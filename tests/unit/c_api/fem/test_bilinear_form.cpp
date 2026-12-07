// Checks CMFEM_BilinearForm_AddDomainIntegratorDiGl against an independent
// 1D spectral-element reference.
//
// On a periodic n^3 hex mesh with order-p Gauss-Lobatto H1 elements, take
// psi = cx(x) cy(y) cz(z) and the lumped mass ML (row sums of the mass matrix),
// and compute ML^-1 K psi with
//   - the Gauss-Lobatto wrapper, partial assembly   -> collocated (SEM) form
//   - the same wrapper, legacy assembly             -> must match PA
//   - the default DiffusionIntegrator, partial      -> exact-stiffness form
// The reference uses the 1D operators A = ML1^-1 K1 and B = ML1^-1 M1:
//   collocated: (A cx) cy cz + cx (A cy) cz + cx cy (A cz)
//   exact:      (A cx)(B cy)(B cz) + (B cx)(A cy)(B cz) + (B cx)(B cy)(A cz)

#include "mfem.hpp"
using namespace mfem;

#include "unit_tests.hpp"

#include "cmfem.h"

#include <cmath>
#include <vector>

namespace
{

using Matrix1D = std::vector<std::vector<double>>;

// Periodic 1D order-p Gauss-Lobatto discretization of [0, 1] with n elements.
struct GllReference1D
{
   int p, n, N;
   std::vector<double> x, ML;
   Matrix1D K, M;

   GllReference1D(int p_, int n_)
      : p(p_), n(n_), N(p_ * n_), x(N), ML(N, 0.0),
      K(N, std::vector<double>(N, 0.0)), M(N, std::vector<double>(N, 0.0))
   {
      // GLL nodes on [-1, 1] from the same 1D points the H1 basis uses.
      const real_t *pts = poly1d.GetPoints(p, BasisType::GaussLobatto);
      std::vector<double> xi(p + 1), c(p + 1, 1.0);
      for (int i = 0; i <= p; i++) { xi[i] = 2.0 * pts[i] - 1.0; }
      for (int i = 0; i <= p; i++)
      {
         for (int k = 0; k <= p; k++) { if (k != i) { c[i] *= xi[i] - xi[k]; } }
      }
      auto lagrange = [&](int i, double s)
      {
         double v = 1.0;
         for (int k = 0; k <= p; k++)
         {
            if (k != i) { v *= (s - xi[k]) / (xi[i] - xi[k]); }
         }
         return v;
      };

      // Gauss-Legendre with p+1 points integrates the degree-2p mass exactly;
      // the GLL weights are the integrals of the Lagrange basis.
      const IntegrationRule &gl = IntRules.Get(Geometry::SEGMENT, 2 * p + 1);
      const double H = 1.0 / n;
      std::vector<double> w(p + 1, 0.0);
      Matrix1D Me(p + 1, std::vector<double>(p + 1, 0.0));
      Matrix1D Ke(p + 1, std::vector<double>(p + 1, 0.0));
      for (int q = 0; q < gl.GetNPoints(); q++)
      {
         const double s = 2.0 * gl.IntPoint(q).x - 1.0;
         const double wq = 2.0 * gl.IntPoint(q).weight;
         for (int i = 0; i <= p; i++)
         {
            w[i] += wq * lagrange(i, s);
            for (int j = 0; j <= p; j++)
            {
               Me[i][j] += (H / 2.0) * wq * lagrange(i, s) * lagrange(j, s);
            }
         }
      }

      // Lagrange derivative matrix D[q][i] = l_i'(xi_q). Gradient products have
      // degree 2p-2, so the GLL rule integrates the 1D stiffness exactly.
      Matrix1D D(p + 1, std::vector<double>(p + 1, 0.0));
      for (int q = 0; q <= p; q++)
      {
         double s = 0.0;
         for (int i = 0; i <= p; i++)
         {
            if (i == q) { continue; }
            D[q][i] = (c[q] / c[i]) / (xi[q] - xi[i]);
            s += D[q][i];
         }
         D[q][q] = -s;
      }
      for (int i = 0; i <= p; i++)
      {
         for (int j = 0; j <= p; j++)
         {
            for (int q = 0; q <= p; q++)
            {
               Ke[i][j] += (2.0 / H) * w[q] * D[q][i] * D[q][j];
            }
         }
      }

      for (int e = 0; e < n; e++)
      {
         for (int i = 0; i <= p; i++)
         {
            const int gi = (p * e + i) % N;
            if (i < p) { x[gi] = (e + (xi[i] + 1.0) / 2.0) * H; }
            ML[gi] += (H / 2.0) * w[i];
            for (int j = 0; j <= p; j++)
            {
               const int gj = (p * e + j) % N;
               K[gi][gj] += Ke[i][j];
               M[gi][gj] += Me[i][j];
            }
         }
      }
   }

   int Index(double coord) const
   {
      coord -= std::floor(coord + 1e-12);
      for (int g = 0; g < N; g++)
      {
         const double d = std::fabs(x[g] - coord);
         if (d < 1e-9 || std::fabs(d - 1.0) < 1e-9) { return g; }
      }
      return -1;
   }

   // (Op f)[g] / ML[g] with f sampled at the 1D nodes.
   double Apply(const Matrix1D &Op, const std::vector<double> &f, int g) const
   {
      double s = 0.0;
      for (int j = 0; j < N; j++) { s += Op[g][j] * f[j]; }
      return s / ML[g];
   }
};

void AddDiGl(BilinearForm &form)
{
   CMFEM_BilinearForm_AddDomainIntegratorDiGl(
      reinterpret_cast<CMFEM_BilinearForm *>(&form));
}

} // namespace

TEST_CASE("CMFEM Gauss-Lobatto diffusion is collocated",
          "[CAPI][PartialAssembly]")
{
   const int p = GENERATE(2, 3, 4);
   const int n = 4;
   CAPTURE(p);

   Mesh base = Mesh::MakeCartesian3D(n, n, n, Element::HEXAHEDRON);
   std::vector<Vector> translations(3, Vector(3));
   for (int d = 0; d < 3; d++)
   {
      translations[d] = 0.0;
      translations[d](d) = 1.0;
   }
   Mesh mesh = Mesh::MakePeriodic(
                  base, base.CreatePeriodicVertexMapping(translations));
   H1_FECollection fec(p, 3);
   FiniteElementSpace fes(&mesh, &fec);
   const int ndofs = fes.GetVSize();

   std::vector<Vector> coords(ndofs, Vector(3));
   Array<int> dofs;
   Vector X(3);
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      fes.GetElementDofs(e, dofs);
      const IntegrationRule &nodes = fes.GetFE(e)->GetNodes();
      ElementTransformation *T = fes.GetElementTransformation(e);
      for (int j = 0; j < dofs.Size(); j++)
      {
         T->Transform(nodes.IntPoint(j), X);
         coords[dofs[j] >= 0 ? dofs[j] : -1 - dofs[j]] = X;
      }
   }

   // Distinct factors per axis so an axis mix-up cannot cancel out.
   auto fx = [](double t) { return std::cos(2 * M_PI * 2 * t); };
   auto fy = [](double t) { return std::cos(2 * M_PI * t + 0.5); };
   auto fz = [](double t) { return std::sin(2 * M_PI * t + 1.0); };
   GridFunction psi(&fes);
   for (int i = 0; i < ndofs; i++)
   {
      psi(i) = fx(coords[i](0)) * fy(coords[i](1)) * fz(coords[i](2));
   }

   BilinearForm mass(&fes);
   mass.AddDomainIntegrator(new MassIntegrator());
   mass.Assemble();
   Vector ones(ndofs), ML(ndofs);
   ones = 1.0;
   mass.Mult(ones, ML);

   auto apply = [&](BilinearForm &form)
   {
      form.Assemble();
      Vector Kpsi(ndofs);
      form.Mult(psi, Kpsi);
      for (int i = 0; i < ndofs; i++) { Kpsi(i) /= ML(i); }
      return Kpsi;
   };

   BilinearForm gllPA(&fes), gllLegacy(&fes), exactPA(&fes);
   gllPA.SetAssemblyLevel(AssemblyLevel::PARTIAL);
   exactPA.SetAssemblyLevel(AssemblyLevel::PARTIAL);
   AddDiGl(gllPA);
   AddDiGl(gllLegacy);
   exactPA.AddDomainIntegrator(new DiffusionIntegrator());
   const Vector hGllPA = apply(gllPA);
   const Vector hGllLegacy = apply(gllLegacy);
   const Vector hExactPA = apply(exactPA);

   GllReference1D ref(p, n);
   std::vector<double> cx(ref.N), cy(ref.N), cz(ref.N);
   for (int g = 0; g < ref.N; g++)
   {
      cx[g] = fx(ref.x[g]);
      cy[g] = fy(ref.x[g]);
      cz[g] = fz(ref.x[g]);
   }

   double scale = 0.0, errColloc = 0.0, errExact = 0.0, errLegacy = 0.0;
   double formGap = 0.0;
   for (int i = 0; i < ndofs; i++)
   {
      const int gx = ref.Index(coords[i](0));
      const int gy = ref.Index(coords[i](1));
      const int gz = ref.Index(coords[i](2));
      REQUIRE((gx >= 0 && gy >= 0 && gz >= 0));
      const double Ax = ref.Apply(ref.K, cx, gx), Bx = ref.Apply(ref.M, cx, gx);
      const double Ay = ref.Apply(ref.K, cy, gy), By = ref.Apply(ref.M, cy, gy);
      const double Az = ref.Apply(ref.K, cz, gz), Bz = ref.Apply(ref.M, cz, gz);
      const double colloc = Ax * cy[gy] * cz[gz] + cx[gx] * Ay * cz[gz] +
                            cx[gx] * cy[gy] * Az;
      const double exact = Ax * By * Bz + Bx * Ay * Bz + Bx * By * Az;
      scale = std::max(scale, std::fabs(colloc));
      errColloc = std::max(errColloc, std::fabs(hGllPA(i) - colloc));
      errExact = std::max(errExact, std::fabs(hExactPA(i) - exact));
      errLegacy = std::max(errLegacy, std::fabs(hGllPA(i) - hGllLegacy(i)));
      formGap = std::max(formGap, std::fabs(colloc - exact));
   }

   REQUIRE(scale > 0.0);
   CHECK(errColloc / scale < 1e-12);
   CHECK(errLegacy / scale < 1e-12);
   CHECK(errExact / scale < 1e-12);
   // The two forms must differ, or the checks above could not tell them apart.
   CHECK(formGap / scale > 1e-6);
}
