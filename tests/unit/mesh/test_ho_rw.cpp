// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

#include "mfem.hpp"
#include "unit_tests.hpp"

namespace mfem
{

TEST_CASE("MFEM High-Order Read/Write", "[Mesh]")
{
   std::string mesh_fname = GENERATE(mfem::test::TestsDataPath("ref-segment.mesh"),
                                     mfem::test::TestsDataPath("ref-triangle.mesh"),
                                     mfem::test::TestsDataPath("ref-square.mesh"),
                                     mfem::test::TestsDataPath("ref-tetrahedron.mesh"),
                                     mfem::test::TestsDataPath("ref-cube.mesh"),
                                     mfem::test::TestsDataPath("ref-prism.mesh"),
                                     mfem::test::TestsDataPath("ref-pyramid.mesh"),
                                     mfem::test::TestsDataPath("ref-pyramid.mesh-pyr0"),
                                     mfem::test::TestsDataPath("tinyzoo-2d.mesh"),
                                     mfem::test::TestsDataPath("tinyzoo-3d.mesh"),
                                     mfem::test::TestsDataPath("tinyzoo-3d.mesh-pyr0")
                                    );

   auto order = GENERATE(1, 2, 3, 4);
   auto discont = GENERATE(0, 1);
   int pyrtype = 1;

   std::size_t d = mesh_fname.rfind("-");
   if (d == mesh_fname.length() - 5)
   {
      mesh_fname.resize(mesh_fname.length() - 5);
      pyrtype = 0;
   }

   CAPTURE(mesh_fname);
   CAPTURE(order);
   CAPTURE(discont);
   CAPTURE(pyrtype);

   int ne = mesh_fname == mfem::test::TestsDataPath("tinyzoo-2d.mesh") ? 2 :
            (mesh_fname == mfem::test::TestsDataPath("tinyzoo-3d.mesh") ? 4 : 1);

   Mesh mesh(mesh_fname, 1, 1);
   REQUIRE(mesh.GetNE() == ne);

   const int dim = mesh.Dimension();

   const char * fe_coll_name = NULL;
   if (order > 1 )
   {
      mesh.SetCurvature(order, discont == 1, dim, 1, pyrtype);
      fe_coll_name = mesh.GetNodes()->FESpace()->FEColl()->Name();
   }

   CAPTURE(fe_coll_name);

   std::ostringstream oss;
   mesh.Print(oss);

   std::istringstream iss(oss.str());
   Mesh imesh(iss);

   REQUIRE(imesh.GetNE() == ne);
}

} // namespace mfem
