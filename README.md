                    Finite Element Discretization Library
                                   __
                       _ __ ___   / _|  ___  _ __ ___
                      | '_ ` _ \ | |_  / _ \| '_ ` _ \
                      | | | | | ||  _||  __/| | | | | |
                      |_| |_| |_||_|   \___||_| |_| |_|

                               https://mfem.org

[MFEM](https://mfem.org) is a modular parallel C++ library for finite element
methods. Its goal is to enable high-performance scalable finite element
discretization research and application development on a wide variety of
platforms, ranging from laptops to supercomputers.

We welcome contributions and feedback from the community. Please see the file
[CONTRIBUTING.md](CONTRIBUTING.md) for additional details about our development
process.

* For build instructions, see the file [INSTALL](INSTALL).

* A Zig 0.17.1 build script is available for the current MFEM library build:
  run `zig build`.

* Copyright and licensing information can be found in files [LICENSE](LICENSE) and [NOTICE](NOTICE).

* The best starting point for new users interested in MFEM's features is to
  review the examples and miniapps at https://mfem.org/examples.

* MFEM's Docker images are maintained in the [mfem/containers](https://github.com/mfem/containers) repository.

Conceptually, MFEM can be viewed as a finite element toolbox that provides the
building blocks for developing finite element algorithms in a manner similar to
that of MATLAB for linear algebra methods. In particular, MFEM provides support
for arbitrary high-order H1-conforming, discontinuous (L2), H(div)-conforming,
H(curl)-conforming and NURBS finite element spaces in 2D and 3D, as well as many
bilinear, linear and nonlinear forms defined on them. It enables the quick
prototyping of various finite element discretizations, including Galerkin
methods, mixed finite elements, Discontinuous Galerkin (DG), isogeometric
analysis, hybridization and Discontinuous Petrov-Galerkin (DPG) approaches.

MFEM includes classes for dealing with a wide range of mesh types: triangular,
quadrilateral, tetrahedral and hexahedral, as well as surface and topologically
periodic meshes. It has general support for mesh refinement, including local
conforming and non-conforming (AMR) adaptive refinement. Arbitrary element
transformations, allowing for high-order mesh elements with curved boundaries,
are also supported.

When used as a "finite element to linear algebra translator", MFEM can take a
problem described in terms of finite element-type objects, and produce the
corresponding linear algebra vectors and fully or partially assembled operators,
e.g. in the form of global sparse matrices or matrix-free operators. The library
includes simple smoothers and Krylov solvers, such as PCG, MINRES and GMRES, as
well as support for sequential sparse direct solvers from the SuiteSparse
library. Nonlinear solvers (the Newton method), eigensolvers (LOBPCG), and
several explicit and implicit Runge-Kutta time integrators are also available.

MFEM supports MPI-based parallelism throughout the library, and can readily be
used as a scalable unstructured finite element problem generator. Starting with
version 4.0, MFEM offers support for GPU acceleration, and programming models,
such as CUDA, HIP, OCCA, RAJA and OpenMP. MFEM-based applications require
minimal changes to switch from a serial to a highly-performant MPI-parallel
version of the code, where they can take advantage of the integrated linear
solvers from the hypre library. Comprehensive support for other external
packages, e.g. PETSc, SUNDIALS and libCEED is also included, giving access to
additional linear and nonlinear solvers, preconditioners, time integrators, etc.

For examples of using MFEM, see the [examples/cpp/](examples/cpp) and [miniapps/](miniapps)
directories, as well as the OpenGL visualization tool GLVis which is available
at https://glvis.org.

## Upstream provenance

This Zig package is **4.10.0+cec2c875c07a**. It is based on upstream MFEM
[v4.10](https://github.com/mfem/mfem/releases/tag/v4.10), released September 1,
2026, plus **805 commits**, through
[`cec2c875c07ae296f5e270cce81aa3eeb7401cea`](https://github.com/mfem/mfem/commit/cec2c875c07ae296f5e270cce81aa3eeb7401cea)
(December 1, 2026). This is a development snapshot after the release.
MFEM's native version remains **4.10.1 (development)**, with Git description
`v4.10-805-gcec2c875c07a`; the Zig package uses the last release plus the
upstream commit to identify its source baseline precisely.

Downstream changes replace the Make/CMake build with Zig 0.17.1, move the
public C++ source and headers under `core/` and C++ examples under
`examples/cpp/`, resolve installed runtime data paths, and add a C API,
translated `cmfem` Zig module, serial C examples, agent notes, and Zig CI.
The upstream release history is retained in [CHANGELOG](CHANGELOG).

## Zig build and ARKODE

See [INSTALL](INSTALL) for requirements, build options, and supported targets.
The default configuration builds the serial, double-precision MFEM library.
`zig build examples`, `zig build c_examples`, and `zig build miniapps` build
supported executables; `zig build test` builds and runs the supported tests.

ARKODE **6.9.0** (shared SUNDIALS **7.9.0**) is pinned to the published
[`ae21a3911a8cb6eb9d0a042ca90f66d8dc87cdd3`](https://github.com/mm318/arkode-zig/commit/ae21a3911a8cb6eb9d0a042ca90f66d8dc87cdd3)
commit and package hash in `build.zig.zon`. Its Kompute dependency is also
pinned remotely. MFEM enables the ARKODE subset of its SUNDIALS integration;
CVODE and KINSOL are outside this build's dependency set.

The C wrappers track the upstream object layouts at this baseline. Implicit
ODE stage-variable selection uses `CMFEM_ODESolver_SetImplicitVariableType`
after `CMFEM_ODESolver_Init`, matching the updated MFEM solver API.

The public C header is `c_api/cmfem.h`. Zig consumers can import the `cmfem`
module exported by this package. Example-specific adapters remain under
`examples/c/adapters/` and are separate from the public C header.

## License

MFEM is distributed under the terms of the BSD-3 license. All new contributions
must be made under this license. See [LICENSE](LICENSE) and [NOTICE](NOTICE) for
details.

SPDX-License-Identifier: BSD-3-Clause <br>
LLNL Release Number: LLNL-CODE-806117 <br>
DOI: 10.11578/dc.20171025.1248
