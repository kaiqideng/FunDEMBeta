# `cmake/`

> **Purpose:** Store the installed package configuration used by `find_package(FunDEM CONFIG)`.

## Core Contents

| File | Responsibility |
| --- | --- |
| `FunDEMConfig.cmake.in` | Load `FunDEMTargets.cmake` and locate CUDA Toolkit and OpenMP dependencies required by the build |

The root `CMakeLists.txt` generates the version and exported-target files during configuration and installation. Core targets are defined under [`src/`](../src/README.md), which supplies the build-tree include root. This directory contains no solver code.

## Key Rules

- Add every new public library target to the root `FunDEMTargets` export set.
- Add new public dependencies here with `find_dependency()`.
- Use `BUILD_INTERFACE` and `INSTALL_INTERFACE` for build-tree and install-tree include paths.
- Install public headers through `FILE_SET public_headers` to preserve `FunDEM/<module>/...` include paths.

## Extension Guide

When adding an installable module, verify target export, public dependencies, and installed include paths, then test `find_package()` from a separate consumer project.

## Configuration and Export Flow

```text
Root CMake options
    -> detect optional CUDA and OpenMP support
    -> create module targets
    -> compose FunDEM::FunDEM
    -> install headers, libraries, and FunDEMTargets.cmake
    -> generate FunDEMConfig.cmake and version metadata
```

The installed configuration records whether the library was built with CUDA and OpenMP. A consuming project therefore resolves only the dependencies required by that installed package: `CUDAToolkit` is requested for CUDA builds, and `OpenMP::OpenMP_CXX` is requested when host parallelism was enabled successfully.

The core enables OpenMP only after the compiler/runtime passes its required
minimum/maximum reduction check. A serial fallback package does not require
OpenMP merely because its build machine found an insufficient implementation.

The primary consumer target is:

```cmake
find_package(FunDEM CONFIG REQUIRED)
target_link_libraries(my_case PRIVATE FunDEM::FunDEM)
```

Individual exported module targets are implementation-level building blocks. Applications should normally link the aggregate target so compile definitions such as `FUNDEM_HAS_CUDA`, include paths, the C++17 requirement, and transitive libraries remain consistent.

## Installation Checklist

1. Configure with `FUNDEM_INSTALL=ON` and an explicit `CMAKE_INSTALL_PREFIX`.
2. Build before invoking `cmake --install`.
3. Test the install from a separate source and build directory.
4. Point the consumer at the prefix with `CMAKE_PREFIX_PATH` rather than including FunDEM source directories manually.
5. Reinstall after adding a public header or changing exported dependencies.

If `find_package(FunDEM)` succeeds but a header is missing, confirm that the
header belongs to a target `FILE_SET public_headers`. The installed
`solver/SPHDEM.h` declares `SPHContinuationState`.
The interaction target exports `interaction/sphInteraction.h` as an
include dependency of the SPH solver. Include `solver/SPHDEM.h` or
`solver/solvers.h` in a consumer to access the solver and continuation types.

`solver/runtimeParticleMutation.h` is likewise a private implementation helper.
Consumers call the public solver reset/removal methods; they must not include
that helper or depend on its compaction implementation.

The current execution target is a compiled library because it implements the
reusable `cpu::pointGrid` queries. Linking `FunDEM::FunDEM` supplies it
transitively; copying headers alone is insufficient. The public file sets also
install `math/PeriodicDomain.h` and `execution/sphFunctions.h`,
which are dependencies of the SPH and CUDA interfaces. Check those installed
headers from a separate consumer that uses only the installed prefix.
