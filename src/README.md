# `src/`

This directory contains FunDEMBeta's eight library modules and the test suite. Each module README documents its types, ownership rules, and extension points. Module-prefixed source paths in those READMEs, such as `execution/sphFunctions.h`, are relative to `src/`; bare filenames name files within the module.

| Directory | Responsibility |
| --- | --- |
| [`data/`](data/README.md) | Host Array-of-Structures and device Structure-of-Arrays containers, level-set input objects, and scientific output |
| [`execution/`](execution/README.md) | Shared numerical formulas, [CPU container loops](execution/cpu/README.md), and [CUDA kernels and launchers](execution/cuda/README.md) |
| [`geometry/`](geometry/README.md) | Reusable level-set descriptors, signed-distance grids, and surface storage |
| [`interaction/`](interaction/README.md) | Contacts, bonds, searches, SPH neighborhoods, and virtual-boundary coupling state |
| [`material/`](material/README.md) | Unified bulk materials and symmetric contact-pair coefficients |
| [`math/`](math/README.md) | CPU/CUDA scalar, vector, matrix, quaternion, tolerance, indexing, and optional periodic-coordinate utilities |
| [`particle/`](particle/README.md) | Rigid, level-set, SPH, and virtual particles, and spatial grids |
| [`solver/`](solver/README.md) | Simulation construction, lifecycle, execution modes, time integration, and synchronization |
| [`tests/`](tests/README.md) | CPU/CUDA regression tests and physical integration checks |

## SPH implementation map

| Responsibility | Source |
| --- | --- |
| Configure fluid, coordinate acoustic and solid steps, and capture represented-time state | [SPHDEM.h](solver/SPHDEM.h), [SPHDEM.cpp](solver/SPHDEM.cpp) |
| Declare CPU stages, unified search caches, wall kinematics, and per-owner loads | [sphInteraction.h](interaction/sphInteraction.h) |
| Build CPU neighbor rows and evaluate host stages and boundary loads | [sphInteraction.cpp](interaction/sphInteraction.cpp) |
| Evaluate CUDA fluid stages and wall reactions | [sphInteractionKernel.cu](execution/cuda/sphInteractionKernel.cu) |
| Share host/device fluid formulas | [sphFunctions.h](execution/sphFunctions.h) |

## Build and include paths

The core component's entry point is its top-level [`CMakeLists.txt`](../CMakeLists.txt). Open a terminal in the parent `workplace/` directory containing `FunDEMBeta/` and keep it there for all commands:

```bash
cmake -S FunDEMBeta -B build -DFUNDEM_ENABLE_CUDA=OFF -DBUILD_TESTING=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

CMake exposes this `src/` directory as the build include root. Public include directives keep their module-relative names:

```cpp
#include "solver/solvers.h"
```

Applications should link `FunDEM::FunDEM` to receive the include paths and transitive dependencies. Installation keeps public headers under `include/FunDEM/<module>/`. A single-configuration build places test executables under `build/src/tests/`; invoke CTest from `workplace/` with `--test-dir build`.

These are build/test entry points, not a report that every registered test
passes for a particular configuration. The
[test guide](tests/README.md#current-bond-law-and-regression-scope) separates
current constitutive references from historical campaign results. Record the
actual source revision, build configuration and CTest output for each run.

## Repository-level resources

The [user documentation](../docs/UserGuide.md), [CMake package support](../cmake/README.md), [tutorials](../tutorial/README.md), [examples](../example/README.md), and [validation cases](../validation/README.md) remain outside `src/` at the repository root. Start with the [project README](../README.md) for setup and the first simulation.
