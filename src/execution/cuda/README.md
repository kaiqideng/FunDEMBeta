# `src/execution/cuda/`

> **Purpose:** Provide GPU kernels and host launch interfaces that operate only on device views.

## Core Contents

| File | Responsibility |
| --- | --- |
| `atomicKernel.cuh` | Atomically accumulate `Real` values and vector components |
| `integrationKernel.*` | Integrate linear/angular velocity and position/orientation |
| `spatialGridKernel.*` | Build hashes, sorted indices, and cell begin/end ranges |
| `contactDetectionKernel.*` | Detect neighbors and contacts for three particle combinations and write prefix results |
| `contactForceKernel.*` | Evaluate contact force/torque and atomically accumulate particle loads |
| `bondForceKernel.*` | Refresh bond copies, evaluate damage, and accumulate force/torque |
| `sphInteractionKernel.*` | Advance SPH density and motion and evaluate fluid and wall interactions |

## Key Rules

- Use the `Kernel` suffix for kernel implementation/header pairs and for `__global__` function names.
- Public launch functions do not use the `Kernel` suffix.
- Every launch interface accepts `cudaStream_t`. Launches and copies follow the supplied stream. Calls that return a host decision wait for the relevant stream work.
- Use atomic accumulation only when multiple threads write the same particle force or torque. Private contact, bond, and SPH state is written directly to its own slot.
- Keep public device views with their particle or container type. Keep kernel-specific views in the owning `.cu` file.
- Containers and solvers own device allocation, host/device copies, and solve-stage transitions.

Contact detection exposes three final launch flows: sphere–sphere, sphere–LS, and LS–LS. LS–LS includes a separate area-weighted effective-mass stage. CUDA SPH normally builds its background grids at advection preparation. Exhausted displacement allowances, appended fluid particles, and changed wall quadrature can trigger earlier rebuilds.

## Extension Guide

- Let launchers handle zero-length work, and retain valid-count bounds checks inside kernels.
- Keep sorted-slot indices separate from original particle indices; particle reads use `particleIndex_[sortedIndex]`.
- Initialize traversal output indices and grid levels to `-1`. Read outputs only after `next()` returns true; each successful call must assign every output.
- Never retain host pointers in kernels or assume identical Host AoS and Device SoA memory layouts.
- Do not hide backend checks inside launchers; calling a launcher means the upper layer has already selected the GPU path.
- After changing a host `DeviceLayout`, update the corresponding device views, launchers, and round-trip tests.

## Kernel and Launcher Structure

```text
solver-selected GPU stage
    -> launchFunction(..., stream)
        -> zero-length guard and launch dimensions
        -> XxxKernel<<<grid, block, 0, stream>>>()
        -> cudaGetLastError validation
```

Ordinary launchers enqueue work. A following kernel on the same stream observes prior writes automatically. SPH displacement and state reductions return host results for solver decisions.

## Spatial-Grid Data Flow

1. Calculate one hash and original particle index per particle.
2. Sort hash/index pairs by hash while leaving the particle container untouched.
3. Clear cell ranges.
4. Scan sorted hashes to write `sortedParticleIndexBegin_` and `sortedParticleIndexEnd_`.
5. During search, map `sortedIndex` back through `particleIndex_[sortedIndex]` before reading particle fields.

The multilevel rigid grid reserves a final level for infinite-mass particles. SPH uses uniform fluid and virtual-particle grids; their interaction kernels query cells directly rather than materializing a device neighbor list.

Candidate counting and filling call the same non-inlined
`spatialGridSearch::next()` device traversal. Their candidate sequence and
termination must agree: prefix sums allocate exact owner ranges, and filling
must initialize every slot in those ranges before narrow-phase sampling reads
it. `FunDEM.LSContactSearch.GPU` verifies these invariants using a drum-wall
fixture and dynamic CPU/GPU/Hybrid cases. SDF interpolation and contact-response
formulas continue through the shared execution helpers.

For SPH periodic axes, `launchBuildSPHSpatialGrid()` and
`launchBuildVirtualParticleSpatialGrid()` accept the configured domain. Hashing
uses periodic cell coordinates, while particle fields keep continuous physical
coordinates. The shared cell-range helpers visit each occupied image cell at
most once, and every interaction uses its minimum-image separation. A periodic
wall contribution is accumulated to the original LS owner with its physical
local lever arm. The ordinary DEM contact pipeline follows its own boundary policy.

## Main Launch Pipelines

### DEM contact

```text
build grid -> count candidates -> prefix sum -> grow contact storage
           -> write contacts -> LS effective-mass correction when required
           -> contact force -> atomic particle accumulation
```

### SPH advection/acoustic cycle

```text
each acoustic step:
    refresh moving boundaries and apply source constraints
    -> [advection start: build grids -> free surface -> density reinitialization -> viscous prior force]
    -> [other acoustic starts: check fluid displacement and include walls if the boundary moves]
    -> density half step -> position half step -> check fluid displacement -> pressure force
    -> velocity step -> apply constraints -> position half step -> check fluid displacement -> density half step
    -> apply endpoint constraints -> collect hydraulic loads
```

`FluidNeighborhood` owns both CUDA grids and the saved build positions.
The first density half-step at an advection start uses the fresh grids
directly. Each displacement check compares the relevant positions with their
saved values. Invalid references, changed populations or displacement beyond
half the search skin trigger a grid rebuild. A rebuild within an advection
interval preserves density, viscous prior force and the current advection
phase. During a rebuild, fluid and wall hash kernels mark nonfinite positions.
The first sorted key detects such input before cell ranges are written.
Fluid-state and boundary-kinematics reductions share the CPU diagnostic rules.
[Shared SPH state](../../interaction/sphInteraction.h)

Wall reaction uses atomic additions because many fluid particles can
contribute to one virtual boundary point. Each fluid thread writes its own
density, pressure, prior force and total force. `launchCollectSPHHydraulicLoads()`
clears the per-body hydraulic wrench and accumulates its samples' world-frame
forces and moments at the acoustic update. `launchComposeSPHLoads()` combines
that wrench with the saved Contact and Bond loads. Ordinary GPU force assembly
captures those mechanical loads before composition. The external-load hook and
finalizer run on the same stream after composition, including at an acoustic
refresh. Hybrid downloads the boundary reaction force array and aggregates its
owner loads on the host.

A current-state observation copies the integrated fluid endpoint to the
host after the solid clock reaches the same time. The caller supplies known
synchronization boundaries before an acoustic interval starts. Only the
existing fluid and wall state participates in the observation transfer.

A derived application may append fluid before a new acoustic interval.
Device storage preserves the integrated prefix and uploads the new tail.
The solver refreshes its grids and invalidates the neighbor reference
before the new particles enter an interaction stage. The device constraint
and effective wall volume hooks use the solver stream. Reporting a
quadrature change triggers advection preparation. [SPH stage coordination](../../solver/README.md#sph-stage-coordination)

### Bond moments and runtime refresh

`bondForceKernel` retains each Bond's force and Bond-point bending/torsion
moment. Master/slave particle torques are local temporaries formed from endpoint
moments and force lever arms, then atomically added to the particle torque
arrays. The Bond-point moment stays with the evaluated Bond response.
Failed Bonds clear their retained force, moment, normal and elastic energies
and contribute zero particle load.

The solver coordinates runtime reset or removal. It synchronizes the accepted
state to the host, compacts particles, remaps interactions, and uploads rebuilt
device storage. The history-preserving load refresh runs on the host for GPU
and Hybrid execution. Later integration, contact, and Bond steps resume on
their configured backend. Rebuild device views to reference the current
allocations after a reset or removal.

## Thrust temporary storage

`thrustTemporaryStorage.cuh` owns allocator-copy cleanup status for each host
algorithm scope. Core scans, sorting and SPH reductions use its synchronous
allocation mode. The desktop periodic-contact sorts use stream-ordered
allocation with their existing `par_nosync` policy and CUDA-version fallback.
Both modes keep the supplied stream and algorithm order.

Allocation errors propagate through `checkCuda`. Deallocation records the first
CUDA error through a nonthrowing allocator, preserving an active algorithm
exception. After a successful Thrust return, `check()` reports a recorded cleanup
error. Owners and allocator copies remain alive through the host call; queued
stream-ordered frees retain CUDA stream ownership. The helper adds no device
synchronization or context reset. `FunDEM.ThrustTemporaryStorage.GPU` checks
normal output, cleanup failure reporting and exception preservation in both
supported allocation modes.

## CUDA Error and Stream Rules

- Every function that reads or writes device data accepts `cudaStream_t`.
- Use `host_device_detail::checkCuda()` for runtime API errors and validate every kernel launch.
- Never call `cudaDeviceSynchronize()` inside a launcher.
- Use asynchronous field copies when only force, torque, or another subset is needed.
- Do not use a pointer from a host object as though it addressed device memory.
- Rebuild a device view after any operation that can reallocate its owning container.
