# `src/particle/`

> **Purpose:** Define moving objects, particle containers, SPH source descriptors, and the multilevel spatial grid without owning contact search or solver control flow.

## Core Contents

```text
pointMass
├── rigidBody
│   └── particle
│       └── LSParticle
├── SPHParticle
└── virtualParticle
```

| Type | Responsibility |
| --- | --- |
| `pointMass` | Position, velocity, force, and inverse mass |
| `rigidBody` | Orientation, angular velocity, torque, and inertia tensors |
| `particle` | Radius, material index, and DEM state for an ordinary sphere |
| `LSParticle` | Level-set geometry reference, grid, surface, and mass properties |
| `SPHParticle` | Density, pressure, density rate, and free-surface state |
| `virtualParticle` | Owner-local geometry, effective volume, sampled world kinematics, and reaction force at an SPH wall sample |
| `spatialGrid` | Particle background grid with at most four levels |

## Key Rules

### Containers and Device Data

- User-insertable objects use `isValid()` and container ownership to prevent invalid or duplicate insertion; internal helper objects do not.
- Every particle container uses Host AoS/Device SoA storage, and only fields declared in `DeviceLayout` enter the GPU.
- Host references to material/geometry containers and CPU calculation copies never become device pointers.
- Uniform SPH properties are owned by `SPHDEM`, not repeated in every `SPHParticle`.
- `virtualParticle` objects are generated internally by the solver and cannot be inserted directly by users.

### Level-Set Geometry

Each host-side `LSParticle` copies the referenced geometry range to reduce indirection during CPU search. GPU kernels retain only the geometry index and read a separate `LSGeometryContainer` device view. Geometry or particle changes therefore require device data to be reinitialized by the solver.

Fixed level-set geometry has zero volume and zero unit-density inertia. An `LSParticle` using it keeps zero inverse mass and zero inertia tensors, representing an infinite-mass rigid body.

### Spatial Grid

The spatial grid consists of two storage groups:

- `spatialGridParticle`: stores `hash_` and the original particle `index_` for each sorted slot; the device fields are `particleHash_` and `particleIndex_`.
- `spatialGridCell`: stores `sortedParticleIndexBegin_` and `sortedParticleIndexEnd_` for each cell.
- `spatialGrid`: stores boundaries, cell size, dimensions, and the two containers above.

`particleIndex_[sortedIndex]` maps a sorted slot back to the original particle container. The particle container itself is never reordered, so contact and history indices remain stable after rebuilding the grid.

The multilevel grid supports at most four levels. Finite-mass particles are assigned to the earlier levels by size, while infinite-mass particles occupy a dedicated final level so they become the slave in cross-level pairs.

## Extension Guide

- Add a new state field to `DeviceLayout` only when GPU calculations require it.
- Put formulas shared by CPU and GPU in `execution/` instead of duplicating them in particle classes.
- Add ownership and `isValid()` only to types that users can insert directly; keep internal temporary types simple.
- Use `math::defaultTolerance` for degeneracy checks instead of hard-coded tiny values.

## State Inheritance and Device Layout

The moving-object types generally extend the base `DeviceLayout`. Virtual wall samples select the base position, velocity, and force fields explicitly:

| Layer | Added dynamic state |
| --- | --- |
| `pointMass` | Position, velocity, force, inverse mass |
| `rigidBody` | Orientation, angular velocity, torque, inertia, inverse inertia |
| `particle` | Radius and material index |
| `LSParticle` | Geometry index only; grid/surface arrays are shared through the geometry container |
| `SPHParticle` | Density, pressure, density rate, free-surface and constraint flags, viscous prior force |
| `virtualParticle` | Local position and normal, effective volume, LS owner index, world normal, acceleration and viscous prior force |

The host object may contain additional references or vectors. Their absence from `DeviceLayout` is intentional. Kernel code receives lightweight device views assembled from the active field arrays.

## Mass and Motion Semantics

`inverseMass == 0` always means infinite mass. `pointMass::setMass()` converts
a finite mass greater than `math::defaultTolerance` into its inverse; other
inputs produce zero inverse mass. `rigidBody::setMassAndInertia()` additionally
requires an invertible inertia tensor; otherwise it resets mass, inertia,
and inverse inertia to the infinite-mass state.

`rigidBodyState` and `rigidBody::restoreState()` provide a separate validated
transport path for already accepted world kinematics and exact cached inverse
mass/inertia tensors. Invalid state is rejected without changing the body;
valid state preserves the supplied unit orientation and clears net force and
torque. Infinite mass requires both inertia tensors to be zero, and finite
mass requires a consistent finite inverse tensor. This path does not bind a
material/geometry or recompute mass properties. Use the solver's fresh-only
`restoreInitialSphere()` / `restoreInitialLSParticle()` wrappers for inserted
particles; source net loads are not part of the body-state payload.

The four shared integration operations are:

1. Linear velocity from force, inverse mass, gravity, and time step.
2. Angular velocity from torque and current orientation/inertia.
3. Position from velocity.
4. Unit-quaternion orientation from angular velocity.

Infinite-mass rigid bodies skip force/gravity-driven linear and angular
velocity updates. Their position and orientation still advance from their
assigned linear and angular velocities. Thus an infinite-mass boundary can
move kinematically; infinite mass does not by itself mean a stationary pose.
Prescribed velocities are application-controlled rather than generated by
force acceleration.

Solver-supported runtime removal preserves surviving particle objects and
returns an old-to-new index map. Use `removeSpheres()` or
`removeLSParticles()` rather than erasing a host vector: the solver also
remaps contacts, rejects removal of bonded endpoints, and rebuilds device
storage. Indices are stable between such explicit compactions; consumers
must apply the returned map after removal. `resetSphereVelocities()` and
`resetLSParticleVelocities()` accept independent `resetLinear` and
`resetAngular` switches, both `true` by default. They clear only the selected
velocity components and return only the kinetic energy removed, without
deleting those particles or changing the other components.

## Level-Set Particle Representation

An `LSParticle` has two intentionally different geometry access paths:

- Host CPU search reads the copied grid and surface ranges stored with the particle for contiguous access.
- CUDA kernels read the shared `LSGeometryContainer` through `geometryIndex_` to avoid repeating geometry arrays on the device.

`setGeometry()` reads the volume, bounding radii, and unit-density inertia from the descriptor. The physical radius determines size ordering, and `searchBoundingRadius()` supplies the conservative extent for contact search. Volume and inertia combine with the material density to give the rigid-body mass and inertia. Fixed geometry stores zero volume and inertia so the rigid body has infinite mass.

An LS–LS Contact stores its master-local surface-node index. Each expanded `surfaceNodeMapping` row pairs that index and the LS owner with the shared geometry surface-node index used for device reads.

## SPH and Virtual Particles

SPH material properties are uniform solver configuration. A user-created `SPHParticle` supplies position and velocity; insertion assigns mass and reference density. CPU and GPU interaction stages update density, pressure, density rate, force, and free-surface state.

Each new LS owner is sampled once when fluid is available. With SPH spacing
`s`, the fixed world lattice has sample origin `(s/2, s/2, s/2)` and spacing
`s` along each axis. The LS grid is interpolated at each candidate point.
Solid-side samples within a two-smoothing-length boundary band receive one
lattice-cell volume.

Within the same solver, later initialization retains existing owner-local positions, normals and sample order and appends samples only for new LS owners. Fluid motion or an LS pose change therefore leaves the accepted local discretization intact. Coupling refreshes world positions and normals from the current owner pose, together with velocity, acceleration and loads. An application boundary hook can set a sample's active volume while retaining its local geometry and slot. Removing LS owners keeps surviving samples in order and remaps their owner indices through the returned compaction map. A legal explicit spacing or smoothing-length change invalidates the sampling and causes a fresh generation on the next initialization.

`VirtualParticleMotion` owns the host owner ranges. A moving wall sample
evaluates its world velocity from the current rigid owner at each DEM left
endpoint. Its velocity field holds the running sum until the next acoustic
projection publishes the mean. The first sample initializes that sum and
saves the start point velocity. Acceleration uses the difference between the
end and start point velocities over the actual interval duration. Startup
uses the current point velocity and zero acceleration. CPU, GPU and Hybrid
use the same calculation.
[Boundary coupling implementation](../interaction/sphInteraction.h).

## Spatial-Grid Ownership

Grid sorting reorders only `(hash, particleIndex)` records. It never reorders the particle container. Cell ranges refer to sorted slots, and `particleIndex_[sortedIndex]` maps back to stable user insertion indices. When adding a grid field, keep this distinction explicit in both host names and device views.

For rigid multilevel grids, size bands reduce unnecessary cell traversal for large diameter ratios. Infinite-mass particles occupy the final level to enforce slave ordering in cross-level pairs. SPH grids are uniform because smoothing length is shared by the whole fluid.

Do not confuse this particle/device grid with
[`cpu::pointGrid`](../execution/cpu/README.md#fixed-radius-point-queries). The
latter indexes arbitrary host point arrays for conservative candidate queries
and exact fixed-radius pair generation; it carries no mass, radius, contact or
periodic-boundary semantics. Neither grid may reorder solver-owned particles.

## Common Failure Modes

- A sphere is invalid: set a positive radius and assign a unified material from the destination solver.
- An LS particle is invalid: assign a unified material and a valid geometry from the destination solver.
- Mass remains infinite: check geometry volume, material density, and inertia invertibility.
- Device state appears stale: reinitialize or perform the appropriate host/device copy after changing host configuration.
- Contact indices change unexpectedly: do not reorder or erase solver-owned host objects directly; after supported runtime removal, apply the returned old-to-new map to application references.
