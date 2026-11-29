# `src/execution/`

> **Purpose:** Provide shared numerical formulas and backend execution helpers, with solver flow owned by `solver/`.

## Core Contents

| File | Responsibility |
| --- | --- |
| `motionIntegration.h` | Integrate velocity, angular velocity, position, and unit quaternion |
| `contactDetection.h` | Compute effective mass and shared sphere/level-set contact geometry |
| `contactFunctions.h` | Evaluate normal, sliding, rolling, and torsional response with Coulomb limits |
| `contactMaterialFunctions.h` | Resolve material-pair overrides, Hertz-Mindlin defaults, nodal damping and normal elastic energy identically on CPU/CUDA |
| `bondFunctions.h` | Evaluate bond force/torque, stiffness, and BK mixed-mode fracture energy |
| `sphFunctions.h` | Provide WCSPH interaction formulas, boundary kinematics and periodic neighbor ranges |
| `cpu/` | Apply host integration/force assembly and reusable occupied-cell fixed-radius point queries |
| `cuda/` | Launch CUDA kernels that call these formulas |

## Key Rules

- Place mutable output parameters before read-only inputs.
- Shared numerical formulas use the project's host/device inline macro and contain no allocation, exceptions, or global state. CPU container loops and CUDA launchers are separate backend helpers.
- Use `math::defaultTolerance` and helpers such as `math::isFinite()` for degeneracy checks.
- `inverseMass == 0` means infinite mass. Rigid-body loops skip force-driven velocity and angular-velocity kicks for these bodies; inertia and inverse inertia default to zero matrices. Position and quaternion drift still use the assigned velocity/angular velocity, allowing prescribed wall motion. An infinite-mass body is stationary only when those velocities are zero.
- Renormalize quaternions after integration to prevent long-term orientation drift.

Tangential damping is limited by projection onto the Coulomb disk: compute the trial tangential force, then constrain the combined elastic and damping force to `mu * |normalForce|`. Rolling and torsional components use their corresponding radius, stiffness, and friction limits.

## Extension Guide

- Implement a formula needed by both CPU and CUDA only once in this directory, then call it from object methods or kernels.
- Public headers must compile with both an ordinary C++ compiler and NVCC.
- Do not introduce kernel launches, device allocation, or container lifecycle operations into shared numerical functions.

## Layer Boundary

The shared formulas at the root of `execution/` operate on mathematical values. [`cpu/`](cpu/README.md) contains host container loops and temporary assembly storage. [`cuda/`](cuda/README.md) contains kernel launchers. The `interaction/` module owns histories, SPH neighborhoods, and boundary-coupling accumulators. Solver stages invoke these layers as follows.

```text
solver stage
    -> CPU container loop, interaction component, or CUDA kernel
        -> execution formula
            -> math primitives
```

This boundary keeps the physical equation identical on CPU and GPU. Object methods may organize cached inputs and outputs, but shared equations belong in the root numerical headers. Backend helpers perform the stage requested by the solver; step ordering, simulation time, initialization, and snapshots remain in `solver/`.

## Signed-Distance Sampling Domain

`sampleLevelSetContact()` checks cell coordinates in floating point before
converting them to integer indices. NaN, infinities, extreme coordinates,
scaling overflow and degenerate grid dimensions return zero overlap and
gradient before accessing samples. Interior and lower-boundary points retain
their existing trilinear interpolation. Cell-domain bounds are half-open and
exclude the final grid node. Shared host/CUDA regression cases exercise
these boundaries with an eight-node grid.

## Contact Response Sequence

1. Contact detection supplies point, unit normal, overlap, area, effective mass, and effective radius.
2. Material IDs select one symmetric pair record. Two Boolean switches select the ordinary four-stiffness group and the four-dashpot group; both backends call `resolveContactResponse()`.
3. For positive overlap, the linear normal response uses the signed `k_n*overlap - c_n*v_n`. `normalForceMagnitude` records its absolute value for friction, rotational resistance, and output. Nonpositive overlap returns zero force and clears sliding history.
4. Sliding damping is projected onto the Coulomb disk together with the elastic spring force.
5. Rolling and torsional responses use their own spring state, stiffness, friction coefficient, and lever arm.
6. Force, torque, elastic energies, and updated history values return to the caller.

`calculateLinearContactForce()` receives the already resolved normal and sliding
dashpot coefficients; `calculateSphereRotationalContactTorque()` receives the rolling and
torsional coefficients. Neither function derives damping from restitution or
mass internally. Host contact evaluation and CUDA kernels obtain those physical
coefficients from the same `resolveContactResponse()` call, so explicit damping
and restitution-derived damping follow one policy.

Degenerate contacts return zero response rather than creating non-finite values. Normals should already be normalized by contact construction; guarded normalization remains appropriate when data crosses a public boundary.

The bulk material stores only Young's modulus, Poisson ratio, restitution and
density. Hertz normal force uses both elastic compliances and `sqrt(R*overlap)`;
Mindlin sliding stiffness uses both shear compliances. The normal dashpot uses
the Hertz **tangent** stiffness, and the elastic normal potential is
`(2/5)*Fn_elastic*overlap`.
These definitions follow the material-based Hertz/Mindlin and coefficient-of-restitution
forms in the [LAMMPS granular model documentation](https://docs.lammps.org/pair_granular.html).
Tangential history uses the displacement-history Mindlin no-slip
approximation.

LS nodal detection already stores `m_node = m_pair*A_node/A_patch`.
`nodalDampingWeight()` recovers the same area fraction without a second reduction
or another device field; explicitly supplied pair damping is multiplied by that
fraction. Restitution-derived nodal damping continues using nodal mass and nodal
stiffness. LS-LS always requires both per-area stiffness values; it does not use
the ordinary linear-stiffness switch, and ignores rotational dashpots. For sphere
contacts, disabling the linear-stiffness group selects Hertz-Mindlin, with both
length-scaled rotational stiffnesses equal to the default sliding stiffness.
This equality is FunDEM's prescribed rotational extension, not a classical
Hertz-Mindlin rolling law. Enabling the damping group applies all four
stored dashpots, including zero values. Dashpots can act without their associated
elastic spring, subject to the existing Coulomb limit.

## Bond Response Sequence

Bond formulas consume the current master/slave rigid-body copies, reference
endpoint bases, equivalent length, four stiffnesses, and irreversible damage
state. They calculate force, the bending/torsion moment at the Bond point,
temporary endpoint moments, and four elastic-energy components. A Bond retains
`force()` and the Bond-point `torque()`. Host accessors `masterTorque()` and
`slaveTorque()` derive particle torques from the evaluated response and the
current owning particles. CUDA derives the particle torques locally and
immediately scatters them to particle accumulators. Particle torques include
force lever arms. Damage and section-stress calculations use the Bond-point
moment.

`fractureMode` selects unbreakable, brittle, or progressive-damage behavior.
Strength initiation uses the undamaged trial response; the damage law then
scales the accepted response. Damage is irreversible: a completely failed Bond
cannot heal. The original normal, shear, bending and torsional stiffness inputs
are retained separately from the EVM coefficients. `updateBondDamage()` in
`bondFunctions.h` computes equivalent separation as the Euclidean norm of the
opening and shear energy-equivalent components.

The CPU assembly helpers accept `preserveHistory` for a solver-requested
runtime cache refresh: Contact spring values survive reevaluation and Bond
force evaluation holds the current damage value. Ordinary time steps update
both histories.

## WCSPH Sequence

The shared SPH formulas are split intentionally:

- Wendland kernel value and gradient;
- free-surface position-divergence contribution;
- density reinitialization;
- fluid and wall Riemann density-rate terms;
- pressure acceleration;
- viscous acceleration;
- wall reaction from each fluid acceleration contribution;
- acoustic/advection time-step limits.

The CPU and CUDA backends expose the same two force stages.
`updateSPHViscousForce()` stores the viscous force on fluid particles and
the corresponding wall reaction at advection preparation.
`updateSPHPressureForce()` starts from those stored forces and adds the
pressure contributions at each acoustic midpoint. Both stages use the
shared fluid and wall pair formulas.

The solver builds the search once at advection start and reuses it
throughout the interval. The predictive skin expands the candidate range.
Pair interactions use current separation and physical support `2h`.
The same acoustic-endpoint diagnostic rules feed the host and CUDA reductions.
[Shared SPH state](../interaction/sphInteraction.h)

The fluid advances with drift–kick–drift (DKD), and solid DEM uses
kick–drift–kick (KDK). The solver chooses the acoustic duration before the
fluid update so each required observation uses a synchronized endpoint.
Each acoustic update aggregates virtual-wall reactions
into one world-frame force and torque per LS body. The first solid half kick
uses the previously assembled load. After drift, the solid force assembly
adds the current fluid force and torque to the Contact and Bond loads, then
applies external loads, damping and constraints. CPU and Hybrid assemble
solid loads on the host. GPU assembles them on the device.

The optional `math::periodicDomain` in `FluidInteractionParameters` supplies
minimum-image separations for fluid and virtual-wall terms. Shared
`sphFunctions.h` bounds periodic cell spans and avoids duplicate visits
when a search skin spans an entire periodic direction. The solver validates the
physical support requirement `4h < period`. Fluid coordinates remain continuous
and interactions use periodic images of existing particles. Solid DEM periodic
contacts follow their own application-level policy.

Derived applications can append fluid, prescribe selected fluid fields, and
change effective wall volumes through the solver's stage hooks. The core
continues to own acoustic-stage ordering, search invalidation, and
assembly of fluid force and torque. [SPH stage coordination](../solver/README.md#sph-stage-coordination)

## Review Checklist for a New Formula

- Inputs are finite or safely guarded.
- Mutable output references appear before constant inputs.
- No container, allocation, exception, or global mutable state is introduced.
- CPU and device compilation take equivalent branches.
- Units and sign conventions match the calling object.
- A focused invariant test covers zero, symmetric, and limiting cases.
