# SPH State, Coupling, and Search Corrections

FunDEM advances SPH with drift-kick-drift (DKD) and solids with
kick-drift-kick (KDK). These sections describe how the solver schedules
coupling, preserves boundary samples, and exposes common-time observations.

| Type | Responsibility |
| --- | --- |
| [`SPHDEM`](../src/solver/SPHDEM.h) | Owns fluid settings, the multirate clock, LS–SPH coupling and observation storage. |
| [`SPHParticle`](../src/particle/SPHParticle.h) | Holds one fluid particle's kinematics, thermodynamic fields and constraint flags. |
| [`virtualParticle`](../src/particle/virtualParticle.h) | Holds one owner-local virtual particle, its current kinematics, quadrature volume and hydraulic force. |
| [`sphInteraction.h`](../src/interaction/sphInteraction.h) | Defines the shared stage inputs, search validity, per-owner loads, CPU interaction stages and wall sampling. |

## 1. Synchronization points and observations

Affected code: the common step and output lifecycle in
`src/solver/solver.cpp` and SPH interval preparation in `src/solver/SPHDEM.cpp`.

For one acoustic interval, SPH advances first. The solids then reach the same
time through ordinary DEM steps. The solver chooses the number of DEM steps
before starting the fluid update. It uses the stability limit and the nearest
required synchronization point. Source transitions may shorten the interval.

- `step()` takes one DEM step and returns at a synchronization point.
- `solve(n)` shortens acoustic intervals at scheduled native output steps and
  ends at the requested DEM step. `solve(0)` synchronizes host data at an
  already synchronized time.
- `step(bound)` takes one DEM step. The positive bound includes that step and
  limits how many steps may remain until the next synchronized observation.
  A bound shorter than the outstanding steps in an active interval is rejected
  before advancement.
- `stepsUntilSynchronized()` returns the outstanding DEM steps in the active
  interval. Zero means the fluid and solids share a clock.

`observeCurrentState(callback)`, immediate native output and physical runtime
edits require a synchronization point. Every observation uses the integrated
fluid endpoint. The host view reads the assembled LS force and torque, evaluates source
constraints on temporary fluid data and presents the current
virtual-wall geometry. Wall acceleration uses the
completed interval's endpoint velocity difference. Before a first completed
interval, wall velocity comes from the current owner and acceleration is zero.
Nested output shares the same view.
Host buffers are restored after the callback, including when it throws.

An interactive application supplies known frame steps, run limits and event
boundaries before starting each interval. An unplanned pause can complete the
outstanding solid steps and report that synchronized time. Different output
or solve boundaries can shorten accepted SPH steps and change subsequent
trajectories. Reading an already synchronized state adds no integration stages.

`captureContinuationState()` exports synchronized time and fluid particle
values. Prepare a fresh solver with its fluid settings, geometry, solids and
matching fluid population before `restoreContinuationState()`. Restoration
uses the recorded fields at elapsed time zero and rebuilds the acoustic plan.
The application retains its own source state.

## 2. A common held-load convention

Affected code includes SPHDEM solid force assembly and the host and CUDA
wall reaction reduction.

CPU, GPU and Hybrid evaluate the fluid reaction once at each acoustic
start. `hydraulicLoads_` stores world force and torque per LS owner.
The reduction uses each virtual sample's lever arm at evaluation time.

The first DEM half kick uses the total already in the LS particle force
and torque fields. At an acoustic boundary, that total still contains the
preceding fluid reaction. After the drift, ordinary DEM assembly clears the
fields, evaluates Contacts and Bonds, and adds the current fluid force and
torque. The inherited `addLSParticleExternalForceAndTorque()` hook adds
external forces and applies damping and constraints before the second half kick. They remain available for the next first half kick.
Initialization assembles the starting load. Gravity enters velocity
integration separately.

| Mode | Wall reaction reduction |
| --- | --- |
| CPU | The host sums each owner's contiguous range. Each lever arm is the world sample position minus the LS owner position. |
| GPU | The device rotates each sample's owner-local position by the owner's current orientation to obtain its world lever arm. |
| Hybrid | The device subtracts the uploaded LS owner position from the world sample position and returns one force and torque per owner to the host. The uploaded position is the torque origin of each owner, including fixed walls. |

The owner load buffer holds the reduced torque. Each wall sample keeps
the reaction force used to form the moment.

## 3. Complete, consistently timed wall kinematics

`SPHDEM::advanceCPU()` and `SPHDEM::advanceGPU()` sample wall-point
velocities through the host and CUDA paths. Hybrid uses the same solid step
as CPU and advances the fluid on the GPU.

At an acoustic boundary, the solver refreshes virtual-particle positions and
normals from the solid poses. The wall velocity supplied to the fluid remains
the average of the left-endpoint point velocities over the preceding solid
interval. Each virtual particle with body-frame position `r_local` has
world velocity `v_point = V + omega × (R * r_local)`, using its owner's
translation velocity `V`, world angular velocity `omega`, and orientation `R`.

When moving boundaries are present, each virtual particle evaluates
`v_point` before the first KDK half kick of every DEM step. The first
left-endpoint sample sets both its running velocity sum and its acoustic
start velocity. Later samples add to the same sum. The acoustic projection
divides each point's sum by the number of completed DEM steps.

The solver evaluates the end point velocity from the completed solid state.
For a completed interval
of `N` solid steps, the virtual-particle acceleration is
`(v_point,end - v_point,start) / (N * DEM_dt)`. The denominator uses the actual
interval duration, including intervals shortened by output, event or source
boundaries. The same calculation applies to force-driven and prescribed LS
owners. Both translational and rotational effects are included through the
endpoint velocities.

At startup and after a deliberate kinematic change, the solver begins a new
reference. Before any complete interval is available it supplies the current
point velocity and zero acceleration. This keeps an event transition or
explicit velocity reset from appearing as a wall acceleration. Fixed walls
remain at zero velocity and acceleration. The resulting averages describe the
preceding interval and enter an explicit, lagged coupling update.

## 4. Hydraulic impulse over one acoustic interval

`SPHDEM::beginSPHInterval()` selects the host `advanceSPH()` overload for
CPU or the CUDA overload for GPU and Hybrid. Both advance fluid by DKD
and reduce wall force and torque before the solid entry points apply KDK.

Let `H = N * delta_t` and let `F_new` be the fluid reaction collected
from the leading SPH step. The first solid half kick reads the preceding
assembled load, including its fluid contribution `F_prev`. The first
post-drift force assembly adds `F_new`. All remaining solid half kicks in
that interval use `F_new`:

```text
fluid: DKD over H, collecting pressure and viscous wall reaction F_new
solid: K(delta_t/2, F_prev), D(delta_t), K(delta_t/2, F_new)
       followed by (N - 1) * [K(delta_t/2, F_new), D(delta_t), K(delta_t/2, F_new)]
I_solid,fluid = delta_t/2 * F_prev + (H - delta_t/2) * F_new
```

The corresponding world torque follows the same half-kick timing. The
equation describes the direct fluid contribution before external controls.
For a changing reaction, the solid and fluid weight the previous and
current forces differently at the interval boundary.

## 5. Retain computed-invalid-state information

Affected code: host density-rate assignment, CUDA density-rate kernel, and existing state-statistics reductions.

The public particle setter continues to reject invalid user input. Internal computed density rates are written to the same field used by the device path instead of silently falling back to a previous finite value. Once a computed rate is nonfinite it remains latched until initialization, so a later finite split stage or particle constraint cannot conceal the earlier failure.

The existing end-of-acoustic-step statistics also inspect density rate, pressure, and position. No full `isValid()` pass was added inside neighbor interactions. Emergency density limits remain a last-resort numerical bound, not a substitute for reporting invalid calculations.

## 6. Build one neighborhood per advection interval

`FluidNeighborhood` owns the CPU fluid and wall candidate lists and the
CUDA fluid and wall grids. The CPU builds both lists with the shared
`pointGrid`, using the bounded grid and periodic settings of the SPH domain.
Initialization builds one search to assemble the
initial fluid force. At each advection start, the solver updates the wall
pose, applies source constraints and builds the active search. The first
neighbor traversal classifies the free surface using the old densities.
A second traversal recomputes density from the kernel sum and writes density
and pressure directly to unconstrained particles. It uses positions and
wall volumes, so all threads can write their own particle's state. The CPU
loops finish in order, and CUDA orders the kernels on the solver stream.
The extra neighbor traversal saves the per-particle density buffer.

CPU reuses those candidate lists and CUDA reuses those grids across the
interval. Both evaluate interactions with current separations and physical
support `2h`. For prediction horizon `T`, the solver estimates each virtual
wall point's travel as `norm(v) * T + 0.5 * norm(a) * T^2`. CPU and CUDA
take the maximum of those per-point estimates to obtain the wall allowance.
Stationary or absent walls contribute zero. Nonfinite wall motion fails
advection preparation.

The fluid allowance uses the larger of the design and measured fluid
speeds together with the measured maximum fluid acceleration. The search
radius adds the greater of twice that fluid allowance and the sum of the
fluid and wall allowances to `2h`. Fluid state validity checks run at the
acoustic endpoint.

Jet emission and changes in the effective wall volume, such as those at a
Jet opening, restart advection before the new search is built. Ordinary
particle motion reuses the current search until the next advection start.
If actual relative motion exceeds the predicted allowance, interactions can
miss eligible neighbors until the next build. Finite endpoint statistics
alone cannot detect those omissions. Device memory reporting includes the
two active grids.

## 7. Safe intervals and application-defined SPH sources

The solver caps acoustic and advection interval ratios to positive values
representable as `int`. The cap preserves the computed stability limit.
The next acoustic interval is quantized once after applying the acoustic limit
and the applicable advection limit or remaining advection duration. The
planned advection duration stays fixed until the next advection interval.
A relative tolerance compares the DEM time step and stability limits, including
at very small acoustic time scales.

`prepareSPHSources(time, plannedSteps)` lets a derived solver append particles
and shorten the next interval to a source transition. Preserve the existing
particle prefix. The solver checks that the count did not shrink and that
the step count stays within the acoustic plan.
Insertion occurs before the acoustic update. CUDA storage preserves the
integrated prefix and initializes the new tail on the solver stream.

Host and device `applySPHParticleConstraints()` hooks evaluate constraints at
the acoustic start, after the kick, and at the acoustic endpoint. Host
observation applies the constraint again at the visible time in a temporary
host view. Only the acoustic start sets `acceptedStart=true` for source
bookkeeping. Constrained particles interact with neighbors, and the density
stages skip their own density updates.

The host and device `updateSPHBoundary()` hooks let applications change
effective wall quadrature. Reporting a change restarts advection preparation,
including viscous prior force. The solver then replaces each owner's fluid force
and torque with the reaction from the updated quadrature.

## 8. Optional minimum-image SPH neighbors

Affected code: `math/PeriodicDomain.h`, `execution/sphFunctions.h`,
CPU `interaction/sphInteraction.cpp`, CUDA `spatialGridKernel.*` and
`sphInteractionKernel.*`, and the `SPHDEM::setSPHPeriodicDomain()` API.

An optional `math::periodicDomain` enables individual Cartesian directions for
fluid/fluid and fluid/virtual-wall interactions in CPU, GPU, and Hybrid modes.
It defaults to all directions disabled. Enabled lengths and bounds must be
finite and valid, and the physical support must satisfy `4h < L` in every
periodic direction. Both SPH-property setup and the domain setter enforce that
condition. The setter rejects changes while initialized, but an identical value
is a no-op. A real change invalidates retained continuation and search state.

Search hashes use wrapped cell coordinates, but physical integration and
synchronized output retain continuous real coordinates. Free-surface, density,
pressure, and viscous terms use minimum-image separations. Shared bounded cell
queries avoid duplicate particle visits when the search skin spans an entire
periodic direction. Wall forces return to the original LS owner with its
physical torque arm. Applications supply their own periodic solid policy.
Device grids, copies, and interaction launchers use the caller's stream.

## 9. Library observations versus application result storage

FunDEMBeta exposes `observeCurrentState()` and the core VTU/DAT output path. A
workbench can build its own frame archive, playback cache, or export format on
top of that observation interface. The application owns its formats and UI
settings. A synchronized particle frame exports physical state for use in a
fresh solver. In-process continuation also retains the current advection
phase, the built neighborhood and coupling loads, and may retain application source
state.

Refer to the application's current user documentation for its storage limits,
cleanup policy, and supported reload behavior, rather than using historical
workbench-version notes as a core-library contract.

## 10. Explicit completed-step state changes

Affected code: `solver::prepareRuntimeMutation()`,
`SPHDEM::commitDeferredStateForMutation()`,
`SPHDEM::initializeRuntimeState()`, and the solid reset/removal interfaces.

Run physical edits on the solver's owning thread at a synchronization point.
`prepareRuntimeMutation()` brings the accepted state to the host before an
edit. SPH invalidates interval and search caches while retaining accepted
particles and the current solver time. The application owns its source
schedule throughout runtime edits.

`resetLSParticleVelocities(indices, resetLinear, resetAngular)` changes only the
selected velocity components; both switches default to `true`. The sphere
counterpart, `resetSphereVelocities()`, has the same contract. Each returns
only the kinetic energy removed by the selected reset.
`removeLSParticles()` compacts solids and returns an old-to-new particle map.
Incident Contacts are removed, retained Contacts keep their springs, and any
Bond referencing a removed solid is rejected. Neither operation deletes SPH
fluid particles. Their lifetime policy is outside this library.

The next initialization preserves accepted virtual-wall samples for existing LS
owners: local position, local normal and sample order remain fixed. New LS
owners receive samples on the same fixed world lattice when fluid is available.
For spacing `s`, its sample origin is `(s/2, s/2, s/2)`. Subsequent sampling
uses this origin regardless of fluid motion or insertion order. LS removal
retains surviving samples in order and remaps owner indices. A legal explicit
spacing or smoothing-length change invalidates the old discretization before
the next initialization.

World positions and normals are refreshed from each current rigid owner pose.
The boundary hook updates active virtual-particle volumes during initialization.
After runtime initialization, the first DEM left-endpoint sample starts
each wall point's new velocity sum and reference. The next acceleration
difference therefore measures motion from the new state after a velocity
reset or kinematic event change. Force and torque live in separate
per-owner storage.
The solver refreshes owner mappings, SPH neighborhoods, coupling references and
current forces. Contact history is held fixed and Bond damage evolution is
disabled during the zero-history-time force refresh. GPU and Hybrid upload
the accepted host samples and fluid state, rebuild their searches and reduce
the fluid reaction on the device. The Contact and Bond refresh runs on the
host. In GPU mode, the solver uploads the refreshed LS fields before adding
the hydraulic contribution and applying load controls. The new acoustic
plan starts at the represented time. Generic cache preparation belongs here; event
definitions, convergence thresholds and archive timelines belong to applications.

These operations intentionally alter the physical state or model. A pause at a
synchronization point retains the current solver and its accepted state.
Use observation for inspection and reserve runtime mutation for physical edits.

## Focused verification

The regression suites cover:

- `SPHCPUStateTest` / `SPHStateTest`: synchronized output, nested and throwing observers, and continuation under a fixed synchronization schedule;
- `SPHCouplingTest`: held torque under rotation, reaction impulse with a known external-force budget, reuse of the assembled load at the first half kick, complete wall kinematics, and non-mutating observations;
- `SPHRobustnessTest`: invalid-rate latching, fresh-grid coordinate guards, buffered pairs entering physical support, and extreme interval conversion.

The CTest targets include `FunDEM.SPHState.CPU`, `FunDEM.SPHCoupling` and
`FunDEM.SPHRobustness`. CUDA-enabled builds also register `FunDEM.SPHState` and
`FunDEM.SPHRobustness.GPU`. The coupling fixture exercises GPU and Hybrid where
CUDA is enabled. [Core test registration](../src/tests/CMakeLists.txt)

The September review verified its earlier CPU/CUDA corrections. Those historical
results are not evidence that a later coupling change has been tested: the
focused suites must be run for the actual CPU, GPU, and Hybrid builds being
delivered. Packaging also requires checks on the actual supported delivery
platform. Tiny regression tests are not substitutes for full hydrostatic,
impact-force, periodic-flow, or long-duration FSI convergence studies.

## Deliberately unchanged model choices

Density reinitialization still uses `max(rho_sum, rho0)`, matching the SPHinXsys FreeSurface scalar update at [commit 5dec24e](https://github.com/Xiangyu-Hu/SPHinXsys/blob/5dec24e4731e5ad8e45cc7f7191cda19871f410f/src/shared/particle_dynamics/fluid_dynamics/density_summation.hpp#L29-L32). Older paper variants and the NearFreeStream branch are different choices, not automatic replacements.

No unverified gradient-correction or particle-shifting model was enabled. The methodological references remain the [dual-criteria paper](https://arxiv.org/abs/1905.12302) and [multi-resolution FSI paper](https://arxiv.org/abs/1911.13255). Constrained particles contribute to neighbor interactions and skip their own density evolution.
