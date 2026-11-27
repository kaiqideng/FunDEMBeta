/**
 * @file SPHDEM.h
 * @brief Declares CPU, GPU, and Hybrid WCSPH coupling to level-set solids.
 */
#pragma once

#include "particle/SPHParticle.h"
#include "particle/virtualParticle.h"
#include "solver/LSDEM.h"
#include "interaction/sphInteraction.h"

#include <cstddef>
#include <vector>

namespace fundem
{

/**
 * Accepted represented-time state for a new acoustic interval. A selected
 * subsystem cannot retain a future endpoint computed with excluded neighbours.
 * Restore preserves physical fields and rebuilds current
 * loads/searches without claiming an uninterrupted leading-interval restart.
 */
struct SPHContinuationState {
    math::Real representedTime{0.0};
    std::vector<SPHParticle> particles;
};

/**
 * Multirate WCSPH solver coupled to rigid level-set solids. SPH may run on CPU
 * or GPU; Hybrid mode keeps LS solids on CPU while SPH remains on the device.
 * Spherical DEM particles are intentionally unavailable.
 */
class SPHDEM : public LSDEM
{
public:
    /** Exposes the common lazy initialization entry point. */
    void initialize() { solver::initialize(); }

    /** Creates a CPU SPH/LS solver targeting @p device for later GPU use. */
    explicit SPHDEM(int device = 0);
    /** Creates an SPH/LS solver in the requested execution mode. */
    SPHDEM(executionMode mode, int device = 0);
    ~SPHDEM() override;

    /** Returns integration storage; use observeCurrentState() for a common-time view between acoustic endpoints. */
    const SPHParticleContainer& SPHParticles() const noexcept { return fluid_.particles_; }
    const virtualParticleContainer& virtualParticles() const noexcept { return virtualParticles_; }

    /** Appends one valid SPH particle after uniform fluid properties are set. */
    int addSPHParticle(const SPHParticle& value);
    /** Appends a batch and returns the first stable index. */
    int addSPHParticles(std::vector<SPHParticle> values);
    /** Appends a cell-centered rectangular lattice of SPH particles. */
    int addSPHBlock(const Vec3& blockMinimum, const int3& particleCount, const Vec3& initialVelocity = Vec3::zero());
    /** Removes LS owners and their samples, preserving surviving local quadrature and remapping ownership. */
    std::vector<int> removeLSParticles(const std::vector<int>& indices) override;
    /** Pure represented-time capture; may share an existing output observation. */
    SPHContinuationState captureContinuationState();
    /** Restores fluid particle fields into a fresh solver at elapsed time zero. */
    void restoreContinuationState(const SPHContinuationState& value);

    Real SPHMaximumVelocity() const noexcept { return fluid_.properties_.maximumVelocity_; }
    Real SPHSoundSpeed() const noexcept { return fluid_.properties_.soundSpeed_; }
    Real SPHSpacing() const noexcept { return fluid_.properties_.spacing_; }
    Real SPHSmoothingLength() const noexcept { return fluid_.properties_.smoothingLength_; }
    Real SPHReferenceDensity() const noexcept { return fluid_.properties_.referenceDensity_; }
    Real SPHDynamicViscosity() const noexcept { return fluid_.properties_.dynamicViscosity_; }
    Real SPHTimeStepLimit() const noexcept { return stepState_.acoustic_.limit_; }
    Real SPHTimeStep() const noexcept { return stepState_.acoustic_.timeStep_; }
    Real SPHAdvectionTimeStepLimit() const noexcept { return stepState_.advection_.limit_; }
    Real SPHAdvectionTimeStep() const noexcept { return stepState_.advection_.timeStep_; }
    int SPHStepInterval() const noexcept { return stepState_.acoustic_.interval_; }
    int SPHAdvectionStepInterval() const noexcept { return stepState_.advection_.interval_; }

    /** Sets uniform SPH discretization and fluid properties shared by all SPH particles. */
    void setSPHProperties(Real spacing, Real smoothingLength, Real referenceDensity, Real dynamicViscosity);
    /** Sets optional translational images for native fluid and virtual-boundary interactions. */
    void setSPHPeriodicDomain(const math::periodicDomain& value);
    const math::periodicDomain& SPHPeriodicDomain() const noexcept { return SPHPeriodicDomain_; }
    /** Sets the configured SPH velocity scale and resets the sound speed to ten times this value. */
    void setSPHMaximumVelocity(Real value);
    void setSPHSoundSpeed(Real value);
    void setSPHParticleVTUFields(std::vector<SPHParticleVTUField> fields);

protected:
    void commitDeferredStateForMutation() override;
    void initializeRuntimeState() override;
    SPHParticleContainer& mutableSPHParticles() noexcept { return fluid_.particles_; }
    virtualParticleContainer& mutableSPHBoundarySamples() noexcept { return virtualParticles_; }
    /** May append host particles and shorten the next interval to 1..plannedSteps.
     * Preserve the existing particle prefix. Seed at least one fluid particle before initialization when LS boundaries are present.
     * The solver uploads the appended tail and refreshes its searches.
     */
    virtual int prepareSPHSources(Real, int plannedSteps) { return plannedSteps; }
    /** Applies prescribed particle fields on the active backend.
     * Advance source bookkeeping only when acceptedStart is true. Other evaluations include reversible observations.
     */
    virtual void applySPHParticleConstraints(Real /*representedTime*/, bool /*acceptedStart*/, cpu::mode) {}
    virtual void applySPHParticleConstraints(Real /*representedTime*/, bool /*acceptedStart*/, gpu::mode, cudaStream_t) {}
    /** Updates sampled boundary quadrature and reports a change.
     * Host initialization follows sample preparation. Host observations use initializing=false.
     */
    virtual bool updateSPHBoundary(bool /*initializing*/, cpu::mode) { return false; }
    virtual bool updateSPHBoundary(gpu::mode, cudaStream_t) { return false; }
    /** Returns the current prescribed-motion mask in LS owner order, or an empty mask.
     * Marked owners supply kinematics from their prescribed trajectory. Their solid mass and inertia are retained.
     */
    virtual std::vector<unsigned char> prescribedLSMotionMask() const { return {}; }
    /** Declares scheduled boundary motion that may start after initialization. */
    void setSPHBoundaryMotionExpected(bool value) noexcept { SPHBoundaryMotionExpected_ = value; }
    /** Accepts CPU, GPU, and SPH-GPU/LS-CPU Hybrid modes. */
    void validateExecutionMode(executionMode value) const override;
    /** Updates fluid and LS storage selection after a mode change. */
    void executionModeChanged(executionMode value) override;
    /** Verifies uniform SPH properties and a usable fluid population. */
    void validateSystemConfiguration() const override;
    /** Initializes host SPH and LS state. */
    void initialize(cpu::mode) override;
    /** Initializes device SPH and LS state. */
    void initialize(gpu::mode, cudaStream_t stream) override;
    /** Initializes device SPH state and host LS boundary state. */
    void initialize(hybrid::mode, cudaStream_t stream) override;
    /** Advances one all-host multirate SPH/LS step. */
    void advanceCPU(Real timeStep) override;
    /** Prepares prescribed motion before boundary sampling and the first solid half kick. */
    virtual void beforeLSParticleDrift(cpu::mode) {}
    /** Prepares device prescribed motion before the leading fluid interval is evaluated. */
    virtual void beforeLSParticleDrift(gpu::mode, cudaStream_t) {}
    /** Apply load-dependent forces and constraints after combining the base and hydraulic loads.
     * The inherited addLSParticleExternalForceAndTorque hook supplies additive loads to the base.
     */
    virtual void finalizeLSParticleLoads(cpu::mode) {}
    virtual void finalizeLSParticleLoads(gpu::mode, cudaStream_t) {}
    /** Advances one all-device multirate SPH/LS step. */
    void advanceGPU(Real timeStep) override;
    /** Advances one SPH-device/LS-host multirate step. */
    void advanceHybrid(Real timeStep) override;
    /** Exposes dense, current-time fluid output without changing the leading interval. */
    void beginOutputSnapshot() override;
    /** Restores leading host buffers after output without changing the integration. */
    void endOutputSnapshot() override;
    /** Retains a synchronized host view while preserving the leading interval for continuation. */
    void beginSolveCompletionSnapshot() override;
    /** Exposes current-time fluid/boundary state and copies inherited LS storage. */
    void copySystemDeviceToHost(cudaStream_t stream) override;
    /** Writes SPH output plus inherited LS and interaction groups. */
    void writeSystemVTU(int frameIndex) override;
    /** Returns combined SPH, boundary, and inherited LS device memory. */
    double systemDeviceMemoryGB() const noexcept override;
    /** Invalidates cached multirate phase and deferred fluid state. */
    void invalidateDeferredState() noexcept override;
    /** Enables restoration of a valid deferred SPH continuation. */
    void resumeContinuation() noexcept override;

private:
    /** Validated uniform fluid properties and their derived constants. */
    struct FluidProperties {
        /** Returns the uniform mass represented by one initially spaced particle. */
        Real particleMass() const noexcept { return referenceDensity_ * spacing_ * spacing_ * spacing_; }
        Real viscousTimeScale() const noexcept
        {
            return dynamicViscosity_ > 0.0 ? referenceDensity_ * smoothingLength_ * smoothingLength_ / dynamicViscosity_ : 0.0;
        }
        /** Creates stage inputs from current properties and gravity. */
        FluidInteractionParameters interactionParameters(const Vec3& gravity, const math::periodicDomain& periodicDomain) const noexcept
        {
            return {smoothingLength_, particleMass(), referenceDensity_, latticeKernelSum3D_, soundSpeed_, dynamicViscosity_, gravity, periodicDomain};
        }

        Real maximumVelocity_{1.0};    ///< Configured design velocity scale.
        Real soundSpeed_{10.0};        ///< Artificial speed of sound.
        Real spacing_{0.0};            ///< Uniform initial particle spacing.
        Real smoothingLength_{0.0};    ///< Kernel smoothing length.
        Real referenceDensity_{0.0};   ///< Equation-of-state reference density.
        Real dynamicViscosity_{0.0};   ///< Dynamic viscosity.
        Real latticeKernelSum3D_{0.0}; ///< Reference three-dimensional lattice kernel sum.
    };

    /** Owns fluid particles and their uniform configuration. */
    struct Fluid {
        SPHParticleContainer particles_;
        FluidProperties properties_;
    };

    /** Fluid fields needed to reconstruct a DEM-time point inside an acoustic interval. */
    struct IntervalStartSample {
        Vec3 position_;
        Vec3 velocity_;
        Real density_;

        struct positionField { inline static constexpr auto member = &IntervalStartSample::position_; };
        struct velocityField { inline static constexpr auto member = &IntervalStartSample::velocity_; };
        struct densityField { inline static constexpr auto member = &IntervalStartSample::density_; };
        using DeviceLayout = deviceLayout<positionField, velocityField, densityField>;
    };
    using IntervalStartStorage = hostAoSDeviceSoA<IntervalStartSample, IntervalStartSample::DeviceLayout>;

    /** One stability limit and its integer-quantized integration interval. */
    struct TimeInterval {
        Real limit_{0.0};    ///< Unquantized stability limit.
        Real timeStep_{0.0}; ///< Quantized physical duration.
        int interval_{1};    ///< DEM steps for acoustics, acoustic steps for advection.
    };

    /** Mutable multirate integration, stability, and neighborhood state. */
    struct StepState {
        IntervalStartStorage intervalStart_; ///< Acoustic-start position, velocity and density.
        TimeInterval acoustic_;       ///< Acoustic stability and DEM-step quantization.
        TimeInterval advection_;      ///< Advection stability and acoustic-step quantization.
        FluidStateStatistics statistics_;  ///< Latest backend-independent fluid extrema.
        Real neighborSearchRadius_{0.0}; ///< Radius valid for the current neighborhood.
        Real timeInAdvectionStep_{0.0};  ///< Represented time since the last grid rebuild.
        int couplingDEMSteps_{0};        ///< Length of the current leading interval, independent of the next acoustic plan.
        int completedDEMSteps_{0};       ///< Completed solid substeps and their complete left-endpoint kinematic samples.

        /** Reset the clocks and counters while retaining the acoustic-start storage. */
        void resetProgress() noexcept
        {
            acoustic_ = {};
            advection_ = {};
            statistics_ = {};
            neighborSearchRadius_ = 0.0;
            timeInAdvectionStep_ = 0.0;
            couplingDEMSteps_ = 0;
            completedDEMSteps_ = 0;
        }

        bool couplingActive() const noexcept { return completedDEMSteps_ < couplingDEMSteps_; }

        /** Advances the advection phase and reports whether its interval has ended. */
        bool advanceAdvectionPhase(Real timeStep) noexcept
        {
            timeInAdvectionStep_ += timeStep;
            const bool completed = timeInAdvectionStep_ + math::defaultTolerance >= advection_.timeStep_;
            if (completed)
                timeInAdvectionStep_ = 0.0;
            return completed;
        }
    };

    enum class SnapshotUse { None, Observation, Retained };

    /** Leading states saved while the host exposes a current-time observation. */
    struct OutputSnapshot {
        SPHParticleContainer::host_container_type SPHParticles_;
        virtualParticleContainer::host_container_type virtualParticles_;
        SnapshotUse use_{SnapshotUse::None};
    };
    bool initialSPHStateRestored_{false}; ///< Skip fresh-fluid resets during the first restored initialization.

    /** Retains accepted owner-local boundary samples, appends new owners, and refreshes shared SPH state. */
    void initializeSPHState();
    /** Creates host neighborhoods and initializes host fluid state. */
    void initializeSPH(cpu::mode);
    /** Shared host-solid KDK schedule for CPU and Hybrid fluid backends. */
    void advanceHostParticles(Real timeStep);
    /** Completes one host SPH and LS force assembly. */
    void assembleForceAndTorque(Real historyTimeStep, cpu::mode);
    /** Completes one device SPH and LS force assembly. */
    void assembleForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);
    /** Saves leading endpoint host buffers and exposes a dense synchronized view. */
    void captureSPHState(cudaStream_t stream, SnapshotUse use);
    /** Restores leading host buffers; no force, history, or device state is changed. */
    void restoreSPHState() noexcept;
    /** Computes a complete leading acoustic interval and replaces only the held hydraulic load. */
    void beginSPHInterval(cudaStream_t stream);
    void requireCompletedSPHStep() const;
    /** Allocates and uploads device fluid and boundary dependencies. */
    void initializeSPHDevice(cudaStream_t stream);
    /** Starts a host advection interval by rebuilding neighborhoods and density. */
    void prepareSPHAdvectionStep(cpu::mode);
    /** Starts a device advection interval by rebuilding grids and density. */
    void prepareSPHAdvectionStep(gpu::mode, cudaStream_t stream);
    /** Invalidates only search caches, without changing fluid phase or forces. */
    void invalidateSPHNeighborhood() noexcept { neighborhood_.invalidate(); }
    /** Refreshes searches, density and viscous forces after population or boundary quadrature changes. */
    void invalidateSPHAdvection() noexcept
    {
        invalidateSPHNeighborhood();
        stepState_.timeInAdvectionStep_ = 0.0;
    }
    /** Rebuilds host neighbors only when motion has exhausted the search skin. */
    void ensureSPHNeighborhood(cpu::mode, bool checkBoundary);
    /** Rebuilds device grids only when motion has exhausted the search skin. */
    void ensureSPHNeighborhood(gpu::mode, cudaStream_t stream, bool checkBoundary);
    /** Shares the DKD and load evaluation schedule across CPU and CUDA. */
    template <bool Host> void advanceSPH(Real interval, cudaStream_t stream = nullptr);
    void advanceCouplingInterval(Real interval, cpu::mode);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    void advanceDeviceCouplingInterval(Real interval, cudaStream_t stream);
#endif
    /** Updates the acoustic limit from host state statistics. */
    void updateSPHAcousticTimeStep(cpu::mode);
    /** Updates the acoustic limit from device-reduced state statistics. */
    void updateSPHAcousticTimeStep(gpu::mode, cudaStream_t stream);
    /** Checks reduced state and computes the common acoustic limit and quantized duration. */
    void updateSPHAcousticTimeStep(const FluidStateStatistics& statistics);
    /** Computes the shared advection search radius from fluid and boundary extrema. */
    void updateSPHNeighborSearchRadius(const BoundaryMotionStatistics& boundaryStatistics);
    /** Updates the advection limit from cached extrema and fluid properties. */
    void updateSPHAdvectionTimeStep();
    /** Quantizes an acoustic limit to an integer multiple of the DEM step. */
    void setSPHAcousticTimeStepFromLimit(Real maximumTimeStep);
    Fluid fluid_;
    virtualParticleContainer virtualParticles_;             ///< Persistent owner-local LS boundary samples, ordered by owner.
    FluidNeighborhood neighborhood_;                       ///< CPU lists, CUDA grids and search reference positions.
    std::vector<SPHParticleVTUField> SPHParticleVTUFields_; ///< Optional SPH output fields.
    virtualParticleCoupling virtualParticleCoupling_;       ///< Host aggregation by LS owner.
    math::periodicDomain SPHPeriodicDomain_{};              ///< Neighbor images; integration keeps continuous physical coordinates.
    StepState stepState_;                             ///< Mutable multirate integration state.
    bool stepInProgress_{false};                            ///< Stays true after an unsuccessful step; partial states cannot be resumed or observed.
    bool SPHBoundaryStatic_{false};                         ///< Whether all LS owners are stationary infinite-mass boundaries.
    bool SPHBoundaryMotionExpected_{false};                 ///< Whether a currently stationary boundary is scheduled to move.
    OutputSnapshot outputSnapshot_;                         ///< Non-destructive synchronization snapshot.
};

} // namespace fundem
