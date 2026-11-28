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

    /** Returns integration storage. Use observeCurrentState() at a synchronized acoustic endpoint. */
    const SPHParticleContainer& SPHParticles() const noexcept { return fluid_.particles_; }
    const virtualParticleContainer& virtualParticles() const noexcept { return virtualParticles_; }
    /** Returns the solid steps needed to reach the active acoustic endpoint. */
    int stepsUntilSynchronized() const noexcept override;

    /** Appends one valid SPH particle after uniform fluid properties are set. */
    int addSPHParticle(const SPHParticle& value);
    /** Appends a batch and returns the first stable index. */
    int addSPHParticles(std::vector<SPHParticle> values);
    /** Appends a cell-centered rectangular lattice of SPH particles. */
    int addSPHBlock(const Vec3& blockMinimum, const int3& particleCount, const Vec3& initialVelocity = Vec3::zero());
    /** Removes LS owners and their virtual particles, preserving surviving local quadrature and remapping ownership. */
    std::vector<int> removeLSParticles(const std::vector<int>& indices) override;
    /** Captures the synchronized endpoint and can share an existing output observation. */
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
    virtualParticleContainer& mutableVirtualParticles() noexcept { return virtualParticles_; }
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
     * Host initialization follows virtual-particle preparation. Host observations use initializing=false.
     */
    virtual bool updateSPHBoundary(bool /*initializing*/, cpu::mode) { return false; }
    virtual bool updateSPHBoundary(gpu::mode, cudaStream_t) { return false; }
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
    /** Applies external loads and constraints to the result of Contact/Bond plus fluid load assembly. */
    virtual void applySolidLoadControls(const LSParticleContainer::host_container_type&, std::vector<ForceAndTorque>&) {}
    /** Receives solid kinematics and the device arrays for the assembled loads. */
    virtual void applySolidLoadControls(LSParticle::device_type, cudaStream_t) {}
    /** Advances one all-device multirate SPH/LS step. */
    void advanceGPU(Real timeStep) override;
    /** Advances one SPH-device/LS-host multirate step. */
    void advanceHybrid(Real timeStep) override;
    /** Exposes synchronized fluid and wall output at an acoustic endpoint. */
    void beginOutputSnapshot() override;
    /** Restores host integration buffers after output. */
    void endOutputSnapshot() override;
    /** Retains synchronized endpoint output for the caller of solve(). */
    void beginSolveCompletionSnapshot() override;
    /** Exposes current-time fluid/boundary state and copies inherited LS storage. */
    void copySystemDeviceToHost(cudaStream_t stream) override;
    /** Writes SPH output plus inherited LS and interaction groups. */
    void writeSystemVTU(int frameIndex) override;
    /** Returns combined SPH, boundary, and inherited LS device memory. */
    double systemDeviceMemoryGB() const noexcept override;
    /** Invalidates cached multirate phase and deferred fluid state. */
    void invalidateDeferredState() noexcept override;
    /** Restores the host integration buffers before resuming. */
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

    /** One stability limit and its integer-quantized integration interval. */
    struct TimeInterval {
        Real limit_{0.0};    ///< Unquantized stability limit.
        Real timeStep_{0.0}; ///< Quantized physical duration.
        int interval_{1};    ///< DEM steps for acoustics, acoustic steps for advection.
    };

    /** Mutable multirate integration, stability, and neighborhood state. */
    struct StepState {
        TimeInterval acoustic_;       ///< Acoustic stability and DEM-step quantization.
        TimeInterval advection_;      ///< Advection stability and acoustic-step quantization.
        Real maximumFluidVelocity_{0.0};     ///< Latest fluid speed bound.
        Real maximumFluidAcceleration_{0.0}; ///< Latest fluid acceleration bound.
        Real neighborSearchRadius_{0.0}; ///< Radius valid for the current neighborhood.
        Real timeInAdvectionStep_{0.0};  ///< Represented time since the last grid rebuild.
        int couplingDEMSteps_{0};        ///< Length of the current leading interval, independent of the next acoustic plan.
        int completedDEMSteps_{0};       ///< Completed solid substeps and their complete left-endpoint kinematics.

        bool couplingActive() const noexcept { return completedDEMSteps_ < couplingDEMSteps_; }
        Real completedDuration(Real DEMTimeStep) const noexcept { return completedDEMSteps_ * DEMTimeStep; }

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

    /** Host integration buffers retained while exposing a synchronized endpoint. */
    struct OutputSnapshot {
        SPHParticleContainer::host_container_type SPHParticles_;
        virtualParticleContainer::host_container_type virtualParticles_;
        SnapshotUse use_{SnapshotUse::None};
    };
    bool initialSPHStateRestored_{false}; ///< Skip fresh-fluid resets during the first restored initialization.

    /** Retains accepted owner-local virtual particles, appends new owners, and refreshes shared SPH state. */
    void initializeSPHState();
    /** Initializes fluid state and loads for the selected backend. */
    void initializeSPH(cpu::mode);
    void initializeSPH(gpu::mode, cudaStream_t stream);
    /** Shared solid KDK schedule, with host or device integration. */
    template <bool Host> void advanceSolidStep(Real timeStep, cudaStream_t stream);
    void assembleForceAndTorque(Real historyTimeStep, cpu::mode);
    void assembleForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);
    void applyLSParticleLoads(cpu::mode);
    void applyLSParticleLoads(gpu::mode, cudaStream_t stream);
    void kickSolid(Real halfTimeStep, cpu::mode);
    void kickSolid(Real halfTimeStep, gpu::mode, cudaStream_t stream);
    /** Exchanges the host Contact/Bond fields with applied loads during a reversible observation. */
    void swapHostSolidLoads() noexcept;
    /** Saves host integration buffers and exposes a synchronized endpoint view. */
    void captureSPHState(cudaStream_t stream, SnapshotUse use);
    /** Restores host integration buffers without updating the device. */
    void restoreSPHState() noexcept;
    /** Computes a leading acoustic interval and assembles the total load for its first solid kick. */
    void beginSPHInterval(cudaStream_t stream);
    int planSPHInterval(cudaStream_t stream);
    void requireCompletedSPHStep() const;
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    void collectHydraulicLoads(gpu::mode, cudaStream_t stream);
#endif
    /** Starts a host advection interval by rebuilding neighborhoods and density. */
    void prepareSPHAdvectionStep(cpu::mode);
    /** Starts a device advection interval by rebuilding grids and density. */
    void prepareSPHAdvectionStep(gpu::mode, cudaStream_t stream);
    /** Refreshes searches, density and viscous forces after population or boundary quadrature changes. */
    void invalidateSPHAdvection() noexcept
    {
        neighborhood_.invalidate();
        stepState_.timeInAdvectionStep_ = 0.0;
    }
    /** Rebuilds host neighbors only when motion has exhausted the search skin. */
    void ensureSPHNeighborhood(cpu::mode, bool checkBoundary);
    /** Rebuilds device grids only when motion has exhausted the search skin. */
    void ensureSPHNeighborhood(gpu::mode, cudaStream_t stream, bool checkBoundary);
    /** Updates boundary/source state and checks the acoustic-start neighborhood. */
    template <bool Host> void prepareFluidAcousticStep(Real start, cudaStream_t stream);
    template <bool Host> void applyFluidConstraints(Real representedTime, bool acceptedStart, cudaStream_t stream);
    template <bool Host> void driftFluid(Real halfStep, cudaStream_t stream);
    /** Shares the DKD and load evaluation schedule across CPU and CUDA. */
    template <bool Host> void advanceSPH(Real interval, cudaStream_t stream = nullptr);
    /** Updates the SPH time limits from host state statistics. */
    void updateSPHTimeSteps(cpu::mode, bool startAdvection);
    /** Updates the SPH time limits from device-reduced state statistics. */
    void updateSPHTimeSteps(gpu::mode, cudaStream_t stream, bool startAdvection);
    /** Quantizes the acoustic step against the updated or remaining advection interval. */
    void updateSPHTimeSteps(const FluidStateStatistics& statistics, bool startAdvection);
    /** Computes the shared advection search radius from fluid and boundary extrema. */
    void updateSPHNeighborSearchRadius(const BoundaryMotionStatistics& boundaryStatistics);
    Fluid fluid_;
    virtualParticleContainer virtualParticles_;             ///< Persistent owner-local LS virtual particles, ordered by owner.
    FluidNeighborhood neighborhood_;                       ///< CPU lists, CUDA grids and search reference positions.
    std::vector<SPHParticleVTUField> SPHParticleVTUFields_; ///< Optional SPH output fields.
    VirtualParticleMotion boundaryMotion_;
    FluidForceAndTorqueContainer hydraulicLoads_;                         ///< Held fluid force and torque for each LS owner.
    AppliedLoadContainer appliedLoads_;                       ///< Final force and torque for the solid half kick.
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    class HybridTorqueOrigins
    {
    public:
        const Vec3* upload(const LSParticleContainer::host_container_type& solids, cudaStream_t stream);
        double deviceMemoryGB() const noexcept { return static_cast<double>(capacity_) * sizeof(Vec3) / (1024.0 * 1024.0 * 1024.0); }

    private:
        host_device_detail::deviceArray<Vec3> positions_;
        std::size_t capacity_{0};
    };
    HybridTorqueOrigins hybridTorqueOrigins_;
#endif
    math::periodicDomain SPHPeriodicDomain_{};              ///< Neighbor images; integration keeps continuous physical coordinates.
    StepState stepState_;                             ///< Mutable multirate integration state.
    bool stepInProgress_{false};                            ///< Stays true after an unsuccessful step; partial states cannot be resumed or observed.
    bool SPHBoundaryStatic_{false};                         ///< Whether all LS owners are stationary infinite-mass boundaries.
    bool SPHBoundaryMotionExpected_{false};                 ///< Whether a currently stationary boundary is scheduled to move.
    OutputSnapshot outputSnapshot_;                         ///< Non-destructive synchronization snapshot.
};

} // namespace fundem
