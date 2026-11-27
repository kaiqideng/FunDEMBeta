/**
 * @file SphereDEM.h
 * @brief Declares sphere and sphere-level-set DEM solver extensions.
 */
#pragma once

#include "particle/particle.h"
#include "solver/LSDEM.h"

#include <vector>

namespace fundem
{

/**
 * DEM solver extending LSDEM with spherical particles, sphere-sphere contacts,
 * sphere-LS contacts, and all three supported execution policies.
 */
class SphereDEM : public LSDEM
{
public:
    /** Exposes the common lazy initialization entry point. */
    void initialize() { solver::initialize(); }

    /** Creates a CPU sphere/LS solver targeting @p device for later GPU use. */
    explicit SphereDEM(int device = 0) : LSDEM(device) {}
    /** Creates a sphere/LS solver in the requested execution mode. */
    SphereDEM(executionMode mode, int device = 0) : LSDEM(device) { setExecutionMode(mode); }
    ~SphereDEM() override = default;

    const particleContainer& spheres() const noexcept { return spheres_; }
    const interactionContainer& sphereInteractions() const noexcept { return sphereInteractions_; }
    const interactionContainer& sphereLSInteractions() const noexcept { return sphereLSInteractions_; }

    /** Appends a valid spherical particle and returns its stable index. */
    int addSphere(const particle& value);
    /** Replaces one sphere position before or between solve calls. */
    void setSpherePosition(int particleIndex, const Vec3& value);
    /** Replaces one sphere linear velocity before or between solve calls. */
    void setSphereVelocity(int particleIndex, const Vec3& value);
    /** Replaces one sphere angular velocity before or between solve calls. */
    void setSphereAngularVelocity(int particleIndex, const Vec3& value);
    /** Installs saved kinematics/mass before initialization, retaining this sphere's radius and material owner. */
    void restoreInitialSphere(int particleIndex, const rigidBodyState& value);
    void restoreInitialContacts(std::vector<contact> values, execution::contactType type) override;
    Real resetSphereVelocities(const std::vector<int>& indices, bool resetLinear = true, bool resetAngular = true);
    std::vector<int> removeSpheres(const std::vector<int>& indices);
    std::vector<int> removeLSParticles(const std::vector<int>& indices) override;
    /** Dispatches a valid bond to the sphere-sphere, sphere-LS, or LS-LS store. */
    int addBond(const bond& value) override;

    void setSphereVTUFields(std::vector<sphereVTUField> fields);

protected:
    void uploadRuntimeState(cudaStream_t stream) override;
    /** Mutable sphere storage for derived frontends implementing prescribed kinematics. */
    particleContainer& mutableSpheres() noexcept { return spheres_; }
    /** Derived edits to sphere radii or fixed/movable policy must invalidate diameter-band and index assignments. */
    void invalidateSphereDeviceSearch() noexcept { sphereGridRequired_ = true; }
    /** Mutable sphere interaction storage for derived frontends restoring a saved host state. */
    interactionContainer& mutableSphereInteractions() noexcept { return sphereInteractions_; }
    /** Mutable sphere-LS interaction storage for derived frontends restoring a saved host state. */
    interactionContainer& mutableSphereLSInteractions() noexcept { return sphereLSInteractions_; }
    /** Aggregates sphere and inherited LS solid-system energy. */
    energyRecord systemEnergy() const override;
    /** Accepts CPU, GPU, and sphere-GPU/LS-CPU Hybrid modes. */
    void validateExecutionMode(executionMode value) const override;
    /** Updates sphere and LS storage selection after a mode change. */
    void executionModeChanged(executionMode value) override;
    /** Refreshes sphere material snapshots as well as the inherited LS particles. */
    void refreshParticleMaterial(int materialIndex) noexcept override;
    /** Initializes both sphere and inherited LS host state. */
    void initialize(cpu::mode) override;
    /** Initializes both sphere and inherited LS device state. */
    void initialize(gpu::mode, cudaStream_t stream) override;
    /** Initializes sphere device state and LS host state. */
    void initialize(hybrid::mode, cudaStream_t stream) override;
    /** Advances one all-host sphere/LS step. */
    void advanceCPU(Real timeStep) override;
    /** Advances one all-device sphere/LS step. */
    void advanceGPU(Real timeStep) override;
    /** Advances one sphere-device/LS-host step. */
    void advanceHybrid(Real timeStep) override;
    /** Enqueues sphere state plus inherited LS state to the host. */
    void copySystemDeviceToHost(cudaStream_t stream) override;
    /** Writes sphere output plus inherited LS and interaction output. */
    void writeSystemVTU(int frameIndex) override;
    /** Returns combined sphere and inherited LS device memory. */
    double systemDeviceMemoryGB() const noexcept override;

    /** Adds user-defined sphere loads after all built-in force assembly. */
    virtual void addSphereExternalForceAndTorque(particleContainer::host_container_type&) {}
    /** Device counterpart of the external sphere load hook; work must use @p stream. */
    virtual void addSphereExternalForceAndTorque(particle::device_type, cudaStream_t) {}

    /** Optional frontend kinematics before the native sphere contact search. */
    virtual void beforeSphereContactDetection(cpu::mode) {}
    virtual void beforeSphereContactDetection(gpu::mode, cudaStream_t) {}
    /** Evaluates native sphere contacts; frontends may replace only their force law. */
    virtual void addSphereContactForceAndTorque(Real historyTimeStep, cpu::mode);
    virtual void addSphereContactForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);
    /** Evaluates detected cross-family contacts, with spheres always ordered as masters. */
    virtual void addSphereLevelSetContactForceAndTorque(Real historyTimeStep, cpu::mode);
    virtual void addSphereLevelSetContactForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);

private:
    bool sphereGridRequired_{true};
    std::size_t sphereGridParticleCount_{0};
    Vec3 sphereGridMinimum_{Vec3::zero()};
    Vec3 sphereGridMaximum_{Vec3::zero()};
    executionMode sphereGridMode_{executionMode::CPU};
    /** Returns one mutable sphere after checked stable-index lookup. */
    particle& mutableSphere(int particleIndex);
    /** Assembles all sphere/LS forces in CPU mode. */
    void assembleForceAndTorque(Real historyTimeStep, cpu::mode);
    /** Assembles all sphere/LS forces in GPU mode. */
    void assembleForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);
    /** Assembles sphere device and LS host forces in Hybrid mode. */
    void assembleForceAndTorque(Real historyTimeStep, hybrid::mode, cudaStream_t stream);
    /** Searches and evaluates sphere interactions on the host. */
    void calculateSphereForceAndTorque(Real historyTimeStep, cpu::mode);
    /** Searches and evaluates sphere interactions on the device. */
    void calculateSphereForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);
    /** Evaluates sphere contacts with hybrid synchronization. */
    void calculateSphereForceAndTorque(Real historyTimeStep, hybrid::mode, cudaStream_t stream);
    /** Uploads sphere, interaction, and spatial-grid state. */
    void initializeSphereDevice(cudaStream_t stream);
    /** Enqueues current sphere and sphere-interaction state to the host. */
    void copySphereDeviceToHost(cudaStream_t stream);
    /** Writes sphere particle/contact/bond groups for one frame. */
    void writeSphereVTU(int frameIndex);
    /** Returns sphere-specific device capacity in GiB. */
    double sphereDeviceMemoryGB() const noexcept;

    particleContainer spheres_;                   ///< Spherical rigid particles.
    interactionContainer sphereInteractions_;     ///< Sphere-sphere contacts, bonds, and histories.
    interactionContainer sphereLSInteractions_;   ///< Sphere-LS contacts and bonds.
    spatialGridContainer sphereSpatialGrid_;      ///< Device multi-level sphere grid.
    contactSearch sphereSearch_;                  ///< CPU sphere-sphere search.
    contactSearch sphereLSSearch_;                ///< CPU sphere-LS search.
    std::vector<sphereVTUField> sphereVTUFields_; ///< Optional sphere output fields.
};

} // namespace fundem
