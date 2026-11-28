/**
 * @file LSDEM.h
 * @brief Declares the level-set DEM solver and shared solid-system services.
 */
#pragma once

#include "data/vtuOutput.h"
#include "geometry/LSGeometry.h"
#include "interaction/contactSearch.h"
#include "interaction/interactionContainer.h"
#include "material/materialPair.h"
#include "particle/LSParticle.h"
#include "particle/spatialGrid.h"
#include "solver/solver.h"

#include <cstddef>
#include <vector>

namespace fundem
{

namespace levelset
{
class LSInfo;
}

/** Successful device uploads/configuration work over this solver's lifetime. */
struct deviceTransferStatistics {
    std::size_t materialUploads{0};
    std::size_t materialPairUploads{0};
    std::size_t geometryUploads{0};
    std::size_t LSMappingRebuilds{0};
    std::size_t LSGridConfigurations{0};
    std::size_t sphereGridConfigurations{0};
    std::size_t LSStateUploads{0};
    std::size_t sphereStateUploads{0};
};

/**
 * Base level-set DEM solver owning materials, reusable geometries, rigid
 * LS particles, interactions, and CPU/GPU search infrastructure.
 */
class LSDEM : public solver
{
public:
    /** Exposes the common lazy initialization entry point. */
    void initialize() { solver::initialize(); }

    using Real = math::Real;
    using Vec3 = math::Vec3;

    /** Creates a CPU LS solver targeting @p device if GPU mode is selected later. */
    explicit LSDEM(int device = 0) : solver(device) {}
    ~LSDEM() override = default;
    LSDEM(const LSDEM&) = delete;
    LSDEM& operator=(const LSDEM&) = delete;
    LSDEM(LSDEM&&) = delete;
    LSDEM& operator=(LSDEM&&) = delete;

    const deviceTransferStatistics& deviceTransfers() const noexcept { return deviceTransfers_; }
    const materialContainer& materials() const noexcept { return materials_; }
    const materialPairContainer& materialPairs() const noexcept { return materialPairs_; }
    const LSGeometryContainer& geometries() const noexcept { return geometries_; }
    const LSParticleContainer& LSParticles() const noexcept { return LSParticles_; }
    const interactionContainer& LSParticleInteractions() const noexcept { return LSParticleInteractions_; }

    /** Appends one unified material and all new unordered pairs, preserving existing pair indices. */
    int addMaterial(const material& value);
    /** Replaces one bulk material between solves, refreshing particle mass/inertia while retaining fixed bodies and kinematics. */
    void setMaterial(int materialIndex, const material& value);
    /** Replaces one existing material-pair configuration before initialization or between solves. */
    void setMaterialPair(const materialPair& value);
    /** Appends one built LSInfo, copying its prepared local coordinates and cached integral properties. */
    int addGeometry(const levelset::LSInfo& value);
    /** Appends a valid LS particle whose material and geometry belong here. */
    int addLSParticle(const LSParticle& value);
    /** Appends a valid LS-LS bond referencing this solver's particle container. */
    virtual int addBond(const bond& value);

    /** Replaces one LS-particle position before or between solve calls. */
    void setLSParticlePosition(int particleIndex, const Vec3& value);
    /** Replaces one LS-particle linear velocity before or between solve calls. */
    void setLSParticleVelocity(int particleIndex, const Vec3& value);
    /** Replaces one LS-particle angular velocity before or between solve calls. */
    void setLSParticleAngularVelocity(int particleIndex, const Vec3& value);
    /** Installs exact saved kinematics/mass on an existing fresh LS particle without changing geometry/material ownership. */
    void restoreInitialLSParticle(int particleIndex, const rigidBodyState& value);
    /** Replaces saved host contact history before the first initialization; geometry/search caches are rebuilt later. */
    virtual void restoreInitialContacts(std::vector<contact> values, execution::contactType type);
    /** Completed-step reset: independently select linear/angular velocity; pose and interaction memory remain. */
    Real resetLSParticleVelocities(const std::vector<int>& indices, bool resetLinear = true, bool resetAngular = true);
    /** Removes complete particles between advances, returning old-to-new indices (-1 for removed). */
    virtual std::vector<int> removeLSParticles(const std::vector<int>& indices);

    void setLSParticleVTUFields(std::vector<LSParticleVTUField> fields);
    void setContactVTUFields(std::vector<contactVTUField> fields);
    void setBondVTUFields(std::vector<bondVTUField> fields);

protected:
    void initializeRuntimeState() override;
    /** Uploads accepted host runtime state and reconstructs device search histories only. */
    virtual void uploadRuntimeState(cudaStream_t stream);
    bool preservingInteractionHistory() const noexcept { return preservingInteractionHistory_; }
    void setPreservingInteractionHistory(bool value) noexcept { preservingInteractionHistory_ = value; }
    /** Constructs an LS base directly in a derived solver's execution mode. */
    LSDEM(int device, executionMode mode) : solver(device, mode) { LSParticles_.setUseDevice(mode == executionMode::GPU); }
    /** Aggregates LS-particle, contact, and bond energy. */
    energyRecord systemEnergy() const override;
    /** Accepts only execution modes supported by a pure LS solver. */
    void validateExecutionMode(executionMode value) const override;
    /** Updates LS container storage selection after a mode change. */
    void executionModeChanged(executionMode value) override;
    /** Initializes LS search and interaction state on the host. */
    void initialize(cpu::mode) override;
    /** Initializes LS geometry, particles, search, and interactions on the device. */
    void initialize(gpu::mode, cudaStream_t stream) override;
    /** Rejects unsupported pure-LS hybrid initialization. */
    void initialize(hybrid::mode, cudaStream_t stream) override;
    /** Advances one host LS-DEM step. */
    void advanceCPU(Real timeStep) override;
    /** Advances one device LS-DEM step. */
    void advanceGPU(Real timeStep) override;
    /** Rejects unsupported pure-LS hybrid advancement. */
    void advanceHybrid(Real timeStep) override;
    /** Enqueues LS particle and interaction copies to host. */
    void copySystemDeviceToHost(cudaStream_t stream) override;
    /** Writes LS particle, contact, and bond VTU groups. */
    void writeSystemVTU(int frameIndex) override;
    /** Returns memory allocated by LS device containers. */
    double systemDeviceMemoryGB() const noexcept override;

    /** Adds user-defined LSParticle loads after built-in force assembly.
     * SPHDEM also evaluates this hook after refreshing the hydraulic load at an acoustic boundary.
     * Compute loads from the supplied state without advancing history here.
     */
    virtual void addLSParticleExternalForceAndTorque(LSParticleContainer::host_container_type&) {}
    /** Optional frontend kinematics at the force-evaluation pose, before host LS contact detection. */
    virtual void beforeLSParticleContactDetection(cpu::mode) {}
    /** Optional streamed frontend kinematics at the force-evaluation pose. */
    virtual void beforeLSParticleContactDetection(gpu::mode, cudaStream_t) {}
    /** Evaluates detected LS contacts; boundary adapters may append image contacts while reusing the native response. */
    virtual void addLSParticleContactForceAndTorque(Real historyTimeStep, cpu::mode);
    virtual void addLSParticleContactForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);
    /** Device counterpart of the external LS load hook; work must use @p stream. */
    virtual void addLSParticleExternalForceAndTorque(LSParticle::device_type, cudaStream_t) {}
    /** Shared validated append path used by derived solvers. */
    int appendMaterial(const material& value);
    /** Refreshes host material snapshots for particles using one changed material; derived families extend this hook. */
    virtual void refreshParticleMaterial(int materialIndex) noexcept;
    /** Reports missing per-area stiffness for LS material combinations that can interact. */
    void validateContactMaterials() const;
    /** Verifies that a bond type and container ownership match this solver. */
    void validateBondForAddition(const bond& value) const;
    /** Appends a validated LS-LS bond and invalidates backend state. */
    int appendLSParticleBond(const bond& value);

    LSParticleContainer& mutableLSParticles() noexcept { return LSParticles_; }
    interactionContainer& mutableLSParticleInteractions() noexcept { return LSParticleInteractions_; }
    spatialGridContainer& mutableLSParticleSpatialGrid() noexcept { return LSParticleSpatialGrid_; }
    const std::vector<contactVTUField>& contactVTUFields() const noexcept { return contactVTUFields_; }
    const std::vector<bondVTUField>& bondVTUFields() const noexcept { return bondVTUFields_; }

    /** Assembles LS contact, bond, and user loads on the host; gravity is applied during velocity integration. */
    void assembleLSParticleForceAndTorque(Real historyTimeStep, cpu::mode);
    /** Assembles LS contact, bond, and user loads on the device; gravity is applied during velocity integration. */
    void assembleLSParticleForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);
    /** Searches and evaluates LS contacts and bonds on the host. */
    void calculateLSParticleForceAndTorque(Real historyTimeStep, cpu::mode);
    /** Searches and evaluates LS contacts and bonds on the device. */
    void calculateLSParticleForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream);

    /** Uploads LS geometry, particle, mapping, interaction, and grid state. */
    void initializeLSParticleDevice(cudaStream_t stream);
    /** Reuses diameter bands and index assignments until population, bounds or mode change. */
    void initializeLSParticleSearchDevice(cudaStream_t stream);
    /** Derived model edits that change LS radius, fixed/movable policy or geometry bindings must invalidate search configuration. */
    void invalidateLSDeviceSearch() noexcept { LSMappingRequired_ = LSGridRequired_ = true; }
    deviceTransferStatistics& mutableDeviceTransfers() noexcept { return deviceTransfers_; }
    /** Copies only LS force and torque fields required by hybrid assembly. */
    void copyLSParticleForceAndTorqueToHost(cudaStream_t stream);

private:
    deviceTransferStatistics deviceTransfers_;
    bool materialUploadRequired_{true};
    bool materialPairUploadRequired_{true};
    bool geometryUploadRequired_{true};
    bool LSMappingRequired_{true};
    bool LSGridRequired_{true};
    std::size_t LSMappedParticleCount_{0};
    std::size_t LSGridParticleCount_{0};
    Vec3 LSGridMinimum_{Vec3::zero()};
    Vec3 LSGridMaximum_{Vec3::zero()};
    executionMode LSGridMode_{executionMode::CPU};
    bool preservingInteractionHistory_{false}; ///< Suppress irreversible updates during an explicit runtime cache refresh.
    /** Returns one mutable LS particle after checked stable-index lookup. */
    LSParticle& mutableLSParticle(int particleIndex);

    materialContainer materials_;                         ///< Append-only shared material definitions.
    materialPairContainer materialPairs_;                 ///< Symmetric contact coefficients, including same-material pairs.
    LSGeometryContainer geometries_;                      ///< Append-only reusable level-set geometries.
    LSParticleContainer LSParticles_;                     ///< Rigid level-set particles.
    interactionContainer LSParticleInteractions_;         ///< LS-LS contacts, bonds, ranges, and histories.
    spatialGridContainer LSParticleSpatialGrid_;          ///< Device multi-level LS search grid.
    contactSearch LSParticleSearch_;                      ///< CPU LS-LS contact search.
    std::vector<LSParticleVTUField> LSParticleVTUFields_; ///< Optional LS output fields.
    std::vector<contactVTUField> contactVTUFields_;       ///< Optional contact output fields.
    std::vector<bondVTUField> bondVTUFields_;             ///< Optional bond output fields.
};

} // namespace fundem
