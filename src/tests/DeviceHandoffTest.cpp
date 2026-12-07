/**
 * @file DeviceHandoffTest.cpp
 * @brief Checks immutable upload reuse and history-neutral runtime edits across execution modes.
 */
#include "data/myLSObject.h"
#include "solver/SphereDEM.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
using namespace fundem;
using math::Real;
using math::Vec3;

void require(bool condition, const char* message)
{
    if (!condition)
        throw std::runtime_error(message);
}

struct History {
    std::vector<Real> values;
    void append(Vec3 v) { values.insert(values.end(), {v.x, v.y, v.z}); }
    explicit History(const SphereDEM& simulation)
    {
        for (const auto* interactions : {&simulation.sphereInteractions(), &simulation.sphereLSInteractions(), &simulation.LSParticleInteractions()})
        {
            values.push_back(Real(interactions->contacts().hostSize()));
            for (const contact& c : interactions->contacts().host())
            {
                values.insert(values.end(), {Real(c.masterParticleIndex()), Real(c.slaveParticleIndex()), Real(c.particleSurfaceNodeIndex())});
                append(c.slidingSpringDeformation());
                append(c.rollingSpringDeformation());
                append(c.torsionalSpringDeformation());
            }
            values.push_back(Real(interactions->bonds().hostSize()));
            for (const bond& b : interactions->bonds().host())
            {
                values.insert(values.end(),
                              {Real(b.masterParticleIndex()),
                               Real(b.slaveParticleIndex()),
                               b.damageFactor(),
                               Real(b.getDamageStarted()),
                               b.getOnsetEffectiveStress(),
                               b.getOnsetEffectiveDisplacement(),
                               b.getMaximumEffectiveDisplacement(),
                               b.getFailureEffectiveDisplacement(),
                               b.getEffectiveFractureEnergy()});
                const auto reference = b.referenceState();
                for (const auto* endpoint : {&reference.master_, &reference.slave_})
                {
                    append(endpoint->normal_);
                    append(endpoint->tangent1_);
                    append(endpoint->tangent2_);
                    append(endpoint->position_);
                }
            }
        }
    }
};

struct Fixture {
    SphereDEM simulation;
    std::filesystem::path directory;
    explicit Fixture(executionMode mode) : simulation(mode)
    {
        directory = std::filesystem::temp_directory_path() / ("fundem-device-handoff-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        simulation.setOutputDirectory(directory.string());
        simulation.setOutputStepInterval(1000000);
        simulation.setVTUOutputEnabled(false);
        simulation.setTimeStep(1.e-6);
        simulation.setGravity(Vec3::zero());
        simulation.setBoundary({-2, -2, -2}, {2, 2, 2});
        simulation.addMaterial(material{1.e9, .25, .8, 1000});
        simulation.setMaterialPair(pair());
        levelset::Sphere geometry{.1};
        geometry.buildSurfaceNode(1);
        geometry.buildLSGrid(.02, 2, false);
        simulation.addGeometry(geometry);
        for (int index = 0; index < 2; ++index)
        {
            particle sphere;
            sphere.setRadius(.1);
            sphere.setMaterial(simulation.materials(), 0);
            sphere.setPosition({.19 * index, -.5, 0});
            sphere.setVelocity({0, .02 * (index ? 1 : -1), 0});
            sphere.setAngularVelocity({.01, .02, .03 * (index ? 1 : -1)});
            simulation.addSphere(sphere);
            LSParticle levelSet;
            levelSet.setGeometry(simulation.geometries(), 0);
            levelSet.setMaterial(simulation.materials(), 0);
            levelSet.setPosition({.19 * index, .5, 0});
            levelSet.setVelocity({0, .02 * (index ? 1 : -1), 0});
            simulation.addLSParticle(levelSet);
        }
        bond connected;
        require(connected.setEquivalentLength(.19), "Bond length was rejected.");
        require(connected.setConnection(simulation.spheres(), 0, 1), "Bond connection was rejected.");
        require(connected.setStiffness(1.e3, 5.e2, 1, 1), "Bond stiffness was rejected.");
        require(connected.setFractureMode(fractureMode::unbreakable), "Bond mode was rejected.");
        require(connected.setDamageFactor(.125), "Retained Bond damage was rejected.");
        simulation.addBond(connected);
        bond broken;
        require(broken.setEquivalentLength(1) && broken.setConnection(simulation.spheres(), 0, simulation.LSParticles(), 0) && broken.setStiffness(1.e3, 5.e2, 1, 1) && broken.setDamageFactor(1),
                "The retained broken Bond fixture was rejected.");
        broken.setFractureMode(fractureMode::unbreakable);
        simulation.addBond(broken);
        simulation.setSpherePosition(1, {.19001, -.5, 0});
    }
    ~Fixture()
    {
        std::error_code ignored;
        std::filesystem::remove_all(directory, ignored);
    }
    static materialPair pair(Real scale = 1)
    {
        materialPair pair{0, 0};
        pair.setLinearStiffness(scale * 2.e4, scale * 1.e4, 1.e3, 1.e3);
        pair.setLevelSetStiffness(scale * 2.e6, scale * 1.e6);
        pair.setFrictionCoefficients(.5, .1, .1);
        return pair;
    }
};

std::vector<Real> continuedState(const SphereDEM& simulation)
{
    History result{simulation};
    result.values.insert(result.values.end(), {simulation.time(), Real(simulation.stepCount())});
    const auto appendBody = [&](const rigidBody& value)
    {
        result.append(value.position());
        result.append(value.velocity());
        result.append(value.angularVelocity());
        result.append(value.force());
        result.append(value.torque());
        const auto rotation = value.orientation();
        result.values.insert(result.values.end(), {rotation.w, rotation.x, rotation.y, rotation.z, value.inverseMass()});
    };
    for (const auto& value : simulation.spheres().host())
        appendBody(value);
    for (const auto& value : simulation.LSParticles().host())
        appendBody(value);
    for (const auto* interactions : {&simulation.sphereInteractions(), &simulation.sphereLSInteractions(), &simulation.LSParticleInteractions()})
    {
        for (const auto& value : interactions->contacts().host())
        {
            result.append(value.point());
            result.append(value.normal());
            result.append(value.force());
            result.append(value.torque());
            result.values.insert(
                result.values.end(),
                {value.overlap(), value.area(), value.normalForceMagnitude(), value.normalElasticEnergy(), value.slidingElasticEnergy(), value.rollingElasticEnergy(), value.torsionalElasticEnergy()});
        }
        for (const auto& value : interactions->bonds().host())
        {
            result.append(value.point());
            result.append(value.normal());
            result.append(value.force());
            result.append(value.torque());
            result.values.insert(result.values.end(), {value.normalElasticEnergy(), value.shearElasticEnergy(), value.bendingElasticEnergy(), value.torsionalElasticEnergy()});
        }
    }
    return result.values;
}

void checkSplitContinuation(executionMode mode)
{
    Fixture uninterrupted{mode};
    Fixture split{mode};
    uninterrupted.simulation.solve(32);
    split.simulation.solve(11);
    const auto initial = split.simulation.deviceTransfers();
    split.simulation.solve(21);
    const auto final = split.simulation.deviceTransfers();
    require(initial.materialUploads == final.materialUploads && initial.geometryUploads == final.geometryUploads && initial.LSMappingRebuilds == final.LSMappingRebuilds &&
                initial.LSGridConfigurations == final.LSGridConfigurations && initial.sphereGridConfigurations == final.sphereGridConfigurations,
            "Unchanged split continuation repeated device initialization.");
    require(continuedState(uninterrupted.simulation) == continuedState(split.simulation), "Split continuation changed particle state, Contact springs/loads or Bond history/loads.");
    std::cout << "DEVICE_HANDOFF_SPLIT_EXACT_PASSED mode=" << int(mode) << " values=" << continuedState(split.simulation).size() << '\n';
}

bool sameStaticWork(const deviceTransferStatistics& first, const deviceTransferStatistics& second)
{
    return first.materialUploads == second.materialUploads && first.materialPairUploads == second.materialPairUploads && first.geometryUploads == second.geometryUploads &&
           first.LSMappingRebuilds == second.LSMappingRebuilds && first.LSGridConfigurations == second.LSGridConfigurations && first.sphereGridConfigurations == second.sphereGridConfigurations;
}

void checkControlsAndInvalidation(executionMode mode)
{
    Fixture fixture{mode};
    auto& simulation = fixture.simulation;
    simulation.solve(8);
    simulation.copyDeviceToHost();
    require(!simulation.sphereInteractions().contacts().host().empty(), "Sphere contacts are required for the handoff regression.");
    require(!simulation.LSParticleInteractions().contacts().host().empty(), "LS contacts are required for the handoff regression.");
    const auto hasSpring = [](const contact& value) { return math::normSquared(value.slidingSpringDeformation()) > 0; };
    require(std::any_of(simulation.LSParticleInteractions().contacts().host().begin(), simulation.LSParticleInteractions().contacts().host().end(), hasSpring),
            "The LS handoff fixture must contain nonzero sliding spring history.");
    require(simulation.sphereLSInteractions().bonds().host().front().damageFactor() == 1, "The retained broken Bond was reactivated.");
    require(math::normSquared(simulation.sphereInteractions().contacts().host().front().slidingSpringDeformation()) > 0, "The handoff fixture must contain nonzero contact history.");
    require(math::normSquared(simulation.sphereInteractions().bonds().host().front().force()) > 0, "The handoff fixture must contain a loaded Bond.");
    const bool device = mode != executionMode::CPU;
    const auto initial = simulation.deviceTransfers();
    require(initial.materialUploads == std::size_t(device) && initial.materialPairUploads == std::size_t(device) && initial.geometryUploads == std::size_t(device),
            "Initial immutable data was uploaded more than once.");
    const auto firstHistory = History{simulation}.values;
    simulation.solve(1);
    require(sameStaticWork(initial, simulation.deviceTransfers()), "Unchanged continuation repeated static device work.");
    simulation.copyDeviceToHost();
    require(History{simulation}.values != firstHistory, "A real integration step did not advance the loaded history.");

    for (int iteration = 0; iteration < 3; ++iteration)
    {
        simulation.prepareRuntimeMutation();
        const auto before = History{simulation}.values;
        const auto transfers = simulation.deviceTransfers();
        const Real time = simulation.time();
        simulation.setGravity({0, 0, iteration & 1 ? 0.0 : .01});
        simulation.setTimeStep(iteration & 1 ? 1.e-6 : 2.e-6);
        simulation.initialize();
        require(time == simulation.time(), "A control refresh advanced the physical clock.");
        require(before == History{simulation}.values, "A control refresh changed Contact or Bond history.");
        require(sameStaticWork(transfers, simulation.deviceTransfers()), "A control-only handoff repeated static device work.");
        simulation.solve(1);
    }

    simulation.prepareRuntimeMutation();
    auto previous = simulation.deviceTransfers();
    simulation.setMaterialPair(Fixture::pair(2));
    simulation.initialize();
    auto current = simulation.deviceTransfers();
    require(current.materialPairUploads == previous.materialPairUploads + std::size_t(device) && current.materialUploads == previous.materialUploads &&
                current.geometryUploads == previous.geometryUploads,
            "Changing a material pair did not invalidate precisely its device coefficients.");
    simulation.solve(1);
    simulation.prepareRuntimeMutation();
    previous = simulation.deviceTransfers();
    simulation.setMaterial(0, material{1.1e9, .26, .75, 1100});
    simulation.initialize();
    current = simulation.deviceTransfers();
    require(current.materialUploads == previous.materialUploads + std::size_t(device) && current.geometryUploads == previous.geometryUploads,
            "Changing a bulk material did not upload its refreshed material data.");
    simulation.solve(1);

    simulation.prepareRuntimeMutation();
    previous = simulation.deviceTransfers();
    simulation.setBoundary(simulation.minimumBoundary(), simulation.maximumBoundary());
    simulation.initialize();
    require(sameStaticWork(previous, simulation.deviceTransfers()), "Equal boundary values invalidated device configuration.");
    simulation.solve(1);
    simulation.prepareRuntimeMutation();
    previous = simulation.deviceTransfers();
    simulation.setBoundary({-3, -3, -3}, {3, 3, 3});
    simulation.initialize();
    current = simulation.deviceTransfers();
    require(current.LSGridConfigurations == previous.LSGridConfigurations + std::size_t(device) && current.sphereGridConfigurations == previous.sphereGridConfigurations + std::size_t(device) &&
                current.geometryUploads == previous.geometryUploads && current.LSMappingRebuilds == previous.LSMappingRebuilds,
            "Boundary changes must reconfigure search without retransferring geometry or mappings.");
    simulation.solve(1);

    simulation.prepareRuntimeMutation();
    previous = simulation.deviceTransfers();
    const int addedMaterial = simulation.addMaterial(material{1.e9, .25, .8, 900});
    materialPair crossPair{0, addedMaterial};
    crossPair.setLinearStiffness(2.e4, 1.e4);
    crossPair.setLevelSetStiffness(2.e6, 1.e6);
    simulation.setMaterialPair(crossPair);
    simulation.initialize();
    current = simulation.deviceTransfers();
    require(current.materialUploads == previous.materialUploads + std::size_t(device) && current.materialPairUploads == previous.materialPairUploads + std::size_t(device) &&
                current.geometryUploads == previous.geometryUploads,
            "Appending material definitions failed to upload the expanded material/pair arrays.");
    simulation.solve(1);

    simulation.prepareRuntimeMutation();
    previous = simulation.deviceTransfers();
    bond addedBond;
    require(addedBond.setEquivalentLength(.19) && addedBond.setConnection(simulation.LSParticles(), 0, 1) && addedBond.setStiffness(1.e3, 5.e2, 1, 1), "Appending an LS Bond was rejected.");
    addedBond.setFractureMode(fractureMode::unbreakable);
    simulation.addBond(addedBond);
    const auto beforeBond = History{simulation}.values;
    simulation.initialize();
    require(sameStaticWork(previous, simulation.deviceTransfers()), "Appending a Bond repeated immutable uploads or search configuration.");
    require(beforeBond == History{simulation}.values, "Appending a Bond altered retained interaction history.");
    simulation.solve(1);

    simulation.prepareRuntimeMutation();
    previous = simulation.deviceTransfers();
    levelset::Sphere otherGeometry{.08};
    otherGeometry.buildSurfaceNode(2);
    otherGeometry.buildLSGrid(.02, 2, false);
    const int geometryIndex = simulation.addGeometry(otherGeometry);
    LSParticle levelSet;
    levelSet.setGeometry(simulation.geometries(), geometryIndex);
    levelSet.setMaterial(simulation.materials(), addedMaterial);
    levelSet.setPosition({1, 1, 1});
    simulation.addLSParticle(levelSet);
    particle sphere;
    sphere.setRadius(.08);
    sphere.setMaterial(simulation.materials(), 0);
    sphere.setPosition({-1, -1, -1});
    simulation.addSphere(sphere);
    const auto beforeAddition = History{simulation}.values;
    simulation.initialize();
    current = simulation.deviceTransfers();
    require(current.geometryUploads == previous.geometryUploads + std::size_t(device) && current.materialUploads == previous.materialUploads &&
                current.LSMappingRebuilds == previous.LSMappingRebuilds + std::size_t(mode == executionMode::GPU) &&
                current.LSGridConfigurations == previous.LSGridConfigurations + std::size_t(device) && current.sphereGridConfigurations == previous.sphereGridConfigurations + std::size_t(device),
            "Structural additions reused stale geometry, mappings or search configuration.");
    require(beforeAddition == History{simulation}.values, "Appending distant particles changed accepted interaction history.");
    simulation.solve(1);

    previous = simulation.deviceTransfers();
    simulation.removeSpheres({2});
    simulation.removeLSParticles({2});
    simulation.initialize();
    current = simulation.deviceTransfers();
    require(current.LSGridConfigurations == previous.LSGridConfigurations + std::size_t(device) && current.sphereGridConfigurations == previous.sphereGridConfigurations + std::size_t(device) &&
                current.geometryUploads == previous.geometryUploads,
            "Removing particles did not reconfigure search or unnecessarily reuploaded immutable geometry.");
    simulation.solve(1);
    previous = simulation.deviceTransfers();
    simulation.resetSphereVelocities({0}, true, true);
    simulation.initialize();
    require(sameStaticWork(previous, simulation.deviceTransfers()), "Velocity reset repeated static device work.");
    simulation.solve(1);
    if (device)
    {
        previous = simulation.deviceTransfers();
        simulation.setExecutionMode(mode == executionMode::GPU ? executionMode::Hybrid : executionMode::GPU);
        simulation.initialize();
        current = simulation.deviceTransfers();
        require(current.LSGridConfigurations > previous.LSGridConfigurations && current.sphereGridConfigurations > previous.sphereGridConfigurations &&
                    current.geometryUploads == previous.geometryUploads,
                "Execution mode changes retained stale search configuration or lost immutable device data.");
    }
    std::cout << "DEVICE_HANDOFF_PASSED mode=" << int(mode) << " ls_contacts=" << simulation.LSParticleInteractions().contacts().hostSize()
              << " nonzero_sphere_and_ls_springs=1 broken_bond_retained=1 contact_history_values=" << History{simulation}.values.size()
              << " geometry_uploads=" << simulation.deviceTransfers().geometryUploads << '\n';
}
void checkSphereOwnerAcrossGridChanges(executionMode mode)
{
    SphereDEM simulation(mode);
    const auto directory = std::filesystem::temp_directory_path() / ("fundem-sphere-owner-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    simulation.setOutputDirectory(directory.string());
    simulation.setVTUOutputEnabled(false);
    simulation.setOutputStepInterval(100000);
    simulation.setGravity(Vec3::zero());
    simulation.setTimeStep(1.e-9);
    simulation.setBoundary({-3, -3, -3}, {15, 3, 3});
    simulation.addMaterial(material{1.e9, .25, .8, 1000});
    simulation.setMaterialPair(Fixture::pair());

    const auto addSphere = [&](Real radius, Real x)
    {
        particle sphere;
        sphere.setRadius(radius);
        sphere.setMaterial(simulation.materials(), 0);
        sphere.setPosition({x, 0, 0});
        simulation.addSphere(sphere);
    };
    addSphere(1.5, 0);
    addSphere(.5, 1.8);

    // Legacy checkpoints could put the larger sphere first when both spheres occupied the same level.
    contact previous;
    require(previous.setMasterSlaveParticle(simulation.spheres(), 0, 1), "Could not create a legacy sphere Contact.");
    previous.setNormal({-1, 0, 0});
    previous.setSlidingSpringDeformation({0, .001, 0});
    previous.setRollingSpringDeformation({0, 0, .002});
    previous.setTorsionalSpringDeformation({.003, 0, 0});
    simulation.restoreInitialContacts({previous}, execution::contactType::sphereSphere);

    const auto checkHistory = [&]
    {
        simulation.observeCurrentState([&](const solver&)
        {
            const auto& contacts = simulation.sphereInteractions().contacts().host();
            require(contacts.size() == 1, "Sphere reconfiguration changed the active Contact count.");
            const auto& c = contacts.front();
            require(c.masterParticleIndex() == 1 && c.slaveParticleIndex() == 0 && c.normal().x > .999,
                    "The smaller mobile sphere must own the pair on both sides of a grid-level change.");
            require(math::norm(c.slidingSpringDeformation() - Vec3{0, -.001, 0}) < 1.e-9 &&
                    math::norm(c.rollingSpringDeformation() - Vec3{0, 0, .002}) < 1.e-9 &&
                    math::norm(c.torsionalSpringDeformation() - Vec3{-.003, 0, 0}) < 1.e-9,
                    "Stored spring histories lost their magnitude or direction.");
        });
    };
    simulation.solve(1);
    checkHistory();
    simulation.prepareRuntimeMutation();
    addSphere(.25, 10); // A distant third sphere moves the original pair into separate grid levels.
    simulation.solve(1);
    checkHistory();
    simulation.removeSpheres({2});
    simulation.solve(1);
    checkHistory();
    std::filesystem::remove_all(directory);
}

} // namespace

int main()
{
    try
    {
        checkSphereOwnerAcrossGridChanges(executionMode::CPU);
        checkSplitContinuation(executionMode::CPU);
        checkControlsAndInvalidation(executionMode::CPU);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        checkSphereOwnerAcrossGridChanges(executionMode::GPU);
        checkSplitContinuation(executionMode::GPU);
        checkControlsAndInvalidation(executionMode::GPU);
        checkSphereOwnerAcrossGridChanges(executionMode::Hybrid);
        checkSplitContinuation(executionMode::Hybrid);
        checkControlsAndInvalidation(executionMode::Hybrid);
#endif
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
