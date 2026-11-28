#include "data/myLSObject.h"
#include "solver/SPHDEM.h"
#include "interaction/sphInteraction.h"

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
#include "execution/cuda/sphInteractionKernel.cuh"
#endif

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

void requireNear(const Vec3& value, const Vec3& expected, const char* message, Real tolerance = 1.0e-10)
{
    if (!math::isFinite(value) || !math::isFinite(expected) || math::norm(value - expected) > tolerance * (1.0 + math::norm(expected)))
    {
        std::cerr << message << ": got " << value.x << ',' << value.y << ',' << value.z << "; expected " << expected.x << ',' << expected.y << ',' << expected.z << '\n';
        throw std::runtime_error(message);
    }
}

LSParticle syntheticOwner()
{
    LSParticle owner;
    static_cast<rigidBody&>(owner).setMassAndInertia(2.0, math::Mat3::diagonal({3.0, 3.0, 3.0}));
    return owner;
}

void testGroupedBoundaryLoads()
{
    LSParticleContainer owners;
    for (int index = 0; index < 3; ++index)
        owners.host().push_back(syntheticOwner());
    owners.host()[2].setPosition({2.0, 0.0, 0.0});
    virtualParticleContainer virtualParticles;
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    virtualParticles.host().emplace_back(Vec3::unitY(), Vec3::unitY(), 1.0, 0);
    virtualParticles.host().emplace_back(Vec3::unitZ(), Vec3::unitZ(), 1.0, 2);
    VirtualParticleMotion coupling;
    coupling.initialize(virtualParticles, owners);
    FluidForceAndTorqueContainer loads;
    virtualParticles.host()[0].setForce({0.0, 1.0, 0.0});
    virtualParticles.host()[1].setForce({-2.0, 0.0, 0.0});
    virtualParticles.host()[2].setForce({4.0, 0.0, 0.0});
    const Vec3 baseForce{1.0, 0.0, 0.0};
    const Vec3 baseTorque{2.0, 0.0, 0.0};
    owners.host()[0].setForce(baseForce);
    owners.host()[1].setForce(baseForce);
    owners.host()[1].setTorque(baseTorque);
    coupling.collectForceAndTorque(virtualParticles, owners, loads);
    addSPHForceAndTorque(owners, loads);
    const auto& particles = owners.host();
    requireNear(particles[0].force(), {-1.0, 1.0, 0.0}, "Grouped loads must retain base force and add each sample once");
    requireNear(particles[0].torque(), {0.0, 0.0, 3.0}, "Grouped samples must sum each owner's torques");
    requireNear(particles[1].force(), baseForce, "An empty owner must retain its base force");
    requireNear(particles[1].torque(), baseTorque, "An empty owner must retain its base torque");
    requireNear(particles[2].force(), {4.0, 0.0, 0.0}, "Owner ranges must skip empty ranges");
    requireNear(particles[2].torque(), {0.0, 4.0, 0.0}, "Torque must use the associated owner's position");

    virtualParticles.host()[0].setForce({1.0e20, 0.0, 0.0});
    virtualParticles.host()[1].setForce(Vec3::zero());
    coupling.collectForceAndTorque(virtualParticles, owners, loads);
    owners.host()[0].setForce(baseForce);
    addSPHForceAndTorque(owners, loads);
    virtualParticles.host()[0].setForce(Vec3::zero());
    coupling.collectForceAndTorque(virtualParticles, owners, loads);
    owners.host()[0].setForce(baseForce);
    addSPHForceAndTorque(owners, loads);
    requireNear(particles[0].force(), baseForce, "Replacing a dominant hydraulic force must restore the original base force", 0.0);
}

void testHeldWorldTorqueAndKDKBudget()
{
    LSParticleContainer owners;
    owners.host().push_back(syntheticOwner());
    virtualParticleContainer virtualParticles;
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    VirtualParticleMotion coupling;
    coupling.initialize(virtualParticles, owners);
    FluidForceAndTorqueContainer loads;
    const Vec3 oldForce = Vec3::unitY();
    virtualParticles.host()[0].setForce(oldForce);
    coupling.collectForceAndTorque(virtualParticles, owners, loads);

    LSParticle& owner = owners.host()[0];
    const Real halfAngle = math::pi / 8.0;
    owner.setOrientation({std::cos(halfAngle), 0.0, 0.0, std::sin(halfAngle)});
    addSPHForceAndTorque(owners, loads);
    const Vec3 oldTorque = owner.torque();
    requireNear(oldTorque, Vec3::unitZ(), "A rotated owner must retain the last world torque until fluid refresh");

    constexpr int stepCount = 5;
    constexpr Real step = 0.01;
    constexpr Real halfStep = 0.5 * step;
    constexpr Real interval = stepCount * step;
    const Vec3 externalForce{0.3, 0.0, 0.0};
    owner.addForce(externalForce);

    // Refresh the fluid reaction while keeping the old load for the first solid kick.
    const Vec3 newForce{0.0, 4.0, 0.0};
    virtualParticles.host()[0].setPosition(owner.position() + math::rotateUnit(owner.orientation(), virtualParticles.host()[0].localPosition()));
    virtualParticles.host()[0].setForce(newForce);
    coupling.collectForceAndTorque(virtualParticles, owners, loads);
    const Vec3 newTorque = math::cross(virtualParticles.host()[0].position() - owner.position(), newForce);
    require(math::norm(newTorque - oldTorque) > 0.1, "The fixture must change the fluid torque");

    SPHParticleContainer fluidParticles;
    fluidParticles.host().emplace_back(Vec3::zero());
    auto& fluid = fluidParticles.host().front();
    fluid.setMass(3.0);
    fluid.setForce(-newForce);
    fluid.updatePosition(0.5 * interval);
    fluid.updateVelocity(Vec3::zero(), interval);
    fluid.updatePosition(0.5 * interval);
    for (int index = 0; index < stepCount; ++index)
    {
        owner.updateVelocityAndAngularVelocity(Vec3::zero(), halfStep);
        owner.updatePositionAndOrientation(step);
        if (index == 0)
            requireNear(owner.position(), step * halfStep * owner.inverseMass() * (oldForce + externalForce),
                        "The first solid drift must follow the old load");
        owner.setForce(Vec3::zero());
        owner.setTorque(Vec3::zero());
        addSPHForceAndTorque(owners, loads);
        owner.addForce(externalForce);
        owner.updateVelocityAndAngularVelocity(Vec3::zero(), halfStep);
    }
    const Vec3 momentum = owner.velocity() / owner.inverseMass();
    requireNear(momentum, halfStep * oldForce + (interval - halfStep) * newForce + interval * externalForce,
                "The solid must use the old load for its first half kick and the new load for the remaining kicks");
    const Vec3 fluidMomentum = fluid.mass() * fluid.velocity();
    requireNear(fluidMomentum, -interval * newForce, "The fluid DKD step must receive the full acoustic impulse");
    requireNear(fluidMomentum + momentum, interval * externalForce + halfStep * (oldForce - newForce),
                "The linear impulse budget must include the acoustic boundary half-step difference");
    requireNear(3.0 * owner.angularVelocity(), halfStep * oldTorque + (interval - halfStep) * newTorque,
                "The first half kick must use the old world torque and the remaining kicks must use the refreshed torque");
}

class forcedBoundarySolver : public SPHDEM
{
public:
    explicit forcedBoundarySolver(executionMode mode = executionMode::CPU) : SPHDEM(mode) { setSPHBoundaryMotionExpected(true); }
    Vec3 externalForce_{Vec3::zero()};
protected:
    void addLSParticleExternalForceAndTorque(LSParticleContainer::host_container_type& owners) override
    {
        for (auto& owner : owners)
            owner.addForce(externalForce_);
    }

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    void addLSParticleExternalForceAndTorque(LSParticle::device_type owners, cudaStream_t stream) override
    {
        if (externalForce_ == Vec3::zero() || owners.size_ == 0)
            return;
        std::vector<Vec3> forces(owners.size_);
        const auto bytes = forces.size() * sizeof(Vec3);
        host_device_detail::checkCuda(cudaMemcpyAsync(forces.data(), owners.force_, bytes, cudaMemcpyDeviceToHost, stream), "external test force download");
        host_device_detail::synchronize(stream);
        for (auto& force : forces)
            force += externalForce_;
        host_device_detail::checkCuda(cudaMemcpyAsync(owners.force_, forces.data(), bytes, cudaMemcpyHostToDevice, stream), "external test force upload");
        host_device_detail::synchronize(stream);
    }
#endif
};

void configureBoundary(SPHDEM& simulation,
                       bool nearbyFluid,
                       bool rotating = false,
                       bool infinite = false,
                       Real dynamicViscosity = 0.0,
                       bool withFluid = true,
                       const Vec3& gravity = Vec3::zero(),
                       const Vec3& nearbyFluidPosition = {0.0, 0.0, 0.055})
{
    constexpr Real spacing = 0.02;
    simulation.setBoundary({-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3});
    simulation.setGravity(gravity);
    simulation.setTimeStep(1.0e-5);
    simulation.setSPHProperties(spacing, 1.3 * spacing, 1000.0, dynamicViscosity);
    simulation.setSPHMaximumVelocity(1.0);
    simulation.setSPHSoundSpeed(10.0);
    if (withFluid)
        simulation.addSPHParticle(SPHParticle{nearbyFluid ? nearbyFluidPosition : Vec3{0.2, 0.2, 0.2}, nearbyFluid ? Vec3{0.0, 0.0, -0.1} : Vec3::zero()});
    const int materialIndex = simulation.addMaterial(material{1.0e9, 0.25, 1.0, 1000.0});
    levelset::BoxParticle box{{0.08, 0.08, 0.08}};
    box.buildLSGrid(spacing, 3);
    const int geometry = simulation.addGeometry(box);
    LSParticle owner;
    owner.setMaterial(simulation.materials(), materialIndex);
    owner.setGeometry(simulation.geometries(), geometry);
    if (rotating)
        owner.setAngularVelocity({0.0, 0.0, 2.0});
    if (infinite)
        owner.setInfiniteMass();
    simulation.addLSParticle(owner);
    simulation.initialize();
    require(infinite == (simulation.LSParticles().host()[0].inverseMass() == 0.0), "Coupling test boundary mass classification is incorrect");
    if (withFluid)
        require(simulation.SPHStepInterval() > 2, "Coupling test must exercise multirate acoustic intervals");
}

Vec3 momentum(const SPHDEM& simulation)
{
    Vec3 result = Vec3::zero();
    for (const SPHParticle& particle : simulation.SPHParticles().host())
        result += particle.mass() * particle.velocity();
    for (const LSParticle& owner : simulation.LSParticles().host())
        if (owner.inverseMass() > 0.0)
            result += owner.velocity() / owner.inverseMass();
    return result;
}

struct synchronizedState
{
    SPHParticleContainer::host_container_type fluid;
    LSParticleContainer::host_container_type owners;
    Vec3 momentum;
    Real time;
    int stepCount;
};

synchronizedState currentState(SPHDEM& simulation)
{
    synchronizedState result;
    simulation.observeCurrentState([&](const solver& state)
    {
        result.fluid = simulation.SPHParticles().host();
        result.owners = simulation.LSParticles().host();
        result.momentum = momentum(simulation);
        result.time = state.time();
        result.stepCount = state.stepCount();
    });
    return result;
}

void requireSameState(const synchronizedState& first, const synchronizedState& second, const char* message, Real tolerance = 1.0e-10)
{
    require(first.fluid.size() == second.fluid.size() && first.owners.size() == second.owners.size(), message);
    require(first.stepCount == second.stepCount && std::abs(first.time - second.time) <= tolerance, message);
    for (std::size_t index = 0; index < first.fluid.size(); ++index)
    {
        const SPHParticle& a = first.fluid[index];
        const SPHParticle& b = second.fluid[index];
        requireNear(a.position(), b.position(), message, tolerance);
        requireNear(a.velocity(), b.velocity(), message, tolerance);
        requireNear({a.density(), a.pressure(), a.densityRate()}, {b.density(), b.pressure(), b.densityRate()}, message, tolerance);
    }
    for (std::size_t index = 0; index < first.owners.size(); ++index)
    {
        const LSParticle& a = first.owners[index];
        const LSParticle& b = second.owners[index];
        requireNear(a.position(), b.position(), message, tolerance);
        requireNear(a.velocity(), b.velocity(), message, tolerance);
        requireNear(a.angularVelocity(), b.angularVelocity(), message, tolerance);
        requireNear({a.orientation().x, a.orientation().y, a.orientation().z}, {b.orientation().x, b.orientation().y, b.orientation().z}, message, tolerance);
        require(std::abs(a.orientation().w - b.orientation().w) <= tolerance, message);
    }
}

virtualParticleContainer::host_container_type currentVirtualParticles(SPHDEM& simulation)
{
    virtualParticleContainer::host_container_type result;
    simulation.observeCurrentState([&](const solver&) { result = simulation.virtualParticles().host(); });
    return result;
}

void requireSamplePrefix(const virtualParticleContainer::host_container_type& before, const virtualParticleContainer::host_container_type& after)
{
    require(after.size() >= before.size(), "A boundary refresh discarded an existing virtual-particle prefix");
    for (std::size_t index = 0; index < before.size(); ++index)
    {
        const auto& a = before[index];
        const auto& b = after[index];
        require(a.ownerLSParticleIndex() == b.ownerLSParticleIndex() && a.localPosition() == b.localPosition() && a.localNormal() == b.localNormal() && a.volume() == b.volume(),
                "A boundary refresh changed an existing virtual particle's order, owner, local geometry or volume");
    }
}

void requireWorldVirtualParticles(SPHDEM& simulation)
{
    simulation.observeCurrentState(
        [&](const solver&)
        {
            for (const auto& wallParticle : simulation.virtualParticles().host())
            {
                require(wallParticle.ownerLSParticleIndex() >= 0 && wallParticle.ownerLSParticleIndex() < static_cast<int>(simulation.LSParticles().hostSize()), "A retained boundary sample has an invalid owner");
                const auto& owner = simulation.LSParticles().host()[wallParticle.ownerLSParticleIndex()];
                requireNear(wallParticle.position(),
                            owner.position() + math::rotateUnit(owner.orientation(), wallParticle.localPosition()),
                            "A retained sample's world position does not follow its current owner pose");
                requireNear(wallParticle.normal(), math::rotateUnit(owner.orientation(), wallParticle.localNormal()), "A retained sample's world normal does not follow its current owner orientation");
            }
        });
}

void appendFarBoundary(SPHDEM& simulation, const Vec3& position)
{
    LSParticle owner = simulation.LSParticles().host().front();
    owner.setPosition(position);
    owner.setVelocity(Vec3::zero());
    owner.setAngularVelocity(Vec3::zero());
    owner.setInfiniteMass();
    simulation.addLSParticle(owner);
}

void requireOriginalSystem(SPHDEM& reference, SPHDEM& appended)
{
    const auto expected = currentState(reference);
    auto actual = currentState(appended);
    require(actual.owners.size() >= expected.owners.size(), "The appended solver lost an original LS owner");
    actual.owners.resize(expected.owners.size());
    requireSameState(expected, actual, "A remote new boundary changed existing particle states during an event refresh", 1.0e-9);
    for (std::size_t index = 0; index < expected.owners.size(); ++index)
    {
        requireNear(actual.owners[index].force(), expected.owners[index].force(), "A remote new boundary changed the original instantaneous hydraulic force", 1.0e-8);
        requireNear(actual.owners[index].torque(), expected.owners[index].torque(), "A remote new boundary changed the original instantaneous hydraulic torque", 1.0e-8);
    }
}

void testAlignedSPHBlock()
{
    SPHDEM simulation{executionMode::CPU};
    constexpr Real spacing = 0.125;
    simulation.setSPHProperties(spacing, 1.3 * spacing, 1000.0, 0.0);
    const Vec3 velocity{0.125, -0.25, 0.5};
    const int first = simulation.addSPHBlock({0.124, 0.1875, -0.1875}, {2, 3, 1}, velocity);
    const int second = simulation.addSPHBlock({-0.0625, -0.011, 0.3125}, {1, 1, 1}, velocity);
    const auto& particles = simulation.SPHParticles().host();
    require(first == 0 && second == 6 && particles.size() == 7, "Snapping an SPH block must preserve the requested counts and append indices");
    for (int y = 0; y < 3; ++y)
    {
        for (int x = 0; x < 2; ++x)
        {
            const Vec3 expected{0.1875 + x * spacing, 0.3125 + y * spacing, -0.1875};
            requireNear(particles[2 * y + x].position(), expected, "SPH block centers must follow the nearest world grid boundary", 0.0);
        }
    }
    requireNear(particles.back().position(), {-0.0625, 0.0625, 0.4375}, "SPH block boundary ties must round away from zero", 0.0);
    for (const auto& particle : particles)
        requireNear(particle.velocity(), velocity, "Snapping an SPH block must preserve its initial velocity", 0.0);
}

void testIncrementalVirtualParticles(executionMode mode)
{
    SPHDEM reference{mode};
    SPHDEM appended{mode};
    configureBoundary(reference, true, true, true);
    configureBoundary(appended, true, true, true);
    const auto initial = currentVirtualParticles(appended);
    require(!initial.empty(), "Incremental boundary regression requires an initial sample population");
    for (int step = 0; step < 7; ++step)
    {
        reference.step();
        appended.step();
    }
    const auto evolved = currentState(appended);
    const Real spacing = appended.SPHSpacing();
    const Real fluidCell = evolved.fluid.front().position().z / spacing - 0.5;
    require(math::norm(evolved.fluid.front().position() - Vec3{0.0, 0.0, 0.055}) > 1.0e-12 &&
                std::abs(fluidCell - std::round(fluidCell)) > 0.1,
            "Boundary regression must displace the first fluid particle and keep it off the world sampling lattice");
    require(std::abs(evolved.owners.front().orientation().z) > 1.0e-12, "Boundary regression must rotate the original LS owner before the event refresh");
    reference.prepareRuntimeMutation();
    appended.prepareRuntimeMutation();
    const Vec3 addedPosition{0.17, -0.17, -0.17};
    appendFarBoundary(appended, addedPosition);
    reference.setTimeStep(5.0e-6);
    appended.setTimeStep(5.0e-6);
    const auto edited = currentState(appended);
    require(edited.owners.size() == 2, "Observation before reinitialization must retain the newly added host owner");
    requireNear(edited.owners.back().position(), addedPosition, "Observation must preserve the edited owner position", 0.0);
    reference.initialize();
    appended.initialize();
    const auto extended = currentVirtualParticles(appended);
    requireSamplePrefix(initial, extended);
    require(extended.size() > initial.size(), "A newly added LS owner did not receive virtual boundary particles");
    for (std::size_t index = initial.size(); index < extended.size(); ++index)
    {
        const auto& particle = extended[index];
        require(particle.ownerLSParticleIndex() == 1, "Incremental generation duplicated a previously sampled LS owner");
        const Vec3 cell = particle.position() / spacing - Vec3{0.5, 0.5, 0.5};
        requireNear(cell, {std::round(cell.x), std::round(cell.y), std::round(cell.z)},
                    "A new LS owner must use fixed world half-spacing even after the first fluid particle moves");
    }
    requireWorldVirtualParticles(appended);
    requireOriginalSystem(reference, appended);
    for (int step = 0; step < 3; ++step)
    {
        reference.step();
        appended.step();
    }
    requireOriginalSystem(reference, appended);

    // Changing event settings reconstructs instantaneous loads, while the
    // accepted local boundary quadrature remains the same discrete object.
    appended.prepareRuntimeMutation();
    appended.setGravity({0.0, 0.0, -0.25});
    appended.setTimeStep(2.5e-6);
    appended.initialize();
    const auto refreshed = currentVirtualParticles(appended);
    require(refreshed.size() == extended.size(), "A settings-only event refresh added or removed boundary samples");
    requireSamplePrefix(extended, refreshed);
    requireWorldVirtualParticles(appended);
    appended.solve(0);
    appended.initialize();
    const auto resumed = currentVirtualParticles(appended);
    require(resumed.size() == refreshed.size(), "Repeated zero-step initialization duplicated boundary samples");
    requireSamplePrefix(refreshed, resumed);
}

void testLateFluidVirtualParticles(executionMode mode)
{
    SPHDEM simulation{mode};
    configureBoundary(simulation, false, false, true, 0.0, false);
    require(simulation.virtualParticles().hostSize() == 0, "A solver without fluid unexpectedly generated SPH boundary particles");
    simulation.prepareRuntimeMutation();
    simulation.addSPHParticle(SPHParticle{{0.2, 0.2, 0.2}});
    simulation.initialize();
    const auto first = currentVirtualParticles(simulation);
    require(!first.empty(), "Adding the first SPH source failed to sample an already present LS owner");
    simulation.prepareRuntimeMutation();
    simulation.addSPHParticle(SPHParticle{{0.2, 0.18, 0.2}});
    simulation.initialize();
    const auto second = currentVirtualParticles(simulation);
    require(first.size() == second.size(), "Adding fluid duplicated existing LS boundary samples");
    requireSamplePrefix(first, second);
    requireWorldVirtualParticles(simulation);
}

void testBoundaryRetryAndOwnerRemoval(executionMode mode)
{
    SPHDEM simulation{mode};
    configureBoundary(simulation, true, false, true);
    const auto original = currentVirtualParticles(simulation);
    simulation.prepareRuntimeMutation();
    appendFarBoundary(simulation, {0.17, -0.17, -0.17});
    levelset::BoxParticle small{{0.002, 0.002, 0.002}};
    small.buildLSGrid(0.0005, 3);
    const int geometry = simulation.addGeometry(small);
    LSParticle tiny;
    tiny.setMaterial(simulation.materials(), 0);
    tiny.setGeometry(simulation.geometries(), geometry);
    tiny.setInfiniteMass();
    const Vec3 worldSample = simulation.SPHSpacing() * Vec3{5.5, 5.5, 7.5};
    tiny.setPosition(worldSample + Vec3{0.01, 0.0, 0.0});
    simulation.addLSParticle(tiny);
    bool rejected = false;
    try
    {
        simulation.initialize();
    }
    catch (const std::invalid_argument&)
    {
        rejected = true;
    }
    require(rejected, "A new owner missing every SPH sampling grid point must reject initialization");
    const auto failed = simulation.virtualParticles().host();
    requireSamplePrefix(original, failed);
    simulation.setLSParticlePosition(2, worldSample + Vec3{0.0004, 0.0, 0.0});
    simulation.initialize();
    const auto accepted = currentVirtualParticles(simulation);
    requireSamplePrefix(failed, accepted);
    require(accepted.size() > original.size(), "Correcting an unsampled owner did not append its boundary samples");
    requireWorldVirtualParticles(simulation);
    simulation.solve(0);
    simulation.initialize();
    require(currentVirtualParticles(simulation).size() == accepted.size(), "Retrying initialization duplicated accepted new-owner samples");

    simulation.prepareRuntimeMutation();
    const auto mapping = simulation.removeLSParticles({0});
    require(mapping.size() == 3 && mapping[0] == -1 && mapping[1] == 0 && mapping[2] == 1, "LS removal returned an unexpected old-to-new owner mapping");
    simulation.initialize();
    const auto surviving = currentVirtualParticles(simulation);
    std::size_t ordinal = 0;
    for (const auto& wallParticle : accepted)
    {
        if (wallParticle.ownerLSParticleIndex() == 0)
            continue;
        require(ordinal < surviving.size(), "Removing one LS owner discarded another owner's boundary samples");
        const auto& current = surviving[ordinal++];
        require(current.ownerLSParticleIndex() == mapping[wallParticle.ownerLSParticleIndex()] && current.localPosition() == wallParticle.localPosition() && current.localNormal() == wallParticle.localNormal() &&
                    current.volume() == wallParticle.volume(),
                "LS removal changed surviving local samples or failed to remap their owners");
    }
    require(ordinal == surviving.size(), "Removed-owner boundary samples remained after owner compaction");
    simulation.prepareRuntimeMutation();
    appendFarBoundary(simulation, {-0.17, 0.17, -0.17});
    simulation.initialize();
    const auto appended = currentVirtualParticles(simulation);
    requireSamplePrefix(surviving, appended);
    require(appended.size() > surviving.size(), "Appending an owner after LS removal failed to generate its new samples");
    for (std::size_t index = surviving.size(); index < appended.size(); ++index)
        require(appended[index].ownerLSParticleIndex() == 2, "Generation after LS removal reused a surviving owner's index");
    requireWorldVirtualParticles(simulation);
}

void testCompleteEndpointAcceleration(executionMode mode)
{
    forcedBoundarySolver simulation{mode};
    simulation.externalForce_ = {0.04, 0.0, 0.0};
    const Vec3 gravity{0.0, 0.0, -9.81};
    configureBoundary(simulation, false, false, false, 0.0, true, gravity);
    const auto checkAcceleration = [&](const Vec3& expected)
    {
        simulation.observeCurrentState([&](const solver&)
        {
            require(simulation.virtualParticles().hostSize() > 0, "Acceleration test requires virtual boundary particles");
            for (const auto& wallParticle : simulation.virtualParticles().host())
                requireNear(wallParticle.acceleration(), expected, "Boundary acceleration must follow the completed solid endpoint velocities");
        });
    };

    checkAcceleration(Vec3::zero());
    const auto start = currentState(simulation).owners[0];
    const Vec3 expected = gravity + start.inverseMass() * simulation.externalForce_;
    simulation.step(2);
    simulation.step();
    const Vec3 endVelocity = currentState(simulation).owners[0].velocity();
    requireNear(endVelocity - start.velocity(), 2.0 * simulation.timeStep() * expected, "Two solid steps must apply gravity and the external force");
    checkAcceleration(expected);
    checkAcceleration(expected);
    requireNear(currentState(simulation).owners[0].velocity(), endVelocity, "Observing the boundary must preserve the solid endpoint velocity");

    simulation.prepareRuntimeMutation();
    simulation.setGravity({0.0, 0.0, 3.0});
    simulation.initialize();
    checkAcceleration(Vec3::zero());
    simulation.solve(2);
    checkAcceleration(simulation.gravity() + start.inverseMass() * simulation.externalForce_);
}

void testFluidLoadsBeforeExternalLoads(executionMode mode)
{
    class ExternalLoadOrderSolver : public SPHDEM
    {
    public:
        explicit ExternalLoadOrderSolver(executionMode mode) : SPHDEM(mode) {}

        const ForceAndTorque external_{{0.02, -0.03, 0.01}, {0.01, 0.02, 0.03}};
        std::vector<ForceAndTorque> inputLoads_;

    protected:
        void addLSParticleExternalForceAndTorque(LSParticleContainer::host_container_type& owners) override
        {
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
            // Inspect individual GPU reactions only in this fixture. The
            // Hybrid solver already receives the total fluid force and torque per LS owner.
            if (mode() == executionMode::Hybrid)
                mutableVirtualParticles().copyDeviceFieldToHost<pointMass::forceField>(gpuStream());
#endif
            auto& owner = owners.front();
            ForceAndTorque hydraulic;
            for (const auto& wallParticle : virtualParticles().host())
            {
                hydraulic.force_ += wallParticle.force();
                hydraulic.torque_ += math::cross(wallParticle.position() - owner.position(), wallParticle.force());
            }
            const auto assembled = addExternal({owner.force(), owner.torque()}, hydraulic);
            owner.setForce(assembled.force_);
            owner.setTorque(assembled.torque_);
        }

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        void addLSParticleExternalForceAndTorque(LSParticle::device_type owners, cudaStream_t stream) override
        {
            const auto& deviceVirtualParticles = virtualParticles();
            const auto count = deviceVirtualParticles.deviceSize();
            require(count > 0, "An external-load regression requires sampled GPU boundaries.");
            std::vector<Vec3> forces(count), positions(count);
            Vec3 ownerPosition;
            ForceAndTorque input;
            const auto copy = [stream](Vec3* destination, const Vec3* source, std::size_t size, cudaMemcpyKind kind)
            {
                host_device_detail::checkCuda(cudaMemcpyAsync(destination, source, size * sizeof(Vec3), kind, stream), "external-load regression copy");
            };
            copy(&input.force_, owners.force_, 1, cudaMemcpyDeviceToHost);
            copy(&input.torque_, owners.torque_, 1, cudaMemcpyDeviceToHost);
            copy(&ownerPosition, owners.position_, 1, cudaMemcpyDeviceToHost);
            copy(forces.data(), deviceVirtualParticles.device<pointMass::forceField>(), count, cudaMemcpyDeviceToHost);
            copy(positions.data(), deviceVirtualParticles.device<pointMass::positionField>(), count, cudaMemcpyDeviceToHost);
            host_device_detail::synchronize(stream);

            ForceAndTorque hydraulic;
            for (std::size_t index = 0; index < count; ++index)
            {
                hydraulic.force_ += forces[index];
                hydraulic.torque_ += math::cross(positions[index] - ownerPosition, forces[index]);
            }
            const ForceAndTorque assembled = addExternal(input, hydraulic);
            copy(owners.force_, &assembled.force_, 1, cudaMemcpyHostToDevice);
            copy(owners.torque_, &assembled.torque_, 1, cudaMemcpyHostToDevice);
            host_device_detail::synchronize(stream);
        }
#endif

    private:
        ForceAndTorque addExternal(const ForceAndTorque& input, const ForceAndTorque& hydraulic)
        {
            requireNear(input.force_, hydraulic.force_, "The external hook must receive the current fluid force before adding its own.");
            requireNear(input.torque_, hydraulic.torque_, "The external hook must receive the current fluid torque before adding its own.");
            inputLoads_.push_back(input);
            return {input.force_ + external_.force_, input.torque_ + external_.torque_};
        }
    } simulation{mode};

    // An immovable owner lets the test reconstruct the held world torque from
    // the off-centre boundary forces, even between acoustic refreshes.
    configureBoundary(simulation, true, false, true, 0.0, true, Vec3::zero(), {0.02, 0.0, 0.055});
    require(simulation.inputLoads_.size() == 1, "Initialization must assemble external loads once.");
    const auto initial = simulation.inputLoads_.front();
    require(math::norm(initial.force_) > math::defaultTolerance && math::norm(initial.torque_) > math::defaultTolerance,
            "The fixture must produce a nonzero hydraulic force and torque before the first step.");

    simulation.step(2);
    require(simulation.stepsUntilSynchronized() == 1, "The two-step interval must still have one solid step to complete.");
    require(simulation.inputLoads_.size() == 2, "The first step of an acoustic interval must assemble external loads once at the right endpoint.");
    const auto refreshed = simulation.inputLoads_.back();
    require(math::norm(refreshed.force_ - initial.force_) > math::defaultTolerance, "The fixture must change the hydraulic force at the acoustic refresh.");

    simulation.step();
    require(simulation.inputLoads_.size() == 3, "An interior solid step must assemble external loads once at the right endpoint.");
    requireNear(simulation.inputLoads_.back().force_, refreshed.force_, "The interior step must reuse the current fluid force.");
    requireNear(simulation.inputLoads_.back().torque_, refreshed.torque_, "The interior step must reuse the current fluid torque.");
    const auto verify = [&](const solver&)
    {
        const auto& owner = simulation.LSParticles().host().front();
        requireNear(owner.force(), refreshed.force_ + simulation.external_.force_, "The complete force must contain exactly one external contribution.");
        requireNear(owner.torque(), refreshed.torque_ + simulation.external_.torque_, "The complete torque must contain exactly one external contribution.");
    };
    simulation.observeCurrentState(verify);
    simulation.observeCurrentState(verify);
    require(simulation.inputLoads_.size() == 3, "Observing the solver must not reapply external loads.");
}

void testVirtualParticleEndpointKinematics([[maybe_unused]] executionMode mode)
{
    LSParticleContainer owners;
    owners.host().push_back(syntheticOwner());
    owners.host().push_back(syntheticOwner());
    owners.host()[0].setInfiniteMass();
    auto& rotating = owners.host()[1];
    rotating.setVelocity({1.0, 0.0, 0.0});
    rotating.setAngularVelocity({0.0, 0.0, 2.0});
    virtualParticleContainer virtualParticles;
    for (int owner = 0; owner < 2; ++owner)
        virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, owner);

    VirtualParticleMotion coupling;
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    if (mode == executionMode::GPU)
    {
        owners.setUseDevice(true);
        virtualParticles.setUseDevice(true);
        owners.copyHostToDeviceAsync();
        virtualParticles.copyHostToDeviceAsync();
    }
    else
#endif
        coupling.initialize(virtualParticles, owners);

    const auto prepare = [&](int completedSteps, Real duration)
    {
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        if (mode == executionMode::GPU)
        {
            cuda::launchPrepareVirtualParticleKinematics(virtualParticles, owners, completedSteps, duration);
            virtualParticles.copyDeviceToHost();
            return;
        }
#endif
        coupling.prepareKinematics(virtualParticles, owners, completedSteps, duration);
    };
    const auto accumulate = [&](bool firstStep)
    {
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        if (mode == executionMode::GPU)
        {
            cuda::launchAccumulateVirtualParticleVelocity(virtualParticles, owners, firstStep);
            return;
        }
#endif
        coupling.accumulateVelocity(virtualParticles, owners, firstStep);
    };
    const auto setEndpoint = [&](const math::Quaternion& orientation, const Vec3& velocity)
    {
        rotating.setOrientation(orientation);
        rotating.setVelocity(velocity);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        if (mode == executionMode::GPU)
        {
            owners.copyHostFieldToDeviceAsync<rigidBody::orientationField>();
            owners.copyHostFieldToDeviceAsync<pointMass::velocityField>();
        }
#endif
    };
    prepare(0, 0.0);
    requireNear(virtualParticles.host()[1].velocity(), {1.0, 2.0, 0.0}, "Startup must expose the instantaneous rotating point velocity");
    requireNear(virtualParticles.host()[1].acceleration(), Vec3::zero(), "Startup must use zero boundary acceleration");

    constexpr Real step = 0.01;
    const Real quarter = std::sqrt(0.5);
    accumulate(true);
    setEndpoint({quarter, 0.0, 0.0, quarter}, {1.02, 0.0, 0.0});
    accumulate(false);
    setEndpoint({0.0, 0.0, 0.0, 1.0}, {1.04, 0.0, 0.0});
    prepare(2, 2.0 * step);
    requireNear(virtualParticles.host()[0].velocity(), Vec3::zero(), "A stationary infinite-mass wall must have zero velocity");
    requireNear(virtualParticles.host()[0].acceleration(), Vec3::zero(), "A stationary infinite-mass wall must have zero acceleration");
    requireNear(virtualParticles.host()[1].velocity(), {0.01, 1.0, 0.0}, "The boundary velocity must average two completed solid left endpoints");
    requireNear(virtualParticles.host()[1].acceleration(), {2.0, -200.0, 0.0}, "The boundary acceleration must use both rotated point-velocity endpoints");
    requireNear(virtualParticles.host()[1].position(), -Vec3::unitX(), "Boundary points must follow the ending orientation");

    accumulate(true);
    setEndpoint({quarter, 0.0, 0.0, -quarter}, {1.06, 0.0, 0.0});
    prepare(1, step);
    requireNear(virtualParticles.host()[1].velocity(), {1.04, -2.0, 0.0}, "The first sample must replace the preceding interval's velocity sum");
    requireNear(virtualParticles.host()[1].acceleration(), {202.0, 200.0, 0.0}, "A new acoustic interval must use its own start point velocity");
}

void testPrescribedEndpointAcrossObservation(executionMode mode)
{
    class AcceleratingWall : public SPHDEM
    {
    public:
        explicit AcceleratingWall(executionMode backend) : SPHDEM(backend) { setSPHBoundaryMotionExpected(true); }

    protected:
        void beforeLSParticleDrift(cpu::mode) override { setVelocity(time()); }
        void advanceCPU(Real step) override
        {
            SPHDEM::advanceCPU(step);
            setVelocity(time() + step);
        }
        void advanceHybrid(Real step) override
        {
            SPHDEM::advanceHybrid(step);
            setVelocity(time() + step);
        }

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        void beforeLSParticleDrift(gpu::mode, cudaStream_t stream) override { setDeviceVelocity(time(), stream); }
        void advanceGPU(Real step) override
        {
            SPHDEM::advanceGPU(step);
            setDeviceVelocity(time() + step, gpuStream());
        }
#endif

    private:
        void setVelocity(Real atTime) { mutableLSParticles().host().front().setVelocity({atTime, 0.0, 0.0}); }
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        void setDeviceVelocity(Real atTime, cudaStream_t stream)
        {
            const Vec3 velocity{atTime, 0.0, 0.0};
            host_device_detail::checkCuda(cudaMemcpyAsync(mutableLSParticles().device<pointMass::velocityField>(), &velocity, sizeof(velocity),
                                                         cudaMemcpyHostToDevice, stream), "prescribed test velocity upload");
            host_device_detail::synchronize(stream);
        }
#endif
    } simulation{mode};

    configureBoundary(simulation, false, false, false, 0.0, true, {0.0, 0.0, -9.81});
    const auto verify = [&](const solver&)
    {
        const auto& owner = simulation.LSParticles().host().front();
        require(owner.inverseMass() > 0.0, "Prescribed motion must preserve the owner's finite mass");
        requireNear(owner.velocity(), {simulation.time(), 0.0, 0.0}, "A completed solid endpoint must carry the imposed velocity");
        const auto& virtualParticles = simulation.virtualParticles().host();
        require(!virtualParticles.empty(), "Prescribed endpoint acceleration requires virtual particles");
        const Vec3 expected = simulation.stepCount() == 0 ? Vec3::zero() : Vec3::unitX();
        for (const auto& wallParticle : virtualParticles)
            requireNear(wallParticle.acceleration(), expected, "SPH acceleration must follow the imposed velocity difference across the completed interval");
    };
    simulation.observeCurrentState(verify);
    for (int interval = 0; interval < 2; ++interval)
    {
        simulation.solve(3);
        simulation.observeCurrentState(verify);
        simulation.observeCurrentState(verify);
    }
}

void testCoupledMomentumAndObservations(executionMode mode, Real dynamicViscosity = 0.0)
{
    forcedBoundarySolver uninterrupted{mode};
    forcedBoundarySolver observed{mode};
    // The CPU hook is deliberately a known non-fluid impulse budget. Device
    // cases use no user force so they exercise only the shared FSI exchange.
    if (mode != executionMode::GPU)
        uninterrupted.externalForce_ = observed.externalForce_ = {0.001, 0.0, 0.0};
    configureBoundary(uninterrupted, true, false, false, dynamicViscosity);
    configureBoundary(observed, true, false, false, dynamicViscosity);
    const auto initial = currentState(uninterrupted);
    const Vec3 initialWallForce = initial.owners[0].force();
    auto previousOwner = initial.owners[0];
    const Real stepSize = uninterrupted.timeStep();
    const Real halfStep = 0.5 * stepSize;
    bool loadChanged = false;
    for (int acoustic = 0; acoustic < 3; ++acoustic)
    {
        const int steps = uninterrupted.SPHStepInterval();
        for (int step = 0; step < steps; ++step)
        {
            uninterrupted.step(steps - step);
            observed.step(steps - step);
            if (step + 1 == steps)
            {
                const int intervalBefore = observed.SPHStepInterval();
                const auto before = currentState(observed);
                observed.observeCurrentState([&](const solver& outer)
                {
                    observed.observeCurrentState([&](const solver& nested)
                    {
                        require(&outer == &nested && nested.stepCount() == before.stepCount, "Nested coupling observations must share one physical time");
                    });
                });
                bool propagated = false;
                try
                {
                    observed.observeCurrentState([](const solver&) { throw std::runtime_error("coupling observer failure"); });
                }
                catch (const std::runtime_error& error)
                {
                    propagated = std::string(error.what()) == "coupling observer failure";
                }
                require(propagated, "A throwing coupling observer must propagate its exception");
                requireSameState(before, currentState(observed), "Nested and throwing coupling observations must not alter current physical state");
                require(observed.SPHStepInterval() == intervalBefore, "Coupling observations must not re-quantize the acoustic interval");
            }
        }
        const auto reference = currentState(uninterrupted);
        const auto actual = currentState(observed);
        const auto& owner = reference.owners[0];
        const Real interval = steps * stepSize;
        const Vec3 solidImpulse = halfStep * previousOwner.force() + (interval - halfStep) * owner.force();
        const Vec3 drift = interval * previousOwner.velocity()
            + halfStep * interval * owner.inverseMass() * (previousOwner.force() + (steps - 1) * owner.force());
        requireNear(owner.velocity() - previousOwner.velocity(), owner.inverseMass() * solidImpulse,
                    "The real solid kicks must switch to the refreshed load after the first drift");
        requireNear(owner.position() - previousOwner.position(), drift, "The real solid drift must reflect both endpoint loads");
        const Vec3 boundaryImpulse = halfStep * (initialWallForce - owner.force());
        requireNear(reference.momentum, initial.momentum + uninterrupted.time() * uninterrupted.externalForce_ + boundaryImpulse,
                    "The real acoustic momentum budget must include the half-step difference in boundary loads", 1.0e-8);
        requireSameState(reference, actual, "Observation cadence must preserve coupled fluid and solid trajectories");
        loadChanged = loadChanged || math::norm(owner.force() - initialWallForce) > 1.0e-6;
        previousOwner = owner;
    }
    require(loadChanged, "Coupled momentum test must include transient wall loads");
}

void testCoupledSolveContinuation(executionMode mode)
{
    SPHDEM uninterrupted{mode};
    SPHDEM segmented{mode};
    SPHDEM singleStepSolves{mode};
    SPHDEM singleStepPauses{mode};
    configureBoundary(uninterrupted, true, true);
    configureBoundary(segmented, true, true);
    configureBoundary(singleStepSolves, true, true);
    configureBoundary(singleStepPauses, true, true);
    const int interval = uninterrupted.SPHStepInterval();
    const int firstPart = interval / 2 + 1;
    const int total = 2 * interval + 7;
    const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    const auto directory = std::filesystem::temp_directory_path() / ("fundem-sph-coupling-" + std::to_string(stamp));
    segmented.setOutputDirectory(directory.string());
    segmented.setVTUOutputEnabled(false);
    uninterrupted.solve(firstPart);
    segmented.solve(firstPart);
    const auto paused = currentState(segmented);
    require(paused.stepCount == firstPart && std::abs(paused.time - firstPart * segmented.timeStep()) < math::defaultTolerance,
            "A paused coupled solve must expose exactly its visible DEM time");
    segmented.writeOutput();
    requireSameState(paused, currentState(segmented), "Writing coupled output at an exact endpoint must not mutate continuation");
    uninterrupted.solve(total - firstPart);
    segmented.solve(total - firstPart);
    requireSameState(currentState(uninterrupted), currentState(segmented), "Observing a finite-mass coupled solve at a shared cut must preserve state");
    for (int step = 0; step < total; ++step)
    {
        singleStepSolves.solve(1);
        singleStepPauses.step();
        singleStepPauses.solve(0);
        requireSameState(currentState(singleStepSolves), currentState(singleStepPauses),
                         "Repeated one-step solves and manual one-step pauses must expose the same current-time state");
    }
    uninterrupted.solve(9);
    segmented.solve(9);
    singleStepSolves.solve(9);
    singleStepPauses.solve(9);
    requireSameState(currentState(uninterrupted), currentState(segmented), "Coupled pause/output/resume must preserve later integration too");
    requireSameState(currentState(singleStepSolves), currentState(singleStepPauses), "Identical one-step cuts must preserve later integration");
    std::filesystem::remove_all(directory);
}

void testAcceleratedCurrentTimeState(executionMode mode)
{
    SPHDEM simulation{mode};
    const Vec3 initialPosition{0.01, -0.02, 0.03};
    const Vec3 initialVelocity{0.4, 0.2, -0.1};
    const Vec3 acceleration{0.0, -2.0, 0.0};
    simulation.setBoundary({-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3});
    simulation.setGravity(acceleration);
    simulation.setTimeStep(1.0e-5);
    simulation.setSPHProperties(0.02, 0.026, 1000.0, 0.0);
    simulation.setSPHSoundSpeed(10.0);
    simulation.addSPHParticle(SPHParticle{initialPosition, initialVelocity});
    simulation.initialize();
    require(simulation.SPHStepInterval() > 2, "Accelerated current-time regression requires a multirate acoustic interval");
    const int totalSteps = 2 * simulation.SPHStepInterval() + 7;
    const auto verify = [&]
    {
        const auto& particle = simulation.SPHParticles().host()[0];
        const Real time = simulation.time();
        requireNear(particle.position(), initialPosition + time * initialVelocity + 0.5 * time * time * acceleration,
                    "The synchronized SPH endpoint must reproduce the exact constant-acceleration DKD trajectory", 1.0e-11);
        requireNear(particle.velocity(), initialVelocity + time * acceleration,
                    "The synchronized SPH endpoint must expose velocity at the DEM clock", 1.0e-11);
    };
    simulation.step(3);
    require(simulation.stepsUntilSynchronized() == 2, "A bounded step must keep its planned acoustic endpoint.");
    for (const auto& prematureAction : {std::function<void()>{[&] { simulation.observeCurrentState([](const solver&) {}); }},
                                        std::function<void()>{[&] { simulation.copyDeviceToHost(); }},
                                        std::function<void()>{[&] { simulation.prepareRuntimeMutation(); }},
                                        std::function<void()>{[&] { simulation.step(); }},
                                        std::function<void()>{[&] { simulation.solve(1); }},
                                        std::function<void()>{[&] { simulation.solve(0); }}})
    {
        bool rejected = false;
        try { prematureAction(); }
        catch (const std::logic_error&) { rejected = true; }
        require(rejected && simulation.stepCount() == 1 && simulation.stepsUntilSynchronized() == 2,
                "A premature snapshot, mutation or shorter deadline must leave the accepted interval intact.");
    }
    simulation.step(2);
    simulation.step();
    require(simulation.stepsUntilSynchronized() == 0, "The planned three-step acoustic interval must land exactly.");
    simulation.observeCurrentState([&](const solver&) { verify(); });
    for (int step = 4; step <= totalSteps; ++step)
    {
        simulation.step();
        simulation.observeCurrentState([&](const solver&) { verify(); });
        if (mode != executionMode::CPU)
        {
            simulation.copyDeviceToHost();
            verify();
        }
        if (step == totalSteps / 2)
        {
            simulation.solve(0);
            verify();
        }
    }
    simulation.solve(0);
    verify();
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
void testDeviceHeldTorqueAndInPlaceLoads()
{
    LSParticleContainer owners;
    owners.setUseDevice(true);
    owners.host().push_back(syntheticOwner());
    const Vec3 baseForce{2.0, 0.0, 0.0};
    const Vec3 baseTorque{3.0, 0.0, 0.0};
    owners.host()[0].setForce(baseForce);
    owners.host()[0].setTorque(baseTorque);
    FluidForceAndTorqueContainer loads;
    virtualParticleContainer virtualParticles;
    virtualParticles.setUseDevice(true);
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    virtualParticles.host()[0].setForce(Vec3::unitY());
    owners.copyHostToDeviceAsync();
    virtualParticles.copyHostToDeviceAsync();
    cuda::launchCollectSPHHydraulicLoads(virtualParticles, owners, loads);
    const Real halfAngle = math::pi / 8.0;
    owners.host()[0].setOrientation({std::cos(halfAngle), 0.0, 0.0, std::sin(halfAngle)});
    owners.copyHostFieldToDeviceAsync<rigidBody::orientationField>();
    cuda::launchAddSPHForceAndTorque(owners, loads);
    owners.copyDeviceToHost();
    requireNear(owners.host()[0].force(), baseForce + Vec3::unitY(), "GPU must add the hydraulic load to the base force");
    requireNear(owners.host()[0].torque(), baseTorque + Vec3::unitZ(), "GPU must hold world torque while owner orientation changes");

    owners.host()[0].setForce(baseForce);
    owners.host()[0].setTorque(baseTorque);
    owners.copyHostFieldToDeviceAsync<rigidBody::forceField>();
    owners.copyHostFieldToDeviceAsync<rigidBody::torqueField>();
    const virtualParticleContainer emptyVirtualParticles;
    cuda::launchCollectSPHHydraulicLoads(emptyVirtualParticles, owners, loads);
    cuda::launchAddSPHForceAndTorque(owners, loads);
    owners.copyDeviceToHost();
    requireNear(owners.host()[0].force(), baseForce, "GPU must clear the previous hydraulic force when no wall samples remain");
    requireNear(owners.host()[0].torque(), baseTorque, "GPU must preserve the base torque when no wall samples remain");
}

void testRotatingBoundaryBackendParity(executionMode mode)
{
    SPHDEM reference;
    SPHDEM device{mode};
    configureBoundary(reference, true, true);
    configureBoundary(device, true, true);
    const auto initial = currentState(device);
    for (int acoustic = 0; acoustic < 2; ++acoustic)
    {
        const int steps = reference.SPHStepInterval();
        for (int step = 0; step < steps; ++step)
        {
            reference.step(steps - step);
            device.step(steps - step);
            if (step + 1 == steps)
            {
                virtualParticleContainer::host_container_type referenceVirtualParticles;
                reference.observeCurrentState([&](const solver&) { referenceVirtualParticles = reference.virtualParticles().host(); });
                device.observeCurrentState([&](const solver&)
                {
                    const auto& deviceVirtualParticles = device.virtualParticles().host();
                    require(deviceVirtualParticles.size() == referenceVirtualParticles.size(), "Current-time boundary observations must retain identical sample ownership across backends");
                    for (std::size_t index = 0; index < referenceVirtualParticles.size(); ++index)
                    {
                        requireNear(deviceVirtualParticles[index].position(), referenceVirtualParticles[index].position(), "Current-time virtual boundary positions must match CPU at completed acoustic steps", 1.0e-8);
                        requireNear(deviceVirtualParticles[index].velocity(), referenceVirtualParticles[index].velocity(), "Current-time virtual boundary velocity must match CPU at completed acoustic steps", 1.0e-8);
                        requireNear(deviceVirtualParticles[index].acceleration(), referenceVirtualParticles[index].acceleration(), "Current-time virtual boundary acceleration must match CPU at completed acoustic steps", 1.0e-8);
                    }
                });
            }
        }
        device.observeCurrentState([](const solver&) {});
        const Vec3 boundaryImpulse = 0.5 * device.timeStep() * (initial.owners[0].force() - device.LSParticles().host()[0].force());
        requireNear(momentum(device), initial.momentum + boundaryImpulse,
                    "Device boundary momentum must include the acoustic half-step difference", 1.0e-8);
        requireNear(device.LSParticles().host()[0].angularVelocity(),
                    reference.LSParticles().host()[0].angularVelocity(),
                    "Rotating finite-mass boundary angular velocity must agree across backends",
                    1.0e-8);
        requireNear(device.LSParticles().host()[0].velocity(), reference.LSParticles().host()[0].velocity(), "Finite-mass boundary velocity must agree across backends", 1.0e-8);
    }
}
#endif
} // namespace

int main()
{
    try
    {
        testGroupedBoundaryLoads();
        testHeldWorldTorqueAndKDKBudget();
        testCompleteEndpointAcceleration(executionMode::CPU);
        testFluidLoadsBeforeExternalLoads(executionMode::CPU);
        testVirtualParticleEndpointKinematics(executionMode::CPU);
        testPrescribedEndpointAcrossObservation(executionMode::CPU);
        testCoupledMomentumAndObservations(executionMode::CPU);
        testCoupledMomentumAndObservations(executionMode::CPU, 0.2);
        testCoupledSolveContinuation(executionMode::CPU);
        testAcceleratedCurrentTimeState(executionMode::CPU);
        testAlignedSPHBlock();
        testIncrementalVirtualParticles(executionMode::CPU);
        testLateFluidVirtualParticles(executionMode::CPU);
        testBoundaryRetryAndOwnerRemoval(executionMode::CPU);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        testVirtualParticleEndpointKinematics(executionMode::GPU);
        testFluidLoadsBeforeExternalLoads(executionMode::GPU);
        testFluidLoadsBeforeExternalLoads(executionMode::Hybrid);
        testCompleteEndpointAcceleration(executionMode::GPU);
        testCompleteEndpointAcceleration(executionMode::Hybrid);
        testPrescribedEndpointAcrossObservation(executionMode::GPU);
        testPrescribedEndpointAcrossObservation(executionMode::Hybrid);
        testDeviceHeldTorqueAndInPlaceLoads();
        testCoupledMomentumAndObservations(executionMode::GPU);
        testCoupledMomentumAndObservations(executionMode::Hybrid);
        testCoupledMomentumAndObservations(executionMode::GPU, 0.2);
        testCoupledMomentumAndObservations(executionMode::Hybrid, 0.2);
        testCoupledSolveContinuation(executionMode::GPU);
        testCoupledSolveContinuation(executionMode::Hybrid);
        testAcceleratedCurrentTimeState(executionMode::GPU);
        testAcceleratedCurrentTimeState(executionMode::Hybrid);
        testRotatingBoundaryBackendParity(executionMode::GPU);
        testRotatingBoundaryBackendParity(executionMode::Hybrid);
        for (const auto mode : {executionMode::GPU, executionMode::Hybrid})
        {
            testIncrementalVirtualParticles(mode);
            testLateFluidVirtualParticles(mode);
            testBoundaryRetryAndOwnerRemoval(mode);
        }
#endif
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
