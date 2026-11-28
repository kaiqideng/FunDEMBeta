#include "data/myLSObject.h"
#include "solver/SPHDEM.h"
#include "interaction/sphInteraction.h"

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
#include "execution/cuda/integrationKernel.cuh"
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
    virtualParticleCoupling coupling;
    coupling.initialize(virtualParticles, owners, Vec3::zero());
    virtualParticles.host()[0].setForce({0.0, 1.0, 0.0});
    virtualParticles.host()[1].setForce({-2.0, 0.0, 0.0});
    virtualParticles.host()[2].setForce({4.0, 0.0, 0.0});
    const Vec3 baseForce{1.0, 0.0, 0.0};
    const Vec3 baseTorque{2.0, 0.0, 0.0};
    owners.host()[0].setForce(baseForce);
    owners.host()[1].setForce(baseForce);
    owners.host()[1].setTorque(baseTorque);
    coupling.collectForceAndTorque(virtualParticles, owners);
    coupling.composeLoads(owners, true);
    coupling.composeLoads(owners);
    requireNear(owners.host()[0].force(), {-1.0, 1.0, 0.0}, "Grouped loads must retain base force and add each sample once");
    requireNear(owners.host()[0].torque(), {0.0, 0.0, 3.0}, "Grouped samples must sum each owner's torques");
    requireNear(owners.host()[1].force(), baseForce, "An empty owner must retain its base force");
    requireNear(owners.host()[1].torque(), baseTorque, "An empty owner must retain its base torque");
    requireNear(owners.host()[2].force(), {4.0, 0.0, 0.0}, "Owner ranges must skip empty ranges");
    requireNear(owners.host()[2].torque(), {0.0, 4.0, 0.0}, "Torque must use the associated owner's position");

    virtualParticles.host()[0].setForce({1.0e20, 0.0, 0.0});
    virtualParticles.host()[1].setForce(Vec3::zero());
    coupling.collectForceAndTorque(virtualParticles, owners);
    coupling.composeLoads(owners);
    virtualParticles.host()[0].setForce(Vec3::zero());
    coupling.collectForceAndTorque(virtualParticles, owners);
    coupling.composeLoads(owners);
    requireNear(owners.host()[0].force(), baseForce, "Replacing a dominant fluid force must restore the original base force exactly");
}

void testHeldWorldTorqueAndKDKBudget()
{
    LSParticleContainer owners;
    owners.host().push_back(syntheticOwner());
    virtualParticleContainer virtualParticles;
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    virtualParticleCoupling coupling;
    coupling.initialize(virtualParticles, owners, Vec3::zero());
    virtualParticles.host()[0].setForce({0.0, 1.0, 0.0});
    coupling.collectForceAndTorque(virtualParticles, owners);
    const auto oldLoads = coupling.ownerLoads().host();

    LSParticle& owner = owners.host()[0];
    const Real halfAngle = math::pi / 8.0;
    owner.setOrientation({std::cos(halfAngle), 0.0, 0.0, std::sin(halfAngle)});
    coupling.composeLoads(owners);
    requireNear(owner.torque(), {0.0, 0.0, 1.0}, "A rotated owner must retain the last world torque until fluid refresh");

    constexpr int stepCount = 5;
    constexpr Real step = 0.01;
    constexpr Real interval = stepCount * step;
    const Vec3 externalForce{0.3, 0.0, 0.0};
    const Vec3 oldForce = owner.force();
    const Vec3 oldTorque = owner.torque();
    // Refresh the acoustic reaction before the FIRST solid half kick. Every
    // KDK substep must use this same world wrench on both sides of its drift.
    virtualParticles.host()[0].setPosition(owner.position() + math::rotateUnit(owner.orientation(), virtualParticles.host()[0].localPosition()));
    virtualParticles.host()[0].setForce({0.0, 4.0, 0.0});
    coupling.collectForceAndTorque(virtualParticles, owners);
    const Vec3 newTorque = math::cross(virtualParticles.host()[0].position() - owner.position(), virtualParticles.host()[0].force());
    SPHParticleContainer fluid;
    fluid.host().emplace_back(Vec3::zero());
    fluid.host()[0].setMass(3.0);
    fluid.host()[0].setForce(-virtualParticles.host()[0].force());
    fluid.host()[0].updatePosition(0.5 * interval);
    fluid.host()[0].updateVelocity(Vec3::zero(), interval);
    fluid.host()[0].updatePosition(0.5 * interval);
    coupling.composeLoads(owners);
    owner.addForce(externalForce);
    for (int index = 0; index < stepCount; ++index)
    {
        owner.updateVelocityAndAngularVelocity(Vec3::zero(), 0.5 * step);
        owner.updatePositionAndOrientation(step);
        owner.setForce(Vec3::zero());
        owner.setTorque(Vec3::zero());
        coupling.composeLoads(owners, true);
        owner.addForce(externalForce);
        owner.updateVelocityAndAngularVelocity(Vec3::zero(), 0.5 * step);
    }
    requireNear(owner.velocity() / owner.inverseMass(),
                interval * (virtualParticles.host()[0].force() + externalForce),
                "Held KDK loads must match the full fluid reaction without duplicating external impulse");
    requireNear(fluid.host()[0].mass() * fluid.host()[0].velocity() + owner.velocity() / owner.inverseMass(),
                interval * externalForce, "Fluid DKD and solid KDK kicks must exchange equal and opposite momentum");
    requireNear(3.0 * owner.angularVelocity(), interval * newTorque, "Every solid half kick must use the same held world torque");
    require(math::norm(newTorque - oldTorque) > 0.1, "Held-wrench test must change the prior reaction");

    coupling.ownerLoads().host() = oldLoads;
    coupling.composeLoads(owners);
    requireNear(owner.force(), oldForce, "Restoring coupling state must restore the held force");
    requireNear(owner.torque(), oldTorque, "Restoring coupling state must restore the held torque");
}

class forcedBoundarySolver : public SPHDEM
{
public:
    explicit forcedBoundarySolver(executionMode mode = executionMode::CPU) : SPHDEM(mode) { setSPHBoundaryMotionExpected(true); }
    Vec3 externalForce_{Vec3::zero()};
protected:
    void addLSParticleExternalForceAndTorque(LSParticleContainer::host_container_type& owners) override
    {
        for (LSParticle& owner : owners)
            owner.addForce(externalForce_);
    }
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
    require(math::norm(evolved.fluid.front().position() - Vec3{0.0, 0.0, 0.055}) > 1.0e-12, "Boundary regression must move the fluid lattice anchor before the event refresh");
    require(std::abs(evolved.owners.front().orientation().z) > 1.0e-12, "Boundary regression must rotate the original LS owner before the event refresh");
    reference.prepareRuntimeMutation();
    appended.prepareRuntimeMutation();
    appendFarBoundary(appended, {0.17, -0.17, -0.17});
    reference.setTimeStep(5.0e-6);
    appended.setTimeStep(5.0e-6);
    reference.initialize();
    appended.initialize();
    const auto extended = currentVirtualParticles(appended);
    requireSamplePrefix(initial, extended);
    require(extended.size() > initial.size(), "A newly added LS owner did not receive virtual boundary particles");
    for (std::size_t index = initial.size(); index < extended.size(); ++index)
        require(extended[index].ownerLSParticleIndex() == 1, "Incremental generation duplicated a previously sampled LS owner");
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
    const Vec3 fluidOrigin = simulation.SPHParticles().host().front().position();
    tiny.setPosition(fluidOrigin + Vec3{0.111, 0.1, 0.1});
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
    simulation.setLSParticlePosition(2, fluidOrigin + Vec3{0.1004, 0.1, 0.1});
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

void testCompleteEndpointAcceleration()
{
    forcedBoundarySolver simulation;
    simulation.externalForce_ = {0.04, 0.0, 0.0};
    configureBoundary(simulation, false);
    const Vec3 expected = simulation.LSParticles().host()[0].inverseMass() * simulation.externalForce_;
    simulation.step();
    const Vec3 velocityBefore = simulation.LSParticles().host()[0].velocity();
    simulation.observeCurrentState(
        [&](const solver&)
        {
            require(simulation.virtualParticles().hostSize() > 0, "Acceleration test requires virtual boundary samples");
            for (const virtualParticle& wallParticle : simulation.virtualParticles().host())
                requireNear(wallParticle.acceleration(), expected, "Boundary acceleration must include the complete previous endpoint external force");
        });
    requireNear(simulation.LSParticles().host()[0].velocity(), velocityBefore, "Observation must not apply a rigid-body impulse");
}

void testExternalLoadsFollowHydraulicWrench(executionMode mode)
{
    class ExternalLoadOrderSolver : public SPHDEM
    {
    public:
        explicit ExternalLoadOrderSolver(executionMode mode) : SPHDEM(mode) {}

        const Wrench external_{{0.02, -0.03, 0.01}, {0.01, 0.02, 0.03}};
        std::vector<Wrench> inputLoads_;

    protected:
        void addLSParticleExternalForceAndTorque(LSParticleContainer::host_container_type& owners) override
        {
            auto& owner = owners.front();
            Wrench hydraulic;
            for (const auto& wallParticle : virtualParticles().host())
            {
                hydraulic.force_ += wallParticle.force();
                hydraulic.torque_ += math::cross(wallParticle.position() - owner.position(), wallParticle.force());
            }
            const Wrench assembled = addExternal({owner.force(), owner.torque()}, hydraulic);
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
            Wrench input;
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

            Wrench hydraulic;
            for (std::size_t index = 0; index < count; ++index)
            {
                hydraulic.force_ += forces[index];
                hydraulic.torque_ += math::cross(positions[index] - ownerPosition, forces[index]);
            }
            const Wrench assembled = addExternal(input, hydraulic);
            copy(owners.force_, &assembled.force_, 1, cudaMemcpyHostToDevice);
            copy(owners.torque_, &assembled.torque_, 1, cudaMemcpyHostToDevice);
            host_device_detail::synchronize(stream);
        }
#endif

    private:
        Wrench addExternal(const Wrench& input, const Wrench& hydraulic)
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
    require(simulation.inputLoads_.size() == 3, "An acoustic refresh and the right solid endpoint must each assemble external loads.");
    const auto refreshed = simulation.inputLoads_[1];
    require(math::norm(refreshed.force_ - initial.force_) > math::defaultTolerance, "The fixture must change the hydraulic force at the acoustic refresh.");
    requireNear(simulation.inputLoads_.back().force_, refreshed.force_, "The right endpoint must reuse the refreshed fluid force.");
    requireNear(simulation.inputLoads_.back().torque_, refreshed.torque_, "The right endpoint must reuse the refreshed fluid torque.");

    simulation.step();
    require(simulation.inputLoads_.size() == 4, "An interior solid step must assemble external loads only at the right endpoint.");
    const auto verify = [&](const solver&)
    {
        const auto& owner = simulation.LSParticles().host().front();
        requireNear(owner.force(), refreshed.force_ + simulation.external_.force_, "The complete force must contain exactly one external contribution.");
        requireNear(owner.torque(), refreshed.torque_ + simulation.external_.torque_, "The complete torque must contain exactly one external contribution.");
    };
    simulation.observeCurrentState(verify);
    simulation.observeCurrentState(verify);
    require(simulation.inputLoads_.size() == 4, "Observing the solver must not reapply external loads.");
}

void testPrescribedAccelerationHistory()
{
    LSParticleContainer owners;
    owners.host().push_back(syntheticOwner());
    owners.host()[0].setInfiniteMass();
    virtualParticleContainer virtualParticles;
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    virtualParticleCoupling coupling;
    coupling.initialize(virtualParticles, owners, Vec3::zero());
    constexpr Real step = 0.01;
    coupling.accumulateKinematics(virtualParticles, owners, Vec3::zero(), step);
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 1);
    requireNear(virtualParticles.host()[0].acceleration(), Vec3::zero(), "Constant prescribed velocity must have zero sampled acceleration");
    owners.host()[0].setVelocity({2.0 * step, 0.0, 0.0});
    coupling.accumulateKinematics(virtualParticles, owners, Vec3::zero(), step);
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 2);
    requireNear(virtualParticles.host()[0].acceleration(), {1.0, 0.0, 0.0}, "Prepared boundary acceleration must average the completed velocity differences");
    const auto savedVirtualParticles = virtualParticles.host();
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 0);
    virtualParticles.host() = savedVirtualParticles;
    coupling.accumulateKinematics(virtualParticles, owners, Vec3::zero(), step);
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 3);
    requireNear(virtualParticles.host()[0].acceleration(), {2.0 / 3.0, 0.0, 0.0}, "A temporary boundary view must preserve the finite-difference history");

    coupling.clearKinematics();
    owners.host()[0].setVelocity({5.0 * step, 0.0, 0.0});
    coupling.accumulateKinematics(virtualParticles, owners, Vec3::zero(), 0.0);
    coupling.clearKinematics();
    coupling.accumulateKinematics(virtualParticles, owners, Vec3::zero(), step);
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 1);
    requireNear(virtualParticles.host()[0].acceleration(), {3.0, 0.0, 0.0}, "Zero-duration sampling must preserve the last prescribed velocity");
}

void testFiniteMassPrescribedVirtualParticles()
{
    LSParticleContainer owners;
    owners.host().push_back(syntheticOwner());
    owners.host().push_back(syntheticOwner());
    owners.host()[0].setVelocity({1.0, 0.0, 0.0});
    owners.host()[0].setAngularVelocity({0.0, 0.0, 2.0});

    virtualParticleContainer virtualParticles;
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    virtualParticles.host().emplace_back(Vec3::unitY(), Vec3::unitY(), 1.0, 1);

    virtualParticleCoupling coupling;
    coupling.setPrescribedMotionMask({1, 0}, owners.hostSize());
    coupling.reset();
    const Vec3 gravity{0.0, 0.0, -9.81};
    coupling.initialize(virtualParticles, owners, gravity);
    requireNear(virtualParticles.host()[0].acceleration(), {-4.0, 0.0, 0.0}, "Prescribed startup must retain centripetal acceleration and omit dynamic acceleration");
    requireNear(virtualParticles.host()[1].acceleration(), gravity, "An unconstrained owner must keep its gravity acceleration");

    constexpr Real step = 0.01;
    owners.host()[0].setVelocity({1.0 + 2.0 * step, 0.0, 0.0});
    coupling.accumulateKinematics(virtualParticles, owners, gravity, step);
    coupling.prepareKinematics(virtualParticles, owners, gravity, 1);
    requireNear(virtualParticles.host()[0].acceleration(), {2.0, 0.0, 0.0}, "A finite prescribed owner must use the actual sample velocity difference");
    requireNear(virtualParticles.host()[1].acceleration(), gravity, "Marking one owner must not affect the other");

    coupling.setPrescribedMotionMask({}, owners.hostSize());
    coupling.initialize(virtualParticles, owners, gravity);
    requireNear(virtualParticles.host()[0].acceleration(), {-4.0, 0.0, -9.81}, "Removing a motion constraint must restore force-derived kinematics");
    require(owners.host()[0].inverseMass() == 0.5 && owners.host()[1].inverseMass() == 0.5, "Boundary-motion flags must preserve the owners' physical masses");
}

void testFiniteMassPrescribedSolver(executionMode mode)
{
    class ControlledBoundary : public SPHDEM
    {
    public:
        ControlledBoundary(executionMode mode, bool prescribed) : SPHDEM(mode), prescribed_(prescribed)
        {
            setSPHBoundaryMotionExpected(true);
        }

    protected:
        std::vector<unsigned char> prescribedLSMotionMask() const override
        {
            return prescribed_ ? std::vector<unsigned char>{1} : std::vector<unsigned char>{};
        }

    private:
        bool prescribed_;
    };

    const Vec3 gravity{0.0, 0.0, -9.81};
    for (const bool prescribed : {true, false})
    {
        ControlledBoundary simulation{mode, prescribed};
        configureBoundary(simulation, false, false, false, 0.0, true, gravity);
        const auto verify = [&](const solver&)
        {
            const auto& virtualParticles = simulation.virtualParticles().host();
            require(!virtualParticles.empty(), "A finite-mass boundary must have SPH samples");
            for (const auto& wallParticle : virtualParticles)
                requireNear(wallParticle.acceleration(), prescribed ? Vec3::zero() : gravity, "Finite-mass boundary acceleration must honor its prescribed-motion flag");
        };
        simulation.observeCurrentState(verify);
        // The first left endpoint is stationary in both cases. The unconstrained
        // body acquires gravity acceleration during the step.
        simulation.step();
        simulation.observeCurrentState(verify);
    }
}

void testLazyBoundaryMotionAfterInitialization()
{
    LSParticleContainer owners;
    owners.host().push_back(syntheticOwner());
    owners.host()[0].setInfiniteMass();
    virtualParticleContainer virtualParticles;
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    virtualParticleCoupling coupling;
    coupling.initialize(virtualParticles, owners, Vec3::zero());
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 0);
    requireNear(virtualParticles.host()[0].velocity(), Vec3::zero(), "Static boundary preparation must work before any samples are accumulated");

    constexpr Real step = 0.01;
    owners.host()[0].setVelocity({2.0 * step, 0.0, 0.0});
    coupling.accumulateKinematics(virtualParticles, owners, Vec3::zero(), step);
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 1);
    requireNear(virtualParticles.host()[0].acceleration(), {2.0, 0.0, 0.0}, "The first moving sample must use the initialized stationary velocity");

    virtualParticles.host().emplace_back(Vec3::unitY(), Vec3::unitY(), 1.0, 0);
    coupling.initialize(virtualParticles, owners, Vec3::zero());
    owners.host()[0].setVelocity({5.0 * step, 0.0, 0.0});
    coupling.accumulateKinematics(virtualParticles, owners, Vec3::zero(), step);
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 1);
    for (const auto& wallParticle : virtualParticles.host())
    {
        requireNear(wallParticle.velocity(), {5.0 * step, 0.0, 0.0}, "Reinitializing boundary samples must discard earlier velocity sums");
        requireNear(wallParticle.acceleration(), {3.0, 0.0, 0.0}, "Reinitializing boundary samples must establish a fresh motion reference");
    }
}

void testPrescribedHistoryAcrossObservation(executionMode mode)
{
    class AcceleratingWall : public SPHDEM
    {
    public:
        explicit AcceleratingWall(executionMode mode) : SPHDEM(mode) { setSPHBoundaryMotionExpected(true); }

    protected:
        void beforeLSParticleDrift(cpu::mode) override { mutableLSParticles().host().front().setVelocity({time(), 0.0, 0.0}); }
    } simulation{mode};

    configureBoundary(simulation, false, false, true);
    for (const Real expectedAcceleration : {2.0 / 3.0, 1.0})
    {
        for (int remaining = 3; remaining > 0; --remaining)
            simulation.step(remaining);
        simulation.observeCurrentState(
            [&](const solver&)
            {
                const auto& virtualParticles = simulation.virtualParticles().host();
                require(!virtualParticles.empty(), "The prescribed-wall history test requires boundary samples");
                for (const auto& wallParticle : virtualParticles)
                    requireNear(wallParticle.acceleration(), {expectedAcceleration, 0.0, 0.0}, "Reading an endpoint must preserve prescribed wall history");
            });
    }
}

void testPrescribedRotationDifference()
{
    LSParticleContainer owners;
    owners.host().push_back(syntheticOwner());
    owners.host()[0].setInfiniteMass();
    owners.host()[0].setAngularVelocity({0.0, 0.0, 1.0});
    virtualParticleContainer virtualParticles;
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    virtualParticleCoupling coupling;
    coupling.initialize(virtualParticles, owners, Vec3::zero());
    constexpr Real step = 0.01;
    const Vec3 oldVelocity{0.0, 1.0, 0.0};
    owners.host()[0].setOrientation({std::cos(0.5 * step), 0.0, 0.0, std::sin(0.5 * step)});
    const Vec3 currentVelocity = math::cross(owners.host()[0].angularVelocity(), math::rotateUnit(owners.host()[0].orientation(), Vec3::unitX()));
    coupling.accumulateKinematics(virtualParticles, owners, Vec3::zero(), step);
    coupling.prepareKinematics(virtualParticles, owners, Vec3::zero(), 1);
    requireNear(virtualParticles.host()[0].acceleration(), (currentVelocity - oldVelocity) / step, "Prescribed rotation must not double count centripetal acceleration");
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
        requireNear(reference.momentum, initial.momentum + uninterrupted.time() * uninterrupted.externalForce_, "A real acoustic interval must match the combined fluid/solid momentum budget", 1.0e-8);
        requireSameState(reference, actual, "Observation cadence must preserve coupled fluid and solid trajectories");
        loadChanged = loadChanged || math::norm(reference.owners[0].force() - initialWallForce) > 1.0e-6;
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
void testDevicePrescribedAcceleration()
{
    LSParticleContainer owners;
    owners.setUseDevice(true);
    owners.host().push_back(syntheticOwner());
    owners.host()[0].setInfiniteMass();
    owners.host()[0].setVelocity({1.0, 0.0, 0.0});
    virtualParticleContainer virtualParticles;
    virtualParticles.setUseDevice(true);
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    owners.copyHostToDeviceAsync();
    virtualParticles.copyHostToDeviceAsync();
    cuda::launchResetVirtualParticleKinematicsReference(virtualParticles, owners);
    const auto wallParticle = [&]
    {
        cuda::launchClearVirtualParticleKinematics(virtualParticles);
        cuda::launchAccumulateVirtualParticleKinematics(virtualParticles, owners, Vec3::zero(), Real{0.01});
        cuda::launchPrepareVirtualParticleKinematics(virtualParticles, owners, Vec3::zero(), 1);
        virtualParticles.copyDeviceToHostAsync();
        host_device_detail::synchronize(nullptr);
    };
    wallParticle();
    requireNear(virtualParticles.host()[0].acceleration(), Vec3::zero(), "GPU constant prescribed motion must have zero difference acceleration");
    owners.host()[0].setVelocity({1.02, 0.0, 0.0});
    owners.host()[0].setAngularVelocity({0.0, 0.0, 0.03});
    owners.copyHostFieldToDeviceAsync<pointMass::velocityField>();
    owners.copyHostFieldToDeviceAsync<rigidBody::angularVelocityField>();
    wallParticle();
    requireNear(virtualParticles.host()[0].acceleration(), {2.0, 3.0, 0.0}, "GPU prescribed linear and angular acceleration must use velocity differences");
    const Vec3 previous = virtualParticles.host()[0].velocity();
    owners.host()[0].setOrientation({std::cos(0.005), 0.0, 0.0, std::sin(0.005)});
    owners.copyHostFieldToDeviceAsync<rigidBody::orientationField>();
    const Vec3 current = owners.host()[0].velocity() + math::cross(owners.host()[0].angularVelocity(), math::rotateUnit(owners.host()[0].orientation(), Vec3::unitX()));
    wallParticle();
    requireNear(virtualParticles.host()[0].acceleration(), (current - previous) / 0.01, "GPU prescribed rotation must not double count centripetal acceleration");
}

void testDeviceHeldTorqueAndKDKBudget()
{
    LSParticleContainer owners;
    owners.setUseDevice(true);
    owners.host().push_back(syntheticOwner());
    const Vec3 baseForce{2.0, 0.0, 0.0};
    const Vec3 baseTorque{3.0, 0.0, 0.0};
    owners.host()[0].setForce(baseForce);
    owners.host()[0].setTorque(baseTorque);
    LSBoundaryLoadContainer loads;
    virtualParticleContainer virtualParticles;
    virtualParticles.setUseDevice(true);
    virtualParticles.host().emplace_back(Vec3::unitX(), Vec3::unitX(), 1.0, 0);
    virtualParticles.host()[0].setForce({0.0, 1.0, 0.0});
    owners.copyHostToDeviceAsync();
    virtualParticles.copyHostToDeviceAsync();
    cuda::launchCollectSPHHydraulicLoads(virtualParticles, owners, loads);
    const Real halfAngle = math::pi / 8.0;
    owners.host()[0].setOrientation({std::cos(halfAngle), 0.0, 0.0, std::sin(halfAngle)});
    owners.copyHostFieldToDeviceAsync<rigidBody::orientationField>();
    cuda::launchComposeSPHLoads(owners, loads, nullptr, true);
    cuda::launchComposeSPHLoads(owners, loads);
    owners.copyDeviceToHostAsync();
    host_device_detail::synchronize(nullptr);
    requireNear(owners.host()[0].force(), baseForce + Vec3::unitY(), "GPU must preserve the base and apply the hydraulic load once");
    requireNear(owners.host()[0].torque(), baseTorque + Vec3::unitZ(), "GPU must hold world torque while owner orientation changes");
    const virtualParticleContainer emptyVirtualParticles;
    cuda::launchCollectSPHHydraulicLoads(emptyVirtualParticles, owners, loads);
    cuda::launchComposeSPHLoads(owners, loads);
    owners.copyDeviceToHost();
    requireNear(owners.host()[0].force(), baseForce, "GPU must clear previous hydraulic force when no wall samples remain");
    requireNear(owners.host()[0].torque(), baseTorque, "GPU must preserve the base torque when no wall samples remain");
    owners.host()[0].setForce(Vec3::zero());
    owners.host()[0].setTorque(Vec3::zero());
    owners.copyHostFieldToDeviceAsync<rigidBody::forceField>();
    owners.copyHostFieldToDeviceAsync<rigidBody::torqueField>();
    virtualParticles.host()[0].setForce({0.0, 4.0, 0.0});
    virtualParticles.copyHostFieldToDeviceAsync<pointMass::forceField>();
    cuda::launchCollectSPHHydraulicLoads(virtualParticles, owners, loads);
    cuda::launchComposeSPHLoads(owners, loads, nullptr, true);

    SPHParticleContainer fluid;
    fluid.setUseDevice(true);
    fluid.host().emplace_back(Vec3::zero());
    fluid.host()[0].setMass(3.0);
    fluid.host()[0].setForce({0.0, -4.0, 0.0});
    fluid.copyHostToDeviceAsync();
    constexpr int stepCount = 5;
    constexpr Real step = 0.01;
    constexpr Real interval = stepCount * step;
    cuda::launchIntegrateSPHPosition(fluid, 0.5 * interval);
    cuda::launchIntegrateSPHVelocity(fluid, Vec3::zero(), interval);
    cuda::launchIntegrateSPHPosition(fluid, 0.5 * interval);
    for (int index = 0; index < stepCount; ++index)
    {
        cuda::launchVelocityAndAngularVelocityIntegration(owners, Vec3::zero(), 0.5 * step);
        cuda::launchPositionAndOrientationIntegration(owners, step);
        cuda::launchComposeSPHLoads(owners, loads);
        cuda::launchVelocityAndAngularVelocityIntegration(owners, Vec3::zero(), 0.5 * step);
    }
    owners.copyDeviceToHostAsync();
    fluid.copyDeviceToHostAsync();
    host_device_detail::synchronize(nullptr);
    const Vec3 newTorque = math::cross(math::rotateUnit({std::cos(halfAngle), 0.0, 0.0, std::sin(halfAngle)}, Vec3::unitX()), Vec3{0.0, 4.0, 0.0});
    requireNear(2.0 * owners.host()[0].velocity(), interval * Vec3{0.0, 4.0, 0.0}, "GPU KDK must use the refreshed load from its first half kick");
    requireNear(3.0 * owners.host()[0].angularVelocity(), interval * newTorque, "GPU KDK must hold the evaluated world torque while the owner rotates");
    requireNear(fluid.host()[0].mass() * fluid.host()[0].velocity() + 2.0 * owners.host()[0].velocity(), Vec3::zero(),
                "GPU fluid DKD and solid KDK must exchange equal and opposite momentum");
}

void testRotatingBoundaryBackendParity(executionMode mode)
{
    SPHDEM reference;
    SPHDEM device{mode};
    configureBoundary(reference, true, true);
    configureBoundary(device, true, true);
    const Vec3 initialMomentum = momentum(reference);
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
        requireNear(momentum(device), initialMomentum, "Device acoustic boundary must conserve linear momentum", 1.0e-8);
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
        testCompleteEndpointAcceleration();
        testExternalLoadsFollowHydraulicWrench(executionMode::CPU);
        testPrescribedAccelerationHistory();
        testFiniteMassPrescribedVirtualParticles();
        testFiniteMassPrescribedSolver(executionMode::CPU);
        testLazyBoundaryMotionAfterInitialization();
        testPrescribedHistoryAcrossObservation(executionMode::CPU);
        testPrescribedRotationDifference();
        testCoupledMomentumAndObservations(executionMode::CPU);
        testCoupledMomentumAndObservations(executionMode::CPU, 0.2);
        testCoupledSolveContinuation(executionMode::CPU);
        testAcceleratedCurrentTimeState(executionMode::CPU);
        testIncrementalVirtualParticles(executionMode::CPU);
        testLateFluidVirtualParticles(executionMode::CPU);
        testBoundaryRetryAndOwnerRemoval(executionMode::CPU);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        testDevicePrescribedAcceleration();
        testExternalLoadsFollowHydraulicWrench(executionMode::GPU);
        testExternalLoadsFollowHydraulicWrench(executionMode::Hybrid);
        testFiniteMassPrescribedSolver(executionMode::GPU);
        testFiniteMassPrescribedSolver(executionMode::Hybrid);
        testPrescribedHistoryAcrossObservation(executionMode::Hybrid);
        testDeviceHeldTorqueAndKDKBudget();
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
