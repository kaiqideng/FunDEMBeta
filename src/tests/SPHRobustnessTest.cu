#include "execution/cuda/sphInteractionKernel.cuh"
#include "execution/cuda/spatialGridKernel.cuh"
#include "solver/SPHDEM.h"
#include "interaction/sphInteraction.h"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>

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

void requireNear(const Vec3& value, const Vec3& expected, const char* message)
{
    if (math::norm(value - expected) > 1.0e-9 * (1.0 + math::norm(expected)))
        throw std::runtime_error(message);
}

void testDenseDeviceGridBounds()
{
    const SPHParticleContainer emptyFluid;
    const virtualParticleContainer emptyWalls;
    spatialGridContainer fluidGrid;
    spatialGridContainer wallGrid;
    const Vec3 minimum{-0.3, -0.3, -0.3};
    const Vec3 maximum{0.3, 0.3, 0.3};
    constexpr Real supportRadius = 0.06;
    const Vec3 largeBoundary{1.0e9, 1.0e9, 1.0e9};

    fluidGrid.setUniform(emptyFluid, supportRadius, minimum, largeBoundary);
    wallGrid.setUniform(emptyWalls, supportRadius, minimum, largeBoundary);
    cuda::launchBuildSPHSpatialGrid(fluidGrid, emptyFluid);
    cuda::launchBuildVirtualParticleSpatialGrid(wallGrid, emptyWalls);
    const double sentinelMemory = 3.0 * sizeof(int) / (1024.0 * 1024.0 * 1024.0);
    require(fluidGrid.cellCount() == 1 && wallGrid.cellCount() == 1 &&
            fluidGrid.deviceMemoryGB() == sentinelMemory && wallGrid.deviceMemoryGB() == sentinelMemory,
            "Empty fluid and wall grids must allocate only one sentinel cell.");

    SPHParticleContainer particles;
    particles.setUseDevice(true);
    particles.host().emplace_back(Vec3{1.0e12, 0.0, 0.0});
    particles.host().emplace_back(Vec3{1.0e12 + 0.01, 0.0, 0.0});
    for (auto& particle : particles.host())
    {
        particle.setMass(1.0);
        particle.setDensity(1000.0);
        particle.setPressure(100.0);
    }

    const auto rejectGrid = [&](Real cellSize, const Vec3& upper)
    {
        bool rejected = false;
        try
        {
            fluidGrid.setUniform(particles, cellSize, Vec3::zero(), upper);
        }
        catch (const std::length_error&)
        {
            rejected = true;
        }
        require(rejected, "An oversized dense spatial grid must be rejected before allocation.");
        require(fluidGrid.cellCount() == 1 && fluidGrid.deviceMemoryGB() == sentinelMemory,
                "Rejecting invalid dimensions must retain the previous grid.");
    };
    rejectGrid(1.0 / 2048.0, {1.0, 1.0, 1.0});
    rejectGrid(0.1, largeBoundary);

    particles.copyHostToDeviceAsync();
    fluidGrid.setUniform(particles, supportRadius, minimum, maximum);
    cuda::launchBuildSPHSpatialGrid(fluidGrid, particles);
    const FluidInteractionParameters parameters{0.03, 1.0, 1000.0, 1.0, 10.0, 0.001, Vec3::zero()};
    virtualParticleContainer noWalls;
    cuda::updateSPHPressureForce(particles, noWalls, fluidGrid.device(), wallGrid.device(), parameters, supportRadius);
    particles.copyDeviceToHost();
    require(math::norm(particles.host()[0].force()) > 1.0e-6, "A far positive particle pair must be found in the upper grid cell.");
    requireNear(particles.host()[0].force() + particles.host()[1].force(), Vec3::zero(), "Clamping dense coordinates must preserve opposite pair forces.");

    const auto requireInvalidPosition = [](const auto& build, const char* message)
    {
        bool rejected = false;
        try
        {
            build();
        }
        catch (const std::runtime_error& error)
        {
            rejected = std::string_view(error.what()) == "Non-finite SPH position while building the neighborhood.";
        }
        require(rejected, message);
    };
    particles.host().back().setPosition({std::numeric_limits<Real>::quiet_NaN(), 0.0, 0.0});
    particles.copyHostFieldToDeviceAsync<pointMass::positionField>();
    requireInvalidPosition([&] { cuda::launchBuildSPHSpatialGrid(fluidGrid, particles); },
                           "A fresh CUDA fluid grid must reject an invalid position.");

    virtualParticleContainer walls;
    walls.setUseDevice(true);
    walls.host().emplace_back(Vec3::zero(), Vec3::unitX(), 1.0, 0);
    walls.host().emplace_back(Vec3::unitZ(), Vec3::unitX(), 1.0, 0);
    walls.host().back().setPosition({0.0, std::numeric_limits<Real>::infinity(), 0.0});
    walls.copyHostToDeviceAsync();
    wallGrid.setUniform(walls, supportRadius, minimum, maximum);
    requireInvalidPosition([&] { cuda::launchBuildVirtualParticleSpatialGrid(wallGrid, walls, {}, nullptr); },
                           "A fresh CUDA wall grid must reject an invalid position.");

    fluidGrid.setUniform(emptyFluid, supportRadius, minimum, largeBoundary);
    cuda::launchBuildSPHSpatialGrid(fluidGrid, emptyFluid);
    host_device_detail::synchronize(nullptr);
    require(fluidGrid.cellCount() == 1 && fluidGrid.deviceMemoryGB() == sentinelMemory, "An empty uniform grid must release its previous allocation.");
}

void testInvalidComputedDensityParity()
{
    SPHParticleContainer cpuParticles;
    SPHParticleContainer deviceParticles;
    virtualParticleContainer boundaries;
    deviceParticles.setUseDevice(true);
    boundaries.setUseDevice(true);
    cpuParticles.host().emplace_back(Vec3::zero());
    cpuParticles.host().emplace_back(Vec3{0.01, 0.0, 0.0});
    for (auto& particle : cpuParticles.host())
    {
        particle.setMass(1.0);
        particle.setDensity(1000.0);
        particle.setPressure(0.0);
        particle.setDensityRate(0.0);
    }
    cpuParticles.host()[1].*SPHParticle::pressureField::member = std::numeric_limits<Real>::quiet_NaN();
    deviceParticles.host() = cpuParticles.host();
    deviceParticles.copyHostToDeviceAsync();
    boundaries.copyHostToDeviceAsync();
    spatialGridContainer fluidGrid;
    spatialGridContainer wallGrid;
    fluidGrid.setUniform(deviceParticles, 0.06, {-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3});
    wallGrid.setUniform(boundaries, 0.06, {-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3});
    cuda::launchBuildSPHSpatialGrid(fluidGrid, deviceParticles);
    cuda::launchBuildVirtualParticleSpatialGrid(wallGrid, boundaries);
    FluidNeighborhood neighborhood;
    neighborhood.buildCandidateLists(cpuParticles, boundaries, {-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3}, 0.06, 0.08);
    const FluidInteractionParameters parameters{0.03, 1.0, 1000.0, 1.0, 10.0, 0.001, Vec3::zero()};
    const auto update = [&]
    {
        cpu::updateSPHDensity(neighborhood, cpuParticles, boundaries, parameters, 1.0e-5);
        cuda::launchUpdateSPHDensity(deviceParticles, boundaries, fluidGrid.device(), wallGrid.device(), parameters, 0.08, 1.0e-5);
        deviceParticles.copyDeviceToHostAsync();
        host_device_detail::synchronize(nullptr);
        require(!math::isFinite(cpuParticles.host()[0].densityRate()) && !math::isFinite(deviceParticles.host()[0].densityRate()), "Computed invalid density rates must survive on CPU and device");
        require(cpuParticles.host()[0].density() == deviceParticles.host()[0].density(), "CPU and GPU emergency density handling must agree");
        const auto cpuStatistics = cpu::calculateFluidStateStatistics(cpuParticles, Vec3::zero());
        const auto gpuStatistics = cuda::calculateFluidStateStatistics(deviceParticles, Vec3::zero());
        require(cpuStatistics.invalidValueCount_ > 0 && cpuStatistics.invalidValueCount_ == gpuStatistics.invalidValueCount_,
                "Computed-rate diagnostics must match even when density/pressure became finite");
    };
    update();
    require(cpuParticles.host()[0].density() == 100.0, "Invalid density integration must retain the shared emergency floor");
    // A later split stage may have finite input again; it must not erase failure.
    for (auto& particle : cpuParticles.host())
        particle.setPressure(0.0);
    for (auto& particle : deviceParticles.host())
        particle.setPressure(0.0);
    deviceParticles.copyHostFieldToDeviceAsync<SPHParticle::pressureField>();
    update();
    for (auto& particle : cpuParticles.host())
        particle.setConstrained(true);
    for (auto& particle : deviceParticles.host())
        particle.setConstrained(true);
    deviceParticles.copyHostFieldToDeviceAsync<SPHParticle::constrainedField>();
    update();
    cpu::initializeSPHParticles(cpuParticles, 1000.0, 10.0);
    deviceParticles.copyDeviceToHostAsync();
    host_device_detail::synchronize(nullptr);
    cpu::initializeSPHParticles(deviceParticles, 1000.0, 10.0);
    deviceParticles.copyHostToDeviceAsync();
    require(cpu::calculateFluidStateStatistics(cpuParticles, Vec3::zero()).invalidValueCount_ == 0 && cuda::calculateFluidStateStatistics(deviceParticles, Vec3::zero()).invalidValueCount_ == 0,
            "Explicit initialization must reset the diagnostic latch on both backends");
}

class displacedSolver : public SPHDEM
{
public:
    explicit displacedSolver(executionMode mode) : SPHDEM(mode) {}
    void crossCellsDuringAdvection()
    {
        auto& particles = mutableSPHParticles();
        particles.host()[1].setPosition({0.054, 0.0, 0.0});
        for (auto& particle : particles.host())
        {
            particle.setDensity(1000.01);
            particle.setPressure(1.0);
        }
        particles.host()[0].setPriorForce({0.001, 0.0, 0.0});
        particles.host()[1].setPriorForce({-0.001, 0.0, 0.0});
        if (particles.usesDevice())
        {
            particles.copyHostFieldToDeviceAsync<pointMass::positionField>(gpuStream());
            particles.copyHostFieldToDeviceAsync<SPHParticle::densityField>(gpuStream());
            particles.copyHostFieldToDeviceAsync<SPHParticle::pressureField>(gpuStream());
            particles.copyHostFieldToDeviceAsync<SPHParticle::priorForceField>(gpuStream());
        }
    }
};

void configure(displacedSolver& simulation)
{
    simulation.setBoundary({-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3});
    simulation.setGravity(Vec3::zero());
    simulation.setTimeStep(1.0e-5);
    simulation.setSPHProperties(0.02, 0.03, 1000.0, 0.0);
    simulation.setSPHSoundSpeed(10.0);
    simulation.addSPHParticle(SPHParticle{Vec3::zero()});
    simulation.addSPHParticle(SPHParticle{{0.061, 0.0, 0.0}});
    simulation.initialize();
    require(simulation.SPHAdvectionStepInterval() >= 3, "Cross-cell test must reuse the same advection interval");
}

void testReusedAdvectionGrid(executionMode mode)
{
    displacedSolver cpu{executionMode::CPU};
    displacedSolver device{mode};
    configure(cpu);
    configure(device);
    const int firstSteps = cpu.SPHStepInterval();
    for (int step = 0; step < firstSteps; ++step)
    {
        cpu.step(firstSteps - step);
        device.step(firstSteps - step);
    }
    requireNear(cpu.SPHParticles().host()[0].force(), Vec3::zero(), "A pair outside the kernel support must exert no pressure force");
    // Cross a cell boundary and enter the 0.06 m kernel support. The 0.007 m
    // displacement stays within the search padding for this advection interval.
    cpu.crossCellsDuringAdvection();
    device.crossCellsDuringAdvection();
    const int nextSteps = cpu.SPHStepInterval();
    for (int step = 0; step < nextSteps; ++step)
    {
        cpu.step(nextSteps - step);
        device.step(nextSteps - step);
    }
    device.observeCurrentState([](const solver&) {});
    const auto& cpuParticles = cpu.SPHParticles().host();
    const auto& deviceParticles = device.SPHParticles().host();
    require(math::norm(cpuParticles[0].force() - cpuParticles[0].priorForce()) > 1.0e-9, "CPU must evaluate pressure using the pair's current positions");
    require(math::norm(deviceParticles[0].force() - deviceParticles[0].priorForce()) > 1.0e-9, "The reused device grid must find the pair inside the current support");
    requireNear(deviceParticles[0].force(), cpuParticles[0].force(), "Pressure from the reused grid must match CPU");
    requireNear(deviceParticles[0].velocity(), cpuParticles[0].velocity(), "Cross-cell CPU/device velocity must agree");
    requireNear(deviceParticles[0].velocity() + deviceParticles[1].velocity(), Vec3::zero(), "The approaching device pair must preserve momentum symmetry");
    requireNear(deviceParticles[0].priorForce(), {0.001, 0.0, 0.0}, "Device prior forces must remain constant inside the advection interval");
    requireNear(cpuParticles[0].priorForce(), {0.001, 0.0, 0.0}, "CPU prior forces must remain constant inside the advection interval");
}
} // namespace

int main()
{
    try
    {
        testDenseDeviceGridBounds();
        testInvalidComputedDensityParity();
        testReusedAdvectionGrid(executionMode::GPU);
        testReusedAdvectionGrid(executionMode::Hybrid);
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
