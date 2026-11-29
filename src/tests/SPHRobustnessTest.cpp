#include "data/myLSObject.h"
#include "execution/sphFunctions.h"
#include "math/Indexing.h"
#include "solver/SPHDEM.h"
#include "interaction/sphInteraction.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace
{
using namespace fundem;
void require(bool value, const char* message)
{
    if (!value)
        throw std::runtime_error(message);
}

void testComputedDensityFailure()
{
    SPHParticleContainer particles;
    virtualParticleContainer boundaries;
    particles.host().push_back(SPHParticle{{0.0, 0.0, 0.0}});
    particles.host().push_back(SPHParticle{{0.01, 0.0, 0.0}});
    for (auto& particle : particles.host())
    {
        particle.setMass(1.0);
        particle.setDensity(1000.0);
        particle.setPressure(0.0);
    }
    FluidNeighborhood neighborhood;
    const FluidInteractionParameters parameters{0.03, 1.0, 1000.0, 1.0, 10.0, 0.001, math::Vec3::zero()};
    neighborhood.buildCandidateLists(particles, boundaries, {-0.2, -0.2, -0.2}, {0.2, 0.2, 0.2}, 0.06, 0.08);
    particles.host()[1].*SPHParticle::pressureField::member = std::numeric_limits<math::Real>::quiet_NaN();
    cpu::updateSPHDensity(neighborhood, particles, boundaries, parameters, 1.0e-5);
    require(!math::isFinite(particles.host()[0].densityRate()), "A computed invalid rate was replaced by old CPU state.");
    require(cpu::calculateFluidStateStatistics(particles, math::Vec3::zero()).invalidValueCount_ > 0, "Invalid density rate escaped existing diagnostics.");
    require(particles.host()[0].density() == 100.0, "CPU emergency density handling differs from the shared device formula.");
    for (auto& particle : particles.host())
    {
        particle.setPressure(0.0);
        particle.setDensity(1000.0);
    }
    cpu::updateSPHDensity(neighborhood, particles, boundaries, parameters, 1.0e-5);
    require(!math::isFinite(particles.host()[0].densityRate()), "A later finite split stage erased the earlier failure.");
    particles.host()[0].setConstrained(true);
    cpu::updateSPHDensity(neighborhood, particles, boundaries, parameters, 1.0e-5);
    require(!math::isFinite(particles.host()[0].densityRate()), "A prescribed-state update erased the earlier failure.");
    cpu::initializeSPHParticles(particles, 1000.0, 10.0);
    require(particles.host()[0].densityRate() == 0.0, "Initialization did not clear the diagnostic latch.");
}

void testBufferedCandidates()
{
    SPHParticleContainer particles;
    virtualParticleContainer boundaries;
    particles.host().emplace_back(math::Vec3{-0.005, 0.0, 0.0});
    particles.host().emplace_back(math::Vec3{0.065, 0.0, 0.0});
    for (auto& particle : particles.host())
    {
        particle.setMass(1.0);
        particle.setDensity(1010.0);
        particle.setPressure(1000.0);
    }
    FluidNeighborhood neighborhood;
    const FluidInteractionParameters parameters{0.03, 1.0, 1000.0, 1.0, 10.0, 0.001, math::Vec3::zero()};
    neighborhood.buildCandidateLists(particles, boundaries, {-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3}, 0.06, 0.08);
    cpu::updateSPHPressureForce(neighborhood, particles, boundaries, parameters);
    require(particles.host()[0].force() == math::Vec3::zero() && particles.host()[1].force() == math::Vec3::zero(),
            "Candidates outside the kernel support must contribute no force.");

    particles.host()[0].setPosition({0.001, 0.0, 0.0});
    particles.host()[1].setPosition({0.059, 0.0, 0.0});
    cpu::updateSPHPressureForce(neighborhood, particles, boundaries, parameters);
    require(math::norm(particles.host()[0].force()) > 0.0, "A buffered pair that enters the support must interact without rebuilding.");
    require(math::norm(particles.host()[0].force() + particles.host()[1].force()) < math::defaultTolerance,
            "A buffered fluid pair lost force symmetry.");
}

void testPeriodicCandidateOrder()
{
    SPHParticleContainer particles;
    const math::Vec3 fluidPositions[]{
        {0.125, 0.375, 0.125}, {0.125, 0.4, 0.125}, {0.875, 0.4, 0.125}, {-0.105, 0.42, 0.1}, {0.375, 0.425, 0.1},
        {0.875, 0.15, 0.125}, {0.875, 0.875, 0.125}, {0.625, 0.425, 0.1}, {0.125, 0.375, 0.4}, {0.875, 0.375, 0.4}
    };
    for (const auto& position : fluidPositions)
        particles.host().emplace_back(position);

    virtualParticleContainer walls;
    const math::Vec3 wallPositions[]{
        {0.125, 0.375, 0.125}, {0.625, 0.375, 0.125}, {0.875, 0.4, 0.125},
        {0.375, 0.4, 0.125}, {0.875, 0.875, 0.125}, {0.875, 0.375, 0.4}
    };
    for (const auto& position : wallPositions)
    {
        walls.host().emplace_back();
        walls.host().back().setPosition(position);
    }

    const math::Vec3 minimum{};
    const math::Vec3 maximum{1.0, 1.0, 1.0};
    const math::periodicDomain domain{minimum, maximum, {true, false, false}};
    constexpr math::Real cellSize = 0.26;
    FluidNeighborhood neighborhood;
    const auto checkRows = [&](math::Real radius, const auto& fluidOrder, const auto& wallOrder)
    {
        neighborhood.buildCandidateLists(particles, walls, minimum, maximum, cellSize, radius, domain);
        const auto fluidRow = neighborhood.fluidNeighbors(0);
        const auto wallRow = neighborhood.wallNeighbors(0);
        require(std::equal(fluidRow.begin(), fluidRow.end(), fluidOrder.begin(), fluidOrder.end()), "The periodic fluid candidate row changed order or membership.");
        require(std::equal(wallRow.begin(), wallRow.end(), wallOrder.begin(), wallOrder.end()), "The periodic wall candidate row changed order or membership.");
    };

    // The narrow query visits x cells 3, 0, 1, while the wide query visits each x cell once.
    checkRows(0.15, std::array{5, 2, 3, 1, 4, 9, 8}, std::array{2, 0, 3, 5});
    checkRows(1.2, std::array{5, 1, 4, 7, 2, 3, 6, 8, 9}, std::array{0, 3, 1, 2, 4, 5});
}

void testCheckedSPHGridCoordinates()
{
    SPHParticleContainer particles;
    virtualParticleContainer walls;
    particles.host().emplace_back(math::Vec3{1.0e10, 0.0, 0.0});
    particles.host().emplace_back(math::Vec3{1.0e10 + 0.01, 0.0, 0.0});
    FluidNeighborhood neighborhood;
    neighborhood.buildCandidateLists(particles, walls, {-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0}, 0.05, 0.06);
    int count = 0;
    for (const int neighbor : neighborhood.fluidNeighbors(0))
    {
        require(neighbor == 1, "The far-coordinate query returned an unexpected candidate.");
        ++count;
    }
    require(count == 1, "The hash and query disagree on the last cell for large finite coordinates.");

    bool rejected = false;
    try
    {
        neighborhood.buildCandidateLists(particles, walls, {}, {3000000.0, 700.0, 2.0}, 1.0, 0.06);
    }
    catch (const std::length_error&)
    {
        rejected = true;
    }
    require(rejected, "An oversized cell indexing domain was not safely rejected.");

    const auto rejectsNonFinitePosition = [&]
    {
        try
        {
            neighborhood.buildCandidateLists(particles, walls, {-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0}, 0.05, 0.06);
        }
        catch (const std::runtime_error&)
        {
            return true;
        }
        return false;
    };
    particles.host()[1].setPosition({0.0, std::numeric_limits<math::Real>::quiet_NaN(), 0.0});
    require(rejectsNonFinitePosition(), "A fresh CPU grid accepted a non-finite fluid coordinate.");
    particles.host()[1].setPosition({0.0, 0.0, 0.0});
    walls.host().emplace_back();
    walls.host().back().setPosition({0.0, 0.0, std::numeric_limits<math::Real>::infinity()});
    require(rejectsNonFinitePosition(), "A fresh CPU grid accepted a non-finite wall coordinate.");

    constexpr int cells = std::numeric_limits<int>::max();
    int begin = 0;
    int end = 0;
    math::gridAxisRange(begin, end, math::Real(cells) - 1.0, 2.0, cells, true);
    require(end - begin == 4 && math::gridCell(begin, cells, true) == cells - 3 &&
            math::gridCell(end, cells, true) == 1, "A wide-coordinate periodic wrap lost or reordered visited cells.");
}

void testFailedAcousticStartDoesNotAdvanceOrExposeState()
{
    class FailingSource : public SPHDEM
    {
      protected:
        void applySPHParticleConstraints(Real, bool acceptedStart, cpu::mode) override
        {
            if (acceptedStart)
                throw std::runtime_error("Intentional acoustic-stage failure.");
        }
    } solver;
    solver.setBoundary({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
    solver.setTimeStep(1.0e-5);
    solver.setGravity(math::Vec3::zero());
    solver.setSPHProperties(0.02, 0.026, 1000.0, 0.0);
    solver.addSPHParticle(SPHParticle{{}, {0.2, 0.0, 0.0}});
    solver.initialize();
    require(solver.SPHStepInterval() > 1, "A failed-start fixture needs a multistep acoustic interval.");

    bool originalError = false;
    try
    {
        solver.step();
    }
    catch (const std::runtime_error& error)
    {
        originalError = std::string_view(error.what()) == "Intentional acoustic-stage failure.";
    }
    require(originalError && solver.time() == 0.0, "The failing acoustic start changed time or obscured the failure.");

    bool retryRejected = false;
    try
    {
        solver.step();
    }
    catch (const std::logic_error&)
    {
        retryRejected = true;
    }
    bool observationRejected = false;
    try
    {
        solver.observeCurrentState([](const fundem::solver&) {});
    }
    catch (const std::logic_error&)
    {
        observationRejected = true;
    }
    require(retryRejected && observationRejected && solver.time() == 0.0,
            "A half-advanced acoustic interval was available for retry or output.");
}

void addTestWall(SPHDEM& solver, const math::Vec3& position = math::Vec3::zero())
{
    levelset::BoxWall wall{{0.1, 0.1, 0.1}};
    wall.buildLSGrid(0.02, 3);
    const int geometry = solver.addGeometry(wall);
    const int materialIndex = solver.addMaterial(material{1.0e9, 0.25, 1.0, 1000.0});
    LSParticle owner;
    owner.setGeometry(solver.geometries(), geometry);
    owner.setMaterial(solver.materials(), materialIndex);
    owner.setPosition(position);
    owner.setVelocity({0.1, 0.0, 0.0});
    solver.addLSParticle(owner);
}

void testSPHDEMWithoutASeededFluid()
{
    for (const bool configured : {false, true})
    {
        SPHDEM solver;
        solver.setBoundary({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
        solver.setTimeStep(1.0e-5);
        solver.setGravity(math::Vec3::zero());
        if (configured)
            solver.setSPHProperties(0.02, 0.026, 1000.0, 0.0);
        addTestWall(solver);
        solver.step();
        require(solver.time() == 1.0e-5 && solver.LSParticles().host()[0].position().x > 0.0 && solver.virtualParticles().hostSize() == 0,
                "An LS-only step did not advance normally.");
    }

    class UnseededSource : public SPHDEM
    {
      protected:
        int prepareSPHSources(Real, int plannedSteps) override
        {
            auto& particle = mutableSPHParticles().host().emplace_back(math::Vec3::zero());
            particle.setMass(1000.0 * 0.02 * 0.02 * 0.02);
            particle.setDensity(1000.0);
            return plannedSteps;
        }
    } solver;
    solver.setBoundary({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
    solver.setTimeStep(1.0e-5);
    solver.setSPHProperties(0.02, 0.026, 1000.0, 0.0);
    addTestWall(solver);
    bool rejected = false;
    try
    {
        solver.step();
    }
    catch (const std::logic_error& error)
    {
        rejected = std::string_view(error.what()).find("Seed an SPH fluid particle") != std::string_view::npos;
    }
    require(rejected && solver.time() == 0.0, "A source began without the wall samples required for fluid-solid coupling.");
}

void testOutOfRangeWallSampling()
{
    SPHDEM solver;
    solver.setBoundary({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
    solver.setTimeStep(1.0e-5);
    solver.setSPHProperties(0.02, 0.026, 1000.0, 0.0);
    addTestWall(solver, {1.0e10, 0.0, 0.0});
    solver.addSPHParticle(SPHParticle{math::Vec3::zero()});
    bool rejected = false;
    try
    {
        solver.initialize();
    }
    catch (const std::length_error& error)
    {
        rejected = std::string_view(error.what()).find("SPH boundary sampling lattice is out of index range") != std::string_view::npos;
    }
    require(rejected && solver.virtualParticles().hostSize() == 0, "An out-of-range wall lattice left partially generated samples.");
}

void testFluidPopulationLimits()
{
    SPHDEM solver;
    const auto requireInvalidMass = [&](math::Real spacing, math::Real density)
    {
        bool rejected = false;
        try
        {
            solver.setSPHProperties(spacing, 1.3 * spacing, density, 0.0);
        }
        catch (const std::invalid_argument&)
        {
            rejected = true;
        }
        require(rejected, "The solver accepted an unrepresentable SPH particle mass.");
    };
    requireInvalidMass(1.0e-6, 1000.0);
    requireInvalidMass(2.0, 1.0e308);
    solver.setSPHProperties(0.02, 0.026, 1000.0, 0.0);
    bool rejected = false;
    try
    {
        solver.addSPHBlock({}, make_int3(65536, 65536, 1));
    }
    catch (const std::length_error&)
    {
        rejected = true;
    }
    require(rejected && solver.SPHParticles().hostSize() == 0, "An overflowing SPH block count altered the fluid population.");
}

void testExtremeConfiguration()
{
    SPHDEM solver;
    solver.setBoundary({-0.1, -0.1, -0.1}, {0.1, 0.1, 0.1});
    solver.setGravity(math::Vec3::zero());
    solver.setTimeStep(1.0e-13);
    solver.setSPHProperties(0.02, 0.03, 1000.0, 0.001);
    solver.addSPHParticle(SPHParticle{{0.0, 0.0, 0.0}});
    solver.initialize();
    require(solver.SPHStepInterval() == std::numeric_limits<int>::max(), "Large acoustic ratio was not safely capped.");
    require(solver.SPHTimeStep() <= solver.SPHTimeStepLimit(), "Interval capping exceeded the acoustic limit.");
    SPHDEM unsafeSolver;
    unsafeSolver.setBoundary({-0.1, -0.1, -0.1}, {0.1, 0.1, 0.1});
    unsafeSolver.setGravity(math::Vec3::zero());
    unsafeSolver.setTimeStep(1.0e-12);
    unsafeSolver.setSPHProperties(0.02, 0.03, 1000.0, 0.001);
    unsafeSolver.setSPHSoundSpeed(1.0e12);
    unsafeSolver.addSPHParticle(SPHParticle{{0.0, 0.0, 0.0}});
    bool rejected = false;
    try
    {
        unsafeSolver.initialize();
    }
    catch (const std::runtime_error&)
    {
        rejected = true;
    }
    require(rejected, "An absolute time tolerance admitted a DEM step far above the acoustic limit.");
}
} // namespace

int main()
{
    try
    {
        testComputedDensityFailure();
        testBufferedCandidates();
        testPeriodicCandidateOrder();
        testCheckedSPHGridCoordinates();
        testFailedAcousticStartDoesNotAdvanceOrExposeState();
        testSPHDEMWithoutASeededFluid();
        testOutOfRangeWallSampling();
        testFluidPopulationLimits();
        testExtremeConfiguration();
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
