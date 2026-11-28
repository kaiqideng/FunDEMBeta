#include "data/myLSObject.h"
#include "execution/sphFunctions.h"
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
    neighborhood.buildHost(particles, boundaries, {-0.2, -0.2, -0.2}, {0.2, 0.2, 0.2}, 0.06, 0.08);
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

void testSearchSkin()
{
    SPHParticleContainer particles;
    virtualParticleContainer boundaries;
    particles.host().push_back(SPHParticle{{0.0, 0.0, 0.0}});
    particles.host().push_back(SPHParticle{{0.2, 0.0, 0.0}});
    for (auto& particle : particles.host())
    {
        particle.setMass(1.0);
        particle.setDensity(1010.0);
        particle.setPressure(1000.0);
    }
    FluidNeighborhood neighborhood;
    neighborhood.buildHost(particles, boundaries, {-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3}, 0.06, 0.08);
    require(!neighborhood.needsRebuild(particles, boundaries, 0.02), "Unmoved particles should reuse neighbors.");
    particles.host()[1].setPosition({0.191, 0.0, 0.0});
    require(!neighborhood.needsRebuild(particles, boundaries, 0.02), "Displacement inside half the skin should reuse neighbors.");
    particles.host()[1].setPosition({0.025, 0.0, 0.0});
    require(neighborhood.needsRebuild(particles, boundaries, 0.02), "An approaching pair crossing cells did not expire the search skin.");
    neighborhood.buildHost(particles, boundaries, {-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3}, 0.06, 0.08);
    const FluidInteractionParameters parameters{0.03, 1.0, 1000.0, 1.0, 10.0, 0.001, math::Vec3::zero()};
    cpu::updateSPHPressureForce(neighborhood, particles, boundaries, parameters);
    require(math::norm(particles.host()[0].force()) > 0.0, "The approaching neighbor was not recovered by rebuilding.");
    require(math::norm(particles.host()[0].force() + particles.host()[1].force()) < math::defaultTolerance, "Rebuilt fluid pair lost force symmetry.");
    boundaries.host().emplace_back();
    neighborhood.buildHost(particles, boundaries, {-0.3, -0.3, -0.3}, {0.3, 0.3, 0.3}, 0.06, 0.08);
    boundaries.host()[0].setPosition({0.011, 0.0, 0.0});
    require(neighborhood.needsRebuild(particles, boundaries, 0.02), "Moving boundary displacement must also expire the skin.");
    require(!neighborhood.needsRebuild(particles, boundaries, 0.02, false), "A fluid-only scan must ignore boundary displacement.");
    particles.host()[1].setPosition({0.036, 0.0, 0.0});
    require(neighborhood.needsRebuild(particles, boundaries, 0.02, false), "A fluid-only scan must still check fluid displacement.");
    particles.host()[1].setPosition({0.025, 0.0, 0.0});

    boundaries.host().emplace_back();
    require(neighborhood.needsRebuild(particles, boundaries, 0.02, false), "A fluid-only scan must detect a different boundary count.");
    const SPHParticle lastParticle = particles.host().back();
    particles.host().pop_back();
    require(neighborhood.needsRebuild(particles, boundaries, 0.02, false), "A change in the population split must expire the references even if the total count stays the same.");
    particles.host().push_back(lastParticle);
    boundaries.host().pop_back();

    neighborhood.invalidate();
    require(neighborhood.needsRebuild(particles, boundaries, 0.02, false), "Restored observation must invalidate search references.");
}

void testCheckedSPHGridCoordinates()
{
    SPHParticleContainer particles;
    virtualParticleContainer walls;
    particles.host().emplace_back(math::Vec3{1.0e10, 0.0, 0.0});
    particles.host().emplace_back(math::Vec3{1.0e10 + 0.01, 0.0, 0.0});
    FluidNeighborhood neighborhood;
    neighborhood.buildHost(particles, walls, {-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0}, 0.05, 0.06);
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
        neighborhood.buildHost(particles, walls, {}, {3000000.0, 700.0, 2.0}, 1.0, 0.06);
    }
    catch (const std::length_error&)
    {
        rejected = true;
    }
    require(rejected && !neighborhood.valid(), "An oversized cell indexing domain was not safely rejected.");

    const auto rejectsNonFinitePosition = [&]
    {
        try
        {
            neighborhood.buildHost(particles, walls, {-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0}, 0.05, 0.06);
        }
        catch (const std::runtime_error&)
        {
            return !neighborhood.valid();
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
    execution::SPHGridAxisRange(begin, end, math::Real(cells) - 1.0, 2.0, cells, true);
    require(end - begin == 4 && execution::SPHGridCell(begin, cells, true) == cells - 3 &&
            execution::SPHGridCell(end, cells, true) == 1, "A wide-coordinate periodic wrap lost or reordered visited cells.");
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
        testSearchSkin();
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
