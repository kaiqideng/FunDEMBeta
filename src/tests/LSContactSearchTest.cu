/**
 * @file LSContactSearchTest.cu
 * @brief Exercises production LS CUDA search ranges and candidate writes independently of a GUI.
 */
#include "TestSupport.h"
#include "ContactSamplingCases.h"
#include "LSContactBoundsCases.h"
#include "execution/contactDetection.h"
#include "data/myLSObject.h"
#include "execution/cuda/contactDetectionKernel.cuh"
#include "execution/cuda/spatialGridKernel.cuh"
#include "solver/SphereDEM.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace
{
using namespace fundem;
using math::Quaternion;
using math::Real;
using math::Vec3;

class TestStream
{
public:
    TestStream() { FUNDEM_TEST_REQUIRE_CUDA(cudaStreamCreateWithFlags(&value_, cudaStreamNonBlocking)); }
    ~TestStream() { (void)cudaStreamDestroy(value_); }
    operator cudaStream_t() const noexcept { return value_; }

private:
    cudaStream_t value_{nullptr};
};

void require(bool condition, const std::string& message)
{
    if (!condition)
        throw std::runtime_error(message);
}

template <class Value> std::vector<Value> download(const Value* device, std::size_t size, cudaStream_t stream)
{
    std::vector<Value> host(size);
    if (size)
        FUNDEM_TEST_REQUIRE_CUDA(cudaMemcpyAsync(host.data(), device, size * sizeof(Value), cudaMemcpyDeviceToHost, stream));
    FUNDEM_TEST_REQUIRE_CUDA(cudaStreamSynchronize(stream));
    return host;
}

std::vector<int> rangeEnds(neighborRange::device_type ranges, std::size_t size, cudaStream_t stream, const char* name)
{
    const auto counts = download(ranges.count_, size, stream);
    const auto ends = download(ranges.prefixSum_, size, stream);
    int sum = 0;
    for (std::size_t index = 0; index < size; ++index)
    {
        require(counts[index] >= 0 && counts[index] <= std::numeric_limits<int>::max() - sum, std::string(name) + ": invalid count at owner " + std::to_string(index));
        sum += counts[index];
        require(ends[index] == sum, std::string(name) + ": incorrect inclusive prefix at owner " + std::to_string(index));
    }
    return ends;
}

Quaternion orientation(std::mt19937_64& engine)
{
    std::uniform_real_distribution<Real> unit(0.0, 1.0);
    const Real u = unit(engine), a = 2 * math::pi * unit(engine), b = 2 * math::pi * unit(engine);
    return math::normalizedOrIdentity(Quaternion{std::sqrt(u) * std::cos(b), std::sqrt(1 - u) * std::sin(a), std::sqrt(1 - u) * std::cos(a), std::sqrt(u) * std::sin(b)});
}

/** Native shape parameters and centered HCP poses of the first Mixing drum filling stage. */
struct DrumFixture {
    TestStream stream; // Destroy stream after every device owner.
    materialContainer materials;
    LSGeometryContainer geometries;
    LSParticleContainer particles;
    interactionContainer interactions;
    spatialGridContainer grid;
    int mappingSize{0};
    std::size_t reservedNeighbors{0};
    std::size_t lastNeighborCount{0};

    DrumFixture()
    {
        materials.host().push_back(material{1.e9, .25, .1, 1800.0});
        levelset::Superellipsoid boxy(.0225, .0175, .0135, .45, .45);
        boxy.buildSurfaceNode(3);
        boxy.buildLSGrid(.003, 3, false);
        geometries.add(boxy);
        levelset::Superellipsoid prolate(.0275, .014, .014, 1.0, 1.0);
        prolate.buildSurfaceNode(3);
        prolate.buildLSGrid(.003, 3, false);
        geometries.add(prolate);
        levelset::Superellipsoid oblate(.021, .021, .011, 1.0, .65);
        oblate.buildSurfaceNode(3);
        oblate.buildLSGrid(.003, 3, false);
        geometries.add(oblate);
        levelset::CylinderWall drum({0, -.15, 0}, {0, .15, 0}, .62);
        drum.setCircumferentialSegments(192);
        drum.buildLSGrid(.02, 2, true);
        drum.reverseSDFSign();
        geometries.add(drum);
        add(3, {}, Quaternion::identity(), true);

        std::vector<Vec3> local;
        Vec3 lower{std::numeric_limits<Real>::infinity(), std::numeric_limits<Real>::infinity(), std::numeric_limits<Real>::infinity()};
        Vec3 upper = -lower;
        for (int z = 0; z < 8; ++z)
            for (int y = 0; y < 6; ++y)
                for (int x = 0; x < 15; ++x)
                {
                    const int parity = z & 1;
                    const Vec3 point{(x + .5 * ((y + parity) & 1)) * .052, (std::sqrt(3.0) * .5 * y + (parity ? std::sqrt(3.0) / 6 : 0)) * .052, z * .042457822208};
                    local.push_back(point);
                    lower = {std::min(lower.x, point.x), std::min(lower.y, point.y), std::min(lower.z, point.z)};
                    upper = {std::max(upper.x, point.x), std::max(upper.y, point.y), std::max(upper.z, point.z)};
                }
        const Vec3 center = .5 * (lower + upper);
        std::mt19937_64 engine(101);
        for (const Vec3& point : local)
            add(0, point - center + Vec3{0, 4.421463195569686e-13, -.301397622272}, orientation(engine), false);
        require(particles.hostSize() == 721, "Drum fixture lost one of its 720 grain poses or its wall.");
        geometries.copyHostToDeviceAsync(stream);
        particles.copyHostToDeviceAsync(stream);
        interactions.initializeDevice(particles, geometries, stream);
        grid.set(particles, {-1, -1, -1}, {1, 1, 1}, stream);
        mappingSize = static_cast<int>(interactions.surfaceNodeMappings().deviceSize());
        reserveNeighbors();
    }

    void add(int geometry, const Vec3& position, const Quaternion& rotation, bool wall)
    {
        LSParticle value;
        value.setMaterial(materials, 0);
        value.setGeometry(geometries, geometry);
        value.setPosition(position);
        value.setOrientation(rotation);
        if (wall)
            value.setInfiniteMass();
        particles.host().push_back(std::move(value));
    }

    void reserveNeighbors()
    {
        const auto count = particles.hostSize();
        reservedNeighbors = count * (count - 1) / 2;
        auto ranges = interactions.particleNeighborRanges();
        std::vector<int> seed(count, 0);
        seed[1] = static_cast<int>(reservedNeighbors);
        FUNDEM_TEST_REQUIRE_CUDA(cudaMemcpyAsync(ranges.count_, seed.data(), count * sizeof(int), cudaMemcpyHostToDevice, stream));
        require(interactions.resizeParticleNeighborList(stream) == static_cast<int>(reservedNeighbors), "Cannot reserve the independent neighbor sentinel array.");
        FUNDEM_TEST_REQUIRE_CUDA(cudaMemsetAsync(ranges.count_, 0, count * sizeof(int), stream));
        FUNDEM_TEST_REQUIRE_CUDA(cudaMemsetAsync(ranges.prefixSum_, 0, count * sizeof(int), stream));
        FUNDEM_TEST_REQUIRE_CUDA(cudaStreamSynchronize(stream));
    }

    void detect(bool neighborsOnly)
    {
        // This fixture owns a mutable mapping. Suppress only its logical device length to
        // isolate the original production neighbor kernels before an invalid neighbor can
        // be consumed by the surface pass. Restore it before testing full LS detection.
        auto& mappings = const_cast<surfaceNodeMappingContainer&>(interactions.surfaceNodeMappings());
        mappings.setDeviceSize(neighborsOnly ? 0 : static_cast<std::size_t>(mappingSize));
        particles.copyHostToDeviceAsync(stream);
        cuda::launchBuildSpatialGrid(grid, particles, stream);
        const auto neighbors = interactions.particleNeighborList();
        FUNDEM_TEST_REQUIRE_CUDA(cudaMemsetAsync(neighbors.particleIndex_, 0xff, reservedNeighbors * sizeof(int), stream));
        cuda::launchLevelSetLevelSetContactDetection(interactions, particles, geometries, grid.device(), stream);
        FUNDEM_TEST_REQUIRE_CUDA(cudaStreamSynchronize(stream));
        checkNeighbors();
        if (!neighborsOnly)
            checkContacts();
    }

    void checkNeighbors()
    {
        const auto count = particles.hostSize();
        const auto ends = rangeEnds(interactions.particleNeighborRanges(), count, stream, "LS candidates");
        const auto indices = download(interactions.particleNeighborList().particleIndex_, static_cast<std::size_t>(ends.back()), stream);
        lastNeighborCount = indices.size();
        for (std::size_t master = 0; master < count; ++master)
        {
            const int begin = master ? ends[master - 1] : 0;
            std::set<int> seen;
            for (int slot = begin; slot < ends[master]; ++slot)
            {
                const int slave = indices[slot];
                require(slave >= 0 && slave < static_cast<int>(count),
                        "LS candidate hole/invalid slave: owner=" + std::to_string(master) + " range=[" + std::to_string(begin) + "," + std::to_string(ends[master]) +
                            ") slot=" + std::to_string(slot) + " slave=" + std::to_string(slave));
                require(slave != static_cast<int>(master) && seen.insert(slave).second, "LS candidate list contains a self pair or duplicate.");
            }
            std::set<int> expected;
            const auto& first = particles.host()[master];
            if (first.inverseMass() > 0.0)
                for (std::size_t slave = 0; slave < count; ++slave)
                {
                    const auto& second = particles.host()[slave];
                    if (second.inverseMass() != 0.0 && (first.boundingRadius() > second.boundingRadius() || (first.boundingRadius() == second.boundingRadius() && master >= slave)))
                        continue;
                    if (execution::boundingSpheresOverlap(first.position(), first.searchBoundingRadius(), second.position(), second.searchBoundingRadius()))
                        expected.insert(static_cast<int>(slave));
                }
            require(seen == expected, "CUDA candidates disagree with an independent all-pairs bounding-sphere query at owner " + std::to_string(master));
            if (master)
                require(seen.count(0) == 1, "A grain inside the drum's bounding sphere lost its wall candidate.");
        }
    }

    void checkContacts()
    {
        const auto ends = rangeEnds(interactions.surfaceNodeNeighborRanges(), static_cast<std::size_t>(mappingSize), stream, "LS surface contacts");
        require(static_cast<std::size_t>(ends.back()) == interactions.contacts().deviceSize(), "Surface prefixes disagree with the logical contact count.");
        interactions.contacts().copyDeviceToHost(stream);
        const auto& records = interactions.contacts().host();
        const auto& mappings = interactions.surfaceNodeMappings().host();
        for (int node = 0; node < mappingSize; ++node)
        {
            const int begin = node ? ends[node - 1] : 0;
            std::set<int> seen;
            for (int index = begin; index < ends[node]; ++index)
            {
                const auto& value = records.at(static_cast<std::size_t>(index));
                require(value.masterParticleIndex() == mappings[node].ownerParticleIndex_ && value.particleSurfaceNodeIndex() == mappings[node].particleSurfaceNodeIndex_,
                        "A contact escaped its expanded-node prefix range.");
                require(value.slaveParticleIndex() >= 0 && value.slaveParticleIndex() < static_cast<int>(particles.hostSize()) && value.slaveParticleIndex() != value.masterParticleIndex() &&
                            seen.insert(value.slaveParticleIndex()).second,
                        "A contact contains an invalid or repeated slave.");
                require(math::isFinite(value.point()) && math::isFinite(value.normal()) && math::isFinite(value.overlap()) && value.overlap() >= 0 && std::abs(math::norm(value.normal()) - 1) < 1.e-10,
                        "A detected contact has nonfinite geometry or an invalid normal.");
            }
        }
    }
};

__global__ void samplerDomainKernel(int* result) { *result = fundem::test::contactSamplingDomainCases(); }

void checkSearchBounds()
{
    TestStream stream;
    materialContainer materials;
    materials.host().push_back(material{1.e9, .25, .1, 1.0});
    LSGeometryContainer geometries;
    LSParticleContainer capsules, boxes;
    particleContainer spheres;
    test::addCapsuleTipPair(materials, geometries, capsules, spheres);
    test::addTouchingBoxes(materials, geometries, boxes);
    geometries.copyHostToDeviceAsync(stream);
    spheres.copyHostToDeviceAsync(stream);
    capsules.copyHostToDeviceAsync(stream);
    boxes.copyHostToDeviceAsync(stream);

    interactionContainer spherePairs;
    spherePairs.initializeDevice(spheres, stream);
    // With the smaller node radius, the second grid puts the capsule center just outside the visited cells.
    for (Real lowerX : {-3.5, -2.95})
    {
        spatialGridContainer grid;
        grid.set(capsules, {lowerX, -2, -2}, {lowerX + 12, 2, 2}, stream);
        cuda::launchBuildSpatialGrid(grid, capsules, stream);
        cuda::launchSphereLevelSetContactDetection(spherePairs, spheres, capsules, geometries, grid.device(), stream);
        spherePairs.contacts().copyDeviceToHost(stream);
        test::checkCapsuleTipContacts(spherePairs.contacts());
    }

    spatialGridContainer grid;
    grid.set(boxes, {-3, -3, -3}, {3, 3, 3}, stream);
    cuda::launchBuildSpatialGrid(grid, boxes, stream);
    interactionContainer nodePairs;
    nodePairs.initializeDevice(boxes, geometries, stream);
    cuda::launchLevelSetLevelSetContactDetection(nodePairs, boxes, geometries, grid.device(), stream);
    nodePairs.contacts().copyDeviceToHost(stream);
    test::checkTouchingBoxContacts(nodePairs.contacts(), boxes.host().front());
}

void checkSamplerDomain()
{
    require(fundem::test::contactSamplingDomainCases() == 0, "Host LS sampler boundary/domain regression failed.");
    TestStream stream;
    host_device_detail::deviceArray<int> result;
    result.allocate(1);
    samplerDomainKernel<<<1, 1, 0, stream>>>(result.data());
    FUNDEM_TEST_REQUIRE_CUDA(cudaGetLastError());
    const auto errors = download(result.data(), 1, stream);
    require(errors.front() == 0, "CUDA LS sampler boundary/domain regression failed with case " + std::to_string(errors.front()));
    std::cout << "LS_SAMPLER_DOMAIN_CHECKS_PASSED host+cuda\n";
}

void checkDrumCandidates()
{
    DrumFixture fixture;
    fixture.detect(true);
    fixture.detect(true); // Reuse the same allocation and freshly rebuilt prefixes.
    fixture.detect(false);
    const Vec3 original = fixture.particles.host()[1].position();
    for (const Real direction : {-std::numeric_limits<Real>::infinity(), std::numeric_limits<Real>::infinity()})
    {
        fixture.particles.host()[1].setPosition({std::nextafter(.61, direction), 0, 0});
        fixture.particles.host()[1].setOrientation(Quaternion::fromUnitAxisAngle(math::normalizedOrZero(Vec3{1, 2, -1}), .73));
        fixture.detect(false);
        std::size_t wallContacts = 0;
        for (const auto& value : fixture.interactions.contacts().host())
            wallContacts += value.slaveParticleIndex() == 0 && value.masterParticleIndex() == 1 && value.overlap() > 0;
        require(wallContacts > 0, "The penetrating near-wall fixture did not exercise a nonempty grain-wall surface range.");
        std::cout << "LS_WALL_CONTACT_RANGE_CHECKS_PASSED side=" << (direction < 0 ? "below" : "above") << " contacts=" << wallContacts << '\n';
    }
    fixture.particles.host()[1].setPosition(original);
    fixture.detect(false);
    std::cout << "LS_DRUM_CANDIDATE_PREFIX_CHECKS_PASSED particles=721 candidates=" << fixture.lastNeighborCount << " reference=all-pairs\n";
}

void checkDynamic(executionMode mode)
{
    SphereDEM solver(mode);
    solver.addMaterial(material{1.e9, .25, .1, 1800.0});
    materialPair pair{0, 0};
    pair.setLevelSetStiffness(1.e10, 4.e9);
    pair.setFrictionCoefficients(.45);
    solver.setMaterialPair(pair);
    levelset::Sphere grain(.025);
    grain.buildSurfaceNode(2);
    grain.buildLSGrid(.005, 3, false);
    const int grainId = solver.addGeometry(grain);
    levelset::PlaneWall wall(Vec3::unitZ(), 2.0);
    wall.buildLSGrid(.025, 2, true);
    const int wallId = solver.addGeometry(wall);
    LSParticle boundary;
    boundary.setMaterial(solver.materials(), 0);
    boundary.setGeometry(solver.geometries(), wallId);
    boundary.setInfiniteMass();
    solver.addLSParticle(boundary);
    std::mt19937_64 engine(303);
    for (int index = 0; index < 12; ++index)
    {
        LSParticle value;
        value.setMaterial(solver.materials(), 0);
        value.setGeometry(solver.geometries(), grainId);
        value.setPosition({.048 * (index % 4), .048 * (index / 4), .0255});
        value.setOrientation(orientation(engine));
        solver.addLSParticle(value);
    }
    solver.setBoundary({-1, -1, -.1}, {1, 1, 1});
    solver.setTimeStep(2.e-5);
    solver.setGravity({0, 0, -9.81});
    std::size_t contactsObserved = 0;
    for (int batch = 0; batch < 32; ++batch)
    {
        solver.solve(64);
        solver.observeCurrentState(
            [&](const fundem::solver&)
            {
                for (const auto& value : solver.LSParticles().host())
                    require(math::isFinite(value.position()) && math::isFinite(value.velocity()) && math::isFinite(value.orientation()), "A dynamic search produced nonfinite particle state.");
                contactsObserved += solver.LSParticleInteractions().contacts().hostSize();
                for (const auto& value : solver.LSParticleInteractions().contacts().host())
                    require(value.masterParticleIndex() >= 0 && value.masterParticleIndex() < 13 && value.slaveParticleIndex() >= 0 && value.slaveParticleIndex() < 13 &&
                                value.masterParticleIndex() != value.slaveParticleIndex(),
                            "A dynamic search produced an invalid contact endpoint.");
            });
    }
    require(solver.stepCount() == 2048 && contactsObserved > 0, "Dynamic search lost a native step or exercised no actual contacts.");
    std::cout << "LS_DYNAMIC_SEARCH_PASSED mode=" << static_cast<int>(mode) << " steps=2048 contact_observations=" << contactsObserved << '\n';
}
} // namespace

int main()
{
    try
    {
        checkSamplerDomain();
        checkSearchBounds();
        checkDrumCandidates();
        for (const auto mode : {executionMode::CPU, executionMode::GPU, executionMode::Hybrid})
            checkDynamic(mode);
        std::cout << "PASS LS CUDA candidate/contact prefix and initialized-write checks; CPU/GPU/Hybrid dynamic search\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
