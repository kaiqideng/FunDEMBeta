/**
 * @file ThrustTemporaryStorageTest.cu
 * @brief Verifies temporary allocation cleanup preserves the primary CUDA algorithm exception.
 */
#include "TestSupport.h"
#include "execution/cuda/thrustTemporaryStorage.cuh"

#include <thrust/device_ptr.h>
#include <thrust/scan.h>
#include <thrust/system/cuda/execution_policy.h>
#include <thrust/version.h>

#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
using Storage = fundem::cuda::thrustTemporaryStorage;
static_assert(noexcept(std::declval<Storage::Allocator&>().deallocate(nullptr, 0)), "Temporary cleanup must preserve exception unwinding.");

void checkRoundtrip(Storage::Mode mode, cudaStream_t stream)
{
    Storage temporary(mode, stream);
    auto allocator = temporary.allocator();
    FUNDEM_TEST_REQUIRE(allocator.allocate(0) == nullptr);
    allocator.deallocate(nullptr, 0);
    auto* bytes = allocator.allocate(64);
    FUNDEM_TEST_REQUIRE_CUDA(cudaMemsetAsync(bytes, 42, 64, stream));
    unsigned char value = 0;
    FUNDEM_TEST_REQUIRE_CUDA(cudaMemcpyAsync(&value, bytes, 1, cudaMemcpyDeviceToHost, stream));
    FUNDEM_TEST_REQUIRE_CUDA(cudaStreamSynchronize(stream));
    FUNDEM_TEST_REQUIRE(value == 42);
    allocator.deallocate(bytes, 64);
    temporary.check();
    FUNDEM_TEST_REQUIRE_CUDA(cudaStreamSynchronize(stream));
    bool rejected = false;
    try
    {
        allocator.allocate(std::numeric_limits<std::size_t>::max());
    }
    catch (const std::length_error&)
    {
        rejected = true;
    }
    FUNDEM_TEST_REQUIRE(rejected);
}

void checkScan(Storage::Mode mode)
{
    constexpr std::size_t count = 8193;
    std::vector<int> input(count, 1), output(count, 0);
    fundem::host_device_detail::deviceArray<int> source, destination;
    source.allocate(count);
    destination.allocate(count);
    cudaStream_t stream = nullptr;
    FUNDEM_TEST_REQUIRE_CUDA(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
    try
    {
        FUNDEM_TEST_REQUIRE_CUDA(cudaMemcpyAsync(source.data(), input.data(), count * sizeof(int), cudaMemcpyHostToDevice, stream));
        {
            Storage temporary(mode, stream);
            auto allocator = temporary.allocator();
#if THRUST_VERSION >= 101600
            auto policy = thrust::cuda::par_nosync(allocator).on(stream);
#else
            auto policy = thrust::cuda::par(allocator).on(stream);
#endif
            thrust::inclusive_scan(policy, thrust::device_pointer_cast(source.data()), thrust::device_pointer_cast(source.data() + count), thrust::device_pointer_cast(destination.data()));
            temporary.check();
        } // The scope owner retires before queued device work is consumed.
        FUNDEM_TEST_REQUIRE_CUDA(cudaMemcpyAsync(output.data(), destination.data(), count * sizeof(int), cudaMemcpyDeviceToHost, stream));
        FUNDEM_TEST_REQUIRE_CUDA(cudaStreamSynchronize(stream));
        for (std::size_t index = 0; index < count; ++index)
            FUNDEM_TEST_REQUIRE(output[index] == static_cast<int>(index + 1));
    }
    catch (...)
    {
        (void)cudaStreamDestroy(stream);
        throw;
    }
    FUNDEM_TEST_REQUIRE_CUDA(cudaStreamDestroy(stream));
}

void checkReportedCleanupFailure(Storage::Mode mode, cudaStream_t stream)
{
    Storage temporary(mode, stream);
    auto copy = temporary.allocator();
    copy.deallocate(reinterpret_cast<char*>(std::uintptr_t{1}), 1);
    FUNDEM_TEST_REQUIRE(temporary.cleanupError() != cudaSuccess);
    bool reported = false;
    try
    {
        temporary.check();
    }
    catch (const std::runtime_error& error)
    {
        reported = std::string(error.what()).find("Thrust temporary storage") != std::string::npos;
    }
    FUNDEM_TEST_REQUIRE(reported);
    (void)cudaGetLastError(); // Clear the expected invalid-pointer test status. The device/context remains live.
}

void checkUnwinding(Storage::Mode mode, cudaStream_t stream)
{
    Storage temporary(mode, stream);
    struct Cleanup {
        Storage::Allocator allocator;
        ~Cleanup() noexcept { allocator.deallocate(reinterpret_cast<char*>(std::uintptr_t{1}), 1); }
    };
    bool primaryPreserved = false;
    try
    {
        Cleanup cleanup{temporary.allocator()};
        throw std::logic_error("primary algorithm failure");
    }
    catch (const std::logic_error& error)
    {
        primaryPreserved = std::string(error.what()) == "primary algorithm failure";
    }
    FUNDEM_TEST_REQUIRE(primaryPreserved && temporary.cleanupError() != cudaSuccess);
    (void)cudaGetLastError();
}
void checkMode(Storage::Mode mode)
{
    cudaStream_t stream = nullptr;
    FUNDEM_TEST_REQUIRE_CUDA(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
    try
    {
        checkRoundtrip(mode, stream);
        checkScan(mode);
        checkReportedCleanupFailure(mode, stream);
        checkUnwinding(mode, stream);
        checkRoundtrip(mode, stream);
        checkScan(mode);
    }
    catch (...)
    {
        (void)cudaStreamDestroy(stream);
        throw;
    }
    FUNDEM_TEST_REQUIRE_CUDA(cudaStreamDestroy(stream));
}

} // namespace

int main()
{
    try
    {
        checkMode(Storage::Mode::synchronous);
#if CUDART_VERSION >= 11020
        int device = 0, poolsSupported = 0;
        FUNDEM_TEST_REQUIRE_CUDA(cudaGetDevice(&device));
        FUNDEM_TEST_REQUIRE_CUDA(cudaDeviceGetAttribute(&poolsSupported, cudaDevAttrMemoryPoolsSupported, device));
        if (poolsSupported)
        {
            checkMode(Storage::Mode::streamOrdered);
            std::cout << "STREAM_ORDERED_TEMPORARY_STORAGE_CHECKS_PASSED\n";
        }
#endif
        std::cout << "THRUST_TEMPORARY_STORAGE_CHECKS_PASSED: nondefault-stream scan, normal cleanup reporting and primary exception preservation.\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
