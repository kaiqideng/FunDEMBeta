/**
 * @file thrustTemporaryStorage.cuh
 * @brief Owns error reporting for host-managed Thrust CUDA temporary allocations.
 */
#pragma once

#include "data/HostAoSDeviceSoA.h"

#include <atomic>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace fundem::cuda
{

/** One algorithm scope retains cleanup failures across all allocator copies.
 * Call check() after a successful Thrust return. Exception unwinding keeps the
 * original algorithm/allocation error and releases temporary storage without throwing.
 * Stream-ordered mode queues allocation/free on the supplied stream and adds no synchronization.
 * The owner and allocator copies remain alive through the host algorithm call.
 */
class thrustTemporaryStorage
{
public:
    enum class Mode
    {
        synchronous,
        streamOrdered
    };

    class Allocator
    {
    public:
        using value_type = char;
        using pointer = char*;
        using size_type = std::size_t;
        using difference_type = std::ptrdiff_t;

        Allocator(std::atomic<cudaError_t>& cleanupError, Mode mode, cudaStream_t stream) noexcept : cleanupError_(&cleanupError), mode_(mode), stream_(stream) {}

        pointer allocate(size_type bytes)
        {
            if (bytes == 0)
                return nullptr;
            if (bytes > static_cast<size_type>(std::numeric_limits<difference_type>::max()))
                throw std::length_error("Thrust temporary allocation exceeds the supported address range.");
            void* result = nullptr;
#if CUDART_VERSION >= 11020
            if (mode_ == Mode::streamOrdered)
                host_device_detail::checkCuda(cudaMallocAsync(&result, bytes, stream_), "cudaMallocAsync Thrust temporary storage");
            else
#endif
                host_device_detail::checkCuda(cudaMalloc(&result, bytes), "cudaMalloc Thrust temporary storage");
            return static_cast<pointer>(result);
        }

        void deallocate(pointer memory, size_type) noexcept
        {
            if (memory == nullptr)
                return;
#if CUDART_VERSION >= 11020
            const auto error = mode_ == Mode::streamOrdered ? cudaFreeAsync(memory, stream_) : cudaFree(memory);
#else
            const auto error = cudaFree(memory);
#endif
            if (error != cudaSuccess)
            {
                auto expected = cudaSuccess;
                cleanupError_->compare_exchange_strong(expected, error, std::memory_order_relaxed);
            }
        }

        bool operator==(const Allocator& other) const noexcept { return cleanupError_ == other.cleanupError_ && mode_ == other.mode_ && stream_ == other.stream_; }
        bool operator!=(const Allocator& other) const noexcept { return !(*this == other); }

    private:
        std::atomic<cudaError_t>* cleanupError_;
        Mode mode_;
        cudaStream_t stream_;
    };

    explicit thrustTemporaryStorage(Mode mode = Mode::synchronous, cudaStream_t stream = nullptr) noexcept : mode_(mode), stream_(stream) {}
    thrustTemporaryStorage(const thrustTemporaryStorage&) = delete;
    thrustTemporaryStorage& operator=(const thrustTemporaryStorage&) = delete;

    Allocator allocator() noexcept { return Allocator(cleanupError_, mode_, stream_); }
    cudaError_t cleanupError() const noexcept { return cleanupError_.load(std::memory_order_relaxed); }
    void check() const
    {
#if CUDART_VERSION >= 11020
        const auto* operation = mode_ == Mode::streamOrdered ? "cudaFreeAsync Thrust temporary storage" : "cudaFree Thrust temporary storage";
#else
        const auto* operation = "cudaFree Thrust temporary storage";
#endif
        host_device_detail::checkCuda(cleanupError(), operation);
    }

private:
    std::atomic<cudaError_t> cleanupError_{cudaSuccess};
    Mode mode_;
    cudaStream_t stream_;
};

} // namespace fundem::cuda
