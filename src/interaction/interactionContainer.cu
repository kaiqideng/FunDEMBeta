#include "interactionContainer.h"
#include "execution/cuda/thrustTemporaryStorage.cuh"

#include <thrust/device_ptr.h>
#include <thrust/scan.h>
#include <thrust/system/cuda/execution_policy.h>

namespace fundem
{

void interactionContainer::buildPrefixSum(neighborRangeContainer& ranges, cudaStream_t stream)
{
    const int valueCount = static_cast<int>(ranges.deviceSize());
    if (valueCount <= 0)
    {
        return;
    }
    cuda::thrustTemporaryStorage temporary;
    thrust::inclusive_scan(thrust::cuda::par(temporary.allocator()).on(stream),
                           thrust::device_pointer_cast(ranges.device<neighborRange::countField>()),
                           thrust::device_pointer_cast(ranges.device<neighborRange::countField>() + valueCount),
                           thrust::device_pointer_cast(ranges.device<neighborRange::prefixSumField>()));
    temporary.check();
    host_device_detail::checkCuda(cudaGetLastError(), "interaction prefix sum");
}

} // namespace fundem
