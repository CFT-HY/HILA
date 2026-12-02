#ifndef HILA_GPU_PROJECTION_H_
#define HILA_GPU_PROJECTION_H_

//////////////////////////////////////////////////////////////////////
/// GPU part of the Field projections (field_projection.h): sum of the rank's own sites
/// into an array over the kept directions.  Written as a plain kernel, which adds the site
/// values atomically to a single device array of n_local elements.  (A ReductionVector is
/// not suitable here: with GPU_VECTOR_REDUCTION_THREAD_BLOCKS > 0 it uses
/// N_blocks*N_threads copies of the array.)
//////////////////////////////////////////////////////////////////////

#if !defined(HILAPP)
// hilapp does not need to read this, there is nothing to convert

#include "plumbing/field.h"
#include "plumbing/backend_gpu/gpu_templated_ops.h"

namespace hila {

/// @internal box [lo, hi] in global coordinates and the index strides of the kept directions
struct projection_box {
    int lo[NDIM], hi[NDIM];
    int64_t stride[NDIM];
};

template <typename T>
__global__ void gpu_projection_sum_kernel(field_storage<T> field, unsigned alloc_size,
                                          unsigned n_sites, projection_box box, T *buf
#ifdef LAYOUT_ON_THE_FLY
                                          ,
                                          hila::site_layout_struct layout
#endif
) {
    for (unsigned i = threadIdx.x + blockIdx.x * blockDim.x; i < n_sites;
         i += blockDim.x * gridDim.x) {

        int c[NDIM];
#ifdef LAYOUT_ON_THE_FLY
        hila::layout_site s = layout.site(i);
        for (int d = 0; d < NDIM; d++)
            c[d] = s.lc[d] + layout.min[d];
#else
        // site index -> coordinates, also with GPU_OVERLAP_COMM
        const CoordinateVector &cv = _dev_coordinates[i];
        for (int d = 0; d < NDIM; d++)
            c[d] = cv.c[d];
#endif
        bool inside = true;
        int64_t idx = 0;
        for (int d = 0; d < NDIM; d++) {
            if (c[d] < box.lo[d] || c[d] > box.hi[d])
                inside = false;
            idx += (c[d] - box.lo[d]) * box.stride[d];
        }
        if (inside) {
            T v = field.get(i, alloc_size);
            atomicAdd(buf + idx, v);
        }
    }
}

/// @internal
/// Sum the field over the sites of this rank inside the box [lo, hi], see
/// projection_local_sum() in field_projection.h.  Memory: n_local elements on the device.
template <typename T, typename BC>
std::vector<T> gpu_projection_local_sum(const Field<T, BC> &f, const CoordinateVector &lo,
                                        const CoordinateVector &hi,
                                        const CoordinateVector &stride, int64_t n_local) {

    const lattice_struct &lat = f.fs->mylattice.ref();

    projection_box box;
    for (int d = 0; d < NDIM; d++) {
        box.lo[d] = lo[d];
        box.hi[d] = hi[d];
        box.stride[d] = stride[d];
    }

    T *buf;
    gpuMalloc(&buf, n_local * sizeof(T));
    gpu_set_zero(buf, n_local);

    unsigned n_sites = lat.mynode.volume;
    // grid-stride loop: no need for more than a few blocks per multiprocessor
    unsigned blocks = std::min<unsigned>((n_sites + N_threads - 1) / N_threads, 4096u);
    if (blocks > 0) {
        gpu_projection_sum_kernel<<<blocks, N_threads, 0, hila::compute_stream()>>>(
            f.fs->payload, (unsigned)lat.mynode.field_alloc_size, n_sites, box, buf
#ifdef LAYOUT_ON_THE_FLY
            ,
            lat.mynode.layout
#endif
        );
        check_device_error("gpu_projection_sum_kernel");
    }

    std::vector<T> res(n_local);
    gpuStreamSynchronize(hila::compute_stream());
    gpuMemcpy(res.data(), buf, n_local * sizeof(T), gpuMemcpyDeviceToHost);
    gpuFree(buf);

    return res;
}

} // namespace hila

#endif // !HILAPP

#endif
