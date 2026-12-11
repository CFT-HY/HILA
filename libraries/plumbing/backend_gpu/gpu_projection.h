#ifndef HILA_GPU_PROJECTION_H_
#define HILA_GPU_PROJECTION_H_

//////////////////////////////////////////////////////////////////////
/// GPU part of the Field projections (field_projection.h): sum of the rank's own sites
/// into an array over the kept directions.
///
/// One thread block per output element: the threads of the block loop over the projected
/// sites of the element in a fixed pattern, and a block reduction sums the threads.  The
/// result is deterministic (atomic additions would give results which differ in the last bits
/// from run to run), and the only memory needed is the output array.  (A ReductionVector is
/// not suitable here either: it may use N_blocks*N_threads copies of the array.)
//////////////////////////////////////////////////////////////////////

#if !defined(HILAPP)
// hilapp does not need to read this, there is nothing to convert

#include "plumbing/field.h"
#include "plumbing/backend_gpu/gpu_templated_ops.h"
#include <cstring>

namespace hila {

/// @internal box of the rank in local coordinates, split to kept and projected directions
struct projection_box {
    int lo[NDIM];  // lower corner, local coordinates
    int ext[NDIM]; // extent
    int kept[NDIM], n_kept;
    int proj[NDIM], n_proj;
    unsigned n_proj_sites; // number of sites summed to one output element
};

#define HILA_PROJECTION_THREADS 128

template <typename T>
__global__ void gpu_projection_sum_kernel(field_storage<T> field, unsigned alloc_size,
                                          projection_box box, hila::site_layout_struct layout,
                                          const unsigned *map_site_index, T *out) {

    using BlockReduce = gpucub::BlockReduce<T, HILA_PROJECTION_THREADS>;
    __shared__ typename BlockReduce::TempStorage temp_storage;

    // coordinates of the kept directions from the output index (lowest direction fastest)
    int lc[NDIM];
    size_t rem = blockIdx.x;
    for (int k = 0; k < box.n_kept; k++) {
        int d = box.kept[k];
        lc[d] = box.lo[d] + rem % box.ext[d];
        rem /= box.ext[d];
    }

    T sum;
    _hila_kernel_set_zero(sum);
    for (unsigned j = threadIdx.x; j < box.n_proj_sites; j += HILA_PROJECTION_THREADS) {
        unsigned r = j;
        for (int k = 0; k < box.n_proj; k++) {
            int d = box.proj[k];
            lc[d] = box.lo[d] + r % box.ext[d];
            r /= box.ext[d];
        }
        unsigned i;
        if (map_site_index == nullptr)
            i = layout.index_of(lc);
        else
            i = map_site_index[layout.lex_of(lc)]; // GPU_OVERLAP_COMM: map from lex. index
        T v = field.get(i, alloc_size);
        _hila_kernel_add_var(sum, v);
    }

    T total = BlockReduce(temp_storage).Sum(sum);
    if (threadIdx.x == 0)
        _hila_kernel_copy_var(out[blockIdx.x], total);
}

/// @internal
/// Sum the field over the sites of this rank inside the box [lo, hi] (global coordinates), see
/// projection_local_sum() in field_projection.h.  stride is 0 for the projected directions.
/// Memory: n_local elements on the device.
template <typename T, typename BC>
std::vector<T> gpu_projection_local_sum(const Field<T, BC> &f, const CoordinateVector &lo,
                                        const CoordinateVector &hi,
                                        const CoordinateVector &stride, int64_t n_local) {

    const lattice_struct &lat = f.fs->mylattice.ref();

    projection_box box;
    box.n_kept = box.n_proj = 0;
    box.n_proj_sites = 1;
    for (int d = 0; d < NDIM; d++) {
        box.lo[d] = lo[d] - lat.mynode.min[d];
        box.ext[d] = hi[d] - lo[d] + 1;
        if (stride[d] == 0) {
            box.proj[box.n_proj++] = d;
            box.n_proj_sites *= box.ext[d];
        } else {
            box.kept[box.n_kept++] = d;
        }
    }

    std::vector<T> res(n_local);
    if (n_local == 0)
        return res;

    // the rank may have no sites inside the range in a projected direction (hi < lo there;
    // n_local counts only the kept directions): the sums are zero
    for (int d = 0; d < NDIM; d++) {
        if (box.ext[d] <= 0) {
            // all-zero bytes are zeros of the arithmetic types
            std::memset((void *)res.data(), 0, n_local * sizeof(T));
            return res;
        }
    }

    unsigned *map = nullptr;
#ifdef GPU_OVERLAP_COMM
    // site index = map_site_index[lexicographic index]
    gpuMalloc(&map, lat.mynode.volume * sizeof(unsigned));
    gpuMemcpy(map, lat.mynode.map_site_index.data(), lat.mynode.volume * sizeof(unsigned),
              gpuMemcpyHostToDevice);
#endif

    T *buf;
    gpuMalloc(&buf, n_local * sizeof(T));

    gpu_projection_sum_kernel<<<n_local, HILA_PROJECTION_THREADS, 0, hila::compute_stream()>>>(
        f.fs->payload, (unsigned)lat.mynode.field_alloc_size, box, lat.mynode.layout, map, buf);
    check_device_error("gpu_projection_sum_kernel");

    gpuStreamSynchronize(hila::compute_stream());
    gpuMemcpy(res.data(), buf, n_local * sizeof(T), gpuMemcpyDeviceToHost);
    gpuFree(buf);
    if (map != nullptr)
        gpuFree(map);

    return res;
}

} // namespace hila

#endif // !HILAPP

#endif
