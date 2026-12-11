#ifndef HILA_PARAMS_H_
#define HILA_PARAMS_H_
/**
 * @file params.h
 * @brief This file contains #defined constants
 * @details
 * These can be overruled in application Makefile, with APP_OPTS := -DPARAMETER=value.
 *
 * There are two types of #define variables, True/False switches or parameter variables.
 *
 * True/False statements can be set with either 0 (False) or 1 (True) as -DPARAMETER=0.
 *
 * Parameter variables are set similary with -DPARAMETER=var where var is the chosen variable
 */

#ifdef RELEASE
/**
 * @brief Turn off asserts which are on by default.
 * @details By defining either RELEASE or NDEBUG (No debug) asserts will be turned off.
 * Static asserts naturally remain active
 */
#ifndef NDEBUG
#define NDEBUG
#endif
#endif

#ifndef NDIM
/**
 * @brief HILA system dimensionality
 * @details Set's HILA dimensionality for which 4 is default. Options are 2,3,4
 */
#define NDIM 4
#endif

#ifndef DEFAULT_OUTPUT_NAME
/**
 * @def DEFAULT_OUTPUT_NAME
 * @brief Default output file name
 */
#define DEFAULT_OUTPUT_NAME "output"
#endif

#ifndef EVEN_SITES_FIRST
/**
 * @brief  EVEN_SITES_FIRST is default. To traverse sites on natural (parity invariant) order use
 * -DEVEN_SITES_FIRST=0
 * @details Without EVEN_SITES_FIRST sites are stored in lexicographic order (x fastest), and
 * neighbour indices and coordinates are always computed on the fly (implies
 * LAYOUT_ON_THE_FLY).  Loops with parity EVEN or ODD work, but go through all sites, and
 * all halo communications are done with parity ALL.  Not available with vectorized (AVX)
 * targets or GPU_OVERLAP_COMM.
 */
#define EVEN_SITES_FIRST
#elif EVEN_SITES_FIRST == 0
#undef EVEN_SITES_FIRST
#endif

/**
 * @brief LAYOUT_ON_THE_FLY: compute neighbour indices and site coordinates arithmetically
 * (see site_layout.h) instead of storing per-site arrays lattice.neighb[] and coordinates
 * (and their GPU copies).  Saves (4*NDIRS + 4*NDIM) bytes/site on GPUs.
 * Not available with GPU_OVERLAP_COMM or vectorized (AVX) targets.  Off by default, enable
 * with -DLAYOUT_ON_THE_FLY.  Always on if EVEN_SITES_FIRST=0.
 */
#ifdef LAYOUT_ON_THE_FLY
#if LAYOUT_ON_THE_FLY == 0
#undef LAYOUT_ON_THE_FLY
#ifndef EVEN_SITES_FIRST
#error "EVEN_SITES_FIRST=0 always uses LAYOUT_ON_THE_FLY, it cannot be turned off"
#endif
#endif
#endif

#if !defined(EVEN_SITES_FIRST) && !defined(LAYOUT_ON_THE_FLY)
#define LAYOUT_ON_THE_FLY
#endif

/**
 * @brief HALO_DEPTH: number of halo layers allocated for each communicated direction.
 * @details Default 1 (nearest neighbours only).  With HALO_DEPTH = D > 1, layers 2..D are
 * allocated after the nearest-neighbour halos (see site_layout.h), enabling direct access
 * to f[X + k*d] with k <= D.  With EVEN_SITES_FIRST the nearest-neighbour halo layout is
 * unchanged.  Costs
 * (D-1) * (boundary surface) elements per field.  Not with GPU_OVERLAP_COMM or vectorized
 * targets.  Local node size in divided directions must be >= D.
 */
#ifndef HALO_DEPTH
#define HALO_DEPTH 1
#endif

/// NODE_LAYOUT_TRIVIAL or NODE_LAYOUT_BLOCK determine how MPI ranks are laid out on logical
/// lattice.  TRIVIAL lays out the lattice on logical order where x-direction runs fastest etc.
/// if NODE_LAYOUT_BLOCK is defined, NODE_LAYOUT_BLOCK consecutive MPI ranks are laid out so that
/// these form a compact "block" of ranks logically close togeter.
/// Define NODE_LAYOUT_BLOCK to be the number of
/// MPI processes within one compute node - tries to maximize the use of fast local communications.
/// Either one of these must be defined.

#if NDIM > 1
#ifndef NODE_LAYOUT_TRIVIAL
#ifndef NODE_LAYOUT_BLOCK
#define NODE_LAYOUT_BLOCK 4
#endif
#endif
#else
#define NODE_LAYOUT_TRIVIAL
#endif

/// WRITE_BUFFER SIZE
/// Size of the write buffer in field writes, in bytes
/// Larger buffer -> less MPI calls in writing, but more memory
#ifndef WRITE_BUFFER_SIZE
#define WRITE_BUFFER_SIZE 2000000
#endif

///////////////////////////////////////////////////////////////////////////
// Special defines for GPU targets
#if defined(CUDA) || defined(HIP)

/// @brief GPU_MEMORY_POOL enables custom memory pool for GPU allocations.
/// Use gpu memory pool by default
/// turn off by using -DGPU_MEMORY_POOL=0 in Makefile
#ifndef GPU_MEMORY_POOL
#define GPU_MEMORY_POOL
#elif GPU_MEMORY_POOL == 0
#undef GPU_MEMORY_POOL
#endif

/// @brief GPU_AWARE_COMM enables using gpu device buffers directly in MPI and NCCL/RCCL
/// communication. By default GPU aware MPI is on. Turn it off in Makefile with -DGPU_AWARE_COMM=0
#ifndef GPU_AWARE_COMM
#define GPU_AWARE_COMM 1
#elif GPU_AWARE_COMM == 0
#undef GPU_AWARE_COMM
#endif

/**
 * @brief GPU_CCL if set and !=0, use NCCL/RCCL for communication. Enable with -DGPU_CCL=1
 */
#ifndef GPU_CCL
// leave undefined by default
#elif GPU_CCL == 0
#undef GPU_CCL
#endif

/**
 * @brief GPU_SHMEM if set and !=0, use NVSHMEM for communication. Enable with -DGPU_SHMEM=1
 */
#ifndef GPU_SHMEM
#elif GPU_SHMEM == 0
#undef GPU_SHMEM
#endif

/**
 * @brief GPU_GLOBALS_IN_CONSTANT_MEMORY if set and !=0, user hila::global variables are placed
 * in GPU __constant__ memory, otherwise in __device__ (global) memory.  Off by default:
 * the CUDA device linker (at least up to CUDA 13.3) does not always lay out __constant__
 * variables defined in several compilation units correctly, leading to "invalid argument"
 * errors in cudaMemcpyToSymbol().  The hila system globals are always in constant memory,
 * all defined in hila_gpu.cpp.
 */
#ifndef GPU_GLOBALS_IN_CONSTANT_MEMORY
// leave undefined by default
#elif GPU_GLOBALS_IN_CONSTANT_MEMORY == 0
#undef GPU_GLOBALS_IN_CONSTANT_MEMORY
#endif

/**
 * @brief GPU_OVERLAP_COMM if set and !=0, overlap communication and computation in onsites()-loops.
 * Enable with -DGPU_OVERLAP_COMM=1
 */
#ifndef GPU_OVERLAP_COMM
// leave undefined by default
#elif GPU_OVERLAP_COMM == 0
#undef GPU_OVERLAP_COMM
#endif

/// GPU_VECTOR_REDUCTION_THREAD_BLOCKS
/// # of thread blocks (of N_threads threads) used in ReductionVector (weighted histogram) ops.
/// A value > 0 for GPU_VECTOR_REDUCTION_THREAD_BLOCKS means that the onsites-loop where the
/// reduction is done is handled by GPU_VECTOR_REDUCTION_THREAD_BLOCKS thread blocks of N_threads
/// threads.  Each thread handles its own histogram, thus there are
/// (GPU_VECTOR_REDUCTION_THREAD_BLOCKS*N_threads) working copies of the histogram which are then
/// combined. Too small value slows the loop where this happens computation, too large uses
/// (temporarily) more memory. Example:
///
/// \code
///      ReductionVector<double> rv(100);
///      Field<int> index;
///      ... (set index to values 0 .. 99)
///      onsites(ALL) {
///           rv[index[X]] += ..
///           ..
///      }
/// \endcode
///
/// The copies are used only if they take at most GPU_VECTOR_REDUCTION_MAX_MEMORY bytes (all
/// ReductionVectors of the loop together), otherwise the loop uses atomic operations on a single
/// copy.  This is decided at run time, separately for each loop.  ReductionVector products
/// (`rv[i] *= ..`) always use atomic operations.
///
/// GPU_VECTOR_REDUCTION_THREAD_BLOCKS = 0 means that the thread block number is not
/// restricted and only a single histogram is used with atomic operations (atomicAdd).  This
/// can be slower, but the performance is GPU hardware/driver dependent.  In some
/// cases GPU_VECTOR_REDUCTION_THREAD_BLOCKS = 0 turns out to be faster.
///
/// Default: 32 is currently OK compromise (32 thread blocks)

#ifndef GPU_VECTOR_REDUCTION_THREAD_BLOCKS
#define GPU_VECTOR_REDUCTION_THREAD_BLOCKS 32
#endif

/// GPU_VECTOR_REDUCTION_MAX_MEMORY: max. memory (bytes) of the per-thread ReductionVector copies,
/// see GPU_VECTOR_REDUCTION_THREAD_BLOCKS.  Default 32 MB: on RTX 4080 atomics were faster already
/// for 1000 elements (copies 66-262 MB), copies faster for 100 elements (26 MB)

#ifndef GPU_VECTOR_REDUCTION_MAX_MEMORY
#define GPU_VECTOR_REDUCTION_MAX_MEMORY (32UL * 1024 * 1024)
#endif


/// GPU_VECTOR_REDUCTION_THREADS defines max threads per block for block reduction
/// ReductionVector uses cub::blockreduce with this many threads per block. Too large
/// value can exhaust the resources on GPUs, which will give runtime error.

#ifndef GPU_BLOCK_REDUCTION_THREADS
#define GPU_BLOCK_REDUCTION_THREADS 128
#endif


// GPU_VECTOR_REDUCTION_SIZE_THRESHOLD is an optimization parameter. If reduction size
// is large than threshold, we use "single pass" kernel; if smaller, hierarchial
// kernel launch. Both use the same amount of memory. The algorithms become
// correspondingly better at extreme ends, but around 500-1000 there is
// a slow changeover, depending on computing hardware.
// NOT USED IN PRESENT ReductionVector implementation

// #ifndef GPU_VECTOR_REDUCTION_SIZE_THRESHOLD
// #define GPU_VECTOR_REDUCTION_SIZE_THRESHOLD 700
// #endif


/// GPUFFT_BATCH_SIZE
/// How many complex fft's in parallel - large value can be faster, small uses less memory.
/// Performance is reduced if the value is too small, but levels to a ~constant
/// when sufficiently large.
#ifndef GPUFFT_BATCH_SIZE
#define GPUFFT_BATCH_SIZE 256
#endif

/// GPUFFT_MPI_SEND_WINDOW
/// Max number of MPI sends a rank keeps in flight in the GPU FFT pencil exchange.  All
/// receives are posted first, and sends go out in rotated order (step s: send to pencil
/// node (me+s) % n), so that at each step every node sends to and receives from different
/// nodes.  Small value reduces network congestion (incast) in large runs, large value
/// may be faster.  Value <= 0 means no limit.
#ifndef GPUFFT_MPI_SEND_WINDOW
#define GPUFFT_MPI_SEND_WINDOW 1
#endif

/** @brief GPU_TIMERS : how hila::timer measures time on GPUs
 *
 * @details GPU kernel launches are asynchronous, so the host clock alone does not show where the
 * GPU spends its time.
 *  - GPU_TIMERS=0 : host clock only.  Fine-grained timers are likely to be misleading.
 *  - GPU_TIMERS=1 : (default) record GPU events at timer start() and stop(), and measure the GPU
 *                   timeline between them.  Does not synchronize the GPU; the intervals are added
 *                   to the timer when they complete.
 *  - GPU_TIMERS=2 : synchronize the GPU at every start() and stop() (host clock).  Exact but
 *                   slows down GPU code.
 * The old option GPU_SYNCHRONIZE_TIMERS (!= 0) is equivalent to GPU_TIMERS=2.
 */

#if defined(GPU_SYNCHRONIZE_TIMERS) && !defined(GPU_TIMERS)
#if (GPU_SYNCHRONIZE_TIMERS + 0) != 0
#define GPU_TIMERS 2
#endif
#endif

#ifndef GPU_TIMERS
#define GPU_TIMERS 1
#endif


/** @brief GPU_GLOBAL_ARG_MAX_SIZE : in some __global__functions gives the max size of variable
 * passed directly as an argument of the function call. Larger value sizes are passed with
 * gpuMemcopy() and a pointer. CUDA < 12.1 limits the total parameter size to 4K, >= 12.1 it is 32K.
 * We set the default to 2K. in HIP/rocm I have not found the size. Passing as an arg is faster, but
 * size limit is relevant only for big "matrices"
 */

#ifndef GPU_GLOBAL_ARG_MAX_SIZE
#define GPU_GLOBAL_ARG_MAX_SIZE 2048
#endif

#else // not CUDA || HIP

// GPU_OVERLAP_COMM has no effect on non-GPU targets
#ifdef GPU_OVERLAP_COMM
#undef GPU_OVERLAP_COMM
#endif

#endif // CUDA || HIP

///////////////////////////////////////////////////////////////////////////
// Special defines for CUDA target

#if defined(CUDA)

/// Global number of threads in a thread block
#ifndef N_threads
#define N_threads 256
#endif


#ifndef GPU_MEMORY_POOL

// CUDA_MALLOC_ASYNC
#ifndef CUDA_MALLOC_ASYNC
// Use async malloc only if version is large enough
// NOTE: does not seem to work with OpenMPI, disable
#if 0 && CUDART_VERSION >= 11020
#define CUDA_MALLOC_ASYNC
#endif

#elif CUDA_MALLOC_ASYNC == 0
#undef CUDA_MALLOC_ASYNC
#endif

#endif // if not GPU_MEMORY_POOL

#endif // CUDA

///////////////////////////////////////////////////////////////////////////
// Same for HIP

#if defined(HIP)

// Global number of threads in a thread block
#ifndef N_threads
#define N_threads 256
#endif


// End of GPU defines
#endif // HIP

#endif
