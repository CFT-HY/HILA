#ifndef HILA_FIELD_H
#define HILA_FIELD_H

/**
 * @file field.h
 * @brief This files containts definitions for the Field class and the classes required to define
 * it such as field_struct.
 */

#include <sstream>
#include <iostream>
#include <list>
#include <string>
#include <cstring> //Memcpy is here...
#include <math.h>
#include <type_traits>

#include "plumbing/defs.h"
#include "plumbing/coordinates.h"
#include "plumbing/lattice.h"
#include "plumbing/boundary_condition.h"
#include "plumbing/field_storage.h"
#include "plumbing/io_flags.h"

#include "plumbing/backend_vector/vector_types.h"

#include "plumbing/com_mpi.h"

#define FIELD_SHIFT_BUFFERING

// When FIELD_COPY_ON_WRITE is defined copy constructor Field<T>(const Field<T> &)
// and default assignment operator operator=(const Field <T> &) make the fields to
// use the same content, without copying. Only when one of the fields is modified the
// content is transparently copied to new storage. This option adds refcounting to the
// to the Field content.  In practice this does not seem to gain anything except in
// trivial test cases.  Probably will be removed at some point.
//
// #define FIELD_COPY_ON_WRITE

// This is a marker for hilapp -- will be removed by it
#define onsites(p) for (Parity par_dummy__(p); par_dummy__ == EVEN; par_dummy__ = ODD)

/// Field<T, BC>: BC is the boundary condition type, see boundary_condition.h.
/// By default it is the default b.c. of the element type T (usually hila::periodic)
template <typename T, typename BC = hila::default_boundary_condition_t<T>>
class Field;

template <typename T, typename BC>
void ensure_field_operators_exist();

#include "plumbing/ensure_loop_functions.h"

/**
 * @class Field
 * @brief The field class implements the standard methods for accessing Fields. Hilapp replaces the
 * parity access patterns, Field[par] with a loop over the appropriate sites. Since the Field class
 * is one of the more important functionalities of HILA, extensive general instructions on the Field
 * class can be read at [HILA Functionality](@ref field_documentation) documentation.
 *
 * @details The Field class contains member functions used by hilapp, which are marked internal, as
 * well as members that are useful for application developers.
 *
 * The Field mainly implements the interface to the Field and not the content.
 *
 * The Field contains a pointer to Field::field_struct, which implements MPI communication of the
 * Field boundaries. Though generally the application developer does not need to worry about the
 * Field::field_struct class, hence it is marked as internal and it's documentation cannot be viewed
 * in the Web documentation.
 *
 * The Field::field_struct points to a field_storage, which is defined by each backend. It
 * implements storing and accessing the Field data, including buffers for storing haloes returned
 * from MPI communication.
 *
 * @tparam T Field content type
 */
template <typename T, typename BC>
class Field {

  public:
    enum class gather_status_t : unsigned { NOT_DONE, STARTED, DONE };

  private:
    /**
     * @internal
     * @class field_struct
     * @brief Stores Field class data and communication parameters for said data
     *
     * Generally the user need not worry about this class.
     * @todo field-specific boundary conditions
     */
    class field_struct {
      public:
        field_storage<T> payload; // TODO: must be maximally aligned, modifiers - never null
        Lattice mylattice;
#ifdef VECTORIZED
        // get a direct ptr from here too, ease access
        vectorized_lattice_struct<hila::vector_info<T>::vector_size> *vector_lattice;
#endif
#ifdef FIELD_COPY_ON_WRITE
        int refcount;
#endif
        unsigned assigned_to;                        // keeps track of first assignment to parities
        gather_status_t gather_status_arr[3][NDIRS]; // is communication done

        // neighbour pointers - because of boundary conditions, can be different for
        // diff. fields
        const unsigned *RESTRICT neighbours[NDIRS];

        MPI_Request receive_request[3][NDIRS];
        MPI_Request send_request[3][NDIRS];
#ifndef VANILLA
        // vanilla needs no special receive buffers
        T *receive_buffer[NDIRS];
#endif
        T *send_buffer[NDIRS];

#if defined(GPU_SHMEM)
        // Halo completion signalling, replacing the global barrier.  One monotonic
        // counter per (direction, parity) slot = (int)d * 3 + parity_idx(p).
        static constexpr int comm_signal_slots = NDIRS * 3;
        uint64_t *comm_signal = nullptr;             // symmetric heap, zeroed
        uint64_t signal_expected[comm_signal_slots]; // host, monotonic
        uint64_t *get_signal_buffer();               // lazy symmetric alloc + zero
#endif

#if HALO_DEPTH > 1
        // deep halo gathers (layers 0..depth-1, always ALL parity), see start_gather_depth()
        gather_status_t deep_status[NDIRS];
        int deep_depth[NDIRS];     // depth of the started or done gather
        unsigned deep_n[2][NDIRS]; // number of elements in layer 0 / deeper layers message
        MPI_Request deep_receive_request[2][NDIRS];
        MPI_Request deep_send_request[2][NDIRS];
        T *deep_send_buffer[NDIRS];
#ifndef VANILLA
        T *deep_receive_buffer[NDIRS];
#endif
#endif

#ifdef FIELD_SHIFT_BUFFERING
        struct shift_buffer_struct {
            Field<T, BC> f;
            CoordinateVector offset;
            Parity par;
        };

        // list: references to the elements must stay valid when more are added
        std::list<shift_buffer_struct> shift_buffer;
#endif


        /**
         * @internal
         * @brief field_struct constructor
         */
        field_struct() {

            mylattice = lattice;
            allocate_payload();
            initialize_communication();
            assigned_to = 0; // and this means that it is not assigned
#ifdef FIELD_COPY_ON_WRITE
            refcount = 1;
#endif

            for (Direction d = (Direction)0; d < NDIRS; ++d) {

#if !defined(CUDA) && !defined(HIP)
                neighbours[d] = lattice->neighb[d];
#else
                payload.neighbours[d] = lattice->backend_lattice->d_neighb[d];
#endif
            }

            // non-periodic b.c. are applied when the neighbour values are read
            // (hila::bc_nb_value), the neighbour arrays are the same for all fields
            if constexpr (!BC::is_periodic) {
                mylattice.ptr()->setup_bc_edge();
            }

#ifdef VECTORIZED
            if constexpr (hila::is_vectorizable_type<T>::value) {
                vector_lattice = lattice->backend_lattice
                                     ->get_vectorized_lattice<hila::vector_info<T>::vector_size>();
            } else {
                vector_lattice = nullptr;
            }
#endif
        }

        /**
         * @internal
         * @brief field_struct destructor
         */
        ~field_struct() {

            free_payload();
            free_communication();

#ifdef FIELD_SHIFT_BUFFERING
            shift_buffer.clear();
#endif
        }


        /**
         * @internal
         * @brief Initialize communication
         */
        void initialize_communication() {
            for (int d = 0; d < NDIRS; d++) {
                for (int p = 0; p < 3; p++)
                    gather_status_arr[p][d] = gather_status_t::NOT_DONE;
                send_buffer[d] = nullptr;
#ifndef VANILLA
                receive_buffer[d] = nullptr;
#endif
#if HALO_DEPTH > 1
                deep_status[d] = gather_status_t::NOT_DONE;
                deep_depth[d] = 0;
                deep_send_buffer[d] = nullptr;
#ifndef VANILLA
                deep_receive_buffer[d] = nullptr;
#endif
#endif
            }
#if defined(GPU_SHMEM)
            comm_signal = nullptr;
            for (int i = 0; i < comm_signal_slots; i++)
                signal_expected[i] = 0;
#endif
        }

        /**
         * @internal
         * @brief Free communication
         *
         */
        void free_communication() {
            for (int d = 0; d < NDIRS; d++) {
                if (send_buffer[d] != nullptr) {
                    payload.free_mpi_buffer(send_buffer[d]);
                    send_buffer[d] = nullptr;
                }
#ifndef VANILLA
                if (receive_buffer[d] != nullptr) {
                    payload.free_mpi_buffer(receive_buffer[d]);
                    receive_buffer[d] = nullptr;
                }
#endif
#if HALO_DEPTH > 1
                if (deep_send_buffer[d] != nullptr) {
                    payload.free_mpi_buffer(deep_send_buffer[d]);
                    deep_send_buffer[d] = nullptr;
                }
#ifndef VANILLA
                if (deep_receive_buffer[d] != nullptr) {
                    payload.free_mpi_buffer(deep_receive_buffer[d]);
                    deep_receive_buffer[d] = nullptr;
                }
#endif
#endif
            }
#if defined(GPU_SHMEM)
            // not freed -- see field_storage<T>::free_mpi_buffer()
            comm_signal = nullptr;
#endif
        }

        /**
         * @internal
         * @brief Allocate payload for lattice
         */
        void allocate_payload() {
            payload.allocate_field(lattice);
        }

        /**
         * @internal
         * @brief Deallocate payload for lattice
         */
        void free_payload() {
            payload.free_field();
        }


#ifndef VECTORIZED
        /**
         * @internal
         * @brief Getter for individual element inside loop
         *
         * @param i
         * @return auto
         */
        inline auto get(const unsigned i) const {
            return payload.get(i, lattice->mynode.field_alloc_size);
        }

        template <typename A>
        inline void set(const A &value, const unsigned i) {
            payload.set(value, i, lattice->mynode.field_alloc_size);
        }

        /**
         * @internal
         * @brief Getter for an element outside a loop. Used to manipulate the field directly
         * outside loops.
         */
        inline auto get_element(const unsigned i) const {
            return payload.get_element(i, lattice);
        }

        template <typename A>
        inline void set_element(const A &value, const unsigned i) {
            payload.set_element(value, i, lattice);
        }
#else
        template <typename vecT>
        inline vecT get_vector(const unsigned i) const {
            return payload.template get_vector<vecT>(i);
        }
        inline T get_element(const unsigned i) const {
            return payload.get_element(i);
        }

        template <typename vecT>
        inline void set_vector(const vecT &val, const unsigned i) {
            return payload.set_vector(val, i);
        }
        inline void set_element(const T &val, const unsigned i) {
            return payload.set_element(val, i);
        }
#endif

        /**
         * @internal
         * @brief Gather boundary elements for communication
         */
        void gather_comm_elements(Direction d, Parity par, T *RESTRICT buffer,
                                  const lattice_struct::comm_node_struct &to_node
#if defined(CUDA) || defined(HIP)
                                  ,
                                  gpuStream_t stream
#endif
        ) const;

        /**
         * @internal
         * @brief Place boundary elements from neighbour
         */
        void place_comm_elements(Direction d, Parity par, T *RESTRICT buffer,
                                 const lattice_struct::comm_node_struct &from_node
#if defined(CUDA) || defined(HIP)
                                 ,
                                 gpuStream_t stream
#endif
        );

        /**
         * @internal
         * @brief Place boundary elements from local lattice (used in vectorized version)
         */
        void set_local_boundary_elements(Direction dir, Parity par);

        /**
         * @internal
         * @brief Gather a list of elements to a single node
         * @param buffer
         * @param coord_list
         * @param root
         */
        void gather_elements(T *buffer, const std::vector<CoordinateVector> &coord_list,
                             int root = 0) const;
        void scatter_elements(T *buffer, const std::vector<CoordinateVector> &coord_list,
                              int root = 0);


        /// get the receive buffer pointer for the communication.
        T *get_receive_buffer(Direction d, Parity par,
                              const lattice_struct::comm_node_struct &from_node);
    };

    // static_assert( std::is_pod<T>::value, "Field expects only pod-type elements
    // (plain data): default constructor, copy and delete");
    static_assert(std::is_trivial<T>::value && std::is_standard_layout<T>::value,
                  "Field expects only pod-type elements (plain data): default "
                  "constructor, copy and delete");

    static_assert(hila::is_field_type<T>::value,
                  "Types used in Field<> must define \"base_type\" and \"argument_type\", usually:\n"
                  "    using base_type = hila::arithmetic_type<T>;\n"
                  "    using argument_type = T;\n");

    static_assert(BC::template supports<T>(),
                  "the boundary condition cannot be used with this element type: antiperiodic "
                  "needs the unary minus (-) -operator (and not unsigned), conjugation conj()");
#ifdef VECTORIZED
    // the neighbour permutations of the vectorized layout do not implement non-periodic
    // b.c. (wrong results also with the earlier runtime set_boundary_condition())
    static_assert(BC::is_periodic || !hila::is_vectorizable_type<T>::value,
                  "non-periodic boundary conditions are not implemented for vectorizable "
                  "types in vectorized (AVX) builds");
#endif

  public:
    /**
     * @brief Field::fs holds all of the field content in Field::field_struct.
     * @details The field_struct class is nonetheless marked as internal so the user need not worry
     * about it.
     */
    field_struct *RESTRICT fs;

    /**
     * @brief Field constructor
     * @details The following ways of constructing a Field object are:
     *
     * __Default constructor__:
     *
     * Assigns Field::fs to nullptr.
     *
     * \code {.cpp}
     * Field<MyType> f;
     * \endcode
     *
     * __Copy constructor__:
     *
     * Copy from already existing field of similar type if conversion exists. For example for float
     * to double.
     *
     * \code {.cpp}
     * Field<MyType> f = g;
     * \endcode
     *
     * __Assignment from constant constructor__:
     *
     * Assign constant to field if conversion exists.
     *
     * \code
     * .
     * . Let a be a constant of type MyType1
     * .
     * Field<MyType2> f = a;
     * \endcode
     */
    Field() {

        // put here some implementation checks for field vars
        // In vectorized archs (AVX2, AVX512) Fields of other than 4 or 8 byte (32 or 64 bit)
        // numbers are not vectorizable: they use the scalar layout, and the site loops
        // accessing them are not vectorized
#if defined(CUDA) || defined(HIP)
        static_assert(!std::is_same<hila::arithmetic_type<T>, long double>::value,
                      "Type 'long double' numbers in Field<> not supported by cuda/hip");
#endif

        fs = nullptr; // lazy allocation on 1st use
    }
    /**
     * @internal
     * @brief Copy constructor with already initialised Field
     * @param other
     */
    Field(const Field &other) : Field() {
        assert(other.is_initialized(ALL) && "Initializer Field value not set");

#if !defined(FIELD_COPY_ON_WRITE)

        (*this)[ALL] = other[X];

#else
        fs = other.fs;
        fs->refcount++;
#endif
    }

    /**
     * @internal
     * @brief Copy constructor form Field of type A to field of type F if the conversion is defined
     * @details Implicit only if the boundary conditions are the same; conversion between
     * different boundary conditions must be explicit: Field<T, BC> f(g);
     * @tparam A
     * @param other
     */
    template <typename A, std::enable_if_t<std::is_convertible<A, T>::value, int> = 0>
    Field(const Field<A, BC> &other) : Field() {
        assert(other.is_initialized(ALL) && "Initializer Field value not set");

        (*this)[ALL] = other[X];
    }

    template <
        typename A, typename B,
        std::enable_if_t<std::is_convertible<A, T>::value && !std::is_same<B, BC>::value, int> = 0>
    explicit Field(const Field<A, B> &other) : Field() {
        assert(other.is_initialized(ALL) && "Initializer Field value not set");

        (*this)[ALL] = other[X];
    }
    /**
     * @internal
     * @brief Construct a new Field object with scalar (val) of type A to a field of type F type if
     * the conversion is defined
     * @tparam A
     * @param val
     */
    template <typename A,
              std::enable_if_t<
                  hila::is_assignable<T &, A>::value || std::is_convertible<A, T>::value, int> = 0>
    Field(const A &val) : Field() {
        (*this)[ALL] = val;
    }
    /**
     * @internal
     * @brief Construct a new Field object with scalar 0 with nullpointer trick
     * @param z
     */
    Field(const std::nullptr_t z) : Field() {
        (*this)[ALL] = 0;
    }

    /**
     * @internal
     * @brief Construct a new Field object by stealing content from previous field (rhs) which will
     * be set to null happens in the case of std::move for example ` Field<MyType> f = g+h` where
     * `g+h` is generated momenterally and then destroyed.
     * @param rhs
     */
    Field(Field &&rhs) noexcept {
        assert(rhs.fs->mylattice.ptr() == lattice.ptr());
        fs = rhs.fs;
        rhs.fs = nullptr;
    }

    ~Field() {
        clear();

#ifdef HILAPP
        // Because destructor is instantiated for all fields,
        // use this to put in a hook for generating call to this function
        // in preprocessing stage
        ensure_field_operators_exist<T, BC>();
#endif
    }

    /**
     * @internal
     * @brief  Sets up memory for field content and communication.
     */
    void allocate() {
        extern hila::timer field_alloc_timer;

        field_alloc_timer.start();
        assert(lattice.is_initialized() && "Fields cannot be used before lattice.setup()");
        assert(fs == nullptr);

        fs = new field_struct;
        mark_changed(ALL); // guarantees communications will be done
        field_alloc_timer.stop();
    }

    /**
     * @brief Destroys field data
     * @details don't call destructors when exiting - either MPI or cuda can already be off.
     */
    void clear() {
        if (fs != nullptr && !hila::about_to_finish) {
#if !defined(GPU_CCL)
            for (Direction d = (Direction)0; d < NDIRS; ++d)
                drop_comms(d, ALL);
#endif
#ifdef FIELD_COPY_ON_WRITE
            fs->refcount--;
            if (fs->refcount > 0) {
                fs = nullptr;
                return;
            }
#endif
            delete fs;
            fs = nullptr;
        }
    }

    void copy_from(const Field<T, BC> &f) {
        check_alloc();

        fs->payload.copy_field(lattice, f.fs->payload);
        mark_changed(ALL);
    }

    /**
     * @brief elementary field copy op
     */

    void copy(const Field<T, BC> &f, Parity par = ALL) {
        (*this)[par] = f[X];
    }

    /**
     * @brief Copy field from neighbours
     */

    void shift_from(const Field<T, BC> &f, Direction d, Parity par = ALL) {
        (*this)[par] = f[X + d];
    }

    /**
     * @brief Returns true if the Field data has been allocated
     * @return bool
     */
    bool is_allocated() const {
        return (fs != nullptr);
    }

    /**
     * @brief Returns true if the Field has been assigned to.
     * @param p Field parity
     * @return bool
     */
    bool is_initialized(Parity p) const {
        return fs != nullptr && ((fs->assigned_to & parity_bits(p)) != 0);
    }

    /**
     * @internal
     * @brief Returns current gather_status_t
     * @param p Field partiy
     * @param d Direction
     * @return gather_status_t
     */
    gather_status_t gather_status(Parity p, int d) const {
        assert(parity_bits(p) && d >= 0 && d < NDIRS);
        return fs->gather_status_arr[(int)p - 1][d];
    }
    void set_gather_status(Parity p, int d, gather_status_t stat) const {
        assert(parity_bits(p) && d >= 0 && d < NDIRS);
        fs->gather_status_arr[(int)p - 1][d] = stat;
    }

    /**
     * @brief  Allocate Field if it is not already allocated
     * @details Check that Field is allocated, and if not do it (if not const). Must be called
     * before the var is actually used. "hilapp" will generate these calls as needed!
     *
     * If Field is const assert that the Field is allocated.
     *
     */
    void check_alloc() {
        if (!is_allocated())
            allocate();
    }

    /**
     * @internal
     * @brief If Field is const assert that the Field is allocated
     */
    void check_alloc() const {
        assert(is_allocated());
    }


    /**
     * @internal
     * @brief Bookkeeping for field communication
     * @details If ALL changes, both parities invalid; if p != ALL, then p and ALL.
     * @param p Field parity
     */
    void mark_changed(const Parity p) const {

        for (Direction i = (Direction)0; i < NDIRS; ++i) {
            // check if there's ongoing comms, invalidate it!
            drop_comms(i, opp_parity(p));

            set_gather_status(opp_parity(p), i, gather_status_t::NOT_DONE);
            if (p != ALL) {
                set_gather_status(ALL, i, gather_status_t::NOT_DONE);
            } else {
                set_gather_status(EVEN, i, gather_status_t::NOT_DONE);
                set_gather_status(ODD, i, gather_status_t::NOT_DONE);
            }
#if HALO_DEPTH > 1
            // deep halos are ALL parity, any change invalidates them (drop_comms waited above)
            fs->deep_status[i] = gather_status_t::NOT_DONE;
            fs->deep_depth[i] = 0;
#endif
        }
        fs->assigned_to |= parity_bits(p);

#ifdef FIELD_SHIFT_BUFFERING
        fs->shift_buffer.clear();
#endif
    }

#ifdef FIELD_COPY_ON_WRITE

    void will_change() {
        if (fs->refcount > 1) {
            Field<T, BC> tmp{*this}; // this just sets the reference (increase refcount)
            clear();             // reset ref
            allocate();
            copy(tmp);
        }
    }
#else
    void will_change() {}

#endif

    /**
     * @internal
     * @brief Checks that Field is appropriately initialized in loop
     * @details If init is incorrect, print error message.
     * @param name name of Field
     * @param f filename
     * @param line line in file
     */

    void check_init(const char *name, Parity p, const char *f, unsigned line) const {
        if (p != Parity::none && !is_initialized(p)) {
            hila::out0 << "\nERROR: File " << f << " on line " << line << " : Field \"" << name
                       << "\" is not properly initialized\n";
            hila::terminate(1);
        }

        if (is_allocated() && fs->mylattice.ptr() != lattice.ptr()) {
            hila::out0 << "\nERROR: File " << f << " on line " << line << " : Field \"" << name
                       << "\" initialized on a lattice of different size\n";
            hila::terminate(1);
        }
    }

    /**
     * @internal
     * @brief Mark the Field already gathered, no need to communicate
     * @details Mark the field parity gathered from Direction
     * In case p=ALL we could mark everything gathered, but we'll be conservative here
     * and mark only this parity, because there might be other parities on the fly and
     * corresponding waits should be done,  This should never happen in automatically
     * generated loops. In any case start_gather, is_gathered, get_gather_parity has
     * intelligence to figure out the right thing to do
     *
     * @param dir
     * @param p
     */
    void mark_gathered(int dir, const Parity p) const {
        set_gather_status(p, dir, gather_status_t::DONE);
    }

    /**
     * @internal
     * @brief Check if the field has been gathered since the previous communication
     * @details par = ALL:   ALL or (EVEN+ODD) are OK\n
     *          par != ALL:  ALL or par are OK
     * @param dir
     * @param par
     * @return true
     * @return false
     */
    bool is_gathered(int dir, Parity par) const {
        if (par != ALL) {
            return gather_status(par, dir) == gather_status_t::DONE ||
                   gather_status(ALL, dir) == gather_status_t::DONE;
        } else {
            return gather_status(ALL, dir) == gather_status_t::DONE ||
                   (gather_status(EVEN, dir) == gather_status_t::DONE &&
                    gather_status(ODD, dir) == gather_status_t::DONE);
        }
    }

    /**
     * @internal
     * @brief Mark communication has started
     * @param dir
     * @param p
     */
    void mark_gather_started(int dir, Parity p) const {
        set_gather_status(p, dir, gather_status_t::STARTED);
    }

    /**
     * @internal
     * @brief Check if communication has started
     * @param dir
     * @param par
     * @return bool
     */
    bool is_gather_started(int dir, Parity par) const {
        return gather_status(par, dir) == gather_status_t::STARTED;
    }

    bool gather_not_done(int dir, Parity par) const {
        return gather_status(par, dir) == gather_status_t::NOT_DONE;
    }

    /**
     * @internal
     * @brief boundary_need_to_communicate(dir) returns false if the halo to direction dir is not
     * needed.  Now always true: the halo contains the plain neighbour values for all b.c.s,
     * the b.c. is applied when the values are read.  A hook for b.c.s which do not read the
     * neighbours across the boundary (e.g. Dirichlet)
     */
    bool boundary_need_to_communicate(const Direction dir) const {
        return true;
    }

    /// The boundary condition type of the Field
    using boundary_condition_type = BC;

    /**
     * @brief Get the boundary condition of the Field to direction dir
     * @details The boundary condition is a compile-time property of the Field type,
     * Field<T, BC>; see boundary_condition.h
     */
    static constexpr hila::bc get_boundary_condition(Direction dir) {
        return BC::kind(dir);
    }

    void print_boundary_condition() const {
        hila::out0 << " ( " << BC::name() << " )\n";
    }

    /// set_boundary_condition() and copy_boundary_condition() are removed: the boundary
    /// condition is the template argument BC of Field<T, BC>
    template <typename... A>
    void set_boundary_condition(A &&...) {
        static_assert(hila::bc_detail::always_false<A...>,
                      "Field::set_boundary_condition() is removed: the boundary condition is "
                      "now part of the Field type, e.g. Field<T, hila::antiperiodic<e_t>>");
    }
    template <typename... A>
    void copy_boundary_condition(A &&...) {
        static_assert(hila::bc_detail::always_false<A...>,
                      "Field::copy_boundary_condition() is removed: the boundary condition is "
                      "now part of the Field type, e.g. Field<T, hila::antiperiodic<e_t>>");
    }

    // Overloading []
    // declarations -- WILL BE implemented by hilapp, not written here
    // let there be const and non-const protos
    T operator[](const Parity p) const;           // f[EVEN]
    T operator[](const X_index_type) const;       // f[X]
    T operator[](const X_plus_direction p) const; // f[X+dir]
    T operator[](const X_plus_offset p) const;    // f[X+dir1+dir2] and others

    T &operator[](const Parity p);     // f[EVEN]
    T &operator[](const X_index_type); // f[X]

    T &operator[](const CoordinateVector &v);       // f[CoordinateVector]
    T &operator[](const CoordinateVector &v) const; // f[CoordinateVector]

    // TEMPORARY HACK: return ptr to bare array
    inline auto field_buffer() const {
        return fs->payload.get_buffer();
    }

#ifndef VECTORIZED

    /**
     * @brief Get an individual element outside a loop. This is also used as a getter in the vanilla
     * code.
     *
     * @param i
     * @return auto
     */
    inline auto get_value_at(const unsigned i) const {
        return fs->get_element(i);
    }
#else
    inline auto get_value_at(const unsigned i) const {
        return fs->get_element(i);
    }
    template <typename vecT>
    inline auto get_vector_at(unsigned i) const {
        return fs->template get_vector<vecT>(i);
    }
    inline auto get_value_at_nb_site(Direction d, unsigned i) const {
        if constexpr (hila::is_vectorizable_type<T>::value)
            return fs->get_element(fs->vector_lattice->site_neighbour(d, i));
        else
            // non-vectorizable types use the scalar layout
            return fs->get_element(fs->neighbours[d][i]);
    }
#endif

#if !defined(CUDA) && !defined(HIP)
    /**
     * @brief Get the element at the neighbour of site i to direction d.  Used in
     * hilapp-generated field functions, f[X+d] inside a function called from a site loop.
     * Works in all CPU layouts, but is not as fast as the neighbour access in loops.
     */
    inline auto get_value_at_nb(Direction d, unsigned i) const {
#if defined(VECTORIZED)
        // vectorized types use the neighbours of the vectorized layout
        if constexpr (hila::is_vectorizable_type<T>::value)
            return get_value_at_nb_site(d, i);
        else
            return nb_value_bc(fs->get_element(fs->neighbours[d][i]), d, i);
#elif defined(LAYOUT_ON_THE_FLY)
        const unsigned *nb = fs->neighbours[d];
        return nb_value_bc(fs->get_element(nb != nullptr ? nb[i] : lattice.ref().neighbour(i, d)),
                           d, i);
#else
        return nb_value_bc(fs->get_element(fs->neighbours[d][i]), d, i);
#endif
    }

  private:
    /// apply the b.c. to the value v of the neighbour of site i to direction d
    template <typename V>
    inline V nb_value_bc(const V &v, Direction d, unsigned i) const {
        if constexpr (BC::is_periodic) {
            return v;
        } else {
            const int dim = hila::bc_dim(d);
            return hila::bc_nb_value<BC>(v, d, 1, fs->mylattice->coordinate(i, (Direction)dim),
                                         fs->mylattice->l_size[dim]);
        }
    }

  public:
#endif

#ifndef VECTORIZED
    /**
     * @brief Set an individual element outside a loop. This is also used as a getter in the vanilla
     * code.
     *
     * @param i
     * @return auto
     */
    template <typename A>
    inline void set_value_at(const A &value, unsigned i) {
        fs->set_element(value, i);
    }

#else
    template <typename vecT>
    inline void set_vector_at(const vecT &value, unsigned i) {
        fs->set_vector(value, i);
    }

    template <typename A>
    inline void set_value_at(const A &value, unsigned i) {
        fs->set_element(value, i);
    }
#endif

    /**
     * @brief Assignment operator.
     *
     * @details Assignment can be performed in the following ways:
     *
     * __Assignment from field:__
     *
     * Assignment from field is possible if types are the same or convertible
     *
     * \code {.cpp}
     * f = g;
     * \endcode
     *
     * __Assignment from scalar:__
     *
     * Assignment from scalar is possible if scalar is convertible to Field type
     *
     * \code {.cpp}
     * f = a; // a is a scalar
     * \endcode
     *
     * @param rhs
     * @return Field<T, BC>& Assigned field
     */
    Field<T, BC> &operator=(const Field<T, BC> &rhs) {

#if !defined(FIELD_COPY_ON_WRITE)

        (*this)[ALL] = rhs[X];

#else

        clear();
        fs = rhs.fs;
        fs->refcount++;
#endif

        // // This is direct memcpy version of the routine, slightly faster on cpus
        //         if (this->fs == rhs.fs)
        //             return *this;
        //
        //         assert(this->fs->mylattice == rhs.fs->mylattice &&
        //                "Cannot assign fields which belong to different lattices!");
        //
        // #if !defined(CUDA) && !defined(HIP)
        //         memcpy(this->field_buffer(), rhs.field_buffer(), sizeof(T) *
        //         lattice->mynode.volume);
        // #else
        //         gpuMemcpy(this->field_buffer(), rhs.field_buffer(), sizeof(T) *
        //         lattice->mynode.volume,
        //                   gpuMemcpyDeviceToDevice);
        // #endif
        //         this->mark_changed(ALL);

        return *this;
    }

    /**
     * @internal
     * @brief More general assignment operation if A can be casted into T
     *
     * @tparam A Type of element to be assigned
     * @param rhs Field to assign from
     * @return Field<T, BC>& Assigned field
     */
    template <typename A, typename B,
              std::enable_if_t<
                  hila::is_assignable<T &, A>::value || std::is_convertible<A, T>::value, int> = 0>
    Field<T, BC> &operator=(const Field<A, B> &rhs) {
        (*this)[ALL] = rhs[X];
        return *this;
    }

    /**
     * @internal
     * @brief Assginment from element
     *
     * @tparam A Type of element to be assigned
     * @param d element to assign to Field
     * @return Field<T, BC>& Assigned Field
     */
    template <typename A,
              std::enable_if_t<
                  hila::is_assignable<T &, A>::value || std::is_convertible<A, T>::value, int> = 0>
    Field<T, BC> &operator=(const A &d) {
        (*this)[ALL] = d;
        return *this;
    }

    /**
     * @internal
     * @brief assignment of 0 - nullptr, zero field
     *
     * @param z nullptr
     * @return Field<T, BC>& Zero Field
     */
    Field<T, BC> &operator=(const std::nullptr_t &z) {
        (*this)[ALL] = 0;
        return *this;
    }

    /**
     * @brief Move Assignment
     *
     * @param rhs
     * @return Field<T, BC>&
     */
    Field<T, BC> &operator=(Field<T, BC> &&rhs) noexcept {
        if (this != &rhs) {
            assert((fs == nullptr || (rhs.fs->mylattice.ptr() == fs->mylattice.ptr())) &&
                   "Field = Field assignment possible only if fields belong to the same lattice");
            clear();
            fs = rhs.fs;
            rhs.fs = nullptr;
        }
        return *this;
    }

    /**
     * @brief Addition assignment operator
     * @details Addition assignmen operator can be called in the following ways as long as types are
     * convertible.
     *
     * __Addition assignment with field:__
     *
     * \code{.cpp}
     * Field<MyType> f,g;
     * . . .
     * f += g;
     * \endcode
     *
     * __Addition assignment with scalar:__
     *
     * \code{.cpp}
     * Field<MyType> f;
     * MyType a;
     * . . .
     * f += a;
     * \endcode
     *
     * @tparam A Type of r.h.s element
     * @param rhs Field to sum
     * @return Field<T, BC>&
     */
    template <typename A, typename B,
              std::enable_if_t<std::is_convertible<hila::type_plus<T, A>, T>::value, int> = 0>
    Field<T, BC> &operator+=(const Field<A, B> &rhs) {
        (*this)[ALL] += rhs[X];
        return *this;
    }

    /**
     * @brief Subtraction assignment operator
     * @details Subtraction assignment operator can be called in the following ways as long as types
     * are convertible.
     *
     * __Subtraction assignment with field:__
     *
     * \code{.cpp}
     * Field<MyType> f,g;
     * . . .
     * f -= g;
     * \endcode
     *
     * __Subtraction assignment with scalar:__
     *
     * \code{.cpp}
     * Field<MyType> f;
     * MyType a;
     * . . .
     * f -= a;
     * \endcode
     *
     * @tparam A Type of r.h.s element
     * @param rhs Field to subtract
     * @return Field<T, BC>&
     */
    template <typename A, typename B,
              std::enable_if_t<std::is_convertible<hila::type_minus<T, A>, T>::value, int> = 0>
    Field<T, BC> &operator-=(const Field<A, B> &rhs) {
        (*this)[ALL] -= rhs[X];
        return *this;
    }

    /**
     * @brief Product assignment operator
     * @details Product assignment operator can be called in the following ways as long as types
     * are convertible.
     *
     * __Product assignment with field:__
     *
     * \code{.cpp}
     * Field<MyType> f,g;
     * . . .
     * f *= g;
     * \endcode
     *
     * __Product assignment with scalar:__
     *
     * \code{.cpp}
     * Field<MyType> f;
     * MyType a;
     * . . .
     * f *= a;
     * \endcode
     *
     * @tparam A Type of r.h.s element
     * @param rhs Field to compute product with
     * @return Field<T, BC>&
     */
    template <typename A, typename B,
              std::enable_if_t<std::is_convertible<hila::type_mul<T, A>, T>::value, int> = 0>
    Field<T, BC> &operator*=(const Field<A, B> &rhs) {
        (*this)[ALL] *= rhs[X];
        return *this;
    }

    /**
     * @brief Division assignment operator
     * @details Division assignment operator can be called in the following ways as long as types
     * are convertible.
     *
     * __Division assignment with field:__
     *
     * \code{.cpp}
     * Field<MyType> f,g;
     * . . .
     * f /= g;
     * \endcode
     *
     * __Division assignment with scalar:__
     *
     * \code{.cpp}
     * Field<MyType> f;
     * MyType a;
     * . . .
     * f /= a;
     * \endcode
     *
     * @tparam A Type of r.h.s element
     * @param rhs Field to divide with
     * @return Field<T, BC>&
     */
    template <typename A, typename B,
              std::enable_if_t<std::is_convertible<hila::type_div<T, A>, T>::value, int> = 0>
    Field<T, BC> &operator/=(const Field<A, B> &rhs) {
        (*this)[ALL] /= rhs[X];
        return *this;
    }

    /**
     * @internal
     * @brief += Operator between element and field if type of rhs and Field type T are compatible
     *
     * @tparam A Type of r.h.s element
     * @param rhs Element to sum
     * @return Field<T, BC>&

     */
    template <typename A,
              std::enable_if_t<std::is_convertible<hila::type_plus<T, A>, T>::value, int> = 0>
    Field<T, BC> &operator+=(const A &rhs) {
        (*this)[ALL] += rhs;
        return *this;
    }

    /**
     * @internal
     * @brief -= Operator between scalar and field if type of rhs and Field type T are compatible
     *
     * @tparam A Type of r.h.s element
     * @param rhs Element to subtract
     * @return Field<T, BC>&
     */
    template <typename A,
              std::enable_if_t<std::is_convertible<hila::type_minus<T, A>, T>::value, int> = 0>
    Field<T, BC> &operator-=(const A &rhs) {
        (*this)[ALL] -= rhs;
        return *this;
    }

    /**
     * @internal
     * @brief *= Operator between element and field if type of rhs and Field type T are compatible
     *
     * @tparam A Type of r.h.s element
     * @param rhs Element to multiply with
     * @return Field<T, BC>&
     */
    template <typename A,
              std::enable_if_t<std::is_convertible<hila::type_mul<T, A>, T>::value, int> = 0>
    Field<T, BC> &operator*=(const A &rhs) {
        (*this)[ALL] *= rhs;
        return *this;
    }

    /**
     * @internal
     * @brief /= Operator between element and field if type of rhs and Field type T are compatible
     *
     * @tparam A Type of r.h.s element
     * @param rhs Element to divide with
     * @return Field<T, BC>&
     */
    template <typename A,
              std::enable_if_t<std::is_convertible<hila::type_div<T, A>, T>::value, int> = 0>
    Field<T, BC> &operator/=(const A &rhs) {
        (*this)[ALL] /= rhs;
        return *this;
    }

    // Unary + and -
    /**
     * @memberof Field
     * @brief Summation operator
     * @details Summation operator can be called in the following ways as long as types are
     * convertible.
     *
     * __unary operator:__
     *
     * Acts as identity of field
     *
     * \code{.cpp}
     * Field<MyType> f,g;
     * . . .
     * f =  +f;
     * \endcode
     *
     * __Summation with field:__
     *
     * \code{.cpp}
     * Field<MyType> f,g;
     * . . .
     * f = f + g;
     * \endcode
     *
     * __Summation with scalar:__
     *
     * \code{.cpp}
     * Field<MyType> f;
     * MyType a;
     * . . .
     * f = f + a;
     * \endcode
     *
     * @tparam A Type of lhs Field
     * @tparam B Type of rhs field
     * @param lhs First (left) Field
     * @param rhs Second (right) Field
     * @return Field<hila::type_plus<A, B>> Summed Field
     */
    Field<T, BC> operator+() const {
        return *this;
    }

    /**
     * @memberof Field
     * @brief Subtraction operator
     * @details Subtraction operator can be called in the following ways as long as types are
     * convertible.
     *
     * __unary operator:__
     *
     * Acts as negation of field
     *
     *  * \code{.cpp}
     * Field<MyType> f,g;
     * . . .
     * f =  -f;
     * \endcode
     *
     * __Subtraction with field:__
     *
     * \code{.cpp}
     * Field<MyType> f,g;
     * . . .
     * f = f - g;
     * \endcode
     *
     * __Subtraction with scalar:__
     *
     * \code{.cpp}
     * Field<MyType> f;
     * MyType a;
     * . . .
     * f = f - a;
     * f = a - f;
     * \endcode
     *
     * @tparam A Type of lhs Field
     * @tparam B Type of rhs field
     * @param lhs First (left) Field
     * @param rhs Second (right) Field
     * @return Field<hila::type_plus<A, B>> Subtracted Field
     */
    Field<T, BC> operator-() const {
        Field<T, BC> f;
        f[ALL] = -(*this)[X];
        return f;
    }

    /**
     * @brief Field comparison operator.
     * @details Fields are equal if their content is element-by-element equal
     *
     * @param rhs Field to compare Field with
     * @return true
     * @return false
     */
    template <typename S, typename B>
    bool operator==(const Field<S, B> &rhs) const {
        double s = 0;
        // novector: the comparison of vectorized elements gives a vector of booleans
#pragma hila novector
        onsites (ALL)
            s += !((*this)[X] == rhs[X]);
        return (s == 0);
    }

    template <typename S, typename B>
    bool operator!=(const Field<S, B> &rhs) const {
        return !(*this == rhs);
    }


    /**
     * @brief Squarenorm
     * @details Squarenorm of Field \f$f\f$ is dependent on how it is defined for Field type T.
     *
     * \f$|f|^2 = \sum_{\forall x \in f} |x|^2\f$
     *
     * If squarenorm is defined for type T then the definition can be seen on the types
     * documentation page.
     * @return double
     */
    double squarenorm() const {
        double n = 0;
        onsites (ALL) {
            n += ::squarenorm((*this)[X]);
        }
        return n;
    }

    /**
     * @brief Norm
     * @details Norm of Field depending on how it is defined for Field type T
     *
     * \f$|f| = \sqrt{\sum_{\forall x \in f} |x|^2}\f$
     *
     * If norm is defined for type T then the definition can be seen on the types
     * documentation page.
     * @return double
     */
    double norm() {
        return sqrt(squarenorm());
    }

    /**
     * @brief Returns field with all elements conjugated depending how conjugate is defined for type
     *
     * @return Field<T, BC>
     */
    Field<T, BC> conj() const {
        Field<T, BC> f;
        f[ALL] = ::conj((*this)[X]);
        return f;
    }

    /**
     * @brief Returns dagger or Hermitian conjugate of Field depending on how it is
     * defined for Field type T
     *
     * @return Field<T, BC>
     */
    template <typename R = T, typename A = decltype(::dagger(std::declval<R>()))>
    Field<A, BC> dagger() const {
        Field<A, BC> f;
        f[ALL] = ::dagger((*this)[X]);
        return f;
    }

    /**
     * @brief Returns real part of Field
     *
     * @tparam R Field current type
     * @tparam A Field real part type
     * @return Field<A, BC>
     */
    template <typename R = T, typename A = decltype(::real(std::declval<R>()))>
    Field<A, BC> real() const {
        Field<A, BC> f;
        f[ALL] = ::real((*this)[X]);
        return f;
    }

    /**
     * @brief Returns imaginary part of Field
     *
     * @tparam R Field current type
     * @tparam A Field imaginary part type
     * @return Field<A, BC>
     */
    template <typename R = T, typename A = decltype(::imag(std::declval<R>()))>
    Field<A, BC> imag() const {
        Field<A, BC> f;
        f[ALL] = ::imag((*this)[X]);
        return f;
    }

    // Communication routines. These are all internal.
    gather_status_t check_communication(Direction d, Parity &p) const;
    Parity resolve_started_parity(Direction d, Parity p, int &n_wait) const;
    dir_mask_t start_communication(Direction d, Parity p = ALL) const;
    dir_mask_t start_gather(Direction d, Parity p = ALL) const;
#if defined(CUDA) || defined(HIP)
    dir_mask_t stream_gather(Direction d, Parity p) const;
    dir_mask_t stream_gather(Direction d, Parity p, gpuStream_t &stream) const;
    dir_mask_t pack_buffers(Direction d, Parity p) const;
    dir_mask_t pack_buffers(Direction d, Parity p, gpuStream_t &stream) const;
#endif
    void wait_gather(Direction d, Parity p) const;
#if defined(CUDA) || defined(HIP)
    void unpack_buffers(Direction d, Parity p) const;
    void unpack_buffers(Direction d, Parity p, gpuStream_t &stream) const;
#endif
    void gather(Direction d, Parity p = ALL) const;
    void drop_comms(Direction d, Parity p) const;

    // Deep halo gathers: halo layers 0..depth-1 in direction d, ALL parity.  depth 1 is
    // the standard nn gather; depth > 1 requires HALO_DEPTH >= depth.
    dir_mask_t start_gather_depth(Direction d, int depth) const;
    void wait_gather_depth(Direction d, int depth) const;
    void gather_depth(Direction d, int depth) const;
    bool is_gathered_depth(Direction d, int depth) const;

    /**
     * @brief Create a periodically shifted copy of the field
     * @details  this is currently OK only for short moves, very inefficient for longer moves
     *
     * @code{.cpp}
     * .
     * . //Field<MyType> f is defined
     * .
     * CoordinateVector v = {1,1,0}
     * f.shift(v) // Shift all elements of field once in the x direction and once in the y direction
     * f.shift(v,EVEN) // Shift all EVEN elements of field once in the x direction and once in the y
     * direction
     * @endcode
     * @param v
     * @param par
     * @param r
     * @return Field<T, BC>& returns a reference to res
     */
    Field<T, BC> &shift(const CoordinateVector &v, Field<T, BC> &r, Parity par) const;

    Field<T, BC> &shift(const CoordinateVector &v, Field<T, BC> &r) const {
        return shift(v, r, ALL);
    }

    Field<T, BC> shift(const CoordinateVector &v) const;

#ifdef FIELD_SHIFT_BUFFERING
    void buffered_shift_offsets(const CoordinateVector &v, Parity par) const;
    const Field<T, BC> &do_buffered_shift(const CoordinateVector &v, Parity par) const;
    void clear_buffered_shifts() const;
#endif

    // General getters and setters

    /// Set a single element. Assuming that each node calls this with the same value, it
    /// is sufficient to set the element locally

    /**
     * @brief Get singular element which will be broadcast to all nodes
     * @details Works as long as `value` type A and field type T match
     * @tparam A type
     * @param coord Coordinate of element to be set
     * @param value Value to be set
     * @return const T
     */
    template <typename A, std::enable_if_t<std::is_assignable<T &, A>::value, int> = 0>
    const T set_element(const CoordinateVector &coord, const A &value) {
        will_change();
        T element;
        element = value;
        assert(is_initialized(ALL) && "Field not initialized yet");
        if (fs->mylattice->is_on_mynode(coord)) {
            set_value_at(element, fs->mylattice->site_index(coord));
        }
        mark_changed(coord.parity());
        return element;
    }

    /**
     * @brief Get singular element which will be broadcast to all nodes
     *
     * @param coord coordinate of fetched element
     * @return const T
     */
    const T get_element(const CoordinateVector &coord) const {
        T element;

        assert(is_initialized(ALL) && "Field not initialized yet");
        int owner = fs->mylattice->node_rank(coord);

        if (hila::myrank() == owner) {
            element = get_value_at(fs->mylattice->site_index(coord));
        }

        hila::broadcast(element, owner);

        return element;
    }

    /**
     * @internal
     * @brief Set an array of elements in the field
     * @remark Assuming that each node calls this with the same value,
     * it is sufficient to set the elements locally
     *
     * @param elements @typedef vector<T> of elements to set
     * @param coord_list @typedef vector<CoordinateVector> of coordinates to set
     */
    void set_elements(const std::vector<T> &elements,
                      const std::vector<CoordinateVector> &coord_list);
    /**
     * @internal
     * @brief Retrieves list of elements to all nodes.
     * @param coord_list vector of coordinates which will be fetched
     * @param broadcast if true then elements retrieved to root node will be broadcast to all nodes
     * @return std::vector<T> list of all elements
     */
    std::vector<T> get_elements(const std::vector<CoordinateVector> &coord_list,
                                bool broadcast = false) const;

    std::vector<T> get_subvolume(const CoordinateVector &cmin, const CoordinateVector &cmax,
                                 bool broadcast = false) const;

    std::vector<T> get_slice(const CoordinateVector &c, bool broadcast = false) const;

    std::pair<CoordinateVector, CoordinateVector>
    get_range_from_slice(const CoordinateVector &slice) const;

    void copy_local_data(std::vector<T> &buffer) const;
    void set_local_data(const std::vector<T> &buffer);

    void copy_local_data_with_halo(std::vector<T> &buffer) const;


    // inline void set_element_at(const CoordinateVector &coord, const A &elem) {
    //     T e;
    //     e = elem;
    //     set_element(e, coord);
    // }

    // inline void set_element_at(const CoordinateVector &coord, std::nullptr_t elem) {
    //     T e;
    //     e = 0;
    //     set_element(e, coord);
    // }

    /// @internal
    /// Compound element ops - used in field element operations like F[cv] += smth;
    /// These are optimized so that do NOT return a value, thus cannot be chained.  This avoids MPI.
    template <typename A,
              std::enable_if_t<std::is_assignable<T &, hila::type_plus<T, A>>::value, int> = 0>
    inline void compound_add_element(const CoordinateVector &coord, const A &av) {
        assert(is_initialized(ALL));
        will_change();
        if (fs->mylattice->is_on_mynode(coord)) {
            auto i = fs->mylattice->site_index(coord);
            auto v = get_value_at(i);
            v += av;
            set_value_at(v, i);
        }
        mark_changed(coord.parity());
    }

    template <typename A,
              std::enable_if_t<std::is_assignable<T &, hila::type_minus<T, A>>::value, int> = 0>
    inline void compound_sub_element(const CoordinateVector &coord, const A &av) {
        assert(is_initialized(ALL));
        will_change();
        if (fs->mylattice->is_on_mynode(coord)) {
            auto i = fs->mylattice->site_index(coord);
            auto v = get_value_at(i);
            v -= av;
            set_value_at(v, i);
        }
        mark_changed(coord.parity());
    }

    template <typename A,
              std::enable_if_t<std::is_assignable<T &, hila::type_mul<T, A>>::value, int> = 0>
    inline void compound_mul_element(const CoordinateVector &coord, const A &av) {
        assert(is_initialized(ALL));
        will_change();
        if (fs->mylattice->is_on_mynode(coord)) {
            auto i = fs->mylattice->site_index(coord);
            auto v = get_value_at(i);
            v *= av;
            set_value_at(v, i);
        }
        mark_changed(coord.parity());
    }

    template <typename A,
              std::enable_if_t<std::is_assignable<T &, hila::type_div<T, A>>::value, int> = 0>
    inline void compound_div_element(const CoordinateVector &coord, const A &av) {
        assert(is_initialized(ALL));
        will_change();
        if (fs->mylattice->is_on_mynode(coord)) {
            auto i = fs->mylattice->site_index(coord);
            auto v = get_value_at(i);
            v /= av;
            set_value_at(v, i);
        }
        mark_changed(coord.parity());
    }


    // pre- and postfix ++ -- return value
    ///@internal
    inline const T increment_postfix_element(const CoordinateVector &coord) {
        T r, v;
        v = get_element(coord);
        r = v;
        v++;
        set_element(coord, v);
        return r;
    }

    ///@internal
    inline const T increment_prefix_element(const CoordinateVector &coord) {
        T v = get_element(coord);
        ++v;
        set_element(coord, v);
        return v;
    }

    ///@internal
    inline const T decrement_postfix_element(const CoordinateVector &coord) {
        T r, v;
        v = get_element(coord);
        r = v;
        v--;
        set_element(coord, v);
        return r;
    }

    ///@internal
    inline const T decrement_prefix_element(const CoordinateVector &coord) {
        T v = get_element(coord);
        --v;
        set_element(coord, v);
        return v;
    }


    // Fourier transform declaration
    Field<T, BC> FFT(fft_direction fdir = fft_direction::forward) const;
    Field<T, BC> FFT(const CoordinateVector &dirs,
                     fft_direction fdir = fft_direction::forward) const;

    // real Fourier transform of real fields, see FFT_real_field() in fft.h
    Field<T, BC> FFT_real(fft_direction fdir = fft_direction::forward) const;
    Field<T, BC> FFT_real(const CoordinateVector &dirs,
                          fft_direction fdir = fft_direction::forward) const;

    // explicit hila::periodic: the default b.c. would need Complex<arithmetic_type<T>> to be
    // a valid type for all T
    Field<Complex<hila::arithmetic_type<T>>, hila::periodic>
    FFT_real_to_complex(fft_direction fdir = fft_direction::forward) const;
    Field<hila::arithmetic_type<T>, hila::periodic>
    FFT_complex_to_real(fft_direction fdir = fft_direction::forward) const;


    // Reflect the field along all or 1 coordinate
    Field<T, BC> reflect() const;
    Field<T, BC> reflect(Direction dir) const;
    Field<T, BC> reflect(const CoordinateVector &dirs) const;

    // Writes the Field to disk
    void write(std::ofstream &outputfile, bool binary = true, int precision = 8) const;
    // this is libfmt version
    void write(std::FILE *outputfile, int precision = 8) const;
    void write(const std::string &filename, bool binary = true, int precision = 8) const;

    /**
     * @brief Write the Field to a file, format given by flags.
     * @details Flags (combine with |):
     *  - hila::io::ascii: one site per line, x running fastest; `precision` digits
     *  - hila::io::binary: raw binary in lexicographic order (x fastest), as write(filename)
     *  - hila::io::hdf5: HDF5 file with dataset "data", see hila::hdf5_file
     *  - hila::io::vtk: HDF5 in VTKHDF format for ParaView (point data array "data"), at
     *    most 3 dimensions: for NDIM = 4 use write_slice(), write_subvolume() or
     *    write_projection()
     *  - hila::io::to_float: floating point numbers in single precision (binary, hdf5, vtk)
     *
     * If no format flag is given, files ending with .h5, .hdf5 or .hdf are written in HDF5,
     * .vtkhdf in VTKHDF, others in binary.  For several datasets or attributes in one HDF5
     * file use hila::hdf5_file directly.  Example: `f.write("phi.h5", hila::io::to_float);`
     */
    void write(const std::string &filename, hila::io::output_flags flags,
               int precision = 8) const;
    /// Write to an open stream, flags as above (hila::io::ascii or hila::io::binary)
    void write(std::ofstream &outputfile, hila::io::output_flags flags, int precision = 8) const;

    void read(std::ifstream &inputfile);
    void read(std::ifstream &inputfile, const CoordinateVector &insize);
    void read(const std::string &filename);

    /**
     * @brief Collective MPI-IO write of the Field to an open MPI file, starting at byte
     * offset `offset`.  Data is in global lexicographic order (x fastest), identical to
     * write(std::ofstream &) binary output.  All ranks must call.
     * @return offset after the written data
     */
    MPI_Offset write_mpi(MPI_File fh, MPI_Offset offset,
                         const std::string &filename = "") const;
    /**
     * @brief Collective MPI-IO read from byte offset `offset`.  If insize is given and
     * differs from the lattice size, the file holds a smaller lattice of size insize, which
     * is replicated periodically to fill the Field (as in read(std::ifstream &, insize)).
     * @return offset after the read data
     */
    MPI_Offset read_mpi(MPI_File fh, MPI_Offset offset, const std::string &filename = "");
    MPI_Offset read_mpi(MPI_File fh, MPI_Offset offset, const CoordinateVector &insize,
                        const std::string &filename = "");

    /// @internal
    void write_subvolume_internal(std::ofstream &out, const CoordinateVector &cmin,
                                  const CoordinateVector &cmax, int precision, bool binary,
                                  bool to_float) const;

    /// @internal
    void write_subvolume_internal(const std::string &filename, const CoordinateVector &cmin,
                                  const CoordinateVector &cmax, int precision, bool binary,
                                  bool to_float) const;
    /**
     * @brief write out subvolume defined by subvolume corners cmin and cmax.
     * Each element is on one line, ordered so that the x runs fastest, then y etc.
     * @param Outf is either filename (std::string) or output stream of open file
     * (std::ofstream)
     */
    template <typename Outf>
    void write_subvolume(Outf &&output, const CoordinateVector &cmin, const CoordinateVector &cmax,
                         int precision = 6) const;

    /**
     * @brief Write subvolume [cmin, cmax], format given by flags, see write(filename, flags).
     * @details Binary: numbers of the element fastest, followed by x, y, ... coordinates.
     * HDF5: dataset "data" with attributes "cmin", "cmax", written in parallel.
     * Example: `f.write_subvolume("box.h5", cmin, cmax);`
     * @param Outf is either filename (std::string) or output stream of open file
     * (std::ofstream; not for HDF5)
     */
    template <typename Outf>
    void write_subvolume(Outf &&output, const CoordinateVector &cmin, const CoordinateVector &cmax,
                         hila::io::output_flags flags, int precision = 6) const;

    /**
     * @brief write subvolume as a binary file.
     * @details Numbers are ordered so that the internal values are fastest, followed by
     * x,y,etc. coordinates.  Param to_float = true converts double values to float, saving space.
     * Equivalent to write_subvolume(output, cmin, cmax, hila::io::binary [| hila::io::to_float]),
     * kept for compatibility.
     */
    template <typename Outf>
    void write_subvolume_binary(Outf &&output, const CoordinateVector &cmin,
                                const CoordinateVector &cmax, bool to_float = false) const;

    /**
     * @brief Write subspace (slice) of the original field.
     * @details parameter slice (CoordinateVector) is either
     * a fixed coordinate value >= 0 or negative value, implying that this coordinate is run
     * through.
     * For example, slice = {5,2,-1,0}; prints the line along z-axis at (x,y,t) = (5,2,0)
     * @param Outf is either filename (std::string) or output stream of open file
     * (std::ofstream)
     */
    template <typename Outf>
    void write_slice(Outf &&output, const CoordinateVector &slice, int precision = 6) const;

    /**
     * @brief Write slice, format given by flags, see write(filename, flags).
     * @details HDF5: dataset "data" has only the running directions, attribute "slice".
     * Otherwise the same as write_subvolume() of the slice.
     */
    template <typename Outf>
    void write_slice(Outf &&output, const CoordinateVector &slice, hila::io::output_flags flags,
                     int precision = 6) const;

    /// Binary slice, kept for compatibility: write_slice(output, slice, hila::io::binary)
    template <typename Outf>
    void write_slice_binary(Outf &&output, const CoordinateVector &slice,
                            bool to_float = false) const;

    /**
     * @brief Projection of the field: sum over the directions in `dirs`.
     * @details The result is an array over the remaining ("kept") directions, ordered so
     * that the lowest kept direction runs fastest. If all directions are projected the
     * result has one element, the sum of the field.
     * The optional range cmin, cmax restricts both the summation range in the projected
     * directions and the output range in the kept directions.
     * Memory use: each MPI rank needs only the projection of its own sites, and
     * rank 0 collects the result. Only rank 0 gets the result unless broadcast == true.
     *
     * Example: in 4 dimensions, `auto p = f.get_projection({e_z, e_t});` gives an
     * array of lattice.size(e_x)*lattice.size(e_y) elements, element (x,y) is at
     * index x + y*lattice.size(e_x).
     */
    std::vector<T> get_projection(const std::vector<Direction> &dirs,
                                  bool broadcast = false) const;
    std::vector<T> get_projection(const std::vector<Direction> &dirs, const CoordinateVector &cmin,
                                  const CoordinateVector &cmax, bool broadcast = false) const;

    /**
     * @brief Write out the projection (sum over directions `dirs`) of the field.
     * @details Each element is on one line, ordered so that the lowest kept direction
     * runs fastest, as in write_subvolume(). See get_projection() for `dirs`, cmin and cmax.
     * Rank 0 writes the result in slabs, and never holds the whole projection
     * (unless the highest kept direction is not divided between MPI ranks).
     * @param Outf is either filename (std::string) or output stream of open file
     * (std::ofstream)
     */
    template <typename Outf>
    void write_projection(Outf &&output, const std::vector<Direction> &dirs,
                          int precision = 6) const;
    template <typename Outf>
    void write_projection(Outf &&output, const std::vector<Direction> &dirs,
                          const CoordinateVector &cmin, const CoordinateVector &cmax,
                          int precision = 6) const;

    /**
     * @brief Write the projection, format given by flags, see write(filename, flags).
     * @details HDF5: dataset "data" over the kept directions, attributes
     * "projected directions", "cmin", "cmax".
     * Example: `f.write_projection("pz.h5", {e_x, e_y});`
     */
    template <typename Outf>
    void write_projection(Outf &&output, const std::vector<Direction> &dirs,
                          hila::io::output_flags flags, int precision = 6) const;
    template <typename Outf>
    void write_projection(Outf &&output, const std::vector<Direction> &dirs,
                          const CoordinateVector &cmin, const CoordinateVector &cmax,
                          hila::io::output_flags flags, int precision = 6) const;

    /**
     * @brief Write the projection as a binary file, see write_projection().
     * @details to_float = true converts double values to float.  Equivalent to
     * write_projection(output, dirs, [cmin, cmax,] hila::io::binary [| hila::io::to_float]),
     * kept for compatibility.
     */
    template <typename Outf>
    void write_projection_binary(Outf &&output, const std::vector<Direction> &dirs,
                                 bool to_float = false) const;
    template <typename Outf>
    void write_projection_binary(Outf &&output, const std::vector<Direction> &dirs,
                                 const CoordinateVector &cmin, const CoordinateVector &cmax,
                                 bool to_float = false) const;

    /// @internal
    /// Compute the projection and hand it to `output` on rank 0 in consecutive slabs.
    /// output is called with (const T *data, size_t n).
    template <typename Func>
    void projection_internal(const std::vector<Direction> &dirs, const CoordinateVector &cmin,
                             const CoordinateVector &cmax, Func &&output) const;

    /// @internal
    void write_projection_internal(std::ofstream &out, const std::vector<Direction> &dirs,
                                   const CoordinateVector &cmin, const CoordinateVector &cmax,
                                   int precision, bool binary, bool to_float) const;
    /// @internal
    void write_projection_internal(const std::string &filename, const std::vector<Direction> &dirs,
                                   const CoordinateVector &cmin, const CoordinateVector &cmax,
                                   int precision, bool binary, bool to_float) const;

    /**
     * @brief Sum reduction of Field
     * @details The sum in the reduction is defined by the Field type T
     * @param par Parity
     * @param allreduce Switch to turn on or off MPI allreduce
     * @return T Field element type reduced to one element
     */
    T sum(Parity par = Parity::all, bool allreduce = true) const;

    /**
     * @brief Product reduction of Field
     * @details The product in the reduction is defined by the Field type T.
     * @param par Parity
     * @param allreduce Switch to turn on or off MPI allreduce
     * @return T Field element type reduced to one element
     */
    T product(Parity par = Parity::all, bool allreduce = true) const;

    /**
     * @brief Declare gpu_reduce here, defined only for GPU targets
     * @internal
     * @param min_or_max
     * @param par
     * @param loc
     * @return T
     */
    T gpu_minmax(bool min_or_max, Parity par, CoordinateVector &loc) const;

    /**
     * @brief Minimum value of Field. If CoordinateVector is passed to function
     * then location of minimum value will be stored in said CoordinateVector
     * @name Min functions
     * @param par ::Parity
     * @return T Minimum value of Field
     */
    /** @{ */
    T min(Parity par = ALL) const;
    T min(CoordinateVector &loc) const;
    T min(Parity par, CoordinateVector &loc) const;
    /** @} */

    /**
     * @brief Maximum value of Field. If CoordinateVector is passed to function
     * then location of maximum value will be stored in said CoordinateVector
     * @name Max functions
     * @param par ::Parity
     * @return T Minimum value of Field
     */
    /** @{ */
    T max(Parity par = ALL) const;
    T max(CoordinateVector &loc) const;
    T max(Parity par, CoordinateVector &loc) const;
    /** @} */

    /**
     * @brief Function to perform min or max operations
     * @internal
     *
     * @param is_min if true we compute min
     * @param par Parity
     * @param loc Location of min or max
     * @return T
     */
    T minmax(bool is_min, Parity par, CoordinateVector &loc) const;

    void random();
    void gaussian_random(double width = 1.0);


    /**
     * @brief Fill blocked lattice Field from parent lattice Field (see lattice.block())
     *
     * @details
     * If Field<T, BC> a belongs to original (parent) lattice and Field<T, BC> belongs to blocked
     * lattice, the operation
     * @code{.cpp}
     * b.block_from(a);
     * @endcode
     * copies data from the sparse (blocked) sites of a to b.
     * @example
     * @code{.cpp}
     * ...
     *
     * Field<Complex<double>> df;
     * df.gaussian_random();
     * smear(df,n);              // do n times semaring op (assuming smear() exists)
     *
     * lattice.block({2,2,2});
     * Field<Complex<double>> dfb1;
     * dfb1.block_from(df);
     * smear(dfb1,n);
     *
     * lattice.block({2,2,2});
     * Field<Complex<double>> dfb2;
     * dfb2.block_from(dfb1);
     * smear(dfb2,n);
     *
     * // analyse dfb2 here ...
     *
     * lattice.switch_to_base();  // undo all blocking
     * @endcode
     *
     * The sites which are blocked can be accessed with the CoordinateVector function is_divisible:
     * @code{.cpp}
     * CoordinateVector factor = {2,2,2};
     * onsites(ALL) {
     *     if (X.coordinates().is_divisible(factor)) {
     *         // now we're on site which will be copied by .block_from()
     *         ...
     *     }
     * }
     * @endcode
     *
     */
    void block_from(Field<T, BC> &orig);


    /**
     * @brief Block the Field to the currently active lattice
     * @details This Field has to be defined on the current active lattice's parent lattice. Useful
     * when blocking in a loop.
     */
    void block_to_current_lattice();

    /**
     * @brief Copy content to the argument Field on blocked (sparse) sites.
     * a.unblock_to(b) is the inverse of a.block_from(b)
     *
     * Leaves other sites of the argument Field unmodified.
     */
    void unblock_to(Field<T, BC> &target) const;

    /**
     * @brief Return the lattice to which this field instance belongs to.
     * @details Useful for switching lattices,for example
     *    lattice.switch_to(a.mylattice());
     * changes active lattice to the one to which Field variable a belongs to.
     */
    Lattice mylattice() const {
        return fs->mylattice;
    }


}; // End of class Field<>

///////////////////////////////
// operators +-*/
// these operators rely on SFINAE, OK if field_hila::type_plus<A,B> exists i.e. A+B is
// OK
// There are several versions of the operators, depending if one of the arguments is
// Field or scalar, and if the return type is the same as the Field argument.  This can
// enable the compiler to avoid extra copies of the args

// operator +  (Field + Field) -generic

template <typename A, typename BA, typename B, typename BB>
auto operator+(const Field<A, BA> &lhs, const Field<B, BB> &rhs)
    -> Field<hila::type_plus<A, B>, hila::combine_boundary_conditions_t<BA, BB>> {
    Field<hila::type_plus<A, B>, hila::combine_boundary_conditions_t<BA, BB>> tmp;
    tmp[ALL] = lhs[X] + rhs[X];
    return tmp;
}

//////////////////////////////
// operator + (Field + scalar)

template <typename A, typename BA, typename B>
auto operator+(const Field<A, BA> &lhs, const B &rhs) -> Field<hila::type_plus<A, B>, BA> {
    Field<hila::type_plus<A, B>, BA> tmp;
    tmp[ALL] = lhs[X] + rhs;
    return tmp;
}

//////////////////////////////
/// operator + (scalar + Field)

template <typename A, typename B, typename BB>
auto operator+(const A &lhs, const Field<B, BB> &rhs) -> Field<hila::type_plus<A, B>, BB> {
    return rhs + lhs;
}

//////////////////////////////
// operator - Field - Field -generic

template <typename A, typename BA, typename B, typename BB>
auto operator-(const Field<A, BA> &lhs, const Field<B, BB> &rhs)
    -> Field<hila::type_minus<A, B>, hila::combine_boundary_conditions_t<BA, BB>> {
    Field<hila::type_minus<A, B>, hila::combine_boundary_conditions_t<BA, BB>> tmp;
    tmp[ALL] = lhs[X] - rhs[X];
    return tmp;
}

//////////////////////////////
/// operator - (Field - scalar)

template <typename A, typename BA, typename B>
auto operator-(const Field<A, BA> &lhs, const B &rhs) -> Field<hila::type_minus<A, B>, BA> {
    Field<hila::type_minus<A, B>, BA> tmp;
    tmp[ALL] = lhs[X] - rhs;
    return tmp;
}

//////////////////////////////
// operator - (scalar - Field)

template <typename A, typename B, typename BB>
auto operator-(const A &lhs, const Field<B, BB> &rhs) -> Field<hila::type_minus<A, B>, BB> {
    Field<hila::type_minus<A, B>, BB> tmp;
    tmp[ALL] = lhs - rhs[X];
    return tmp;
}

///////////////////////////////
// operator * (Field * Field)
// generic
/**
 * @memberof Field
 * @brief Multiplication operator
 * @details Multiplication operator can be called in the following ways as long as types are
 * convertible.
 *
 * __Multiplication with field:__
 *
 * \code{.cpp}
 * Field<MyType> f,g;
 * . . .
 * f = f * g;
 * \endcode
 *
 * __Multiplication with scalar:__
 *
 * \code{.cpp}
 * Field<MyType> f;
 * MyType a;
 * . . .
 * f = f * a;
 * f = a * f;
 * \endcode
 *
 * @tparam A Type of lhs Field
 * @tparam B Type of rhs field
 * @param lhs First (left) Field
 * @param rhs Second (right) Field
 * @return Field<hila::type_plus<A, B>> Multiplied Field
 */
template <typename A, typename BA, typename B, typename BB>
auto operator*(const Field<A, BA> &lhs, const Field<B, BB> &rhs)
    -> Field<hila::type_mul<A, B>, hila::combine_boundary_conditions_t<BA, BB>> {
    Field<hila::type_mul<A, B>, hila::combine_boundary_conditions_t<BA, BB>> tmp;
    tmp[ALL] = lhs[X] * rhs[X];
    return tmp;
}

/////////////////////////////////
// operator * (scalar * field)

template <typename A, typename B, typename BB>
auto operator*(const A &lhs, const Field<B, BB> &rhs) -> Field<hila::type_mul<A, B>, BB> {
    Field<hila::type_mul<A, B>, BB> tmp;
    tmp[ALL] = lhs * rhs[X];
    return tmp;
}

/////////////////////////////////
// operator * (field * scalar)

template <typename A, typename BA, typename B>
auto operator*(const Field<A, BA> &lhs, const B &rhs) -> Field<hila::type_mul<A, B>, BA> {
    Field<hila::type_mul<A, B>, BA> tmp;
    tmp[ALL] = lhs[X] * rhs;
    return tmp;
}

///////////////////////////////
// operator / (Field / Field)
// generic
/**
 * @memberof Field
 * @brief Division operator
 * @details Division operator can be called in the following ways as long as types are
 * convertible.
 *
 * __Division with field:__
 *
 * \code{.cpp}
 * Field<MyType> f,g;
 * . . .
 * f = f / g;
 * \endcode
 *
 * __Division with scalar:__
 *
 * \code{.cpp}
 * Field<MyType> f;
 * MyType a;
 * . . .
 * f = f / a;
 * f = a / f;
 * \endcode
 *
 * @tparam A Type of lhs Field
 * @tparam B Type of rhs field
 * @param lhs First (left) Field
 * @param rhs Second (right) Field
 * @return Field<hila::type_plus<A, B>> Subtracted Field
 */
template <typename A, typename BA, typename B, typename BB>
auto operator/(const Field<A, BA> &l, const Field<B, BB> &r)
    -> Field<hila::type_div<A, B>, hila::combine_boundary_conditions_t<BA, BB>> {
    Field<hila::type_div<A, B>, hila::combine_boundary_conditions_t<BA, BB>> tmp;
    tmp[ALL] = l[X] / r[X];
    return tmp;
}


//////////////////////////////////
// operator /  (scalar/Field)
template <typename A, typename B, typename BB>
auto operator/(const A &lhs, const Field<B, BB> &rhs) -> Field<hila::type_div<A, B>, BB> {
    Field<hila::type_div<A, B>, BB> tmp;
    tmp[ALL] = lhs / rhs[X];
    return tmp;
}

//////////////////////////////////
// operator /  (Field/scalar)
template <typename A, typename BA, typename B>
auto operator/(const Field<A, BA> &lhs, const B &rhs) -> Field<hila::type_div<A, B>, BA> {
    Field<hila::type_div<A, B>, BA> tmp;
    tmp[ALL] = lhs[X] / rhs;
    return tmp;
}

namespace hila {

/**
 * @brief Implement hila::swap() for Fields too, equivalent to std::swap()
 */
template <typename T, typename BC>
void swap(Field<T, BC> &A, Field<T, BC> &B) {
    std::swap(A.fs, B.fs);
}
} // namespace hila


///////////////////////////////////////////////////////////////////////
// Allow some arithmetic functions if implemented


/**
 * @name Mathematical methods.
 * @tparam T Field element type of arg
 * @tparam R Field return type
 * @param arg input Field
 * @return Field<R>
 * @memberof Field
 * @details See [field documentation](@ref mathematical_methods_field)
 *
 * @{
 */

/**
 * @brief Exponential
 */
template <typename T, typename BC, typename R = decltype(exp(std::declval<T>()))>
Field<R, BC> exp(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = exp(arg[X]);
    }
    return res;
}

/**
 * @brief Logarithm
 */
template <typename T, typename BC, typename R = decltype(log(std::declval<T>()))>
Field<R, BC> log(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = log(arg[X]);
    }
    return res;
}

/**
 * @brief Sine
 */
template <typename T, typename BC, typename R = decltype(sin(std::declval<T>()))>
Field<R, BC> sin(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = sin(arg[X]);
    }
    return res;
}

/**
 * @brief Cosine
 */
template <typename T, typename BC, typename R = decltype(cos(std::declval<T>()))>
Field<R, BC> cos(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = cos(arg[X]);
    }
    return res;
}

/**
 * @brief Tangent
 */
template <typename T, typename BC, typename R = decltype(tan(std::declval<T>()))>
Field<R, BC> tan(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = tan(arg[X]);
    }
    return res;
}

/**
 * @brief Arcsine
 */
template <typename T, typename BC, typename R = decltype(asin(std::declval<T>()))>
Field<R, BC> asin(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = asin(arg[X]);
    }
    return res;
}

/**
 * @brief Arccosine
 */
template <typename T, typename BC, typename R = decltype(acos(std::declval<T>()))>
Field<R, BC> acos(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = acos(arg[X]);
    }
    return res;
}

/**
 * @brief Arctangent
 */
template <typename T, typename BC, typename R = decltype(atan(std::declval<T>()))>
Field<R, BC> atan(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = atan(arg[X]);
    }
    return res;
}

/**
 * @brief Absolute value
 */
template <typename T, typename BC, typename R = decltype(abs(std::declval<T>()))>
Field<R, BC> abs(const Field<T, BC> &arg) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = abs(arg[X]);
    }
    return res;
}

/**
 * @brief Power
 * @param p exponent to which Field element is raised to.
 */
template <typename T, typename BC, typename P,
          typename R = decltype(pow(std::declval<T>()), std::declval<P>())>
Field<R, BC> pow(const Field<T, BC> &arg, const P p) {
    Field<R, BC> res;
    onsites (ALL) {
        res[X] = pow(arg[X], p);
    }
    return res;
}

/**
 * @brief Squared norm \f$|f|^2\f$
 */
template <typename T, typename BC>
double squarenorm(const Field<T, BC> &arg) {
    double r = 0;
    onsites (ALL) {
        r += squarenorm(arg[X]);
    }
    return r;
}


template <typename T, typename BC>
double norm(const Field<T, BC> &arg) {
    return sqrt(squarenorm(arg));
}

template <typename T, typename BC>
Field<T, BC> conj(const Field<T, BC> &arg) {
    return arg.conj();
}

template <typename T, typename BC, typename A = decltype(::dagger(std::declval<T>()))>
Field<A, BC> dagger(const Field<T, BC> &arg) {
    return arg.dagger();
}

template <typename T, typename BC, typename A = decltype(::real(std::declval<T>()))>
Field<A, BC> real(const Field<T, BC> &arg) {
    return arg.real();
}

template <typename T, typename BC, typename A = decltype(::imag(std::declval<T>()))>
Field<A, BC> imag(const Field<T, BC> &arg) {
    return arg.imag();
}

/**
 * @brief Squarenorm relative \f$|a-b|^2\f$
 *
 * @tparam A Element type of Field a
 * @tparam B Element type of Field b
 * @param a Field a
 * @param b Field b
 * @return double
 */
template <typename A, typename BA, typename B, typename BB,
          typename R = decltype(std::declval<A>() - std::declval<B>())>
double squarenorm_relative(const Field<A, BA> &a, const Field<B, BB> &b) {
    double res = 0;
    onsites (ALL) {
        res += squarenorm(a[X] - b[X]);
    }
    return res;
}

/// @}

template <typename T, typename BC>
Field<T, BC> Field<T, BC>::shift(const CoordinateVector &v) const {
    Field<T, BC> res;
    shift(v, res, ALL);
    return res;
}


///  @internal
///  drop_comms(): if field is changed or deleted, 'cancel' ongoing communications. Now just wait
///  for the communications to finish don't actually cancel them. Still separate this from using
///  only wait_gather since this needs to be called in ~Field() and we need to check if there are
///  ongoing communications. User gets nottified if there was redundant communications if
///  drop_comms_timer is in the run print out.
///
///  This should happen very seldom, only if there are "by-hand" start_gather operations and these
///  are not needed.
template <typename T, typename BC>
void Field<T, BC>::drop_comms(Direction d, Parity p) const {
#if !defined(GPU_CCL)
    if (hila::is_comm_initialized()) {
#if HALO_DEPTH > 1
        if (fs->deep_status[d] == gather_status_t::STARTED) {
            drop_comms_timer.start();
            wait_gather_depth(d, fs->deep_depth[d]);
            drop_comms_timer.stop();
        }
#endif
        if (is_gather_started(d, ALL)) {
            drop_comms_timer.start();
            wait_gather(d, ALL);
            drop_comms_timer.stop();
        }
        if (p != ALL) {
            if (is_gather_started(d, p)) {
                drop_comms_timer.start();
                wait_gather(d, p);
                drop_comms_timer.stop();
            }
        } else {
            if (is_gather_started(d, EVEN)) {
                drop_comms_timer.start();
                wait_gather(d, EVEN);
                drop_comms_timer.stop();
            }
            if (is_gather_started(d, ODD)) {
                drop_comms_timer.start();
                wait_gather(d, ODD);
                drop_comms_timer.stop();
            }
        }
    }
#endif
}


///  @internal And a convenience combi function
template <typename T, typename BC>
void Field<T, BC>::gather(Direction d, Parity p) const {
    start_gather(d, p);
    wait_gather(d, p);
}


// Read in the "technical" communication bits

#include "field_comm.h"


template <typename T, typename BC>
void Field<T, BC>::random() {

#if defined(CUDA) || defined(HIP)

    if (!hila::is_device_rng_on()) {

        std::vector<T> rng_buffer(lattice->mynode.volume);
        for (auto &element : rng_buffer)
            hila::random(element);
        (*this).set_local_data(rng_buffer);

    } else {
        onsites (ALL) {
            hila::random((*this)[X]);
        }
    }
#else

    onsites (ALL) {
        hila::random((*this)[X]);
    }

#endif
}

template <typename T, typename BC>
void Field<T, BC>::gaussian_random(double width) {

#if defined(CUDA) || defined(HIP)

    if (!hila::is_device_rng_on()) {

        std::vector<T> rng_buffer(lattice->mynode.volume);
        for (auto &element : rng_buffer)
            hila::gaussian_random(element, width);
        (*this).set_local_data(rng_buffer);

    } else {
        onsites (ALL) {
            hila::gaussian_random((*this)[X], width);
        }
    }
#else

    onsites (ALL) {
        hila::gaussian_random((*this)[X], width);
    }

#endif
}


#ifdef HILAPP

////////////////////////////////////////////////////////////////////////////////
// A couple of placeholder functions, not included in produced code.
// These are here in order for hilapp to generate explicitly
// some Direction and CoordinateVector operations, which may not exist in
// original code as such.  It is easiest to let the general hilapp
// code generation to do it using this hack, instead of hard-coding these to
// hilapp.
//
// These are needed because hilapp changes X+d-d -> +d-d, which may involve
// an operator not met before

inline void dummy_X_f() {
    Direction d1 = e_x;
    CoordinateVector v1(0);
    Parity par = EVEN;
    onsites (par) {
        Direction d;
        d = +d1;
        d = -d1; // unaryops
        CoordinateVector vec;
        vec = +v1;
        vec = -v1;

        // Direction + vector combos
        vec = d + d1;
        vec = d - d1;
        vec = v1 + d1;
        vec = v1 - d1;
        vec = d1 + v1;
        vec = d1 - v1;
        vec = vec + v1;
        vec = vec - v1;

        // and Direction index func
        vec[e_x] = vec[0] + vec[e_x] + vec.e(e_x);
    }
}

/**
 * @internal
 * @brief  Dummy function including Field<T> functions and methods which
 * need to be explicitly seen by hilapp during 1st pass in order to
 * generater necessary functions.  Add here ops as needed
 */
template <typename T, typename BC>
inline void ensure_field_operators_exist() {

    ensure_unary_minus_is_loop_function<T>();
    ensure_assign_zero_is_loop_function<T>();
    ensure_bc_is_loop_function<T, BC>();

    // make shift also explicit
    CoordinateVector v = 0;
    Field<T, BC> f;
    f = f.shift(v);
#ifdef FIELD_COPY_ON_WRITE
    f.copy(f);
    f.shift_from(f, e_x);
#endif
}

#endif
#endif // FIELD_H
