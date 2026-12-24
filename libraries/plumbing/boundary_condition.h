#ifndef HILA_BOUNDARY_CONDITION_H_
#define HILA_BOUNDARY_CONDITION_H_

///////////////////////////////////////////////////////////////////////////////
/// Boundary condition types for Field<T, BC>
///
/// The boundary condition (b.c.) of a Field is a compile-time property of its type:
///
///     Field<double> a;                                   // periodic
///     Field<double, hila::antiperiodic<e_t>> b;          // antiperiodic in t
///     Field<Complex<double>, hila::antiperiodic<e_x, e_y>> c;
///
/// If the BC argument is omitted, Field<T> uses the default b.c. of the element type T:
/// T::default_boundary_condition if T declares it, otherwise hila::periodic:
///
///     struct my_fermion {
///         ...
///         using default_boundary_condition = hila::antiperiodic<e_t>;
///     };
///     Field<my_fermion> psi;                             // antiperiodic in t
///
/// For types which cannot be modified, specialize the trait:
///
///     template <>
///     struct hila::default_boundary_condition<Wilson_vector<3, double>> {
///         using type = hila::antiperiodic<e_t>;
///     };
///
/// More generally, a symmetry operation g_d of the field can be applied at the boundary of
/// each direction: f(x + L_d) = g_d f(x), and f(x - L_d) = g_d^-1 f(x):
///
///     // f(x + Lx) = -f(x),  f(y + Ly) = f(y)^*
///     struct my_bc : hila::symmetry_bc<hila::bc_at<e_x, hila::bc_negate>,
///                                      hila::bc_at<e_y, hila::bc_conj>> {};
///     Field<Complex<double>, my_bc> phi;
///
/// See hila::symmetry_bc below for the operations and for writing new ones.
///
/// A b.c. type is an empty struct with static members:
///     static constexpr bool is_periodic;              // true only if periodic to all directions
///     static constexpr hila::bc kind(Direction d);    // b.c. to direction d (up or down)
///     template <typename T> static constexpr bool supports(); // can be used with Field<T>
///     template <typename T> static T cross(const T &v, int d); // v taken across the boundary
///                                                     // to direction d (up or down)
///     static std::string name();                      // for printing
///
/// The b.c. is applied when a neighbour value is read: the value of f[X + d] is transformed
/// if the step from X to direction d crosses the lattice boundary, see hila::bc_nb_value().  The field storage and the halo contain the plain (periodic) values,
/// thus the communications and the field memory layout do not depend on the b.c.
///////////////////////////////////////////////////////////////////////////////

#include <string>
#include <type_traits>
#include "plumbing/coordinates.h"
#include "plumbing/has_unary_minus.h"

#ifndef HILA_HOST_DEVICE
#if defined(CUDA) || defined(HIP)
#define HILA_HOST_DEVICE __host__ __device__
#else
#define HILA_HOST_DEVICE
#endif
#endif

namespace hila {

/// list of boundary condition kinds per direction
enum class bc { PERIODIC, ANTIPERIODIC, SYMMETRY };

namespace bc_detail {
/// constexpr "abs" of Direction: e_x_down -> e_x etc.
constexpr unsigned up_dir(Direction d) {
    return (unsigned)d < NDIM ? (unsigned)d : NDIRS - 1 - (unsigned)d;
}
/// for static_assert in templates which must not be instantiated
template <typename...>
inline constexpr bool always_false = false;
} // namespace bc_detail

/// dimension 0 .. NDIM-1 of direction d (up or down)
HILA_HOST_DEVICE constexpr int bc_dim(int d) {
    return d < NDIM ? d : NDIRS - 1 - d;
}

/// Periodic boundary conditions to all directions (the default)
struct periodic {
    static constexpr bool is_periodic = true;
    static constexpr hila::bc kind(Direction) {
        return hila::bc::PERIODIC;
    }
    template <typename T>
    static constexpr bool supports() {
        return true;
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T cross(const T &v, int) {
        return v;
    }
    static std::string name() {
        return "periodic";
    }
};

/// Antiperiodic boundary conditions to the listed directions, periodic to others.
/// Example: hila::antiperiodic<e_t>, hila::antiperiodic<e_x, e_y>
template <Direction... dirs>
struct antiperiodic {
    static_assert(sizeof...(dirs) > 0, "hila::antiperiodic<> needs at least one direction");
    static_assert(((dirs < NDIM) && ...),
                  "hila::antiperiodic<...>: give the up directions e_x, e_y, ...");

    static constexpr bool is_periodic = false;
    static constexpr unsigned antiperiodic_mask = ((1u << (unsigned)dirs) | ...);
    static constexpr hila::bc kind(Direction d) {
        return ((bc_detail::up_dir(d) == (unsigned)dirs) || ...) ? hila::bc::ANTIPERIODIC
                                                                 : hila::bc::PERIODIC;
    }
    template <typename T>
    static constexpr bool supports() {
        return hila::has_unary_minus<T>::value;
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T cross(const T &v, int d) {
        if ((antiperiodic_mask >> bc_dim(d)) & 1u)
            return -v;
        return v;
    }
    static std::string name() {
        std::string s = "antiperiodic(";
        bool first = true;
        for (unsigned d : {(unsigned)dirs...}) {
            if (!first)
                s += ',';
            s += "xyzt"[d];
            first = false;
        }
        return s + ')';
    }
};

///////////////////////////////////////////////////////////////////////////////
/// Symmetry operations at the boundary.  An operation is an empty struct with
///     static constexpr hila::bc kind;                  // normally hila::bc::SYMMETRY
///     template <typename T> static constexpr bool supports();   // T can be transformed
///     template <typename T> static T up(const T &v);   // g v, for f(x + L) = g f(x)
///     template <typename T> static T down(const T &v); // g^-1 v, for f(x - L) = g^-1 f(x)
///     static std::string name();
/// up() and down() are used in site loops: mark them HILA_HOST_DEVICE, and use only
/// functions which are available on the GPU.
///
/// The evolution or action must be invariant under the operations.
///
/// If two directions both have an operation, the operations must commute,
/// g_x g_y f = g_y g_x f: otherwise the value of f across a corner depends on the path.
/// This cannot be checked here.  All operations below commute with each other.
///////////////////////////////////////////////////////////////////////////////

namespace bc_detail {
template <typename T, typename = void>
struct has_conj : std::is_arithmetic<T> {};
template <typename T>
struct has_conj<T, std::void_t<decltype(std::declval<const T &>().conj())>>
    : std::is_convertible<decltype(std::declval<const T &>().conj()), T> {};

/// complex conjugate, real numbers are unchanged
template <typename T>
HILA_HOST_DEVICE inline T conj_value(const T &v) {
    if constexpr (std::is_arithmetic<T>::value)
        return v;
    else
        return v.conj();
}
} // namespace bc_detail

/// f(x + L) = -f(x)
struct bc_negate {
    static constexpr hila::bc kind = hila::bc::ANTIPERIODIC;
    template <typename T>
    static constexpr bool supports() {
        return hila::has_unary_minus<T>::value;
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T up(const T &v) {
        return -v;
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T down(const T &v) {
        return -v;
    }
    static std::string name() {
        return "-f";
    }
};

/// f(x + L) = f(x)^*, C-periodic.  For matrices the elements are conjugated, no transpose
struct bc_conj {
    static constexpr hila::bc kind = hila::bc::SYMMETRY;
    template <typename T>
    static constexpr bool supports() {
        return bc_detail::has_conj<T>::value;
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T up(const T &v) {
        return bc_detail::conj_value(v);
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T down(const T &v) {
        return bc_detail::conj_value(v);
    }
    static std::string name() {
        return "conj(f)";
    }
};

/// f(x + L) = -f(x)^*
struct bc_negate_conj {
    static constexpr hila::bc kind = hila::bc::SYMMETRY;
    template <typename T>
    static constexpr bool supports() {
        return bc_negate::supports<T>() && bc_conj::supports<T>();
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T up(const T &v) {
        return -bc_detail::conj_value(v);
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T down(const T &v) {
        return -bc_detail::conj_value(v);
    }
    static std::string name() {
        return "-conj(f)";
    }
};

/// Operation op at the lattice boundary of direction dir, see symmetry_bc
template <Direction dir, typename op>
struct bc_at {
    static_assert(dir < NDIM, "hila::bc_at<dir, op>: give the up direction e_x, e_y, ...");
    static constexpr Direction direction = dir;
    using operation = op;
};

/// Boundary condition f(x + L_d) = g_d f(x) with an operation g_d for each of the listed
/// directions, periodic to others.  Arguments hila::bc_at<direction, operation>.
///
/// Give the b.c. a name with a struct in file scope, and use that in the Field type:
///     struct my_bc : hila::symmetry_bc<hila::bc_at<e_x, hila::bc_negate>,
///                                      hila::bc_at<e_y, hila::bc_conj>> {};
/// Not with "using my_bc = ..": hilapp does not print the nested template arguments of
/// Field<T, hila::symmetry_bc<..>> correctly in the specializations it generates.
///
/// Fields derived from f may need another b.c. than f: e.g. with f(x + L) = f(x)^*, the
/// real part of f is periodic but the imaginary part and the phase are antiperiodic.  The
/// functions f.real(), f.imag(), f.arg() ... of a Field keep the b.c. type of f, and bc_conj
/// does not change real numbers: declare the result with the right b.c. if its neighbours
/// are used, e.g. Field<double, hila::antiperiodic<e_y>> im = f.imag();
template <typename... at>
struct symmetry_bc {
    static_assert(sizeof...(at) > 0, "hila::symmetry_bc<> needs at least one hila::bc_at<>");

    static constexpr bool is_periodic = false;

  private:
    static constexpr unsigned dir_mask = ((1u << (unsigned)at::direction) | ...);
    static_assert(((1u << (unsigned)at::direction) + ...) == dir_mask,
                  "hila::symmetry_bc<...>: a direction is given more than once");

    template <typename A, typename T>
    HILA_HOST_DEVICE static inline void cross_one(T &r, const T &v, int d) {
        if (d == (int)A::direction)
            r = A::operation::up(v);
        else if (d == NDIRS - 1 - (int)A::direction)
            r = A::operation::down(v);
    }

  public:
    static constexpr hila::bc kind(Direction d) {
        hila::bc k = hila::bc::PERIODIC;
        ((k = (bc_detail::up_dir(d) == (unsigned)at::direction) ? at::operation::kind : k), ...);
        return k;
    }
    template <typename T>
    static constexpr bool supports() {
        return (at::operation::template supports<T>() && ...);
    }
    template <typename T>
    HILA_HOST_DEVICE static inline T cross(const T &v, int d) {
        T r = v;
        (cross_one<at>(r, v, d), ...);
        return r;
    }
    static std::string name() {
        std::string s = "symmetry(";
        bool first = true;
        ((s += (first ? "" : ", "), s += "xyzt"[(unsigned)at::direction],
          s += ": " + at::operation::name(), first = false),
         ...);
        return s + ')';
    }
};

/// Default b.c. of element type T: T::default_boundary_condition if it exists, else periodic.
/// Can be specialized for types which cannot be modified.
template <typename T, typename = void>
struct default_boundary_condition {
    using type = hila::periodic;
};

template <typename T>
struct default_boundary_condition<T, std::void_t<typename T::default_boundary_condition>> {
    using type = typename T::default_boundary_condition;
};

template <typename T>
using default_boundary_condition_t = typename default_boundary_condition<T>::type;

/// The value v of the neighbour of a site to direction d with the b.c. BC applied.
/// cross: the step crosses the lattice boundary, v is then transformed by the b.c.
/// Used in the hilapp-generated neighbour accesses of non-periodic fields
template <typename BC, typename T>
HILA_HOST_DEVICE inline T bc_nb_value_cross(const T &v, int d, bool cross) {
    if constexpr (BC::is_periodic) {
        return v;
    } else {
        if (cross)
            return BC::cross(v, d);
        return v;
    }
}

/// The same for the neighbour X + k*d (k >= 1): x is the global coordinate of X along the
/// dimension of d, L the lattice size along it
template <typename BC, typename T>
HILA_HOST_DEVICE inline T bc_nb_value(const T &v, int d, int k, int x, int L) {
    return bc_nb_value_cross<BC>(v, d, d < NDIM ? (x + k >= L) : (x < k));
}

/// Boundary condition of the result of a binary Field operation (e.g. Field + Field):
/// equal b.c.s are kept; if one of them is periodic, the other is used.
/// Two different non-periodic b.c.s are an error.
template <typename B1, typename B2>
struct combine_boundary_conditions {
    static_assert(B1::is_periodic || B2::is_periodic,
                  "Field operation with two different non-periodic boundary conditions");
    using type = std::conditional_t<B1::is_periodic, B2, B1>;
};

template <typename B>
struct combine_boundary_conditions<B, B> {
    using type = B;
};

template <typename B1, typename B2>
using combine_boundary_conditions_t = typename combine_boundary_conditions<B1, B2>::type;

} // namespace hila

#endif
