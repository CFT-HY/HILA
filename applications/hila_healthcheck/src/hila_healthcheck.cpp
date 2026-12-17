/**
 * @file hila_healthcheck.cpp
 * @author Kari Rummukainen
 * @brief HILA healthcheck application.
 * @details Performs a comprehensive health check on HILA libraries.
 */
#include "hila.h"

#include "clusters.h"
#include <map>

// unistd.h needed for isatty()
#include <unistd.h>

// Default boundary condition of an element type through the trait:
// all Field<Vector<5, double>> are antiperiodic in y (see test_boundary_conditions())
// Antiperiodic b.c. is not implemented for vectorizable types in vectorized (AVX) builds
#if !defined(VECTORIZED)
#define HC_TEST_ANTIPERIODIC
#endif

#if NDIM > 1 && defined(HC_TEST_ANTIPERIODIC)
namespace hila {
template <>
struct default_boundary_condition<Vector<5, double>> {
    using type = hila::antiperiodic<e_y>;
};
} // namespace hila
#endif


// report the result of the test -- TODO: nicer formatting?
bool report_pass(std::string message, double eps, double limit) {

    static int is_terminal = -1;
    static std::string ok_string, fail_string;

    if (is_terminal < 0) {
        is_terminal = isatty(fileno(stdout));

        if (is_terminal) {
            ok_string = "\x1B[32m --- \033[0m ";
            fail_string = "\x1B[31m *** \033[0m ";
        } else {
            ok_string = " ---  ";
            fail_string = " ***  ";
        }
    }

    if (abs(eps) < limit) {
        hila::out0 << ok_string << message << " passed" << std::endl;
        return true;
    } else {
        hila::out0 << fail_string << message << " FAILED: eps " << eps << " limit " << limit
                   << std::endl;
        return false;
    }
}

//////////////////////////////////////////////////////////////////////////////////////
// hila::global variables in namespaces, used in onsites() and loop functions

namespace hc_globals {
hila::global<double> a;

// unqualified reference inside the namespace
#pragma hila loop_function
inline double times_a(double x) {
    return x * a();
}

namespace inner {
hila::global<double> b;
}

// partially qualified reference
#pragma hila loop_function
inline double get_b() {
    return inner::b();
}
} // namespace hc_globals

namespace {
hila::global<double> hc_anon_global;
}

hila::global<double> hc_top_global;

/**
 * @brief Test hila::global variables in namespaces
 * @details On GPUs globals are __constant__ device variables, whose names hilapp
 * generates from the namespaces of the declaration
 */
void test_globals() {

    // function-local using-directive, hilapp copies it to GPU kernels
    using namespace hc_globals;

    hc_globals::a = 1;
    hc_globals::inner::b = 10;
    hc_anon_global = 100;
    hc_top_global = 1000;

    Field<double> f;
    onsites (ALL) {
        f[X] = hc_globals::a() + times_a(1.0) + hc_globals::inner::b() + get_b() +
               hc_anon_global() + a() + hc_top_global();
    }
    // 1 + 1 + 10 + 10 + 100 + 1 + 1000
    report_pass("hila::global in namespaces", f.sum() / lattice.volume() - 1123, 1e-12);
}

//////////////////////////////////////////////////////////////////////////////////////
// Field of a hila type (template class with base_type and argument_type) declared in a
// namespace: hilapp generates specializations of Field methods for it, which must be
// placed outside the namespace

namespace hc_types {
template <typename T>
struct pt {
    using base_type = hila::arithmetic_type<T>;
    using argument_type = T;
    T x;
};

// Field<pt<double>> used inside the namespace, after the type
inline double neighbour_product_sum() {
    Field<pt<double>> p;
    onsites (ALL) p[X].x = X.x();
    double s = 0;
    onsites (ALL) s += p[X + e_x].x * p[X].x;
    return s;
}
} // namespace hc_types

void test_namespace_field_type() {
    // sum over x of x * ((x+1) mod L), times the number of x-rows
    int L = lattice.size(e_x);
    double expect = 0;
    for (int x = 0; x < L; x++)
        expect += x * ((x + 1) % L);
    expect *= lattice.volume() / L;
    report_pass("Field of a hila type in a namespace",
                (hc_types::neighbour_product_sum() - expect) / expect, 1e-12);
}

/**
 * @brief Test various functions on fields.
 * @details Test functions exp (on both real and complex field) and sin.
 *
 */
void test_functions() {

    Field<double> df = 0;
    report_pass("Field functions: real exp", exp(df).sum() - lattice.volume(), 1e-8);

    Field<Complex<double>> cf = 0;
    report_pass("Field functions: complex exp", abs(exp(cf).sum() - lattice.volume()), 1e-8);

    df[ALL] = sin(X.x() * 2 * M_PI / lattice.size(e_x));
    report_pass("Field functions: sin", df.sum(), 1e-8);
}


/////////////////////////////////////////////////////////////////////////////////////

/**
 * @brief Test reduction operations on fields
 * @details Test normal reduction `+=` and ReductionVector on fields with different types such as
 * real, complex, matrix and SU matrix.
 *
 */
void test_reductions() {


    // test reductions

    {
        Field<Complex<double>> f;
        f[ALL] = expi(2 * M_PI * X.coordinate(e_x) / lattice.size(e_x));

        Complex<double> sum = 0;
        onsites (ALL)
            sum += f[X];

        sum /= lattice.volume();
        report_pass("Complex reduction value " + hila::prettyprint(sum), abs(sum), 1e-4);

        ReductionVector<Complex<double>> rv(lattice.size(e_x));

        onsites (ALL) {
            rv[X.coordinate(e_x)] += f[X];
        }

        sum = 0;
        for (int i = 0; i < lattice.size(e_x); i++) {
            sum += expi(2 * M_PI * i / lattice.size(e_x)) -
                   rv[i] / (lattice.volume() / lattice.size(e_x));
        }
        report_pass("Complex ReductionVector, sum " + hila::prettyprint(sum), abs(sum), 1e-4);

        // do a combined reduction too
        sum = 0;
        rv = 0;
        onsites (ALL) {
            rv[X.x()] += f[X];
            rv[0] += 1;
            rv[1] += -0.01;

            sum += f[X];
        }

        sum /= lattice.volume();
        Complex<double> sum2 = 0;
        rv[0] -= lattice.volume();
        rv[1] += 0.01 * lattice.volume();

        for (int i = 0; i < lattice.size(e_x); i++) {
            sum2 += expi(2 * M_PI * i / lattice.size(e_x)) -
                    rv[i] / (lattice.volume() / lattice.size(e_x));
        }
        report_pass("Combined reductions, sum " + hila::prettyprint(sum) + ", sum2 " +
                        hila::prettyprint(sum2),
                    abs(sum) + abs(sum2), 1e-4);


        f[ALL] = 1;
        f[ODD] = -1;

        sum = 0;
        onsites (EVEN)
            sum += f[X];
        report_pass("Even site reduction", abs(sum - lattice.volume() / 2), 1e-2);

        sum = 0;
        onsites (ODD)
            sum += f[X];
        report_pass("Odd site reduction", abs(sum + lattice.volume() / 2), 1e-2);
    }

    {
        // reductionvector with long
        Field<int64_t> lf;
        lf[ALL] = X.x();

        ReductionVector<int64_t> rv(lattice.size(e_x));

        onsites (ALL) {
            rv[X.x()] += lf[X];
        }

        long s = 0;
        for (int x = 0; x < rv.size(); x++) {
            s += abs(rv[x] - x * (lattice.volume() / lattice.size(e_x)));
        }

        report_pass("ReductionVector<int64_t>, sum " + hila::prettyprint(s), s, 1e-15);

        int64_t psum = 0;
        onsites (ALL) {
            if (X.parity() == EVEN)
                psum += 1;
        }
        // If volume is odd there is 1 extra even site
        psum -= lattice.volume() / 2 + lattice.volume() % 2;

        report_pass("Reduction with parity", psum, 1e-15);
    }

    {
        // reductionvector with long
        Field<int64_t> lf;
        lf[ALL] = X.x();

        ReductionVector<int64_t> rv(lattice.size(e_x));

        onsites (ALL) {
            rv[X.x()] += lf[X];
        }

        long s = 0;
        for (int x = 0; x < rv.size(); x++) {
            s += abs(rv[x] - x * (lattice.volume() / lattice.size(e_x)));
        }

        report_pass("ReductionVector<int64_t>, sum " + hila::prettyprint(s), s, 1e-15);
    }

    {
        // Large ReductionVectors: on GPUs these do not fit as per-thread copies
        // (GPU_VECTOR_REDUCTION_MAX_MEMORY) and use atomic adds.  Size up to 2^20,
        // and with all sites in one element (maximal atomic contention)
        int64_t n = std::min<int64_t>(lattice.volume(), 1 << 20);
        for (int64_t size : {n, n / 3 + 1, (int64_t)1}) {
            ReductionVector<Complex<double>> rv(size);
            ReductionVector<int64_t> rc(size);
            onsites (ALL) {
                int64_t idx = SiteIndex(X.coordinates()).value % size;
                rv[idx] += Complex<double>(1, idx);
                rc[idx] += 1;
            }
            int64_t err = 0;
            for (int64_t i = 0; i < size; i++) {
                int64_t expect = lattice.volume() / size + (i < lattice.volume() % size ? 1 : 0);
                if (rc[i] != expect || rv[i] != Complex<double>(expect, expect * i))
                    err++;
            }
            report_pass("Large ReductionVector, size " + hila::prettyprint(size) +
                            ", wrong elements " + hila::prettyprint(err),
                        err, 1e-15);
        }
    }

    {

        constexpr int N = 5;

        Field<SU<N, double>> mf;
        mf = 1;
        // onsites(ALL) mf[X] = (mf[X] + mf[X])*0.5;

        ReductionVector<SU<N, double>> rmf(lattice.size(e_x));

        onsites (ALL) {
            rmf[X.x()] += mf[X];
        }

        double slice_volume = lattice.volume() / lattice.size(e_x);

        double diff = 0;
        for (int i = 0; i < lattice.size(e_x); i++) {
            diff += (rmf[i] - slice_volume).squarenorm();
        }


        report_pass("SU(" + std::to_string(N) + ") ReductionVector", diff, 1e-8);
    }

    {
        // reductions in loops with gathers.  With GPU_OVERLAP_COMM loops with
        // communication are split into interior and boundary site ranges, the
        // reduction must collect both
        Field<int64_t> lf;
        lf[ALL] = X.x();

        int64_t nx = lattice.size(e_x);
        int64_t slice_volume = lattice.volume() / nx;
        int64_t expect = slice_volume * nx * (nx - 1) / 2;

        double diff = 0, vdiff = 0;
        foralldir (d) {
            int64_t s = 0;
            Reduction<double> rd = 0;
            onsites (ALL) {
                s += lf[X + d];
                rd += lf[X - d];
            }
            diff += abs(s - expect) + abs(rd.value() - expect);

            ReductionVector<int64_t> rv(nx);
            onsites (ALL) {
                rv[X.x()] += lf[X + d];
            }
            for (int x = 0; x < nx; x++) {
                int64_t xs = (d == e_x) ? (x + 1) % nx : x;
                vdiff += abs(rv[x] - xs * slice_volume);
            }
        }

        // these should be actually exactly = 0 ...
        report_pass("Reduction with gathers", diff, 1e-16);
        report_pass("ReductionVector with gathers", vdiff, 1e-16);
    }
}


/**
 * @brief Test site access
 * @details Test simple site access by writing and reading to random field site index c.
 *
 */
void test_site_access() {

    Field<Complex<double>> f = 0;
    Complex<double> sum;

    CoordinateVector c;
    for (int i = 0; i < 3; i++) {
        foralldir (d)
            c[d] = hila::random() * lattice.size(d);
        hila::broadcast(c); // need to broadcast!

        f[c] = 4;   // write to location c
        sum = f[c]; // read back - does mpi comm
        report_pass("Setting and reading a value at " + hila::prettyprint(c.transpose()),
                    abs(sum - 4), 1e-10);
    }
}


/**
 * @brief Test min and max operations on fields
 * @details Test min and max operations on fields with different parities.
 *
 */
void test_minmax() {

    CoordinateVector c, loc;
    Field<double> n;

    for (Parity par : {ALL, EVEN, ODD}) {

        n[par] = hila::random();
        do {
            foralldir (d)
                c[d] = hila::random() * lattice.size(d);
        } while (!(par == ALL || c.parity() == par));
        hila::broadcast(c);
        n[c] = 2;

        if (par != ALL)
            n[opp_parity(par)] = 3;

        auto v = n.max(par, loc);
        report_pass("Maxloc parity " + hila::prettyprint(par) + " is " +
                        hila::prettyprint(loc.transpose()),
                    (c - loc).norm(), 1e-8);
        report_pass("Max parity " + hila::prettyprint(par) + " value " + hila::prettyprint(v),
                    v - 2, 1e-9);

        do {
            foralldir (d)
                c[d] = hila::random() * lattice.size(d);
        } while (!(par == ALL || c.parity() == par));
        hila::broadcast(c);
        n[c] = -1;

        if (par != ALL)
            n[opp_parity(par)] = -3;

        v = n.min(par, loc);
        report_pass("Minloc parity " + hila::prettyprint(par) + " is " +
                        hila::prettyprint(loc.transpose()),
                    (c - loc).norm(), 1e-8);
        report_pass("Min parity " + hila::prettyprint(par) + " value " + hila::prettyprint(v),
                    v + 1, 1e-9);
    }
}

/**
 * @brief Test Gaussian random field generation
 * @details Generate a Gaussian random field and check its average and width^2.
 *
 */
void test_random() {

    constexpr int n_loops = 100;

    Field<double> f;

    double fsum = 0, fsqr = 0;
    for (int i = 0; i < n_loops; i++) {
        f.gaussian_random();
        double s = 0, s2 = 0;
        onsites (ALL) {
            s += f[X];
            s2 += sqr(f[X]);
        }
        fsum += s / lattice.volume();
        fsqr += s2 / lattice.volume();
    }

    fsum /= n_loops;
    fsqr /= n_loops;

    report_pass("Gaussian random average (6 sigma limit) " + hila::prettyprint(fsum), abs(fsum),
                6 / sqrt(((double)n_loops) * lattice.volume()));

    report_pass("Gaussian random width^2 " + hila::prettyprint(fsqr), fsqr - 1,
                6 / sqrt(((double)n_loops) * lattice.volume()));
}


/**
 * @brief Test setting elements and selecting them
 * @details Set elements in a field at random coordinates and then select them using SiteSelect
 * and SiteValueSelect.
 */
void test_set_elements_and_select() {

    Field<Complex<double>> f = 0;
    CoordinateVector c;

    std::vector<CoordinateVector> cvec;
    std::vector<Complex<double>> vals;


    if_rank0 () {
        int k = 1;
        for (int i = 0; i <= 50; i++) {
            foralldir (d)
                c[d] = hila::random() * lattice.size(d);
            bool found = false;

            // don't overwrite previous loc
            for (auto &r : cvec)
                if (r == c)
                    found = true;
            if (!found) {
                cvec.push_back(c);
                vals.push_back(Complex<double>(k, k));
                k++;
            }
        }
    }

    hila::broadcast(vals);
    hila::broadcast(cvec);

    f.set_elements(vals, cvec);

    vals = f.get_elements(cvec, true);

    Complex<double> sum = 0;
    for (int i = 0; i < vals.size(); i++) {
        sum += vals[i] - Complex<double>(i + 1, i + 1);
    }

    report_pass("Field set_elements and get_elements with " + hila::prettyprint(vals.size()) +
                    " coordinates",
                abs(sum), 1e-8);

    // use the same vector for siteselect

    SiteSelect s;
    SiteValueSelect<Complex<double>> sv;

    onsites (ALL) {
        if (squarenorm(f[X]) >= 1) {
            s.select(X);
            sv.select(X, f[X]);
        }
    }

    report_pass("SiteSelect size " + hila::prettyprint(s.size()), s.size() - cvec.size(), 1e-3);
    report_pass("SiteValueSelect size " + hila::prettyprint(sv.size()), sv.size() - cvec.size(),
                1e-3);

    int ok = 1;

    for (auto &c : cvec) {
        bool found = false;
        for (int i = 0; !found && i < s.size(); i++) {
            if (s.coordinates(i) == c)
                found = true;
        }
        if (!found)
            ok = 0;
    }

    report_pass("SiteSelect content", 1 - ok, 1e-6);

    ok = 1;
    for (int k = 0; k < cvec.size(); k++) {

        bool found = false;
        for (int i = 0; !found && i < sv.size(); i++) {
            if (sv.coordinates(i) == cvec[k] && sv.value(i) == vals[k])
                found = true;
        }
        if (!found)
            ok = 0;
    }

    report_pass("SiteValueSelect content", 1 - ok, 1e-6);


    onsites (ALL) {}
}

/**
 * @brief Shifts
 */

void test_shift() {

#if NDIM > 1

    Field<CoordinateVector> cf;

    onsites (ALL) {
        cf[X] = X.coordinates();
    }

    int64_t sumvx = 0, sumvxy = 0;
    onsites (ALL) {
        sumvx += (cf[X + 3 * e_x] - cf[X]).mod(lattice.size()).norm_L1() - 3;
        sumvxy += (cf[X + e_x] - cf[X - 2 * e_y]).mod(lattice.size()).norm_L1() - 3;
    }

    report_pass("Shift fields", abs(sumvx) + abs(sumvxy), 1e-6);

#endif
}


/**
 * @brief Test subvolume operations
 *
 */
/**
 * @brief Test boundary conditions, Field<T, BC>
 * @details Neighbour access f[X+d] across the boundary to all directions, for several element
 * types and b.c.s, with a periodic field read in the same loop.  Constant directions and
 * loop-local directions use different generated code, test both.
 */
template <typename T, typename B>
double bc_neighbour_error(const T &unit) {

    CoordinateVector mult;
    foralldir (d)
        mult[d] = 1 + 13 * (int)d;

    Field<T, B> f, g;
    Field<T, hila::periodic> p;
    f[ALL] = (1.0 + X.coordinates().dot(mult)) * unit;
    p[ALL] = f[X];

    double err = 0;
    for (Direction d = e_x; d < NDIRS; ++d) {
        g[ALL] = f[X + d] + p[X + d];

        Direction ad = abs(d);
        CoordinateVector dv = 0;
        dv[ad] = is_up_dir(d) ? 1 : -1;
        int L = lattice.size(ad);
        bool ap = (B::kind(d) == hila::bc::ANTIPERIODIC);

        onsites (ALL) {
            CoordinateVector c = X.coordinates() + dv;
            double sign = 1;
            if (c[ad] < 0 || c[ad] >= L) {
                c[ad] = (c[ad] + L) % L;
                if (ap)
                    sign = -1;
            }
            // f with b.c. B, p periodic
            err += squarenorm(g[X] - (sign + 1) * (1.0 + c.dot(mult)) * unit);
        }
    }

    // loop-local direction: the sum of the neighbours to all directions
    Field<T> sum, expect;
    sum[ALL] = 0;
    onsites (ALL) {
        for (Direction d = e_x; d < NDIRS; ++d)
            sum[X] += f[X + d];
    }
    expect[ALL] = 0;
    for (Direction d = e_x; d < NDIRS; ++d) {
        Direction ad = abs(d);
        CoordinateVector dv = 0;
        dv[ad] = is_up_dir(d) ? 1 : -1;
        int L = lattice.size(ad);
        bool ap = (B::kind(d) == hila::bc::ANTIPERIODIC);
        onsites (ALL) {
            CoordinateVector c = X.coordinates() + dv;
            double sign = 1;
            if (c[ad] < 0 || c[ad] >= L) {
                c[ad] = (c[ad] + L) % L;
                if (ap)
                    sign = -1;
            }
            expect[X] += sign * (1.0 + c.dot(mult)) * unit;
        }
    }
    onsites (ALL)
        err += squarenorm(sum[X] - expect[X]);

    return err / lattice.volume();
}

/**
 * @brief Neighbour access of a Field selected with a loop-local index, F[mu][X+d] with mu
 * defined inside the site loop, with b.c. B.  Compared with the same accesses with a loop
 * extern index.  Constant, loop-local and index-dependent directions use different code.
 */
#if !defined(VECTORIZED)
template <typename B>
double bc_loop_local_index_error() {

    Field<double, B> F[NDIM];
    foralldir (mu) {
        F[mu][ALL] = 1.0 + 1000 * (int)mu;
        foralldir (d)
            F[mu][ALL] += (1 + 13 * (int)d) * X.coordinate(d);
    }

    // reference: the index mu is loop extern
    Field<double> ref_x = 0, ref_c = 0, ref_mu = 0, ref_d = 0;
    foralldir (mu) {
        ref_x[ALL] += F[mu][X];
        ref_c[ALL] += F[mu][X + e_x] + F[mu][X - e_x];
        ref_mu[ALL] += F[mu][X + mu] - F[mu][X - mu];
        for (Direction d = e_x; d < NDIRS; ++d)
            ref_d[ALL] += (int)mu * F[mu][X + d];
    }

    Field<double> s_x, s_c, s_mu, s_d;
    onsites (ALL) {
        double a = 0, b = 0, c = 0, e = 0;
        foralldir (mu) {
            a += F[mu][X];
            b += F[mu][X + e_x] + F[mu][X - e_x];
            c += F[mu][X + mu] - F[mu][X - mu];
            for (Direction d = e_x; d < NDIRS; ++d)
                e += (int)mu * F[mu][X + d];
        }
        s_x[X] = a;
        s_c[X] = b;
        s_mu[X] = c;
        s_d[X] = e;
    }

    return ((s_x - ref_x).squarenorm() + (s_c - ref_c).squarenorm() +
            (s_mu - ref_mu).squarenorm() + (s_d - ref_d).squarenorm()) /
           lattice.volume();
}
#endif

/**
 * @brief Fields selected with a loop local index, U[mu][X + nu] with mu, nu defined inside the site
 * loop, and gathers which depend on variables defined outside the loop (conditional gathers, see
 * the hilapp documentation). Compared with the same computations with loop extern indices.
 */
void test_loop_local_index() {

    Field<double> F[NDIM], G[NDIM];
    foralldir (mu)
        onsites (ALL)
            F[mu][X] = hila::random();

#if !defined(VECTORIZED)
    // hilapp supports a loop local Field index only in non-vectorized targets
    {
        // plaquette-like: only the (field, direction) pairs used are gathered
        Field<double> s = 0, r = 0;
        onsites (ALL) {
            foralldir (mu)
                foralldir (nu)
                    if (mu < nu)
                        s[X] += F[mu][X] * F[nu][X + mu] - F[nu][X] * F[mu][X + nu];
        }
        foralldir (mu)
            foralldir (nu)
                if (mu < nu)
                    r[ALL] = r[X] + F[mu][X] * F[nu][X + mu] - F[nu][X] * F[mu][X + nu];
        report_pass("Loop local index, U[mu][X + nu] with mu < nu",
                    (s - r).squarenorm() / lattice.volume(), 1e-20);
    }

    {
        // gathers conditional on d1 defined outside the loop: F[d2] is not gathered in direction
        // d1 for d2 == d1. The fields change between the loops, a halo left from an earlier
        // gather would be stale
        Field<double> s = 0, r = 0;
        foralldir (mu)
            G[mu] = F[mu];
        foralldir (d1) {
            onsites (ALL) {
                foralldir (d2)
                    if (d2 != d1)
                        s[X] += F[d2][X + d1];
            }
            foralldir (mu)
                F[mu][ALL] = F[mu][X] + 1;
        }
        foralldir (d1) {
            foralldir (d2)
                if (d2 != d1)
                    r[ALL] = r[X] + G[d2][X + d1];
            foralldir (mu)
                G[mu][ALL] = G[mu][X] + 1;
        }
        report_pass("Loop local index, gathers conditional on a loop extern direction",
                    (s - r).squarenorm() / lattice.volume(), 1e-20);
    }

#if NDIM > 1
    {
        // range based for over a list of directions, next to a loop whose bound is known only
        // at run time (not related to the field indices)
        const int n = lattice.size(e_x) / 2;
        Field<double> s = 0, r = 0;
        onsites (ALL) {
            double t = 0;
            for (int i = 0; i < n; i++)
                t += i;
            for (Direction d : {e_x, e_y})
                s[X] += t * F[d][X - d];
        }
        const double t = 0.5 * n * (n - 1);
        r[ALL] = t * (F[e_x][X - e_x] + F[e_y][X - e_y]);
        report_pass("Loop local index, range based for over {e_x, e_y}",
                    (s - r).squarenorm() / lattice.volume(), 1e-20);
    }
#endif
#endif // !VECTORIZED

    {
        // gathers conditional on variables defined outside the loop, without a loop local index
        Field<double> f, g, s = 0, r = 0;
        onsites (ALL) {
            f[X] = hila::random();
            g[X] = hila::random();
        }
        Field<double> f2 = f, g2 = g;
        for (int iter = 0; iter < 2; iter++) {
            const bool odd = (iter == 1);
            foralldir (d1) {
                onsites (ALL) {
                    if (d1 != e_x)
                        s[X] += f[X + e_x];
                    if (odd)
                        s[X] += g[X - d1];
                }
                f[ALL] = f[X] + 1;
                g[ALL] = g[X] + 1;
            }
            foralldir (d1) {
                if (d1 != e_x)
                    r[ALL] = r[X] + f2[X + e_x];
                if (odd)
                    r[ALL] = r[X] + g2[X - d1];
                f2[ALL] = f2[X] + 1;
                g2[ALL] = g2[X] + 1;
            }
        }
        report_pass("Gathers conditional on loop extern variables, no loop local index",
                    (s - r).squarenorm() / lattice.volume(), 1e-20);
    }
}

void test_boundary_conditions() {

    static_assert(std::is_same<Field<double>, Field<double, hila::periodic>>::value,
                  "default b.c. should be periodic");

    // element types can carry a default b.c.
    struct ap_type {
        using default_boundary_condition = hila::antiperiodic<e_x>;
    };
    static_assert(
        std::is_same<hila::default_boundary_condition_t<ap_type>, hila::antiperiodic<e_x>>::value,
        "T::default_boundary_condition not found");

    report_pass("Periodic b.c., double", bc_neighbour_error<double, hila::periodic>(1.0), 1e-20);
#if !defined(VECTORIZED)
    // hilapp supports a loop-local Field index only in non-vectorized targets
    report_pass("Periodic b.c., loop-local Field index F[mu][X+d]",
                bc_loop_local_index_error<hila::periodic>(), 1e-20);
#endif

#ifdef HC_TEST_ANTIPERIODIC

#if NDIM > 2
    using ap_xz = hila::antiperiodic<e_x, e_z>;
#else
    using ap_xz = hila::antiperiodic<e_x>;
#endif
    static_assert(ap_xz::kind(e_x) == hila::bc::ANTIPERIODIC &&
                      ap_xz::kind(e_x_down) == hila::bc::ANTIPERIODIC,
                  "antiperiodic kind error");

    // results of Field operations
    {
        Field<double, ap_xz> fa;
        Field<double> fp;
        static_assert(std::is_same<decltype(fa + fp), Field<double, ap_xz>>::value &&
                          std::is_same<decltype(2.0 * fa), Field<double, ap_xz>>::value &&
                          std::is_same<decltype(fp - 1.0), Field<double>>::value &&
                          std::is_same<decltype(exp(fa)), Field<double, ap_xz>>::value,
                      "b.c. of Field operation results");
        static_assert(!std::is_convertible<Field<double, ap_xz>, Field<double>>::value,
                      "conversion between b.c.s must be explicit");

        fa[ALL] = X.coordinate(e_x);
        Field<double> fc(fa); // explicit conversion copies the values
        fp = fa;              // so does assignment
        report_pass("Field<T, BC> conversion and assignment", (fc == fa && fp == fa) ? 0 : 1,
                    1e-10);
    }

    report_pass("Antiperiodic b.c. " + ap_xz::name() + ", double",
                bc_neighbour_error<double, ap_xz>(1.0), 1e-20);
    report_pass("Antiperiodic b.c. " + ap_xz::name() + ", Complex<double>",
                bc_neighbour_error<Complex<double>, ap_xz>(Complex<double>(1, 2)), 1e-20);
    report_pass("Antiperiodic b.c. " + ap_xz::name() + ", loop-local Field index F[mu][X+d]",
                bc_loop_local_index_error<ap_xz>(), 1e-20);

#if NDIM > 1
    // default b.c. of Vector<5,double> is set at the top of this file
    {
        using V5 = Vector<5, double>;
        static_assert(std::is_same<Field<V5>, Field<V5, hila::antiperiodic<e_y>>>::value,
                      "default_boundary_condition specialization not used");
        V5 unit;
        for (int i = 0; i < 5; i++)
            unit[i] = i + 1;
        report_pass("Default b.c. of the element type, antiperiodic(y), Vector<5,double>",
                    bc_neighbour_error<V5, hila::default_boundary_condition_t<V5>>(unit), 1e-20);
    }
#endif

    // shift by the lattice size: -f to antiperiodic directions, f to periodic
    {
        Field<double, ap_xz> f;
        f[ALL] = 1.0 + X.coordinate(e_x) + 3 * X.coordinate(e_y);
        double err = 0;
        foralldir (d) {
            CoordinateVector v = 0;
            v[d] = lattice.size(d);
            auto s = f.shift(v);
            double sign = (ap_xz::kind(d) == hila::bc::ANTIPERIODIC) ? -1 : 1;
            onsites (ALL)
                err += squarenorm(s[X] - sign * f[X]);
        }
        report_pass("shift() across antiperiodic boundary", err, 1e-20);
    }
#endif
}

void test_subvolumes() {

    bool ok = true;
    for (int i = 0; i < 20; i++) {
        CoordinateVector c;
        foralldir (d)
            c[d] = hila::random() * lattice.size(d);
        auto si = SiteIndex(c);
        if (si.coordinates() != c)
            ok = false;
    }


    report_pass("SiteIndex", ok == false, 1e-2);


    Field<SiteIndex> f;
    f[ALL] = SiteIndex(X.coordinates());

    CoordinateVector c;
    c.fill(-1);
    size_t vol = lattice.volume();
    foralldir (d)
        if (d < NDIM - 1) {
            c[d] = hila::random() * lattice.size(d);
            hila::broadcast(c);

            auto slice = f.get_slice(c);

            vol /= lattice.size(d);
            if_rank0 () {

                report_pass(hila::prettyprint(NDIM - (int)d - 1) + "-dimensional slice size " +
                                hila::prettyprint(vol),
                            slice.size() - vol, 1e-3);


                bool pass = true;

                CoordinateVector mycoord = 0;
                foralldir (d2) {
                    if (c[d2] >= 0)
                        mycoord[d2] = c[d2];
                }
                foralldir (d2) {
                    if (c[d2] < 0) {
                        mycoord[d2] = -1;
                        break;
                    }
                }

                for (auto s : slice) {

                    // get the coordinate which should be here
                    bool add = true;
                    foralldir (d2) {
                        if (add && c[d2] < 0) {
                            mycoord[d2]++;
                            if (mycoord[d2] < lattice.size(d2)) {
                                add = false;
                            } else {
                                mycoord[d2] = 0;
                            }
                        }
                    }

                    if (pass && mycoord != s.coordinates()) {
                        hila::out0 << "Slice coord error, should be "
                                   << hila::prettyprint(mycoord.transpose()) << " is "
                                   << hila::prettyprint(s.coordinates().transpose()) << " slice is "
                                   << hila::prettyprint(c.transpose()) << '\n';
                        pass = false;
                        break;
                    }
                }

                report_pass("slice content", pass == false, 1e-2);
            }
        }
}

/**
 * @brief Test Field projections
 * @details Compare get_projection() and write_projection_binary() with a reference
 * computed with ReductionVector, for all sets of projected directions, for the
 * full lattice and for a subvolume.
 */
void test_projection() {

    Field<Complex<double>> f;
    f.gaussian_random();

    // subvolume corners
    CoordinateVector smin, smax;
    foralldir (d) {
        smin[d] = hila::random() * lattice.size(d) / 2;
        smax[d] = smin[d] + 1 + hila::random() * (lattice.size(d) - smin[d] - 1);
    }
    hila::broadcast2(smin, smax);

    double maxerr_bin = 0;

    for (int mask = 1; mask < (1 << NDIM); mask++) {
        std::vector<Direction> dirs;
        std::string dirname;
        foralldir (d) {
            if (mask & (1 << d)) {
                dirs.push_back(d);
                dirname += hila::prettyprint(d) + ' ';
            }
        }

        double maxerr = 0;
        for (int sub = 0; sub < 2; sub++) {
            CoordinateVector cmin = 0, cmax = lattice.size();
            cmax.asArray() -= 1;
            if (sub) {
                cmin = smin;
                cmax = smax;
            }

            // Reference: checksums over all sites, which need no memory proportional to the
            // projection size (lattice may be large):
            //   total sum, and sum with a phase exp(i a idx) depending on the projection index.
            // Errors are relative to the sum of |f|.
            CoordinateVector stride = 0;
            int64_t n = 1;
            foralldir (d) {
                if (!(mask & (1 << d))) {
                    stride[d] = n;
                    n *= cmax[d] - cmin[d] + 1;
                }
            }
            constexpr double phase_a = 0.7310585786300049;
            Reduction<Complex<double>> ref_sum = 0, ref_phase = 0;
            Reduction<double> ref_abs = 0;
            ref_sum.delayed();
            ref_phase.delayed();
            ref_abs.delayed();
            onsites (ALL) {
                CoordinateVector c = X.coordinates();
                bool inside = true;
                int64_t idx = 0;
                foralldir (d) {
                    if (c[d] < cmin[d] || c[d] > cmax[d])
                        inside = false;
                    idx += (c[d] - cmin[d]) * stride[d];
                }
                if (inside) {
                    ref_sum += f[X];
                    ref_phase += f[X] * expi(phase_a * idx);
                    ref_abs += abs(f[X]);
                }
            }
            ref_sum.reduce();
            ref_phase.reduce();
            ref_abs.reduce();

            auto p = f.get_projection(dirs, cmin, cmax);
            // the result must be the same in every evaluation (no atomics on GPUs)
            auto p2 = f.get_projection(dirs, cmin, cmax);

            if_rank0 () {
                if (p.size() != n || p2 != p) {
                    maxerr = 1;
                } else {
                    Complex<double> psum = 0, pphase = 0;
                    for (int64_t i = 0; i < n; i++) {
                        psum += p[i];
                        pphase += p[i] * expi(phase_a * i);
                    }
                    double norm = 1 + ref_abs.value();
                    maxerr = std::max(maxerr, abs(psum - ref_sum.value()) / norm);
                    maxerr = std::max(maxerr, abs(pphase - ref_phase.value()) / norm);
                }
            }

            // binary writer, read back on rank 0
            if (sub == 1 && mask == (1 << (NDIM - 1))) {
                std::string fname = "projection_test.dat";
                f.write_projection_binary(fname, dirs, cmin, cmax);
                if_rank0 () {
                    std::ifstream in(fname, std::ios::binary);
                    std::vector<Complex<double>> b(n);
                    in.read((char *)b.data(), n * sizeof(Complex<double>));
                    if (!in || in.peek() != EOF || p.size() != n) {
                        maxerr_bin = 1;
                    } else {
                        // compare with get_projection, checked above
                        for (int64_t i = 0; i < n; i++)
                            maxerr_bin = std::max(maxerr_bin, abs(b[i] - p[i]));
                    }
                    in.close();
                    std::remove(fname.c_str());
                }
            }
        }

        hila::broadcast(maxerr);
        report_pass("Projection over " + dirname, maxerr, 1e-10);
    }

    hila::broadcast(maxerr_bin);
    report_pass("write_projection_binary", maxerr_bin, 1e-10);
}

/**
 * @brief Test FFT
 * @details Test forward and inverse FFT on fields.
 *
 */


void test_fft() {


    {
        Field<Complex<double>> f, p, p2;

        // Start with unit field
        f = 1;

        // After one FFT the field is 0 except at coord 0
        p2 = 0;

        p2[CoordinateVector(0)] = lattice.volume();

        FFT_field(f, p);

        double eps = squarenorm_relative(p, p2);

        report_pass("FFT Complex<double> constant field", eps, 1e-13 * sqrt(lattice.volume()));

        //-----------------------------------------------------------------
        // After two applications the field should be back to a constant * volume

        FFT_field(p, f, fft_direction::back);

        double sum = 0;
        double tnorm = 0;
        onsites (ALL) {
            sum += (f[X] - lattice.volume()).squarenorm();
            tnorm += f[X].squarenorm();
        }

        eps = fabs(sum / tnorm);

        report_pass("FFT Complex<double> inverse transform", eps, 1e-10);
    }

    {
        Field<Complex<float>> f, p, p2;

        // Start with unit field
        f = 1;

        // After one FFT the field is 0 except at coord 0
        p2 = 0;

        p2[CoordinateVector(0)] = lattice.volume();

        FFT_field(f, p);

        double eps = squarenorm_relative(p, p2);

        // float rounding is larger for lattice sizes with large prime factors (e.g. 122 = 2*61)
        report_pass("FFT Complex<float> constant field", eps, 5e-6 * sqrt(lattice.volume()));

        //-----------------------------------------------------------------
        // After two applications the field should be back to a constant * volume

        FFT_field(p, f, fft_direction::back);

        double sum = 0;
        double tnorm = 0;
        onsites (ALL) {
            sum += (f[X] - lattice.volume()).squarenorm();
            tnorm += f[X].squarenorm();
        }

        eps = fabs(sum / tnorm);

        report_pass("FFT Complex<float> inverse transform", eps, 1e-10);
    }


    //-----------------------------------------------------------------

    {

        Field<Complex<double>> f, p, p2;
        double eps;

        for (int iter = 0; iter < 5; iter++) {
            Vector<NDIM, double> kv;
            CoordinateVector kx;
            foralldir (d) {
                kx[d] = hila::broadcast(hila::random()) * lattice.size(d);
            }

            kv = kx.convert_to_k();


            onsites (ALL) {
                double d = kv.dot(X.coordinates());
                f[X] = expi(d);
            }

            FFT_field(f, p);

            p2 = 0;
            p2[kx] = lattice.volume();

            eps = squarenorm_relative(p, p2);

            report_pass("FFT of wave vector " + hila::prettyprint(kx.transpose()), eps,
                        1e-13 * sqrt(lattice.volume()));
        }

        //-----------------------------------------------------------------

        {
            Field<double> r;
            onsites (ALL)
                r[X] = hila::gaussrand();

            f = r.FFT_real_to_complex();
            p = f.FFT(fft_direction::back) / lattice.volume();
            eps = squarenorm_relative(r, p);

            report_pass("FFT real to complex", eps, 1e-13 * sqrt(lattice.volume()));

            bool is_odd = false;
            foralldir (d)
                is_odd |= (lattice.size(d) % 2 > 0);
            if (!is_odd) {
                auto r2 = f.FFT_complex_to_real(fft_direction::back) / lattice.volume();
                eps = squarenorm_relative(r, r2);

                report_pass("FFT complex to real", eps, 1e-13 * sqrt(lattice.volume()));
            } else {
                hila::out0 << " ...  Skipping FFT complex to real because lattice size is odd\n";
            }
        }

        //-----------------------------------------------------------------
        // Check fft norm


        onsites (ALL) {
            p[X] = hila::random() * exp(-X.coordinates().convert_to_k().squarenorm());
        }
        double np = p.squarenorm();

        bool is_odd = false;
        foralldir (d)
            is_odd |= (lattice.size(d) % 2 > 0);
        if (!is_odd) {
            f = p.FFT(fft_direction::back) / sqrt(lattice.volume());

            double nf = f.squarenorm();
            report_pass("Norm of field = " + hila::prettyprint(nf) +
                            " and FFT = " + hila::prettyprint(np),
                        (nf - np) / nf, 1e-10);
        } else {
            hila::out0 << " ...  Skipping FFT norm check because lattice size is odd\n";
        }


        hila::k_binning b;
        b.k_max(M_PI * sqrt(1.0 * NDIM));

        auto bf = b.bin_k_field(p.conj() * p);

        double s = 0;
        for (auto b : bf) {
            s += abs(b);
        }
        hila::broadcast(s);

        report_pass("Norm of binned FFT = " + hila::prettyprint(s), (s - np) / np, 1e-10);
    }
}

/**
 * @brief Test real Fourier transform FFT_real
 * @details Compare with the complex FFT: element values to one direction, binned power
 * and cross spectra, Parseval, inverse transform, float and multi-component fields.
 */
void test_fft_real() {

    // relative difference of two binned spectra
    auto rel_diff = [](const std::vector<double> &a, const std::vector<double> &b) {
        double d = 0, n = 0;
        for (int i = 0; i < a.size(); i++) {
            d += fabs(a[i] - b[i]);
            n += fabs(b[i]);
        }
        return hila::broadcast(d / n);
    };

    Field<double> r, g;
    onsites (ALL) {
        r[X] = hila::gaussrand();
        g[X] = 0.5 * r[X] + hila::gaussrand();
    }
    double rnorm = r.squarenorm();

    // transform to one direction at a time, compare elementwise with the complex transform:
    // h(k) = sqrt(2) Re F(k) for 0 < k < L/2,  h(L-k) = sqrt(2) Im F(k) = -sqrt(2) Im F(L-k)
    foralldir (d) {
        CoordinateVector dirs;
        dirs.fill(false);
        dirs[d] = true;

        Field<Complex<double>> F;
        onsites (ALL)
            F[X] = Complex<double>(r[X], 0);
        F = F.FFT(dirs);

        Field<double> h = r.FFT_real(dirs);
        int L = lattice.size(d);
        double eps = 0;
        onsites (ALL) {
            int k = X.coordinate(d);
            double expect;
            if (k == 0 || 2 * k == L)
                expect = F[X].real();
            else if (2 * k < L)
                expect = M_SQRT2 * F[X].real();
            else
                expect = -M_SQRT2 * F[X].imag();
            eps += squarenorm(h[X] - expect);
        }
        report_pass("FFT_real to direction " + hila::prettyprint(d) + " vs. complex FFT",
                    eps / rnorm, 1e-26 * L);
    }

    Field<double> hr = r.FFT_real();
    Field<double> hg = g.FFT_real();

    {
        // all directions at once vs. one direction at a time
        Field<double> hs = r;
        foralldir (d) {
            CoordinateVector dirs;
            dirs.fill(false);
            dirs[d] = true;
            hs = hs.FFT_real(dirs);
        }
        report_pass("FFT_real all directions vs. one at a time",
                    squarenorm_relative(hr, hs) / hr.squarenorm(), 1e-26);
    }

    // Parseval
    report_pass("FFT_real Parseval", fabs(hr.squarenorm() / lattice.volume() - rnorm) / rnorm,
                1e-12);

    // inverse
    Field<double> r2 = hr.FFT_real(fft_direction::back) / lattice.volume();
    report_pass("FFT_real inverse transform", squarenorm_relative(r, r2) / rnorm, 1e-26);

    // binned power and cross spectra vs complex FFT
    {
        auto Fr = r.FFT_real_to_complex();
        auto Fg = g.FFT_real_to_complex();

        hila::k_binning b;
        b.k_max(M_PI * sqrt(1.0 * NDIM));

        report_pass("FFT_real binned power spectrum",
                    rel_diff(b.bin_k_field_squarenorm(hr), b.bin_k_field_squarenorm(Fr)), 1e-12);

        Field<double> prod_real = hr * hg;
        Field<double> prod_cmplx;
        onsites (ALL)
            prod_cmplx[X] = (Fr[X].conj() * Fg[X]).real();

        report_pass("FFT_real binned cross spectrum",
                    rel_diff(b.bin_k_field(prod_real), b.bin_k_field(prod_cmplx)), 1e-12);

        // spectraldensity() uses FFT_real for real fields
        Field<Complex<double>> rc;
        onsites (ALL)
            rc[X] = Complex<double>(r[X], 0);
        report_pass("spectraldensity of real field",
                    rel_diff(b.spectraldensity(r), b.spectraldensity(rc)), 1e-12);
    }

    // multi-component field: each component transformed separately
    {
        Field<Vector<2, double>> v;
        onsites (ALL) {
            v[X].e(0) = r[X];
            v[X].e(1) = g[X];
        }
        auto hv = v.FFT_real();
        double eps = 0;
        onsites (ALL) {
            eps += squarenorm(hv[X].e(0) - hr[X]) + squarenorm(hv[X].e(1) - hg[X]);
        }
        report_pass("FFT_real Vector<2,double>", eps / hr.squarenorm(), 1e-26);
    }

    // float
    {
        Field<float> rf;
        onsites (ALL)
            rf[X] = r[X];
        Field<float> hf = rf.FFT_real();
        double eps = 0;
        onsites (ALL)
            eps += squarenorm(hf[X] - hr[X]);
        report_pass("FFT_real float vs double", eps / hr.squarenorm(), 1e-11);

        Field<float> rf2 = hf.FFT_real(fft_direction::back) / lattice.volume();
        report_pass("FFT_real float inverse", squarenorm_relative(rf, rf2) / rnorm, 1e-11);
    }

}

/**
 * @brief Test spectral density
 * @details Test spectral density extraction from field.
 *
 */
void test_spectraldensity() {


    // test spectral density for single waves

    Field<Complex<double>> f, p;

    hila::k_binning b;
    b.k_max(M_PI * sqrt(1.0 * NDIM));
    b.bins(b.bins() - 1); // reduce the number of default bins by 1
    b.k_round();

    // test std binning first

    for (int iter = 0; iter < 3; iter++) {
        Vector<NDIM, double> kv;
        CoordinateVector kx;
        foralldir (d) {
            kx[d] = hila::broadcast(hila::random()) * lattice.size(d);
        }
        kv = kx.convert_to_k();
        auto absk = kv.norm();

        // test first std. binning (normally )
        f = 0;
        f[kx] = 1;

        auto fb = b.bin_k_field(f);

        double sum = 0;
        for (int i = 0; i < b.bins(); i++) {
            if (b.bin_min(i) <= absk && b.bin_max(i) > absk) {
                // should be one hit here
                sum += squarenorm(fb[i] - 1);
            } else {
                sum += squarenorm(fb[i]);
            }
        }

        report_pass("Binning test at vector " + hila::prettyprint(kx.transpose()), sum, 1e-10);

        // then test the spectral density extraction
        // set single wave
        onsites (ALL) {
            double d = kv.dot(X.coordinates());
            f[X] = expi(d);
        }

        auto fsd = b.spectraldensity(f);

        sum = 0;
        for (int i = 0; i < b.bins(); i++) {
            if (b.bin_min(i) <= absk && b.bin_max(i) > absk) {
                // should be one hit here
                sum += fabs(fsd[i] / pow(lattice.volume(), 2) - 1);
            } else {
                sum += fabs(fsd[i]);
            }
        }

        report_pass("Spectral density test with above vector ", sum, 1e-10);
    }
}

/**
 * @brief Test cross spectrum
 * @details Compare k_binning::cross_spectrum with Re(F^* G) binned from complex FFTs,
 * for real, complex and Vector fields
 */
void test_cross_spectrum() {

    auto rel_diff = [](const std::vector<double> &a, const std::vector<double> &b) {
        double d = 0, n = 0;
        for (int i = 0; i < a.size(); i++) {
            d += fabs(a[i] - b[i]);
            n += fabs(b[i]);
        }
        return hila::broadcast(d / n);
    };

    hila::k_binning b;
    b.k_max(M_PI * sqrt(1.0 * NDIM));

    // real fields, correlated
    Field<double> r, s;
    onsites (ALL) {
        r[X] = hila::gaussrand();
        s[X] = 0.5 * r[X] + hila::gaussrand();
    }

    // reference: Re(F^* G) from complex FFTs
    auto Fr = r.FFT_real_to_complex();
    auto Fs = s.FFT_real_to_complex();
    Field<double> ref;
    onsites (ALL)
        ref[X] = (Fr[X].conj() * Fs[X]).real();

    report_pass("cross_spectrum of real fields",
                rel_diff(b.cross_spectrum(r, s), b.bin_k_field(ref)), 1e-12);

    report_pass("cross_spectrum(f,f) == spectraldensity(f)",
                rel_diff(b.cross_spectrum(r, r), b.spectraldensity(r)), 1e-12);

    // complex fields
    Field<Complex<double>> cr, cs;
    onsites (ALL) {
        cr[X] = Complex<double>(hila::gaussrand(), hila::gaussrand());
        cs[X] = 0.5 * cr[X] + Complex<double>(hila::gaussrand(), hila::gaussrand());
    }
    auto Fcr = cr.FFT();
    auto Fcs = cs.FFT();
    onsites (ALL)
        ref[X] = (Fcr[X].conj() * Fcs[X]).real();

    report_pass("cross_spectrum of complex fields",
                rel_diff(b.cross_spectrum(cr, cs), b.bin_k_field(ref)), 1e-12);

    // Vector field: sum over components
    Field<Vector<2, double>> v, w;
    onsites (ALL) {
        v[X].e(0) = r[X];
        v[X].e(1) = s[X];
        w[X].e(0) = s[X];
        w[X].e(1) = 2 * r[X];
    }
    auto c_vw = b.cross_spectrum(v, w);
    auto c_rs = b.cross_spectrum(r, s);
    auto c_sr = b.cross_spectrum(s, r);
    std::vector<double> c_sum(c_rs.size());
    for (int i = 0; i < c_sum.size(); i++)
        c_sum[i] = c_rs[i] + 2 * c_sr[i];

    report_pass("cross_spectrum of Vector<2,double> fields", rel_diff(c_vw, c_sum), 1e-12);
}

//--------------------------------------------------------------------------------

void test_field_slices() {

    Field<SiteIndex> s;
    onsites (ALL) {
        s[X] = SiteIndex(X.coordinates());
    }
}


/**
 * @brief Test matrix operations
 * @details Test matrix multiplication and addition, as well as operations with imaginary operator.
 *
 */
void test_matrix_operations() {

    Field<Matrix<3, 2, Complex<double>>> mf;

    onsites (ALL)
        mf[X].fill(1 + I);

    Matrix<3, 3, Complex<double>> cm;
    cm.asArray() = 4;
    double sum = 0;
    onsites (ALL) {
        sum += (mf[X] * mf[X].dagger() - cm).squarenorm();
    }

    report_pass("matrix multiply and addition", sum, 1e-8);

    auto dm = cm * I - 2 * I;
    dm.asArray() *= I;
    dm = ((dm - 2).asArray() + 4).asMatrix();
    report_pass("Array and imaginary unit operations", dm.squarenorm(), 1e-8);
}


/**
 * @brief Test matrix decomposition
 * @details Test matrix decompositions such as eigen decomposition and singular value decomposition
 * (SVD).
 */
void test_matrix_algebra() {

    using myMatrix = SquareMatrix<4, Complex<double>>;

    Field<myMatrix> M;
    Field<double> delta;

    M.gaussian_random(2.0);

    // eigenvalue test - show that  M = U D U^*, where D is diagonal eigenvalue matrix and U
    // matrix of eigenvectors

    onsites (ALL) {
        auto H = M[X] * M[X].dagger(); // make hermitean

        auto r = H.eigen_hermitean();
        delta[X] = (H - r.eigenvectors * r.eigenvalues * r.eigenvectors.dagger()).norm();
    }

    auto max_delta = delta.max();

    report_pass("Eigenvalue analysis with " + hila::prettyprint(myMatrix::rows()) + "x" +
                    hila::prettyprint(myMatrix::columns()) + " Hermitean matrix",
                max_delta, 1e-10);

    // Singular value test - non-pivoted

    onsites (ALL) {
        auto r = M[X].svd();
        delta[X] = (M[X] - r.U * r.singularvalues * r.V.dagger()).norm();
    }

    max_delta = delta.max();

    report_pass("SVD with " + hila::prettyprint(myMatrix::rows()) + "x" +
                    hila::prettyprint(myMatrix::columns()) + " Complex matrix",
                max_delta, 1e-10);

    // pivoted singular values

    M.gaussian_random();

    onsites (ALL) {
        auto r = M[X].svd_pivot(hila::sort::ascending);
        delta[X] = (M[X] - r.U * r.singularvalues * r.V.dagger()).norm();
    }

    max_delta = delta.max();

    report_pass("Fully pivoted SVD with " + hila::prettyprint(myMatrix::rows()) + "x" +
                    hila::prettyprint(myMatrix::columns()) + " Complex matrix",
                max_delta, 1e-10);


    M += 2; // ensure that M is invertible
    // one
    auto one = myMatrix(1);
    onsites (ALL) {
        auto inv = M[X].LU_solve(one);
        delta[X] = (M[X] * inv - one).norm();
    }
    max_delta = delta.max();

    report_pass("LU Inversion of " + hila::prettyprint(myMatrix::rows()) + "x" +
                    hila::prettyprint(myMatrix::columns()) + " Complex matrix",
                max_delta, 1e-10);
}

/**
 * @brief Test matrix/vector elementwise operations
 *
 */

void test_element_operations() {

    Field<Matrix<3, 2, Complex<double>>> mf;

    mf = 0;

    double sum = 0, sum2 = 0, sum3 = 0;
    onsites (ALL) {
        mf[X] = hila::elem::exp(mf[X]);
        sum += (hila::elem::sub(mf[X], 1)).squarenorm();
        sum2 += hila::elem::log(mf[X]).squarenorm();
        sum3 += (hila::elem::mul(hila::elem::add(mf[X], -2 * mf[X]), -1) - mf[X]).squarenorm();
    }

    report_pass("hila::elem::exp, log, sub, add, mul", sum + sum2 + sum3, 1e-8);
}


/**
 * @brief Test extended type
 * @details Test extended type for sums that exibit loss in accuracy with double.
 *
 */
void test_extended() {

    // ExtendedPrecision type test with T = double
    Field<double> g;

    ExtendedPrecision e = 2.4;
    e = 5 * e - e - e - 3 * e;
    report_pass("ExtendedPrecision basic arithmetics: " + hila::prettyprint(e), fabs(e.to_double()),
                1e-20);

    e = 1;
    e += 1e-25;
    bool ok = (e > 1) && (e == e);

    report_pass("ExtendedPrecision comparison ops", ok ? 0 : 1, 1e-20);

    double power = 150.0 / lattice.volume();

    onsites (ALL) {
        auto i = SiteIndex(X.coordinates()).value;
        g[X] = exp(-(i * power));
    }

    ExtendedPrecision ev = 0;
    double s = 0;
    float f = 0;

    for (int i = 0; i < 100; i++) {
        onsites (ALL) {
            ev += g[X];
            s += g[X];
            f += g[X];
        }
    }

    double result = ev.to_double();

    for (int i = 0; i < 100; i++) {
        onsites (ALL) {
            ev += -g[X];
            s += -g[X];
            f += -g[X];
        }
    }

    // hila::out0 << ev.value << ' ' << ev.compensation << ' ' << ev.compensation2 << '\n';

    std::stringstream ssres;
    ssres << "ExtendedPrecision reduction: residual " << ev.to_double() / result << " (double "
          << s / result << ", float " << f / result << ")";

    report_pass(ssres.str(), ev.to_double() / result, 1e-25);
}


//--------------------------------------------------------------------------------

void test_clusters() {

    foralldir (d) {
        if (lattice.size(d) == 1) {
            hila::out0 << " ...  Skipping cluster test because lattice extent is 1\n";
            return;
        }
    }

    {
#if NDIM > 2

        Field<int> m;

        m = hila::Clusters::background;

        onsites (ALL) {
            auto c = X.coordinates();
            if (c[e_x] == 0 && c[e_y] == 0)
                m[X] = 1;
            else if (c[e_x] == 2 && c[e_z] == 2)
                m[X] = 2;
            else if (c[e_x] == 4 && c[e_y] < 3 && c[e_z] > 1 && c[e_z] <= 4)
                m[X] = 3;
        }

        hila::Clusters cl(m);

        report_pass("Cluster test: number of clusters ", cl.number() - 3, 1e-10);
        if (cl.number() == 3) {
            double sumsize =
                fabs(cl[0].size() - (lattice.volume() / (lattice.size(e_x) * lattice.size(e_y)))) +
                fabs(cl[1].size() - (lattice.volume() / (lattice.size(e_x) * lattice.size(e_z)))) +
                fabs(cl[2].size() - 1 * 3 * 3 * (lattice.volume() / (lattice.size(e_x) *
                                                                       lattice.size(e_y) *
                                                                       lattice.size(e_z))));
            report_pass("Cluster test: cluster sizes ", sumsize, 1e-10);

            double types = abs(cl[0].type() - 1) + abs(cl[1].type() - 2) + abs(cl[2].type() - 3);
            report_pass("Cluster test: cluster types ", types, 1e-10);

#if NDIM == 3
            double area = abs(cl[0].area() - 4 * lattice.size(e_z)) +
                          abs(cl[1].area() - 4 * lattice.size(e_y)) +
                          abs(cl[2].area() - 2 * (1 * 3 + 1 * 3 + 3 * 3));

            report_pass("Cluster test: cluster area ", area, 1e-10);

#endif
        }

        // test coordinates of cluster
        m = hila::Clusters::background;
        CoordinateVector cv = 0;
        for (int x = 0; x < 4; x++) {
            cv[e_x] = x;
            m[cv] = 1;
        }
        cl.find(m);

        int ok = (cl.number() == 1);
        if (ok) {
            auto c = cl[0].sites();
            ok = (c.size() == 4);

            // the coordinates are in unspecified order
            for (int i = 0; ok && i < 4; i++) {
                auto cvc = c[i].coordinates();
                bool found = false;
                for (int x = 0; !found && x < 4; x++) {
                    cv[e_x] = x;
                    found = (cv == cvc);
                }
                ok = found;
            }
        }
        report_pass("Cluster test: cluster sites ", ok - 1, 1e-10);
    }
    {
#if NDIM == 3
        VectorField<uint8_t> link = 0;
        onsites (ALL) {
            auto c = X.coordinates();
            if ((c[e_x] == 0 || c[e_x] == lattice.size(e_x) / 2) &&
                (c[e_y] == 0 || c[e_y] == lattice.size(e_y) / 2) &&
                c[e_z] < lattice.size(e_z) / 2) {
                link[e_z][X] = 1;
            }

            if ((c[e_x] == 0 || c[e_x] == lattice.size(e_x) / 2) &&
                c[e_y] < lattice.size(e_y) / 2 &&
                (c[e_z] == 0 || c[e_z] == lattice.size(e_z) / 2)) {
                link[e_y][X] = 1;
            }
        }

        hila::Clusters cl(link);

        report_pass("Link cluster test: number of clusters ", cl.number() - 2, 1e-10);

        if (cl.number() == 2) {
            auto s = 2 * (lattice.size(e_y) / 2 + lattice.size(e_z) / 2);
            s = abs(cl[0].size() - s) + abs(cl[1].size() - s);
            report_pass("Link cluster sizes", s, 1e-10);
        }

#endif

#endif
    }
}
//--------------------------------------------------------------------------------

/// Reference cluster labels by label propagation: smallest SiteIndex value of the cluster,
/// hila::Clusters::background_label for background sites.  Slow (iterates ~ cluster diameter
/// times), but simple.
template <typename T>
Field<uint64_t> reference_cluster_labels(const Field<T> &type, T bg) {
    Field<uint64_t> lab, nl;
    onsites (ALL) {
        if (type[X] != bg)
            lab[X] = SiteIndex(X.coordinates()).value;
        else
            lab[X] = hila::Clusters::background_label;
    }
    int64_t changed;
    do {
        changed = 0;
        onsites (ALL) {
            uint64_t c = lab[X];
            if (type[X] != bg) {
                for (Direction d = e_x; d < NDIRS; ++d) {
                    if (type[X + d] == type[X] && lab[X + d] < c)
                        c = lab[X + d];
                }
            }
            if (c < lab[X])
                changed += 1;
            nl[X] = c;
        }
        lab = nl;
    } while (changed > 0);
    return lab;
}

/// Reference labels of bond clusters: link[d][X] != 0 connects X and X+d
/// (direction loops outside the site loops, link[d] with site loop d does not vectorize)
Field<uint64_t> reference_link_cluster_labels(const VectorField<int> &link) {
    Field<uint64_t> lab, nl;
    Field<int> active = 0;
    foralldir (d) {
        onsites (ALL) {
            if (link[d][X] != 0 || link[d][X - d] != 0)
                active[X] = 1;
        }
    }
    onsites (ALL) {
        if (active[X] != 0)
            lab[X] = SiteIndex(X.coordinates()).value;
        else
            lab[X] = hila::Clusters::background_label;
    }
    int64_t changed;
    do {
        nl = lab;
        foralldir (d) {
            onsites (ALL) {
                uint64_t c = nl[X];
                if (link[d][X] != 0 && lab[X + d] < c)
                    c = lab[X + d];
                if (link[d][X - d] != 0 && lab[X - d] < c)
                    c = lab[X - d];
                nl[X] = c;
            }
        }
        changed = 0;
        onsites (ALL) {
            if (nl[X] < lab[X])
                changed += 1;
        }
        lab = nl;
    } while (changed > 0);
    return lab;
}

/// compare cluster labels with the reference: number of differing sites, and check that
/// the cluster list is consistent (number of clusters, total size)
int64_t compare_cluster_labels(const hila::Clusters &cl, const Field<uint64_t> &ref) {
    int64_t diff = 0, nroots = 0, nsites = 0;
    const auto &lab = cl.get_labels();
    onsites (ALL) {
        if (lab[X] != ref[X])
            diff += 1;
        if (ref[X] == SiteIndex(X.coordinates()).value)
            nroots += 1;
        if (ref[X] != hila::Clusters::background_label)
            nsites += 1;
    }
    int64_t total = 0;
    for (size_t i = 0; i < cl.number(); i++)
        total += cl[i].size();
    if (cl.number() != nroots || total != nsites)
        diff += 1;
    return diff;
}

/**
 * @brief Cluster finding on random fields, compared with label propagation
 */
/// check hila::Clusters links(): the total over the clusters and the links of 3 clusters,
/// counted directly.  joined[d][X] != 0 if the sites X and X + d are joined.
int64_t check_cluster_links(const hila::Clusters &cl, const VectorField<int> &joined) {
    const auto &lab = cl.get_labels();
    int64_t err = 0, total = 0, nl = 0;
    for (size_t i = 0; i < cl.number(); i++)
        total += cl[i].links();
    foralldir (d) {
        onsites (ALL) {
            if (joined[d][X] != 0)
                nl += 1;
        }
    }
    if (total != nl)
        err++;
    if (cl.number() > 0) {
        for (size_t k : {(size_t)0, cl.number() / 2, cl.number() - 1}) {
            uint64_t L = cl[k].label();
            int64_t c = 0;
            foralldir (d) {
                onsites (ALL) {
                    if (joined[d][X] != 0 && lab[X] == L)
                        c += 1;
                }
            }
            if (c != cl[k].links())
                err++;
        }
    }
    return err;
}

/// merge methods to test: on several ranks both explicitly (vectorized: always iterate)
std::vector<hila::Clusters::merge_method> cluster_merge_methods() {
#ifndef VECTORIZED
    if (hila::number_of_nodes() > 1)
        return {hila::Clusters::merge_method::iterate, hila::Clusters::merge_method::gather};
#endif
    return {hila::Clusters::merge_method::automatic};
}

std::string merge_name(const hila::Clusters &cl) {
    auto &mi = cl.merge_info();
    switch (mi.method) {
    case hila::Clusters::merge_method::iterate:
        return ", iterate " + std::to_string(mi.iterations);
    case hila::Clusters::merge_method::gather:
        return ", gather " + std::to_string(mi.pairs) + " pairs";
    default:
        return "";
    }
}

/// the requested method was used
int64_t check_merge_method(const hila::Clusters &cl, hila::Clusters::merge_method m) {
    if (m == hila::Clusters::merge_method::automatic)
        return 0;
    return cl.merge_info().method != m;
}

void test_clusters_random() {

    // site percolation thresholds for the colour field test
#if NDIM == 2
    constexpr double pc = 0.5927;
#elif NDIM == 3
    constexpr double pc = 0.3116;
#else
    constexpr double pc = 0.1969;
#endif

    {
        // one colour at the percolation threshold, and 3 colours, background -1
        for (int ncol : {1, 3}) {
            Field<int> col;
            double p = (ncol == 1) ? pc : 0.6;
            onsites (ALL) {
                if (hila::random() < p)
                    col[X] = hila::random() * ncol;
                else
                    col[X] = -1;
            }
            auto ref = reference_cluster_labels(col, -1);
            for (auto method : cluster_merge_methods()) {
                hila::Clusters cl;
                cl.set_merge_method(method);
                cl.find(col, -1);
                int64_t diff = compare_cluster_labels(cl, ref) + check_merge_method(cl, method);

                // types of the clusters: type of the label site
                int64_t terr = 0;
                if (cl.number() > 0) {
                    for (int k : {0, (int)cl.number() / 2, (int)cl.number() - 1}) {
                        SiteIndex s(cl[k].label());
                        if (col.get_element(s.coordinates()) != cl[k].type())
                            terr++;
                    }
                }

                // links: neighbouring sites of the same colour
                VectorField<int> joined;
                foralldir (d) {
                    onsites (ALL) {
                        joined[d][X] = (col[X] != -1 && col[X + d] == col[X]) ? 1 : 0;
                    }
                }
                int64_t lerr = check_cluster_links(cl, joined);

                report_pass("Clusters of random field, " + std::to_string(ncol) + " colours, " +
                                std::to_string(cl.number()) + " clusters" + merge_name(cl),
                            diff + terr + lerr, 1e-10);
            }
        }
    }

    {
        // bond clusters at p = 0.25 (near 3d bond percolation)
        VectorField<int> link;
        foralldir (d) {
            onsites (ALL) {
                link[d][X] = (hila::random() < 0.25) ? 1 : 0;
            }
        }
        auto ref = reference_link_cluster_labels(link);
        for (auto method : cluster_merge_methods()) {
            hila::Clusters cl;
            cl.set_merge_method(method);
            cl.find(link);
            report_pass("Link clusters of random links, " + std::to_string(cl.number()) +
                            " clusters" + merge_name(cl),
                        compare_cluster_labels(cl, ref) + check_cluster_links(cl, link) +
                            check_merge_method(cl, method),
                        1e-10);
        }
    }

    {
        // two neighbouring lines of links without links between them: 2 clusters
        VectorField<int> link = 0;
        onsites (ALL) {
            auto c = X.coordinates();
            bool on = (c[e_y] == 0 || c[e_y] == 1);
            for (int d = 2; d < NDIM; d++)
                if (c[d] != 0)
                    on = false;
            if (on)
                link[e_x][X] = 1;
        }
        hila::Clusters cl(link);
        int64_t err = (cl.number() != 2);
        // closed lines: as many links as sites
        if (!err)
            err = std::abs(cl[0].size() - lattice.size(e_x)) +
                  std::abs(cl[1].size() - lattice.size(e_x)) +
                  std::abs(cl[0].links() - lattice.size(e_x)) +
                  std::abs(cl[1].links() - lattice.size(e_x));
        report_pass("Link clusters: neighbouring unconnected lines", err, 1e-10);
    }
}

//--------------------------------------------------------------------------------
// Winding of the clusters around the periodic lattice

std::string winding_str(const hila::ClusterWinding &w) {
    std::string s = "{";
    for (int k = 0; k < w.rank; k++) {
        s += (k > 0) ? ", (" : "(";
        for (int d = 0; d < NDIM; d++)
            s += (d > 0 ? " " : "") + std::to_string(w.v[k][d]);
        s += ")";
    }
    return s + "}";
}

/// winding basis given directly (must be in the normal form)
hila::ClusterWinding winding_of(const std::vector<CoordinateVector> &rows) {
    hila::ClusterWinding w;
    w.rank = rows.size();
    for (int k = 0; k < w.rank; k++)
        w.v[k] = rows[k];
    return w;
}

CoordinateVector cvec(int x, int y, int z = 0) {
    CoordinateVector c = 0;
    c[0] = x;
    c[1] = y;
#if NDIM > 2
    c[2] = z;
#endif
    return c;
}

/// set the links of a path from start, steps +-d (lattice periodic)
void add_link_path(VectorField<int> &link, CoordinateVector c, const std::vector<Direction> &steps) {
    std::vector<CoordinateVector> cs[NDIM];
    for (Direction s : steps) {
        if (is_up_dir(s)) {
            cs[s].push_back(c);
            c = (c + s).mod(lattice.size());
        } else {
            c = (c + s).mod(lattice.size());
            cs[-s].push_back(c);
        }
    }
    foralldir (d) {
        if (cs[d].size() > 0)
            link[d].set_elements(std::vector<int>(cs[d].size(), 1), cs[d]);
    }
}

/// steps of a closed staircase path with a * size(x) steps to x and b * size(y) to y
std::vector<Direction> staircase(int a, int b) {
    int nx = a * lattice.size(e_x), ny = b * lattice.size(e_y), n = nx + ny;
    std::vector<Direction> st;
    for (int i = 0; i < n; i++)
        st.push_back(((int64_t)(i + 1) * nx / n > (int64_t)i * nx / n) ? e_x : e_y);
    return st;
}

std::vector<Direction> repeat(Direction d, int n) {
    return std::vector<Direction>(n, d);
}

/// Reference windings: label propagation which carries also the position W of each site
/// relative to its label site, in units of the lattice periods.  At convergence W is defined by
/// the propagation tree, and the windings W(X) + crossing - W(X + d) of the links of a cluster
/// (the windings of the fundamental cycles) generate its winding lattice.
/// joined[d][X] != 0 if X and X + d are joined.
std::map<uint64_t, hila::ClusterWinding> reference_windings(const VectorField<int> &joined) {
    Field<uint64_t> lab, nl;
    Field<CoordinateVector> W, nW;
    Field<int> active = 0;
    foralldir (d) {
        onsites (ALL) {
            if (joined[d][X] != 0 || joined[d][X - d] != 0)
                active[X] = 1;
        }
    }
    onsites (ALL) {
        if (active[X] != 0)
            lab[X] = SiteIndex(X.coordinates()).value;
        else
            lab[X] = hila::Clusters::background_label;
        W[X] = 0;
    }
    CoordinateVector top;
    foralldir (d)
        top[d] = lattice.size(d) - 1;

    int64_t changed;
    do {
        nl = lab;
        nW = W;
        foralldir (d) {
            CoordinateVector ed = 0;
            ed[d] = 1;
            onsites (ALL) {
                // W(X + d) = W(X) + e_d if the link X -> X + d crosses the lattice boundary
                if (joined[d][X] != 0 && lab[X + d] < nl[X]) {
                    nl[X] = lab[X + d];
                    nW[X] = W[X + d];
                    if (X.coordinate(d) == top[d])
                        nW[X] -= ed;
                }
                if (joined[d][X - d] != 0 && lab[X - d] < nl[X]) {
                    nl[X] = lab[X - d];
                    nW[X] = W[X - d];
                    if (X.coordinate(d) == 0)
                        nW[X] += ed;
                }
            }
        }
        changed = 0;
        onsites (ALL) {
            if (nl[X] < lab[X])
                changed += 1;
        }
        lab = nl;
        W = nW;
    } while (changed > 0);

    std::map<uint64_t, hila::ClusterWinding> res;
    foralldir (d) {
        CoordinateVector ed = 0;
        ed[d] = 1;
        SiteValueSelect<Vector<NDIM + 1, int64_t>> sv;
        onsites (ALL) {
            if (joined[d][X] != 0) {
                CoordinateVector c = W[X] - W[X + d];
                if (X.coordinate(d) == top[d])
                    c += ed;
                if (c.squarenorm() != 0) {
                    Vector<NDIM + 1, int64_t> v;
                    v[0] = (int64_t)lab[X];
                    for (int e = 0; e < NDIM; e++)
                        v[e + 1] = c[e];
                    sv.select(X, v);
                }
            }
        }
        for (size_t i = 0; i < sv.size(); i++) {
            auto v = sv.value(i);
            CoordinateVector c;
            for (int e = 0; e < NDIM; e++)
                c[e] = v[e + 1];
            res[(uint64_t)v[0]].add(c);
        }
    }
    return res;
}

/// compare the windings of all clusters with the reference; returns the number of differences,
/// the number of wrapping clusters to nwrap and a description of the largest rank to desc
int64_t compare_windings(const hila::Clusters &cl,
                         const std::map<uint64_t, hila::ClusterWinding> &ref, int &nwrap,
                         std::string &desc) {
    int64_t err = 0;
    nwrap = 0;
    int maxrank = -1;
    for (size_t k = 0; k < cl.number(); k++) {
        auto w = cl[k].winding();
        auto it = ref.find(cl[k].label());
        hila::ClusterWinding r = (it != ref.end()) ? it->second : hila::ClusterWinding();
        if (w != r)
            err++;
        if (w.wraps()) {
            nwrap++;
            if (w.rank > maxrank) {
                maxrank = w.rank;
                desc = winding_str(w);
            }
        }
    }
    // all reference windings belong to some cluster
    int nref = 0;
    for (auto &e : ref)
        if (e.second.wraps())
            nref++;
    if (nref != nwrap)
        err++;
    return err;
}

/// find the link clusters with all merge methods, expect one cluster with winding w
/// merge methods for the winding tests: the windings join the links across the lattice
/// boundary also on one rank, test both methods there too
std::vector<hila::Clusters::merge_method> winding_merge_methods() {
    return {hila::Clusters::merge_method::iterate, hila::Clusters::merge_method::gather};
}

void check_link_winding(const std::string &name, const VectorField<int> &link,
                        const hila::ClusterWinding &w, int64_t length) {
    for (auto method : winding_merge_methods()) {
        hila::Clusters cl;
        cl.set_merge_method(method);
        cl.set_winding();
        cl.find(link);
        int64_t err = check_merge_method(cl, method) + (cl.number() != 1);
        std::string got;
        if (cl.number() == 1) {
            got = winding_str(cl[0].winding());
            err += (cl[0].winding() != w) + (cl[0].links() != length) +
                   (cl[0].wraps() != w.wraps());
        }
        report_pass("Cluster winding: " + name + " " + got + merge_name(cl), err, 1e-10);
    }
}

void test_clusters_winding() {
#ifdef VECTORIZED
    hila::out0 << "Cluster windings are not available on vectorized targets, not tested\n";
    return;
#endif

    {
        // the normal form of the winding basis
        hila::ClusterWinding w;
        w.add(cvec(-2, -1));
        int64_t err = (w != winding_of({cvec(2, 1)}));
        w.add(cvec(4, 2));
        err += (w != winding_of({cvec(2, 1)}));
        w.add(cvec(3, 0));
        err += (w != winding_of({cvec(1, 2), cvec(0, 3)}));
        w.add(cvec(0, 1));
        err += (w != winding_of({cvec(1, 0), cvec(0, 1)}));
        hila::ClusterWinding u;
        u.add(cvec(0, 2));
        u.add(cvec(0, 3));
        err += (u != winding_of({cvec(0, 1)})) + (u.direction_mask() != 2);
        report_pass("Cluster winding basis (Hermite normal form)", err, 1e-10);
    }

    bool small = false;
    foralldir (d)
        if (lattice.size(d) < 16)
            small = true;
    if (small) {
        hila::out0 << "Lattice too small for the cluster winding geometry tests\n";
    } else {
        const int Lx = lattice.size(e_x), Ly = lattice.size(e_y);
        foralldir (d) {
            VectorField<int> link = 0;
            CoordinateVector c = cvec(3, 5, 7);
            add_link_path(link, c, repeat(d, lattice.size(d)));
            CoordinateVector ed = 0;
            ed[d] = 1;
            check_link_winding(std::string("line along ") + hila::prettyprint(d), link,
                               winding_of({ed}), lattice.size(d));
        }
        {
            VectorField<int> link = 0;
            add_link_path(link, cvec(Lx / 4, Ly / 4, 3),
                          {e_x, e_x, e_x, e_y, e_y, -e_x, -e_x, -e_x, -e_y, -e_y});
            check_link_winding("small loop", link, hila::ClusterWinding(), 10);
        }
        {
            // a loop which crosses the x boundary twice, in opposite directions
            VectorField<int> link = 0;
            std::vector<Direction> st = repeat(e_x, 6);
            for (auto v : {repeat(e_y, 3), repeat(-e_x, 6), repeat(-e_y, 3)})
                st.insert(st.end(), v.begin(), v.end());
            add_link_path(link, cvec(Lx - 3, Ly / 2, 1), st);
            check_link_winding("loop across the boundary", link, hila::ClusterWinding(), 18);
        }
        {
            VectorField<int> link = 0;
            add_link_path(link, cvec(0, 0, 2), staircase(1, 1));
            check_link_winding("staircase loop", link, winding_of({cvec(1, 1)}), Lx + Ly);
        }
        {
            VectorField<int> link = 0;
            add_link_path(link, cvec(0, 0, 2), staircase(2, 1));
            check_link_winding("staircase loop", link, winding_of({cvec(2, 1)}), 2 * Lx + Ly);
        }
        {
            // a line to x and a line to y, joined at a site
            VectorField<int> link = 0;
            add_link_path(link, cvec(Lx / 2, Ly / 2, 4), repeat(e_x, Lx));
            add_link_path(link, cvec(Lx / 2, Ly / 2, 4), repeat(e_y, Ly));
            check_link_winding("crossing lines", link, winding_of({cvec(1, 0), cvec(0, 1)}),
                               Lx + Ly);
        }
        {
            // the loops above in one field: several clusters
            VectorField<int> link = 0;
            add_link_path(link, cvec(3, 5, 7), repeat(e_x, Lx));
            add_link_path(link, cvec(Lx / 4, Ly / 4, 3),
                          {e_x, e_x, e_x, e_y, e_y, -e_x, -e_x, -e_x, -e_y, -e_y});
            add_link_path(link, cvec(0, 0, 2), staircase(2, 1));
            add_link_path(link, cvec(Lx / 2, Ly / 2, 4), repeat(e_x, Lx));
            add_link_path(link, cvec(Lx / 2, Ly / 2, 4), repeat(e_y, Ly));
            std::map<uint64_t, hila::ClusterWinding> expect;
            expect[SiteIndex(cvec(0, 5, 7)).value] = winding_of({cvec(1, 0)});
            expect[SiteIndex(cvec(0, 0, 2)).value] = winding_of({cvec(2, 1)});
            expect[SiteIndex(cvec(Lx / 2, 0, 4)).value] = winding_of({cvec(1, 0), cvec(0, 1)});
            for (auto method : winding_merge_methods()) {
                hila::Clusters cl;
                cl.set_merge_method(method);
                cl.set_winding();
                cl.find(link);
                int nwrap;
                std::string desc;
                int64_t err = (cl.number() != 4) + check_merge_method(cl, method) +
                              compare_windings(cl, expect, nwrap, desc);
                report_pass("Cluster winding: 4 loops, " + std::to_string(nwrap) + " wrap" +
                                merge_name(cl),
                            err, 1e-10);
            }
        }
    }

    {
        // colour clusters: a plane x = 1 (colour 0) and a bar of colour 1 (3 x 3 sites wide,
        // along the directions >= 2); the whole lattice
        Field<int> col;
        onsites (ALL) {
            auto c = X.coordinates();
            if (c[e_x] == 1)
                col[X] = 0;
            else if (c[e_x] >= 4 && c[e_x] < 7 && c[e_y] < 3)
                col[X] = 1;
            else
                col[X] = -1;
        }
        std::vector<CoordinateVector> plane;
        for (int d = 1; d < NDIM; d++) {
            CoordinateVector ed = 0;
            ed[d] = 1;
            plane.push_back(ed);
        }
        std::vector<CoordinateVector> all = plane;
        CoordinateVector ex = 0;
        ex[0] = 1;
        all.insert(all.begin(), ex);
        for (auto method : winding_merge_methods()) {
            hila::Clusters cl;
            cl.set_merge_method(method);
            cl.set_winding();
            cl.find(col, -1);
            int64_t err = (cl.number() != 2) + check_merge_method(cl, method);
            if (cl.number() == 2)
                err += (cl[0].winding() != winding_of(plane));
            report_pass("Cluster winding: plane of sites " +
                            (cl.number() > 0 ? winding_str(cl[0].winding()) : "") +
                            merge_name(cl),
                        err, 1e-10);

            Field<int> one = 0;
            cl.find(one, -1);
            err = (cl.number() != 1) + (cl.number() == 1 && cl[0].winding() != winding_of(all));
            report_pass("Cluster winding: whole lattice " +
                            (cl.number() > 0 ? winding_str(cl[0].winding()) : "") +
                            merge_name(cl),
                        err, 1e-10);
        }
    }

    {
        // random clusters compared with the reference, and the same labels as without windings
#if NDIM == 2
        constexpr double pc = 0.5927;
#elif NDIM == 3
        constexpr double pc = 0.3116;
#else
        constexpr double pc = 0.1969;
#endif
        // a little above the percolation threshold, so that some cluster wraps
        Field<int> col;
        onsites (ALL) {
            col[X] = (hila::random() < 1.03 * pc) ? 0 : -1;
        }
        VectorField<int> joined, link;
        foralldir (d) {
            onsites (ALL) {
                joined[d][X] = (col[X] != -1 && col[X + d] == col[X]) ? 1 : 0;
                link[d][X] = (hila::random() < 0.25) ? 1 : 0;
            }
        }
        auto ref_col = reference_windings(joined);
        auto ref_link = reference_windings(link);
        for (auto method : winding_merge_methods()) {
            hila::Clusters plain, cl;
            plain.set_merge_method(method);
            cl.set_merge_method(method);
            cl.set_winding();
            for (int lk = 0; lk < 2; lk++) {
                if (lk == 0) {
                    plain.find(col, -1);
                    cl.find(col, -1);
                } else {
                    plain.find(link);
                    cl.find(link);
                }
                int nwrap;
                std::string desc;
                int64_t err = compare_windings(cl, lk == 0 ? ref_col : ref_link, nwrap, desc) +
                              compare_cluster_labels(cl, plain.get_labels()) +
                              check_merge_method(cl, method);
                report_pass(std::string("Cluster winding: random ") +
                                (lk == 0 ? "sites" : "links") + ", " + std::to_string(nwrap) +
                                " of " + std::to_string(cl.number()) + " wrap " + desc +
                                merge_name(cl),
                            err, 1e-10);
            }
        }
    }
}

/**
 * @brief Test k_binning on an anisotropically blocked lattice
 * @details Field cos(2 pi n x_d / L_d) g(x_perp), blocked by 2 to direction d, has the same
 * Fourier modes as the unblocked one.  Binned spectra must agree if k is scaled to base
 * lattice units and the spectrum by (blocking volume)^2.
 */
void test_spectraldensity_blocking() {

    Direction db = NDIRECTIONS;
    foralldir (d) {
        if (db == NDIRECTIONS && lattice.size(d) % 2 == 0 && lattice.size(d) >= 8)
            db = d;
    }
    if (db == NDIRECTIONS || !lattice.is_base())
        return;

    CoordinateVector blocking;
    blocking.fill(1);
    blocking[db] = 2;
    // e.g. the vectorized (AVX) layouts cannot be blocked anisotropically
    if (!lattice.can_block(blocking))
        return;

    hila::print_dashed_line();
    hila::out0 << "Testing spectraldensity on lattice blocked by " << blocking << '\n';

    const int n = 3;
    const int L = lattice.size(db);
    Field<double> f, fb;
    onsites (ALL) {
        double g = 1;
        foralldir (d) {
            if (d != db) {
                int x = X.coordinate(d);
                g *= 1.0 + sin(0.7 * x * x + 1.3 * (d + 1) * x);
            }
        }
        f[X] = cos(2 * M_PI * n * X.coordinate(db) / L) * g;
    }

    hila::k_binning b;
    auto sd = b.spectraldensity(f);

    lattice.block(blocking);
    fb.block_from(f);
    auto sdb = b.spectraldensity(fb);
    auto csb = b.cross_spectrum(fb, fb);
    lattice.unblock();

    double diff = 0, cdiff = 0, norm = 0;
    for (int i = 0; i < sd.size(); i++) {
        diff += fabs(sd[i] - sdb[i]);
        cdiff += fabs(sd[i] - csb[i]);
        norm += fabs(sd[i]);
    }
    report_pass("Spectral density, anisotropic blocking", hila::broadcast(diff / norm), 1e-10);
    report_pass("Cross spectrum, anisotropic blocking", hila::broadcast(cdiff / norm), 1e-10);
}

//--------------------------------------------------------------------------------

void test_blocking() {

    CoordinateVector blocking;
    blocking.fill(2);
    if (lattice.can_block(blocking)) {

        Field<CoordinateVector> cvf, cvfb;
        cvf[ALL] = X.coordinates();

        GaugeField<SU<2, float>> gf;
        gf = -1;

        hila::print_dashed_line();
        lattice.block(blocking);
        hila::out0 << "Testing blocked lattice of size " << lattice.size() << '\n';

        cvfb.block_from(cvf);
        double sum = 0;
        onsites (ALL) {
            sum += (cvfb[X] - 2 * X.coordinates()).squarenorm();
            cvfb[X] *= -1;
        }

        report_pass("Field blocking test", sum, 1e-5);

        gf.block_gauge_to_current_lattice();

        Complex<float> one(1, 0);
        sum = 0;
        foralldir (d) {
            onsites (ALL) {
                sum += (gf[d][X] - one).squarenorm();
            }
        }

        report_pass("GaugeField blocking test", sum, 1e-5);

        test_site_access();
        test_set_elements_and_select();
        test_fft();
        test_fft_real();
        test_projection();

        lattice.unblock();
        cvfb.unblock_to(cvf);

        hila::print_dashed_line();
        hila::out0 << "Return lattice to size " << lattice.size() << '\n';


        sum = 0;
        CoordinateVector divisor;
        divisor.fill(2);
        onsites (ALL) {
            if (X.coordinates().is_divisible(divisor)) {
                sum += (X.coordinates() + cvf[X]).squarenorm();
            }
        }

        report_pass("Field unblocking test", sum, 1e-5);

        test_site_access();
        test_set_elements_and_select();
    }
}


//////////////////////////////////////////////////////////////////////////////////////////

/// Compare two files byte by byte on rank 0
bool files_identical(const std::string &a, const std::string &b) {
    bool same = false;
    if_rank0 () {
        std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
        std::vector<char> va((std::istreambuf_iterator<char>(fa)), std::istreambuf_iterator<char>());
        std::vector<char> vb((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
        same = fa.good() || fa.eof();
        same = same && (fb.good() || fb.eof()) && va.size() > 0 && va == vb;
    }
    hila::broadcast(same);
    return same;
}

/**
 * @brief Test parallel (MPI-IO) binary Field I/O against the rank 0 serial path.
 * @details Files written by the two paths must be byte identical, and reading with either
 * path must reproduce the data exactly.  Also tests write_fields/read_fields, GaugeField
 * config_write/config_read, writing a Field of another lattice, and reading a smaller
 * (blocked) lattice configuration replicated to the full lattice.
 */
void test_field_io() {

    const bool saved_parallel_io = hila::parallel_io;
    const std::string fa = "hila_io_test_a.dat", fb = "hila_io_test_b.dat",
                      fc = "hila_io_test_c.dat";

    Field<Matrix<3, 3, Complex<double>>> f, g, h;
    Field<Vector<5, float>> v, w;
    f.gaussian_random();
    v.gaussian_random();

    // Field::write / read
    hila::parallel_io = true;
    f.write(fa);
    hila::parallel_io = false;
    f.write(fb);
    report_pass("Parallel Field::write == serial write", files_identical(fa, fb) ? 0 : 1, 0.5);

    hila::parallel_io = true;
    g.read(fb);
    hila::parallel_io = false;
    h.read(fa);
    double diff = 0;
    onsites (ALL) {
        diff += (g[X] - f[X]).squarenorm() + (h[X] - f[X]).squarenorm();
    }
    report_pass("Parallel/serial Field::read", diff, 1e-20);

    // write_fields / read_fields
    hila::parallel_io = true;
    write_fields(fa, f, v);
    hila::parallel_io = false;
    write_fields(fb, f, v);
    report_pass("Parallel write_fields == serial", files_identical(fa, fb) ? 0 : 1, 0.5);

    hila::parallel_io = true;
    g = 0;
    read_fields(fb, g, w);
    diff = 0;
    onsites (ALL) {
        diff += (g[X] - f[X]).squarenorm() + (w[X] - v[X]).squarenorm();
    }
    report_pass("Parallel read_fields", diff, 1e-20);

    // GaugeField config_write / config_read
    GaugeField<SU<3, double>> U, V, W;
    foralldir (d)
        U[d].gaussian_random();

    hila::parallel_io = true;
    U.config_write(fa);
    hila::parallel_io = false;
    U.config_write(fb);
    report_pass("Parallel GaugeField::config_write == serial", files_identical(fa, fb) ? 0 : 1,
                0.5);

    hila::parallel_io = true;
    V.config_read(fb);
    diff = 0;
    foralldir (d) {
        onsites (ALL) {
            diff += (V[d][X] - U[d][X]).squarenorm();
        }
    }
    report_pass("Parallel GaugeField::config_read", diff, 1e-20);

    CoordinateVector blocking;
    blocking.fill(2);
    if (lattice.can_block(blocking)) {
        // serial reference of f, written on the full lattice
        hila::parallel_io = false;
        f.write(fc);

        lattice.block(blocking);
        {
            // write a Field of the (non-current) full lattice
            hila::parallel_io = true;
            f.write(fb);
            report_pass("Parallel write of Field on non-current lattice",
                        files_identical(fb, fc) ? 0 : 1, 0.5);

            // config of the blocked lattice
            GaugeField<SU<3, double>> Ub;
            foralldir (d)
                Ub[d].gaussian_random();
            Ub.config_write(fa);
        }
        lattice.unblock();

        // read blocked config to full lattice: replicates the blocked lattice periodically
        hila::parallel_io = true;
        V.config_read(fa);
        hila::parallel_io = false;
        W.config_read(fa);
        diff = 0;
        foralldir (d) {
            onsites (ALL) {
                diff += (V[d][X] - W[d][X]).squarenorm();
            }
        }
        report_pass("Parallel config_read of smaller lattice", diff, 1e-20);
    }

    hila::parallel_io = saved_parallel_io;

    if_rank0 () {
        std::remove(fa.c_str());
        std::remove(fb.c_str());
        std::remove(fc.c_str());
    }
}

/// @internal Check an HDF5 file holding one dataset: signature, end-of-file address equal to
/// the file size, and dataset raw data (at the first aligned address, 4096) equal to the
/// contents of binary file fbin.
bool hdf5_dataset_matches(const std::string &fh5, const std::string &fbin) {
    bool ok = false;
    if_rank0 () {
        std::ifstream a(fh5, std::ios::binary), b(fbin, std::ios::binary);
        std::vector<char> h5((std::istreambuf_iterator<char>(a)), std::istreambuf_iterator<char>());
        std::vector<char> raw((std::istreambuf_iterator<char>(b)), std::istreambuf_iterator<char>());

        const uint64_t data_start = 4096;
        uint64_t eof = 0;
        if (h5.size() >= 48)
            for (int i = 0; i < 8; i++)
                eof |= (uint64_t)(uint8_t)h5[28 + i] << (8 * i);

        ok = h5.size() >= data_start + raw.size() && raw.size() > 0 &&
             std::memcmp(h5.data(), "\x89HDF\r\n\x1a\n", 8) == 0 && eof == h5.size() &&
             std::equal(raw.begin(), raw.end(), h5.begin() + data_start);
    }
    return hila::broadcast(ok);
}

/**
 * @brief Basic test of HDF5 output (hila::hdf5_file) without the HDF5 library.
 * @details For full Field, subvolume, slice and projection datasets, compares the raw data in
 * the HDF5 file with the binary output of Field::write, write_subvolume_binary,
 * write_slice_binary and write_projection_binary, and checks the file signature and
 * end-of-file address.  Full validation of the files with h5py: applications/test_hdf5.
 */
void test_hdf5_output() {

    const std::string fh5 = "hila_hdf5_test.h5", fbin = "hila_hdf5_test.bin";

    Field<Complex<double>> f;
    f.gaussian_random();

    f.write(fbin);
    {
        hila::hdf5_file h5(fh5);
        h5.attribute("lattice size", lattice.size()).attribute("program", "hila_healthcheck");
        h5.write("f", f);
        h5.write("group/f_float", f, hila::io::to_float).attribute("note", "single precision");
    }
    report_pass("HDF5 Field dataset", hdf5_dataset_matches(fh5, fbin) ? 0 : 1, 0.5);

    // subvolume: from 1/4 to 3/4 of the lattice, not on all ranks
    CoordinateVector cmin, cmax, slice;
    foralldir (d) {
        cmin[d] = lattice.size(d) / 4;
        cmax[d] = (3 * lattice.size(d)) / 4;
        slice[d] = (d == e_x || d == e_y) ? -1 : lattice.size(d) / 3;
    }
    f.write_subvolume_binary(fbin, cmin, cmax, true);
    {
        hila::hdf5_file h5(fh5);
        h5.write_subvolume("f", f, cmin, cmax, hila::io::to_float);
    }
    report_pass("HDF5 subvolume dataset", hdf5_dataset_matches(fh5, fbin) ? 0 : 1, 0.5);

    f.write_slice_binary(fbin, slice);
    {
        hila::hdf5_file h5(fh5);
        h5.write_slice("f", f, slice);
    }
    report_pass("HDF5 slice dataset", hdf5_dataset_matches(fh5, fbin) ? 0 : 1, 0.5);

    f.write_projection_binary(fbin, {e_y}, cmin, cmax);
    {
        hila::hdf5_file h5(fh5);
        h5.write_projection("f", f, {e_y}, cmin, cmax);
    }
    report_pass("HDF5 projection dataset", hdf5_dataset_matches(fh5, fbin) ? 0 : 1, 0.5);

    if_rank0 () {
        std::remove(fh5.c_str());
        std::remove(fbin.c_str());
    }
}

/**
 * @brief Test the Field output functions with format flags (hila::io::output_flags) against
 * the established writers, with parallel_io on and off.
 */
void test_output_flags() {

    const std::string fa = "hila_flags_a.dat", fb = "hila_flags_b.dat", fh5 = "hila_flags.h5";
    const bool saved_parallel_io = hila::parallel_io;

    Field<Complex<double>> f;
    f.gaussian_random();

    CoordinateVector cmin, cmax, lmin, lmax, slice;
    foralldir (d) {
        cmin[d] = lattice.size(d) / 4;
        cmax[d] = (3 * lattice.size(d)) / 4;
        lmin[d] = 0;
        lmax[d] = lattice.size(d) - 1;
        slice[d] = (d == e_x || d == e_y) ? -1 : lattice.size(d) / 3;
    }

    // check that flag version (run with parallel_io on and off) gives file identical to fb
    auto check = [&](const std::string &msg, auto &&write_a) {
        bool ok = true;
        for (bool par : {true, false}) {
            hila::parallel_io = par;
            write_a();
            ok = ok && files_identical(fa, fb);
        }
        hila::parallel_io = saved_parallel_io;
        report_pass("Output flags: " + msg, ok ? 0 : 1, 0.5);
    };

    f.write(fb, true);
    check("write binary", [&]() { f.write(fa, hila::io::binary); });

    f.write_subvolume_binary(fb, lmin, lmax, true);
    check("write binary to_float", [&]() { f.write(fa, hila::io::binary | hila::io::to_float); });

    f.write_subvolume_binary(fb, cmin, cmax, true);
    check("write_subvolume binary to_float",
          [&]() { f.write_subvolume(fa, cmin, cmax, hila::io::binary | hila::io::to_float); });

    f.write_subvolume(fb, cmin, cmax, 7);
    check("write_subvolume ascii", [&]() { f.write_subvolume(fa, cmin, cmax, hila::io::ascii, 7); });

    f.write_slice_binary(fb, slice);
    check("write_slice default format", [&]() { f.write_slice(fa, slice, hila::io::none); });

    f.write_projection_binary(fb, {e_y}, cmin, cmax, true);
    check("write_projection binary to_float", [&]() {
        f.write_projection(fa, {e_y}, cmin, cmax, hila::io::binary | hila::io::to_float);
    });

    // HDF5 from file name with the old signatures, and with flags
    f.write(fb, true);
    f.write(fh5);
    report_pass("Output flags: write(\"*.h5\") gives HDF5", hdf5_dataset_matches(fh5, fb) ? 0 : 1,
                0.5);

    f.write_slice_binary(fb, slice);
    f.write_slice(fh5, slice);
    report_pass("Output flags: write_slice(\"*.h5\") gives HDF5",
                hdf5_dataset_matches(fh5, fb) ? 0 : 1, 0.5);

    f.write_projection_binary(fb, {e_y}, cmin, cmax, true);
    f.write_projection(fh5, {e_y}, cmin, cmax, hila::io::hdf5 | hila::io::to_float);
    report_pass("Output flags: write_projection hdf5 to_float",
                hdf5_dataset_matches(fh5, fb) ? 0 : 1, 0.5);

    // VTKHDF: flag vtk implies hdf5, conflicts with ascii/binary, implied by name *.vtkhdf
    using namespace hila::io;
    bool vtk_flags_ok = output_format(vtk, "a.dat") == hdf5 &&
                        output_format(vtk | hila::io::to_float, "a.h5") == hdf5 &&
                        output_format(vtk | binary, "a.dat") == none &&
                        output_format(none, "a.vtkhdf") == hdf5 &&
                        output_format(none, "a.hdf") == hdf5 && is_vtk_output(none, "a.vtkhdf") &&
                        is_vtk_output(vtk, "a.h5") && !is_vtk_output(hdf5, "a.h5");
    report_pass("Output flags: vtk flag and file names", vtk_flags_ok ? 0 : 1, 0.5);

    // 2d slice (x, y) in VTKHDF format, data identical to the binary slice
    const std::string fvtk = "hila_flags.vtkhdf";
    f.write_slice_binary(fb, slice, true);
    f.write_slice(fvtk, slice, hila::io::to_float);
    report_pass("Output flags: write_slice(\"*.vtkhdf\") to_float",
                hdf5_dataset_matches(fvtk, fb) ? 0 : 1, 0.5);

    if_rank0 () {
        std::remove(fa.c_str());
        std::remove(fb.c_str());
        std::remove(fh5.c_str());
        std::remove(fvtk.c_str());
    }
}

//////////////////////////////////////////////////////////////////////////////////////////

int main(int argc, char **argv) {

    hila::cmdline.add_flag("-no_io", "skip the Field file I/O tests (they write files of "
                                     "the size of a few Fields)",
                           "", 0);

    hila::initialize(argc, argv);

    // Field file I/O tests are on by default
    bool do_io_tests = !hila::cmdline.flag_present("-no_io");

    hila::input par("parameters");

    CoordinateVector lsize = par.get("lattice size"); // reads NDIM numbers
    long seed = par.get("random seed");

    par.close();

    // setting up the lattice is convenient to do after reading
    // the parameters
    lattice.setup(lsize);

    // We need random number here
    hila::seed_random(seed);


    ///////////////////////////////////////////////////////////////
    // start tests

    test_reductions();
    test_globals();
    test_namespace_field_type();
    test_functions();
    test_site_access();
    test_minmax();
    test_random();
    test_set_elements_and_select();
    test_shift();
    test_boundary_conditions();
    test_loop_local_index();
    test_subvolumes();
    test_projection();
    test_matrix_operations();
    test_element_operations();
    test_fft();
    test_fft_real();
    test_spectraldensity();
    test_cross_spectrum();
    test_matrix_algebra();
    test_extended();
    test_clusters();
    test_clusters_random();
    test_clusters_winding();
    if (do_io_tests) {
        test_field_io();
        test_hdf5_output();
        test_output_flags();
    } else {
        hila::out0 << "Field I/O tests skipped (-no_io)\n";
    }
    test_blocking();
    test_spectraldensity_blocking();

    hila::finishrun();
}
