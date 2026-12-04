#ifndef HILA_CLUSTERS_H_
#define HILA_CLUSTERS_H_

#include "hila.h"

#include <algorithm>

#include "gpucub.h"

/**
 * @file clusters.h
 * @brief provides cluster finding tools
 * @details Clusters are nearest-neighbour connected sets of sites.  There are two ways to define
 * the connections:
 *
 * 1. "Colour" field Field<T>, T any integral type: neighbouring sites with the same colour are
 *    connected.  Sites with the background colour (by default hila::Clusters::background = 255)
 *    do not belong to any cluster.
 * 2. "Link" field VectorField<T>: non-zero link[d][X] connects sites X and X+d (bond clusters).
 *    Sites without any non-zero links do not belong to any cluster.
 *
 * Example:
 * ----------------------
 * @code {.cpp}
 * #include "clusters.h"
 *
 * Field<uint8_t> cltype;
 * // initialize field cltype to values 0, 1 or background
 * onsites(ALL) {
 *     if (<some condition 1>) cltype[X] = 0;
 *     else if (condition 2>) cltype[X] = 1;
 *     else cltype[X] = hila::Clusters::background;
 * }
 *
 * // create connected clusters of sites with cltype values 0 and 1
 * hila::Clusters cl(cltype);
 *
 * if_rank0() {
 *     hila::out << "Got " << cl.number() << " clusters\n";
 *     for (int i = 0; i < cl.number(); i++) {
 *         hila::out << "Cluster " << i << " type " << cl[i].type() << " size " << cl[i].size() <<
 * '\n';
 *     }
 * }
 * @endcode
 * ----------------------
 * Any integral type and background value can be used:
 * @code {.cpp}
 * Field<int> colour;
 * ...
 * hila::Clusters cl(colour, -1);    // sites with colour -1 are background
 * @endcode
 * With vectorized targets (AVX2, AVX512) the site loops which access Fields of 1 or 2 byte types
 * (e.g. uint8_t) are not vectorized; Field<int> is faster there.
 * ----------------------
 * Alternatively, using links:
 * ----------------------
 * @code {.cpp}
 * VectorField<uint8_t> link = 0;
 *
 * foralldir(d) {
 *     onsites(ALL) {
 *         if (<cond>) link[d][X] = 1;
 *     }
 * }
 * hila::Clusters cl(link);
 * ...
 * // same functions as in first case, type() is 0
 * @endcode
 * ----------------------
 *
 * Functions:
 *
 * Constructor: hila::Clusters(const Field<T> & clustertype, T background = 255),
 * or hila::Clusters(const VectorField<T> & link)
 * Example:
 *      hila::Clusters cluster(cltype);   // initialize var cluster
 *
 * Above is equivalent with
 *      hila::Clusters cluster;
 *      cluster.find(cltype);
 *
 * size_t hila::Clusters::number() - return the total number of clusters.
 * Example:
 *      hila::out0 << "Found " << cluster.number() << " clusters\n";
 *
 * The clusters are ordered by type, then by label.  The properties of the cluster number i are
 * accessed with array index syntax []:
 * hila::Clusters::cluster_ref  hila::Clusters::operator[](int64_t)
 * i.e. `cluster[i]` returns a const reference to cluster number i
 *
 * Properties can be queried by functions
 * int64_t hila::Clusters::cluster_ref::size() - the size of cluster (number of sites)
 * int64_t hila::Clusters::cluster_ref::links() - number of nearest-neighbour links inside the
 *     cluster: non-zero links for link clusters, neighbouring site pairs for colour clusters
 * int64_t hila::Clusters::cluster_ref::area() - the surface area of cluster
 * std::vector<SiteIndex> hila::Clusters::cluster_ref::sites() - vector of cluster sites
 * int64_t hila::Clusters::cluster_ref::type() - the type (colour) of the cluster, 0 for links
 * uint64_t hila::Clusters::cluster_ref::label() - label of the cluster: the smallest
 *     SiteIndex(..).value of its sites.  The label Field (get_labels()) contains the label of
 *     each site, or hila::Clusters::background_label for sites not in any cluster.
 *
 * area() and sites() are expensive operators and must be called by all MPI ranks
 * Area is defined by the number of links where one end belongs to the cluster, another does not.
 *
 * Example:
 * @code {.cpp}
 *      Field<uint8_t> cltypes:
 *      ... // fill cltypes
 *
 *      hila::Clusters cl(cltypes);   // create clusters
 *
 *      hila::out0 << "Number of clusters found: " << cl.number() << '\n';
 *      for (int64_t i = 0; i < cl.number(); ++i) {
 *           hila::out0 << "Cluster " << i << " size: " << cl[i].size()
 *                      << " surface area: " << cl[i].area()
 *                      << " type " << cl[i].type() << '\n';
 *      }
 *
 *      hila::out0 << "Cluster 0 coordinates:\n";
 *      auto sitelist = cl[0].sites();
 *      for (auto s : sitelist) {
 *           hila::out0 << s.coordinates() << '\n';
 *      }
 * @endcode
 *
 * Method: union-find (on GPUs with atomic operations) on the sites of each MPI rank, then
 * the clusters which cross rank boundaries are joined by iteratively exchanging labels across
 * the boundaries.  The number of passes over the lattice does not grow with the lattice size,
 * only with the number of rank domains a cluster passes through.
 */


namespace hila {

#define CLUSTER_BACKGROUND_ 0xFF

namespace cluster_internal {

/// connection mask of a site: bit d (d < NDIM) = connected to X+d, bit 7 = site is in a cluster
#ifdef VECTORIZED
using conn_t = uint32_t; // 4 or 8 byte Fields are vectorized
#else
using conn_t = uint8_t;
#endif
constexpr conn_t active_bit = 0x80;

/// in classify, the number of links of a site (0..NDIM) is packed to the low bits of the
/// sort key: key = label << link_bits | links (labels are smaller than the volume)
constexpr int link_bits = 3;
static_assert(NDIM < (1 << link_bits), "too many dimensions for the link count");

/// union-find over the on-node connections given by conn.  labels must contain the
/// SiteIndex value of each active site; on return they contain the smallest SiteIndex value
/// of each node-local connected set.  Returns the root (local site index) of each site,
/// free with free_roots()
unsigned *local_union_find(const Field<conn_t> &conn, Field<uint64_t> &labels);

void free_roots(unsigned *root);

#ifndef VECTORIZED

/// connections from the sites of this rank to the sites of other ranks (in the halo)
struct boundary_edges {
    unsigned *site = nullptr; // local site index
    unsigned *halo = nullptr; // field index of the connected neighbour, in the halo
    size_t n = 0;
};

/// The edges to the other ranks.  conn must be gathered to the - directions.
boundary_edges make_boundary_edges(const Field<conn_t> &conn);

/// Lower the root labels of the local sets with the labels across the edges (labels must
/// be gathered), and relabel the edge sites.  Returns the number of lowered roots.
int64_t hook_edges(const boundary_edges &edges, const unsigned *root, Field<uint64_t> &labels);

/// label of the root to all sites
void relabel_all(const unsigned *root, Field<uint64_t> &labels);

void free_edges(boundary_edges &edges);

#else

/// Lower the labels of the node-local sets with the candidate labels cand from other ranks.
/// Returns the number of lowered roots.
int64_t hook_roots(const unsigned *root, const Field<uint64_t> &cand, Field<uint64_t> &labels);

#endif

} // namespace cluster_internal


class Clusters {

  private:
    // label of each site: the smallest SiteIndex value of the cluster
    Field<uint64_t> labels;

    // number of connections of each site to the + directions, for the link counts
    Field<cluster_internal::conn_t> nlinks;

    struct cl_struct {
        uint64_t label;
        int64_t size;
        int64_t type;
        int64_t links;
    };

    // clist vector contains information for all clusters
    std::vector<cl_struct> clist;

    class cluster_ref {
        const Clusters &clusters;
        size_t index;

      public:
        cluster_ref() = delete;
        cluster_ref(const Clusters &clust, const size_t i) : clusters(clust), index(i) {}
        ~cluster_ref() = default;

        /// @brief return size of cluster
        auto size() const {
            return clusters.clist[index].size;
        }

        /// @brief return type of the cluster (the colour of its sites, 0 for link clusters)
        int64_t type() const {
            return clusters.clist[index].type;
        }

        /// @brief return the label of cluster i
        /// Each cluster has unique 64-bit label, the smallest SiteIndex value of its sites
        uint64_t label() const {
            return clusters.clist[index].label;
        }

        /// @brief return the number of nearest-neighbour links inside the cluster: for link
        /// clusters the number of non-zero links, for colour clusters the number of
        /// neighbouring site pairs.  E.g. a closed loop of links has as many links as sites,
        /// but a loop which crosses itself has more links than sites.
        int64_t links() const {
            return clusters.clist[index].links;
        }

        /// @brief returns the area of the cluster
        /// Must be called from all MPI ranks - involves reduction
        int64_t area() const {
            assert_all_ranks_present();

            uint64_t lbl = clusters.clist[index].label;
            int64_t cl_area = 0;

            onsites (ALL) {
                if (clusters.labels[X] == lbl) {
                    for (Direction d = e_x; d < NDIRS; ++d) {
                        if (clusters.labels[X + d] != lbl)
                            cl_area += 1;
                    }
                }
            }

            return cl_area;
        }

        /// @brief returns std::vector of SiteIndex for cluster
        /// Expensive operation, can possibly overflow the memory of the node 0
        /// Must be called from all MPI ranks

        std::vector<SiteIndex> sites() const {
            assert_all_ranks_present();

            SiteSelect sites;
            uint64_t la = clusters.clist[index].label;

            onsites (ALL) {
                if (clusters.labels[X] == la)
                    sites.select(X);
            }
            return sites.move_sites();
        }

        ///////////////////////////////////////////////////////////////////
        /// Make this iterator by the rest of the definitions
        /// Now we can use
        /// for (auto r : cls) hila::out0 << r.size();

        using iterator_category = std::input_iterator_tag;
        using difference_type = std::ptrdiff_t;

        /// deref operator returns the item, not a pointer to it!
        /// this tomfoolery makes the iterator work
        auto operator*() const {
            return *this;
        }

        auto operator++() {
            index++;
            return *this;
        }
        auto operator++(int) {
            auto tmp = *this;
            ++(*this);
            return tmp;
        }
        friend bool operator!=(const hila::Clusters::cluster_ref &a,
                               const hila::Clusters::cluster_ref &b) {
            return a.index != b.index;
        }
        friend bool operator==(const hila::Clusters::cluster_ref &a,
                               const hila::Clusters::cluster_ref &b) {
            return a.index == b.index;
        }

        /// iterator definitions end
        /////////////////////////////////////////////////////////////////
    };


    void make_local_clist(); // defined below, inline

    /// local cluster list from the runs of equal sort keys (label << link_bits | links of
    /// the site), in increasing key order; background sites (key background_label) skipped
    void clist_from_runs(const uint64_t *keys, const unsigned *counts, size_t nruns) {
        clist.clear();
        for (size_t i = 0; i < nruns; i++) {
            if (keys[i] == hila::Clusters::background_label)
                continue;
            uint64_t label = keys[i] >> cluster_internal::link_bits;
            int64_t nl = keys[i] & ((1 << cluster_internal::link_bits) - 1);
            if (clist.size() == 0 || clist.back().label != label)
                clist.push_back({label, 0, 0, 0});
            clist.back().size += counts[i];
            clist.back().links += nl * counts[i];
        }
    }

    /// Timer "Cluster finding" of the label growth and classification.  find() calls
    /// make_labels() and classify(): the timer runs only in the outermost call.
    class timer_guard {
        static hila::timer &timer() {
            static hila::timer t("Cluster finding");
            return t;
        }
        static int &depth() {
            static int d = 0;
            return d;
        }

      public:
        timer_guard() {
            if (depth()++ == 0)
                timer().start();
        }
        ~timer_guard() {
            if (--depth() == 0)
                timer().stop();
        }
    };

    void assert_cl_index(size_t i) const {
        if (i >= clist.size()) {
            hila::out0 << "Incorrect cluster index " << i << ", there are only " << clist.size()
                       << " clusters\n";
            exit(0);
        }
    }

    /// labels from the connection mask, see cluster_internal::active_bit
    void make_labels_from_connections(const Field<cluster_internal::conn_t> &conn) {

        assert_all_ranks_present();

        // links to the + directions of each site
        onsites (ALL) {
            cluster_internal::conn_t c = 0;
            foralldir (d)
                c += (conn[X] >> (int)d) & 1;
            nlinks[X] = c;
        }

        // start from the SiteIndex of each active site
        onsites (ALL) {
            if (conn[X] & cluster_internal::active_bit)
                labels[X] = SiteIndex(X.coordinates()).value;
            else
                labels[X] = hila::Clusters::background_label;
        }

        // node-local clusters
        unsigned *root = cluster_internal::local_union_find(conn, labels);

        // join the clusters across rank boundaries: take the smallest label of the
        // connected neighbours on other ranks, lower the label of the local set
        if (hila::number_of_nodes() > 1) {
#ifndef VECTORIZED
            // Only the sites with connections to other ranks take part.  The connection
            // of X - d to X is in conn[X - d], gather conn to the - directions
            foralldir (d)
                conn.gather(-d, ALL);
            auto edges = cluster_internal::make_boundary_edges(conn);
            int64_t changed;
            do {
                for (Direction d = e_x; d < NDIRS; ++d)
                    labels.start_gather(d, ALL);
                for (Direction d = e_x; d < NDIRS; ++d)
                    labels.wait_gather(d, ALL);
                changed = cluster_internal::hook_edges(edges, root, labels);
                hila::reduce_node_sum(changed, true);
            } while (changed > 0);
            cluster_internal::free_edges(edges);
            // the labels of the other sites from their roots
            cluster_internal::relabel_all(root, labels);
#else
            // vectorized layout: candidate labels with a site loop
            Field<uint64_t> cand;
            int64_t changed;
            do {
                onsites (ALL) {
                    uint64_t c = hila::Clusters::background_label;
                    if (conn[X] & cluster_internal::active_bit) {
                        foralldir (d) {
                            if ((conn[X] >> (int)d) & 1) {
                                if (labels[X + d] < c)
                                    c = labels[X + d];
                            }
                            if ((conn[X - d] >> (int)d) & 1) {
                                if (labels[X - d] < c)
                                    c = labels[X - d];
                            }
                        }
                    }
                    cand[X] = c;
                }
                changed = cluster_internal::hook_roots(root, cand, labels);
                hila::reduce_node_sum(changed, true);
            } while (changed > 0);
#endif
        }

        cluster_internal::free_roots(root);
    }


  public:
    /// @brief hila::Clusters::background is the default background colour, which marks
    /// "non-interesting" sites
    static constexpr uint8_t background = CLUSTER_BACKGROUND_; // 8 ones here = 255

    /// @brief label of the sites which are not in any cluster
    static constexpr uint64_t background_label = ~static_cast<uint64_t>(0);

    Clusters() = default;
    ~Clusters() = default;

    template <typename inttype, std::enable_if_t<std::is_integral<inttype>::value, int> = 0>
    Clusters(const Field<inttype> &type,
             const inttype bg = static_cast<inttype>(hila::Clusters::background)) {
        find(type, bg);
    }

    template <typename inttype, std::enable_if_t<std::is_integral<inttype>::value, int> = 0>
    Clusters(const VectorField<inttype> &vfield) {
        find(vfield);
    }

    /// @brief find nearest-neighbour -connected clusters which have the same type
    /// @param type field which contains the type ("colour") of the site
    /// @param bg type value which indicates that the site does not belong to any cluster,
    /// default hila::Clusters::background (255)
    template <typename inttype, std::enable_if_t<std::is_integral<inttype>::value, int> = 0>
    void find(const Field<inttype> &type,
              const inttype bg = static_cast<inttype>(hila::Clusters::background)) {
        timer_guard timing;
        make_labels(type, bg);
        classify(type);
    }

    /// @brief nearest-neighbour -connected clusters which connecting link
    /// @param link[d][X] is non-zero if sites X and X + d are to be connected
    /// Sites without any links do not belong to any cluster.  The type of the clusters is 0.
    template <typename inttype, std::enable_if_t<std::is_integral<inttype>::value, int> = 0>
    void find(const VectorField<inttype> &link) {
        timer_guard timing;
        assert_all_ranks_present();
        using cluster_internal::conn_t;
        Field<conn_t> conn = 0;
        // direction loop outside: link[d] with d inside the site loop does not vectorize
        foralldir (d) {
            onsites (ALL) {
                if (link[d][X] != 0)
                    conn[X] |= (conn_t)((1 << (int)d) | cluster_internal::active_bit);
                if (link[d][X - d] != 0)
                    conn[X] |= cluster_internal::active_bit;
            }
        }
        make_labels_from_connections(conn);
        classify();
    }


    /// @brief number of clusters found
    size_t number() const {
        return clist.size();
    }

    /// @brief number of clusters found
    size_t size() const {
        return clist.size();
    }

    /// @brief access cluster number i
    const auto operator[](size_t i) const {
        assert_cl_index(i);
        return cluster_ref(*this, i);
    }


    cluster_ref begin() {
        return cluster_ref(*this, 0);
    }
    cluster_ref end() {
        return cluster_ref(*this, clist.size());
    }


    /// @brief make only the Field representation of cluster labels, without counting the clusters
    /// @param type - input field classifying the sites
    /// @param bg - background value of type
    /// @details Usually this call is not needed, use hila::Clusters::find() or constructor
    template <typename inttype, std::enable_if_t<std::is_integral<inttype>::value, int> = 0>
    void make_labels(const Field<inttype> &type,
                     const inttype bg = static_cast<inttype>(hila::Clusters::background)) {

        timer_guard timing;
        assert_all_ranks_present();
        using cluster_internal::conn_t;
        Field<conn_t> conn;
        onsites (ALL) {
            conn_t m = 0;
            if (type[X] != bg) {
                m = cluster_internal::active_bit;
                foralldir (d) {
                    if (type[X + d] == type[X])
                        m |= (conn_t)(1 << (int)d);
                }
            }
            conn[X] = m;
        }
        make_labels_from_connections(conn);
    }

    /// @brief obtain const refence to cluster label Field var
    /// Clusters::find() must have been called before this

    const auto &get_labels() const {
        return labels;
    }

    /// @brief classify clusters from existing label field (make_labels() called before)
    /// @details Constructs vector with cluster info, which can be queried
    /// Normally not needed, hila::Clusters::find() already does the search
    /// @param type the type field given to make_labels()
    template <typename inttype, std::enable_if_t<std::is_integral<inttype>::value, int> = 0>
    void classify(const Field<inttype> &type) {
        timer_guard timing;
        start_classify();

        // The type of a cluster is the type of its label site.  The label site is on exactly
        // one rank, the other ranks keep type 0 and the merge sums the types.
        std::vector<unsigned> idx;
        std::vector<size_t> which;
        for (size_t k = 0; k < clist.size(); k++) {
            CoordinateVector c = SiteIndex(clist[k].label).coordinates();
            if (lattice->is_on_mynode(c)) {
                idx.push_back(lattice->site_index(c));
                which.push_back(k);
            }
        }
        if (idx.size() > 0) {
            std::vector<inttype> tv(idx.size());
            type.fs->payload.gather_elements(tv.data(), idx.data(), (int)idx.size(), lattice);
            for (size_t i = 0; i < idx.size(); i++)
                clist[which[i]].type = tv[i];
        }

        finish_classify();
    }

    /// @brief classify without types (type of all clusters is 0)
    void classify() {
        timer_guard timing;
        start_classify();
        finish_classify();
    }

  private:
    /// local cluster list (label, size) of this rank, type 0
    void start_classify() {

        if (!labels.is_initialized(ALL)) {
            hila::error("hila::Clusters::classify() called without preceding "
                        "hila::Clusters::make_labels()");
        }
        assert_all_ranks_present();

        clist.clear();
        make_local_clist();
    }

    /// merge the local lists of the ranks, order and deliver the result to all ranks
    void finish_classify() {

        // Now merge the clist across mpi ranks
        // communicate and merge in node pairs

        int nn = hila::number_of_nodes();
        int myrank = hila::myrank();

        for (int step = 1; step < nn; step *= 2) {
            if (myrank % (2 * step) == step) {

                // we're "odd" pair, send to "even"
                hila::send_to(myrank - step, clist);
                clist.clear(); // in order to save space

            } else if (myrank % (2 * step) == 0 && myrank + step < nn) {

                // Now "even", receive from "odd" and merge data
                std::vector<cl_struct> clist_n, merged;
                hila::receive_from(myrank + step, clist_n);

                size_t i = 0, n = 0;
                while (i < clist.size() && n < clist_n.size()) {
                    if (clist[i].label < clist_n[n].label) {
                        merged.push_back(clist[i++]);

                    } else if (clist[i].label == clist_n[n].label) {
                        merged.push_back(clist[i++]);
                        merged.back().size += clist_n[n].size;
                        merged.back().links += clist_n[n].links;
                        merged.back().type += clist_n[n++].type; // type is set on one rank

                    } else {
                        merged.push_back(clist_n[n++]);
                    }
                }
                // only 1 of the following is done (if either)
                while (i < clist.size()) {
                    merged.push_back(clist[i++]);
                }
                while (n < clist_n.size()) {
                    merged.push_back(clist_n[n++]);
                }
                clist_n.clear();
                clist = std::move(merged);
            }
        }

        // order by type, then label
        // (sort indices: std::sort of cl_struct would find also hila::swap)
        if (myrank == 0) {
            std::vector<size_t> idx(clist.size());
            for (size_t i = 0; i < idx.size(); i++)
                idx[i] = i;
            std::sort(idx.begin(), idx.end(), [this](size_t a, size_t b) {
                return clist[a].type < clist[b].type ||
                       (clist[a].type == clist[b].type && clist[a].label < clist[b].label);
            });
            std::vector<cl_struct> sorted(clist.size());
            for (size_t i = 0; i < idx.size(); i++)
                sorted[i] = clist[idx[i]];
            clist = std::move(sorted);
        }

        hila::barrier();

        // deliver clist to all ranks after all
        hila::broadcast(clist);

    } // void finish_classify()


}; // class clusters


#if !defined(HILAPP)

#if defined(CUDA) || defined(HIP)

namespace cluster_internal {

/// neighbour index of site i to direction d (d < NDIM); >= volume if off-node
struct nb_access {
#ifdef LAYOUT_ON_THE_FLY
    hila::site_layout_struct layout;
    __device__ inline unsigned operator()(unsigned i, int d) const {
        return layout.neighbour(i, d);
    }
#else
    const unsigned *nb[NDIRS];
    __device__ inline unsigned operator()(unsigned i, int d) const {
        return nb[d][i];
    }
#endif
};

inline nb_access make_nb_access() {
    nb_access a;
#ifdef LAYOUT_ON_THE_FLY
    a.layout = lattice->mynode.layout;
#else
    for (int d = 0; d < NDIRS; d++)
        a.nb[d] = lattice->backend_lattice->d_neighb[d];
#endif
    return a;
}

/// root of i; parent array is read as volatile, it is changed by other threads
__device__ inline unsigned find_root(const unsigned *parent, unsigned i) {
    const volatile unsigned *p = parent;
    unsigned q = p[i];
    while (q != i) {
        i = q;
        q = p[i];
    }
    return i;
}

/// join the sets of a and b: the larger root is attached to the smaller one
/// (Playne & Hawick, IEEE TPDS 29 (2018) 1217)
__device__ inline void unite(unsigned *parent, unsigned a, unsigned b) {
    while (true) {
        a = find_root(parent, a);
        b = find_root(parent, b);
        if (a == b)
            return;
        if (a > b) {
            unsigned t = a;
            a = b;
            b = t;
        }
        unsigned old = atomicMin(parent + b, a);
        if (old == b)
            return;
        // b was attached to old by another thread meanwhile: join a and old
        b = old;
    }
}

__global__ void uf_init_kernel(unsigned *parent, unsigned n) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i < n)
        parent[i] = i;
}

__global__ void uf_union_kernel(unsigned *parent, const conn_t *conn, nb_access nb, unsigned n) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i < n) {
        conn_t m = conn[i];
        if (m & active_bit) {
            for (int d = 0; d < NDIM; d++) {
                if ((m >> d) & 1) {
                    unsigned j = nb(i, d);
                    if (j < n)
                        unite(parent, i, j);
                }
            }
        }
    }
}

__global__ void uf_flatten_kernel(unsigned *parent, unsigned n) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i < n)
        parent[i] = find_root(parent, i);
}

/// smallest label of the set to its root
__global__ void uf_root_min_kernel(const unsigned *root, uint64_t *label, unsigned n) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i < n) {
        unsigned r = root[i];
        if (r != i)
            atomicMin((unsigned long long *)(label + r), (unsigned long long)label[i]);
    }
}

/// label of the root to all sites
__global__ void uf_relabel_kernel(const unsigned *root, uint64_t *label, unsigned n) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i < n) {
        unsigned r = root[i];
        if (r != i)
            label[i] = label[r];
    }
}

/// edges to the halo of site i: up directions from conn[i], down directions from the
/// conn halo.  Counts the edges (site == nullptr) or writes them to slots from pos
__global__ void uf_edges_kernel(const conn_t *conn, nb_access nb, unsigned n, unsigned *site,
                                unsigned *halo, unsigned long long *pos) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i < n) {
        for (int d = 0; d < NDIM; d++) {
            unsigned j = nb(i, d);
            bool up = j >= n && ((conn[i] >> d) & 1);
            unsigned jd = nb(i, NDIRS - 1 - d); // opposite direction of d
            bool down = jd >= n && ((conn[jd] >> d) & 1);
            if (up || down) {
                unsigned long long k = atomicAdd(pos, (unsigned long long)(up + down));
                if (site != nullptr) {
                    if (up) {
                        site[k] = i;
                        halo[k++] = j;
                    }
                    if (down) {
                        site[k] = i;
                        halo[k] = jd;
                    }
                }
            }
        }
    }
}

__global__ void uf_edge_hook_kernel(const unsigned *site, const unsigned *halo, size_t ne,
                                    const unsigned *root, uint64_t *label,
                                    unsigned long long *count) {
    size_t k = threadIdx.x + (size_t)blockIdx.x * blockDim.x;
    if (k < ne) {
        uint64_t c = label[halo[k]];
        unsigned r = root[site[k]];
        if (c < label[r]) {
            unsigned long long old =
                atomicMin((unsigned long long *)(label + r), (unsigned long long)c);
            if (old > c)
                atomicAdd(count, 1ULL);
        }
    }
}

__global__ void uf_edge_relabel_kernel(const unsigned *site, size_t ne, const unsigned *root,
                                       uint64_t *label) {
    size_t k = threadIdx.x + (size_t)blockIdx.x * blockDim.x;
    if (k < ne) {
        unsigned i = site[k];
        label[i] = label[root[i]];
    }
}

inline unsigned *local_union_find(const Field<conn_t> &conn, Field<uint64_t> &labels) {
    unsigned n = lattice->mynode.volume;
    unsigned blocks = (n + N_threads - 1) / N_threads;
    auto stream = hila::compute_stream();

    unsigned *parent;
    gpuMalloc(&parent, n * sizeof(unsigned));
    uint64_t *lb = labels.field_buffer();

    uf_init_kernel<<<blocks, N_threads, 0, stream>>>(parent, n);
    uf_union_kernel<<<blocks, N_threads, 0, stream>>>(parent, conn.field_buffer(),
                                                      make_nb_access(), n);
    uf_flatten_kernel<<<blocks, N_threads, 0, stream>>>(parent, n);
    uf_root_min_kernel<<<blocks, N_threads, 0, stream>>>(parent, lb, n);
    uf_relabel_kernel<<<blocks, N_threads, 0, stream>>>(parent, lb, n);
    check_device_error("cluster union-find");

    labels.mark_changed(ALL);
    return parent;
}

inline boundary_edges make_boundary_edges(const Field<conn_t> &conn) {
    unsigned n = lattice->mynode.volume;
    unsigned blocks = (n + N_threads - 1) / N_threads;
    auto stream = hila::compute_stream();
    boundary_edges e;

    unsigned long long *d_pos, ne = 0;
    gpuMalloc(&d_pos, sizeof(unsigned long long));
    gpuMemcpy(d_pos, &ne, sizeof(unsigned long long), gpuMemcpyHostToDevice);
    uf_edges_kernel<<<blocks, N_threads, 0, stream>>>(conn.field_buffer(), make_nb_access(), n,
                                                      nullptr, nullptr, d_pos);
    gpuStreamSynchronize(stream);
    gpuMemcpy(&ne, d_pos, sizeof(unsigned long long), gpuMemcpyDeviceToHost);
    e.n = ne;
    if (e.n > 0) {
        gpuMalloc(&e.site, e.n * sizeof(unsigned));
        gpuMalloc(&e.halo, e.n * sizeof(unsigned));
        ne = 0;
        gpuMemcpy(d_pos, &ne, sizeof(unsigned long long), gpuMemcpyHostToDevice);
        uf_edges_kernel<<<blocks, N_threads, 0, stream>>>(conn.field_buffer(), make_nb_access(),
                                                          n, e.site, e.halo, d_pos);
        check_device_error("cluster boundary edges");
    }
    gpuFree(d_pos);
    return e;
}

inline int64_t hook_edges(const boundary_edges &e, const unsigned *root,
                          Field<uint64_t> &labels) {
    auto stream = hila::compute_stream();
    unsigned long long count = 0;
    if (e.n > 0) {
        size_t blocks = (e.n + N_threads - 1) / N_threads;
        unsigned long long *d_count;
        gpuMalloc(&d_count, sizeof(unsigned long long));
        gpuMemcpy(d_count, &count, sizeof(unsigned long long), gpuMemcpyHostToDevice);

        uint64_t *lb = labels.field_buffer();
        uf_edge_hook_kernel<<<blocks, N_threads, 0, stream>>>(e.site, e.halo, e.n, root, lb,
                                                              d_count);
        uf_edge_relabel_kernel<<<blocks, N_threads, 0, stream>>>(e.site, e.n, root, lb);
        check_device_error("cluster hook");

        gpuStreamSynchronize(stream);
        gpuMemcpy(&count, d_count, sizeof(unsigned long long), gpuMemcpyDeviceToHost);
        gpuFree(d_count);
    }
    // on all ranks: the halo exchange must be done by all
    labels.mark_changed(ALL);
    return count;
}

inline void relabel_all(const unsigned *root, Field<uint64_t> &labels) {
    unsigned n = lattice->mynode.volume;
    unsigned blocks = (n + N_threads - 1) / N_threads;
    uf_relabel_kernel<<<blocks, N_threads, 0, hila::compute_stream()>>>(
        root, labels.field_buffer(), n);
    check_device_error("cluster relabel");
    labels.mark_changed(ALL);
}

inline void free_edges(boundary_edges &e) {
    if (e.n > 0) {
        gpuFree(e.site);
        gpuFree(e.halo);
    }
    e.n = 0;
}

inline void free_roots(unsigned *root) {
    gpuFree(root);
}

} // namespace cluster_internal


namespace cluster_internal {

/// sort keys in place of the labels, see link_bits
__global__ void pack_link_keys_kernel(uint64_t *label, const conn_t *nl, unsigned n) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i < n) {
        uint64_t l = label[i];
        if (l != hila::Clusters::background_label)
            label[i] = (l << link_bits) | nl[i];
    }
}

__global__ void unpack_link_keys_kernel(uint64_t *label, unsigned n) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i < n) {
        uint64_t l = label[i];
        if (l != hila::Clusters::background_label)
            label[i] = l >> link_bits;
    }
}

} // namespace cluster_internal

inline void Clusters::make_local_clist() {

    // Sort the keys (label and the links of the site) and count the runs of equal keys.
    // The keys are made in place of the labels and restored after the sort.
    // Memory: keys are sorted to buf, and the temporary storage of the sort is reused for
    // the run keys
    const unsigned volume = lattice->mynode.volume;
    const unsigned blocks = (volume + N_threads - 1) / N_threads;
    auto stream = hila::compute_stream();
    uint64_t *lb = labels.field_buffer();

    cluster_internal::pack_link_keys_kernel<<<blocks, N_threads, 0, stream>>>(
        lb, nlinks.field_buffer(), volume);
    check_device_error("cluster pack keys");
    gpuStreamSynchronize(stream);

    uint64_t *buf;
    gpuMalloc(&buf, volume * sizeof(uint64_t));

    size_t sort_bytes = 0;
    GPU_CHECK(gpucub::DeviceRadixSort::SortKeys(nullptr, sort_bytes, lb, buf, volume));
    void *big;
    gpuMalloc(&big, std::max(sort_bytes, volume * sizeof(uint64_t)));
    GPU_CHECK(gpucub::DeviceRadixSort::SortKeys(big, sort_bytes, lb, buf, volume));

    cluster_internal::unpack_link_keys_kernel<<<blocks, N_threads, 0, stream>>>(lb, volume);
    check_device_error("cluster unpack keys");

    uint64_t *d_keys = (uint64_t *)big;
    unsigned *d_counts, *d_num_runs;
    gpuMalloc(&d_counts, (volume + 1) * sizeof(unsigned));
    d_num_runs = d_counts + volume; // the last element

    void *d_temp_storage = nullptr;
    size_t temp_storage_bytes = 0;
    GPU_CHECK(gpucub::DeviceRunLengthEncode::Encode(d_temp_storage, temp_storage_bytes, buf,
                                                    d_keys, d_counts, d_num_runs, volume));
    gpuMalloc(&d_temp_storage, temp_storage_bytes);
    GPU_CHECK(gpucub::DeviceRunLengthEncode::Encode(d_temp_storage, temp_storage_bytes, buf,
                                                    d_keys, d_counts, d_num_runs, volume));
    gpuFree(d_temp_storage);

    unsigned nruns;
    gpuMemcpy(&nruns, d_num_runs, sizeof(unsigned), gpuMemcpyDeviceToHost);

    std::vector<uint64_t> keys(nruns);
    std::vector<unsigned> counts(nruns);
    if (nruns > 0) {
        gpuMemcpy(keys.data(), d_keys, sizeof(uint64_t) * nruns, gpuMemcpyDeviceToHost);
        gpuMemcpy(counts.data(), d_counts, sizeof(unsigned) * nruns, gpuMemcpyDeviceToHost);
    }

    gpuFree(d_counts);
    gpuFree(big);
    gpuFree(buf);

    clist_from_runs(keys.data(), counts.data(), nruns);
}

#else // CPU

namespace cluster_internal {

/// neighbour index of site i to direction d (d < NDIM); >= volume if off-node
inline unsigned neighbour_index(unsigned i, int d) {
#ifdef LAYOUT_ON_THE_FLY
    return lattice->mynode.layout.neighbour(i, d);
#else
    return lattice->neighb[d][i];
#endif
}

inline unsigned *local_union_find(const Field<conn_t> &conn, Field<uint64_t> &labels) {
    const unsigned n = lattice->mynode.volume;
    unsigned *parent = new unsigned[n];

    // root with path halving
    auto find_root = [parent](unsigned i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };

    for (unsigned i = 0; i < n; i++)
        parent[i] = i;

    for (unsigned i = 0; i < n; i++) {
        conn_t m = conn.fs->get_element(i);
        if (m & active_bit) {
            for (int d = 0; d < NDIM; d++) {
                if ((m >> d) & 1) {
                    unsigned j = neighbour_index(i, d);
                    if (j < n) {
                        unsigned a = find_root(i), b = find_root(j);
                        if (a < b)
                            parent[b] = a;
                        else if (b < a)
                            parent[a] = b;
                    }
                }
            }
        }
    }

    for (unsigned i = 0; i < n; i++)
        parent[i] = find_root(i);

    // smallest label of each set to its root, and then to all sites of the set
    std::vector<uint64_t> lb(n);
    for (unsigned i = 0; i < n; i++)
        lb[i] = labels.fs->get_element(i);
    for (unsigned i = 0; i < n; i++)
        if (lb[i] < lb[parent[i]])
            lb[parent[i]] = lb[i];
    for (unsigned i = 0; i < n; i++)
        labels.fs->set_element(lb[parent[i]], i);

    labels.mark_changed(ALL);
    return parent;
}

#ifndef VECTORIZED

inline boundary_edges make_boundary_edges(const Field<conn_t> &conn) {
    const unsigned n = lattice->mynode.volume;
    std::vector<unsigned> site, halo;
    for (unsigned i = 0; i < n; i++) {
        conn_t m = conn.fs->get_element(i);
        for (int d = 0; d < NDIM; d++) {
            unsigned j = neighbour_index(i, d);
            if (j >= n && ((m >> d) & 1)) {
                site.push_back(i);
                halo.push_back(j);
            }
            j = neighbour_index(i, NDIRS - 1 - d); // opposite direction of d
            if (j >= n && ((conn.fs->get_element(j) >> d) & 1)) {
                site.push_back(i);
                halo.push_back(j);
            }
        }
    }
    boundary_edges e;
    e.n = site.size();
    if (e.n > 0) {
        e.site = new unsigned[e.n];
        e.halo = new unsigned[e.n];
        std::copy(site.begin(), site.end(), e.site);
        std::copy(halo.begin(), halo.end(), e.halo);
    }
    return e;
}

inline int64_t hook_edges(const boundary_edges &e, const unsigned *root,
                          Field<uint64_t> &labels) {
    int64_t count = 0;
    for (size_t k = 0; k < e.n; k++) {
        uint64_t c = labels.fs->get_element(e.halo[k]);
        unsigned r = root[e.site[k]];
        if (c < labels.fs->get_element(r)) {
            labels.fs->set_element(c, r);
            count++;
        }
    }
    for (size_t k = 0; k < e.n; k++) {
        unsigned i = e.site[k];
        labels.fs->set_element(labels.fs->get_element(root[i]), i);
    }
    // on all ranks: the halo exchange must be done by all
    labels.mark_changed(ALL);
    return count;
}

inline void relabel_all(const unsigned *root, Field<uint64_t> &labels) {
    const unsigned n = lattice->mynode.volume;
    for (unsigned i = 0; i < n; i++)
        if (root[i] != i)
            labels.fs->set_element(labels.fs->get_element(root[i]), i);
    labels.mark_changed(ALL);
}

inline void free_edges(boundary_edges &e) {
    delete[] e.site;
    delete[] e.halo;
    e.site = e.halo = nullptr;
    e.n = 0;
}

#else

inline int64_t hook_roots(const unsigned *root, const Field<uint64_t> &cand,
                          Field<uint64_t> &labels) {
    const unsigned n = lattice->mynode.volume;
    int64_t count = 0;
    std::vector<uint64_t> lb(n);
    for (unsigned i = 0; i < n; i++)
        lb[i] = labels.fs->get_element(i);
    for (unsigned i = 0; i < n; i++) {
        uint64_t c = cand.fs->get_element(i);
        if (c < lb[i]) {
            count++;
            if (c < lb[root[i]])
                lb[root[i]] = c;
        }
    }
    if (count > 0) {
        for (unsigned i = 0; i < n; i++)
            labels.fs->set_element(lb[root[i]], i);
    }
    // on all ranks: the halo exchange must be done by all
    labels.mark_changed(ALL);
    return count;
}

#endif

inline void free_roots(unsigned *root) {
    delete[] root;
}

} // namespace cluster_internal


inline void Clusters::make_local_clist() {

    const size_t volume = lattice->mynode.volume;

    // sort keys (label and the links of the site, see link_bits) of the sites in clusters
    std::vector<uint64_t> lt;
    lt.reserve(volume);
    for (size_t i = 0; i < volume; i++) {
        uint64_t l = labels.fs->get_element(i);
        if (l != hila::Clusters::background_label)
            lt.push_back((l << cluster_internal::link_bits) | nlinks.fs->get_element(i));
    }
    std::sort(lt.begin(), lt.end());

    // runs of equal keys
    std::vector<uint64_t> keys;
    std::vector<unsigned> counts;
    size_t i = 0;
    while (i < lt.size()) {
        size_t istart = i;
        for (++i; i < lt.size() && lt[i] == lt[istart]; ++i)
            ;
        keys.push_back(lt[istart]);
        counts.push_back(i - istart);
    }
    clist_from_runs(keys.data(), counts.data(), keys.size());
}

#endif // CPU

#endif // !HILAPP


} // namespace hila


#endif
