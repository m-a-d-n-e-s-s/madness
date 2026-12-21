/// \file magnetic_peierls.h
/// \brief Peierls-folded Gaussian convolutions: the phase conjugation e^{-i kappa x_b x_a} G_a e^{+i kappa x_b x_a}
///        of a Gaussian convolution along axis a as one convolution with the kernel g(D) e^{-i kappa x_b D},
///        D = x_a - x_a', x_b a spectator coordinate; no function is multiplied by a phase.
///
/// The operator is applied in the non-standard form like the low-dimensional apply of SeparatedConvolution
/// (apply2_lowdim_full), with the spectator axis b no longer an identity: per box of half width h and centre
/// X along b, x_b = X + h t, |t| <= 1, and (Rayleigh)
///
///     e^{-i kappa h D t} = sum_j (2j+1) (-i)^j j_j(kappa h D) P_j(t).
///
/// Projected onto the degree-(k-1) polynomials of the box along b, P_j(t) has the matrix
/// N_j(r,s) = int phi_r phi_s P_j, which vanishes for j > 2k-2: the projected operator is the finite sum
///
///     P [g e^{-i kappa x_b D}] P = sum_{j=0}^{2k-2} [g(D) e^{-i kappa X D} (2j+1)(-i)^j j_j(kappa h D)] (x) N_j,
///
/// exact.  The active factor of term j is a translation-invariant 1D kernel (ModulatedGaussianFamily, all j),
/// with q = kappa X and z = kappa h fixed per spectator box.  In the NS form the R blocks (children basis) take
/// the spectator in the children basis, one child at a time (its own centre and half width), the T blocks the
/// parent box.
///
/// Cost: the kernel blocks are built on first use and kept for the process (all orders j of one (expnt, q, z) in one
/// quadrature pass, each block once).
#ifndef MADNESS_MRA_MAGNETIC_PEIERLS_H__INCLUDED
#define MADNESS_MRA_MAGNETIC_PEIERLS_H__INCLUDED

#include <madness/mra/magnetic_primitives.h>
#include <madness/mra/legendre.h>
#include <madness/world/worldhashmap.h>
#include <cmath>
#include <mutex>
#include <memory>
#include <atomic>

namespace madness {
namespace magnetic {

/// j_0(x) .. j_J(x) for x >= 0 in one sweep (J < 256): upward recurrence while n <= x (stable there), above it the
/// ratios r_n = j_n / j_{n-1} from the downward continued fraction r_n = x / (2n + 1 - x r_{n+1}); small x by the
/// series.  Absolute error below 2e-13 for x <= 1e4, j <= 30 (against std::sph_bessel, which costs ~2 us per call)
inline void sph_bessel_all(const int J, const double x, double* b) {
    if (x < 1e-3) {   // j_n(x) = x^n / (2n+1)!! (1 - x^2 / (2 (2n+3)) + x^4 / (8 (2n+3)(2n+5)))
        double t = 1.0;
        const double x2 = x * x;
        for (int n = 0; n <= J; ++n) {
            if (n > 0) t *= x / (2 * n + 1);
            b[n] = t * (1.0 - x2 / (2.0 * (2 * n + 3)) + x2 * x2 / (8.0 * (2 * n + 3) * (2 * n + 5)));
        }
        return;
    }
    const double s = std::sin(x), c = std::cos(x);
    b[0] = s / x;
    if (J == 0) return;
    b[1] = (s / x - c) / x;
    // upward up to m = min(J, floor(x)); a start value near a zero of j_m is avoided (m - 1 then)
    int m = std::min(J, int(std::floor(x)));
    for (int n = 2; n <= m; ++n) b[n] = (2 * n - 1) / x * b[n - 1] - b[n - 2];
    if (m >= J) return;
    if (m < 1) m = 1;   // j_0, j_1 are exact; ratios from n = 2 on
    if (m >= 2 && std::abs(b[m]) < 0.1 * std::abs(b[m - 1])) --m;
    const int nstart = J + 20 + int(std::sqrt(40.0 * (J + 1)));
    double r = 0.0;
    double rr[256];
    for (int n = nstart; n > m; --n) {
        r = x / (2 * n + 1 - x * r);
        if (n <= J) rr[n] = r;
    }
    for (int n = m + 1; n <= J; ++n) b[n] = rr[n] * b[n - 1];
}

/// all Bessel orders j = 0..2k-2 of the modulated 1D kernel in simulation coordinates,
/// K_j(X) = sqrt(expnt/pi) e^{-expnt X^2} e^{-i q X} (2j+1) (-i)^j j_j(z X):
/// the rnlp blocks of all orders come from one quadrature pass (the Gaussian, the phase and the Legendre functions
/// are shared, the Bessel functions of all orders from one recurrence), and every (n, lx) is computed once
/// (threads asking for it meanwhile wait)
class ModulatedGaussianFamily {
public:
    const int k;
    const double expnt, q, z;

    /// the NS blocks of one order j at (n, lx), as Convolution1D::nonstandard (without its SVD approximations)
    struct NSBlock {
        Tensor<double_complex> R, T;   ///< empty if negligible
        double Rnormf = 0.0, Tnormf = 0.0;
    };

    ModulatedGaussianFamily(int k, double expnt, double q, double z) : k(k), expnt(expnt), q(q), z(z) {
        MADNESS_CHECK(autoc(k, &c_));
        Tensor<double> hg;
        MADNESS_CHECK(two_scale_hg(k, &hg));
        hgT_ = transpose(hg);
    }

    /// NS blocks of all orders j = 0..2k-2 at (n, lx), computed once
    const std::vector<NSBlock>& ns_all(const Level n, const Translation lx) const {
        NSEntry* e = entry(ns_entries_, LKey{n, lx});
        std::call_once(e->once, [&] { e->v = compute_ns(n, lx); });
        return e->v;
    }

    /// v_p^{(j)} = 2^{-n/2} int_{lx}^{lx+1} K_j(x 2^{-n}) phi_p(x - lx) dx, p < 2k, all j (zero where negligible)
    const std::vector<Tensor<double_complex>>& rnlp_all(const Level n, const Translation lx) const {
        return rnlp_entry(n, lx)->v;
    }

    /// highest order with a nonzero rnlp at (n, lx) (-1: all zero)
    int rnlp_order(const Level n, const Translation lx) const { return rnlp_entry(n, lx)->J; }

    /// as GaussianConvolution1D::issmall: |modulation| <= 2j+1 is covered by the tolerances, the Gaussian decides
    bool issmall(Level n, Translation lx) const {
        if (lx == 0) return false;
        const double beta = expnt * std::pow(0.25, double(n));
        const auto ll = lx > 0 ? lx - 1 : lx + 1;
        return beta * ll * ll > 49.0;
    }

private:
    struct Entry {
        std::once_flag once;
        std::vector<Tensor<double_complex>> v;
        int J = -1;
    };
    struct NSEntry {
        std::once_flag once;
        std::vector<NSBlock> v;
    };
    struct LKey {
        Level n;
        Translation l;
        bool operator==(const LKey& o) const { return n == o.n && l == o.l; }
        hashT hash() const {
            hashT h = hash_value(l);
            hash_combine(h, n);
            return h;
        }
    };
    template <typename E>
    using EntryMap = ConcurrentHashMap<LKey, std::shared_ptr<E>>;
    mutable EntryMap<Entry> entries_;
    mutable EntryMap<NSEntry> ns_entries_;
    Tensor<double> c_, hgT_;

    /// the entry of key, created empty if absent (entries are never removed, the pointer stays valid)
    template <typename E>
    static E* entry(EntryMap<E>& map, const LKey& key) {
        {
            typename EntryMap<E>::const_accessor a;
            if (map.find(a, key)) return a->second.get();
        }
        typename EntryMap<E>::accessor a;
        [[maybe_unused]] const bool inserted = map.insert(a, key);
        if (!a->second) a->second = std::make_shared<E>();
        return a->second.get();
    }

    /// the rnlp entry of (n, lx), computed once
    Entry* rnlp_entry(const Level n, const Translation lx) const {
        Entry* e = entry(entries_, LKey{n, lx});
        std::call_once(e->once, [&] { e->J = compute(n, lx, e->v); });
        return e;
    }

    /// r_ij at (n, lx) of order j, as Convolution1D::rnlij
    Tensor<double_complex> rnlij(const Level n, const Translation lx, const int j) const {
        const int twok = 2 * k;
        Tensor<double_complex> R(2 * twok);
        R(Slice(0, twok - 1)) = rnlp_all(n, lx - 1)[j];
        R(Slice(twok, 2 * twok - 1)) = rnlp_all(n, lx)[j];
        R.scale(std::pow(0.5, 0.5 * n));
        return inner(c_, R);
    }

    /// as Convolution1D::nonstandard for every order
    std::vector<NSBlock> compute_ns(const Level n, const Translation lx) const {
        const int nj = 2 * k - 1;
        std::vector<NSBlock> v(nj);
        if (issmall(n, lx)) return v;
        const Translation lx2 = 2 * lx;
        int J = -1;
        for (Translation l = lx2 - 2; l <= lx2 + 1; ++l) J = std::max(J, rnlp_order(n + 1, l));
        for (int j = 0; j <= J; ++j) {
            const Tensor<double_complex> r0 = rnlij(n + 1, lx2, j);
            const Tensor<double_complex> rp = rnlij(n + 1, lx2 + 1, j);
            const Tensor<double_complex> rm = rnlij(n + 1, lx2 - 1, j);
            Tensor<double_complex> R(2 * k, 2 * k);
            copy_2d_patch(R.ptr(), 2 * k, r0.ptr(), k, k, k);
            copy_2d_patch(R.ptr() + 2 * k * k + k, 2 * k, r0.ptr(), k, k, k);
            copy_2d_patch(R.ptr() + 2 * k * k, 2 * k, rp.ptr(), k, k, k);
            copy_2d_patch(R.ptr() + k, 2 * k, rm.ptr(), k, k, k);
            R = transform(R, hgT_);
            Tensor<double_complex> RT(2 * k, 2 * k);
            fast_transpose(2 * k, 2 * k, R.ptr(), RT.ptr());
            NSBlock& b = v[j];
            b.R = RT;
            b.T = Tensor<double_complex>(k, k);
            copy_2d_patch(b.T.ptr(), k, b.R.ptr(), 2 * k, k, k);
            b.Rnormf = b.R.normf();
            b.Tnormf = b.Rnormf > 1e-20 ? b.T.normf() : 0.0;
        }
        return v;
    }

    /// fills v (orders 0..2k-2), returns the highest order computed (-1 if the block is negligible)
    int compute(const Level n, const Translation lx, std::vector<Tensor<double_complex>>& v) const {
        const int twok = 2 * k, nj = 2 * k - 1, npt = k + 11;
        v.clear();
        if (issmall(n, lx)) {
            for (int j = 0; j < nj; ++j) v.push_back(Tensor<double_complex>(twok));
            return -1;
        }
        const double s = std::pow(0.5, double(n));
        const double beta = expnt * s * s;
        const double osc = (std::abs(q) + std::abs(z)) * s;   // radians per unit of x
        // subintervals of k + 11 Gauss-Legendre points: at most 8 radians of the modulation (|q| + |z|) each (2.6 points
        // per radian; 1.5 to 16 radians change the blocks by < 3e-12 relative at B = 100..2000), and resolving the
        // Gaussian; subintervals where the Gaussian is below e^-55 are skipped, so the cost follows the support
        long nbox = std::max(1L, long(std::ceil(2.0 * std::sqrt(beta))));
        nbox = std::max(nbox, long(std::ceil(osc / 8.0)));
        nbox = std::min(nbox, 2000000L);
        const double h = 1.0 / nbox;

        // the highest order needed: (2j+1) |j_j(z X)| <= (2j+1) min(1, (|z| X)^j / (2j+1)!!) on |X| <= (|lx|+1) s
        const double xz = std::abs(z) * (std::abs(double(lx)) + 1.0) * s;
        int J = nj - 1;
        {
            double b = 1.0;
            for (int j = 1; j < nj; ++j) {
                b *= xz / (2 * j + 1);
                if ((2 * j + 1) * std::min(1.0, b) < 1e-16) {
                    J = j - 1;
                    break;
                }
            }
        }

        const std::vector<double>& qx = quad_x();
        const std::vector<double>& qw = quad_w();
        std::vector<double_complex> acc(std::size_t(nj) * twok, 0.0);
        double phix[2 * MAXK], bes[256];
        double_complex u[2 * MAXK];
        const double c0 = std::sqrt(expnt / constants::pi);
        for (long box = 0; box < nbox; ++box) {
            const double xlo = lx + box * h, xhi = xlo + h;
            const double xmin = (xlo <= 0.0 && xhi >= 0.0) ? 0.0 : std::min(std::abs(xlo), std::abs(xhi));
            if (beta * xmin * xmin > 55.0) continue;
            for (int i = 0; i < npt; ++i) {
                const double xx = xlo + h * qx[i];
                const double X = xx * s;
                const double th = -q * X;
                const double_complex a = (c0 * std::exp(-expnt * X * X) * qw[i] * h) *
                                         double_complex(std::cos(th), std::sin(th));
                legendre_scaling_functions(xx - lx, twok, phix);
                for (int p = 0; p < twok; ++p) u[p] = a * phix[p];
                const double zx = z * X;
                sph_bessel_all(J, std::abs(zx), bes);
                if (zx < 0.0)
                    for (int j = 1; j <= J; j += 2) bes[j] = -bes[j];
                for (int j = 0; j <= J; ++j) {
                    double_complex* aj = acc.data() + std::size_t(j) * twok;
                    const double bj = bes[j];
                    for (int p = 0; p < twok; ++p) aj[p] += bj * u[p];
                }
            }
        }
        const double scale = std::pow(0.5, 0.5 * n);
        double_complex ij(1.0, 0.0);
        for (int j = 0; j < nj; ++j) {
            Tensor<double_complex> t(twok);
            if (j <= J) {
                const double_complex f = scale * double(2 * j + 1) * ij;
                for (int p = 0; p < twok; ++p) t(p) = f * acc[std::size_t(j) * twok + p];
            }
            v.push_back(t);
            ij *= double_complex(0.0, -1.0);
        }
        return J;
    }

    /// Gauss-Legendre points and weights on [0, 1] (k + 11 points, as Convolution1D)
    const std::vector<double>& quad_x() const { init_quad(); return qx_; }
    const std::vector<double>& quad_w() const { init_quad(); return qw_; }
    void init_quad() const {
        std::call_once(qonce_, [this] {
            const int npt = k + 11;
            qx_.resize(npt);
            qw_.resize(npt);
            MADNESS_CHECK(gauss_legendre(npt, 0.0, 1.0, qx_.data(), qw_.data()));
        });
    }
    mutable std::once_flag qonce_;
    mutable std::vector<double> qx_, qw_;
};

/// key of a family: exact parameters (no hash-only identity)
struct ModulatedFamilyKey {
    int k;
    double expnt, q, z;
    bool operator==(const ModulatedFamilyKey& o) const {
        return k == o.k && expnt == o.expnt && q == o.q && z == o.z;
    }
    hashT hash() const {
        hashT h = hash_value(expnt);
        hash_combine(h, q);
        hash_combine(h, z);
        hash_combine(h, k);
        return h;
    }
};

using ModulatedFamilyMap = ConcurrentHashMap<ModulatedFamilyKey, std::shared_ptr<const ModulatedGaussianFamily>>;

/// all modulated kernel families of the process
inline ModulatedFamilyMap& modulated_family_map() {
    static ModulatedFamilyMap map;
    return map;
}

/// global cache of the modulated kernel families, keyed by the exact (k, expnt, q, z)
inline std::shared_ptr<const ModulatedGaussianFamily> modulated_gauss_family(int k, double expnt, double q, double z) {
    ModulatedFamilyMap& map = modulated_family_map();
    const ModulatedFamilyKey key{k, expnt, q, z};
    {
        auto it = map.find(key);
        if (it != map.end()) return it->second;
    }
    // a concurrent insert of the same key keeps the first one; the iterator points to the entry kept
    [[maybe_unused]] auto [it, inserted] = map.insert(std::make_pair(key, std::make_shared<const ModulatedGaussianFamily>(k, expnt, q, z)));
    return it->second;
}

/// N_j(r, s) = int_0^1 phi_r(t) phi_s(t) P_j(2t - 1) dt, j = 0..2k-2 (zero beyond)
inline const std::vector<Tensor<double>>& spectator_legendre_matrices(const int k) {
    static std::mutex mtx;
    static std::map<int, std::vector<Tensor<double>>> cache;
    std::lock_guard<std::mutex> lock(mtx);
    auto it = cache.find(k);
    if (it != cache.end()) return it->second;
    const int nj = 2 * k - 1, npt = 2 * k + 2;
    std::vector<double> x(npt), w(npt);
    MADNESS_CHECK(gauss_legendre(npt, 0.0, 1.0, x.data(), w.data()));
    std::vector<Tensor<double>> N;     // (not N(nj, Tensor(k, k)): Tensor copies share their data)
    for (int jj = 0; jj < nj; ++jj) N.push_back(Tensor<double>(k, k));
    double phi[2 * MAXK], P[4 * MAXK];
    for (int i = 0; i < npt; ++i) {
        legendre_scaling_functions(x[i], k, phi);
        legendre_polynomials(2.0 * x[i] - 1.0, nj, P);
        for (int jj = 0; jj < nj; ++jj)
            for (int r = 0; r < k; ++r)
                for (int s = 0; s < k; ++s) N[jj](r, s) += w[i] * phi[r] * phi[s] * P[jj];
    }
    return cache[k] = N;
}

/// Gaussian convolution on OPDIM contiguous axes of a 3D complex function (like gauss_conv_1d/2d), with the
/// factor of active op dimension `ma` modulated by e^{-i kappa x_b D}, x_b the user coordinate of the spectator
/// function axis `sb`.  variances in user units; particle 1 = axes [0, OPDIM), 2 = [3-OPDIM, 3).
template <std::size_t OPDIM>
class PeierlsGaussConvolution : public SeparatedConvolution<double_complex, OPDIM> {
    using baseT = SeparatedConvolution<double_complex, OPDIM>;

    static std::vector<ConvolutionND<double_complex, OPDIM>> plain_ops(int k, const std::array<double, OPDIM>& ex) {
        ConvolutionND<double_complex, OPDIM> c;
        for (std::size_t d = 0; d < OPDIM; ++d)
            c.setop(d, GaussianConvolution1DCache<double_complex>::get(k, ex[d], 0, LatticeRange(false)));
        return {c};
    }

public:
    std::array<double, OPDIM> expnt;    ///< simulation-coordinate exponents 0.5 W^2 / variance
    int ma, sb, first;                   ///< modulated op dim, spectator function axis, first active function axis
    double kappa;                        ///< user units
    double lo, width;                    ///< cell (cubic)

    /// leaves: also apply to the leaf scaling coefficients (SeparatedConvolution::doleaves), so the output gets the
    /// detail one level below the input's leaves (the modulated kernel creates structure the input tree lacks)
    PeierlsGaussConvolution(World& world, int k, const std::array<double, OPDIM>& variance, int particle, int ma,
                            int sb, double kappa, bool leaves = false)
        : baseT(world, plain_ops(k, sim_expnt(variance)), k), expnt(sim_expnt(variance)), ma(ma), sb(sb),
          kappa(kappa) {
        this->set_particle(particle);
        this->doleaves = leaves;
        first = particle == 1 ? 0 : 3 - int(OPDIM);
        MADNESS_CHECK_THROW(sb < first || sb >= first + int(OPDIM), "PeierlsGaussConvolution: sb must be a spectator");
        const Tensor<double>& cell = FunctionDefaults<3>::get_cell();
        lo = cell(0, 0);
        width = cell(0, 1) - cell(0, 0);
    }

    static std::array<double, OPDIM> sim_expnt(const std::array<double, OPDIM>& variance) {
        const double W = FunctionDefaults<3>::get_cell_width()[0];
        std::array<double, OPDIM> e;
        for (std::size_t d = 0; d < OPDIM; ++d) e[d] = 0.5 * W * W / variance[d];
        return e;
    }

    /// the modulated 1D kernels (all orders j) for a spectator interval of centre X and half width h (user units)
    std::shared_ptr<const ModulatedGaussianFamily> family(double X, double h) const {
        return modulated_gauss_family(this->get_k(), expnt[ma], kappa * X * width, kappa * h * width);
    }

    /// NS apply of one displacement on the full-rank (2k)^3 source coefficients; dest is the 3D destination key
    template <typename T>
    GenTensor<double_complex> apply2_lowdim_dest(const Key<3>& dest, const Key<OPDIM>& source,
                                                 const Key<OPDIM>& shift, const GenTensor<T>& coeff_in,
                                                 double tol, double /*tol2*/) const {
        static_assert(std::is_same_v<T, double_complex>, "PeierlsGaussConvolution: complex functions only");
        const int k = this->get_k();
        Tensor<double_complex> c = coeff_in.full_tensor();
        MADNESS_ASSERT(c.ndim() == 3);
        if (c.dim(0) == k) {   // a leaf (doleaves): scaling coefficients only, no differences, as SeparatedConvolution::apply
            Tensor<double_complex> c2(2 * k, 2 * k, 2 * k);
            c2(std::vector<Slice>(3, Slice(0, k - 1))) = c;
            c = c2;
        }
        MADNESS_ASSERT(c.dim(0) == 2 * k);
        const Level n = source.level();
        const Translation lb = dest.translation()[sb];
        const SeparatedConvolutionData<double_complex, OPDIM>* plain = this->getop(n, shift, source);
        const auto& N = spectator_legendre_matrices(k);
        const int nj = int(N.size());
        const FunctionCommonData<double, 1>& cd = FunctionCommonData<double, 1>::get(k);
        const Tensor<double>& hg = cd.hg;
        const Tensor<double>& hgT = cd.hgT;
        const double wn = width * std::pow(0.5, double(n));     // box width at level n (user)
        const Translation lma = shift.translation()[ma];

        double plainR = 1.0, plainT = 1.0;
        for (std::size_t d = 0; d < OPDIM; ++d) {
            if (int(d) == ma) continue;
            plainR *= plain->muops[0].ops[d]->Rnormf;
            plainT *= plain->muops[0].ops[d]->Tnormf;
        }
        const double cut = 0.01 * tol;   // tol is relative to the norm of the source coefficients
        // reach of the displacement (simulation units): the kernel argument |X| <= xmax
        const double xmax = std::min((std::abs(double(lma)) + 1.0) * std::pow(0.5, double(n)),
                                     std::sqrt(40.0 / expnt[ma]));
        // upper bound of the modulation factor of term j, (2j+1) |j_j(z X)| <= (2j+1) min(1, (z X)^j / (2j+1)!!)
        auto jbound = [](int j, double x) {
            double b = 1.0;
            for (int i = 1; i <= j; ++i) b *= x / (2 * i + 1);
            return (2 * j + 1) * std::min(1.0, b);
        };

        // R part: spectator in the children basis
        Tensor<double_complex> cch = transform_dir(c, hg, sb);
        // the unmodulated active factors first (they commute with the rest)
        for (std::size_t d = 0; d < OPDIM; ++d)
            if (int(d) != ma) cch = transform_dir(cch, plain->muops[0].ops[d]->R, first + int(d));
        Tensor<double_complex> rch(2 * k, 2 * k, 2 * k);
        if (plainR > 0.0) {
            for (int ch = 0; ch < 2; ++ch) {
                std::vector<Slice> sl(3, _);
                sl[sb] = Slice(ch * k, ch * k + k - 1);
                const Tensor<double_complex> sub = copy(cch(sl));
                Tensor<double_complex> acc = copy(sub);
                acc.fill(0.0);
                const double X = lo + 0.5 * wn * (2 * lb + ch + 0.5);
                const double h = 0.25 * wn;
                const double zx = std::abs(kappa * h * width) * xmax;
                const auto& ns = family(X, h)->ns_all(n, lma);
                for (int j = 0; j < nj; ++j) {
                    if (j > 0 && jbound(j, zx) * plainR < cut) break;   // the bound decreases with j once small
                    const auto& m = ns[j];
                    if (m.Rnormf * plainR < cut) continue;
                    Tensor<double_complex> t = transform_dir(sub, N[j], sb);
                    acc += transform_dir(t, m.R, first + ma);
                }
                rch(sl) += acc;
            }
        }
        Tensor<double_complex> result = transform_dir(rch, hgT, sb);

        // T part (level > 0): scaling parts only, spectator in the parent basis, subtracted
        if (n > 0 && plainT > 0.0) {
            const std::vector<Slice> s0(3, Slice(0, k - 1));
            Tensor<double_complex> c0 = copy(c(s0));
            for (std::size_t d = 0; d < OPDIM; ++d)
                if (int(d) != ma) c0 = transform_dir(c0, plain->muops[0].ops[d]->T, first + int(d));
            Tensor<double_complex> acc(k, k, k);
            const double X = lo + wn * (lb + 0.5);
            const double h = 0.5 * wn;
            const double zx = std::abs(kappa * h * width) * xmax;
            const auto& ns = family(X, h)->ns_all(n, lma);
            for (int j = 0; j < nj; ++j) {
                if (j > 0 && jbound(j, zx) * plainT < cut) break;
                const auto& m = ns[j];
                if (m.Tnormf * plainT < cut) continue;
                Tensor<double_complex> t = transform_dir(c0, N[j], sb);
                acc += transform_dir(t, m.T, first + ma);
            }
            result(s0) -= acc;
        }
        const double_complex fac = this->get_ops()[0].getfac();
        if (fac != double_complex(1.0, 0.0)) result.scale(fac);
        return GenTensor<double_complex>(result);
    }
};

}  // namespace magnetic

namespace archive {
/// task arguments carry the operator as a WorldObject pointer, as for SeparatedConvolution
template <class Archive, std::size_t OPDIM>
struct ArchiveLoadImpl<Archive, const magnetic::PeierlsGaussConvolution<OPDIM>*> {
    static inline void load(const Archive& ar, const magnetic::PeierlsGaussConvolution<OPDIM>*& ptr) {
        WorldObject<SeparatedConvolution<double_complex, OPDIM>>* p = nullptr;
        ar & p;
        ptr = static_cast<const magnetic::PeierlsGaussConvolution<OPDIM>*>(
            static_cast<const SeparatedConvolution<double_complex, OPDIM>*>(p));
    }
};
template <class Archive, std::size_t OPDIM>
struct ArchiveStoreImpl<Archive, const magnetic::PeierlsGaussConvolution<OPDIM>*> {
    static inline void store(const Archive& ar, const magnetic::PeierlsGaussConvolution<OPDIM>* const& ptr) {
        ar & static_cast<const WorldObject<SeparatedConvolution<double_complex, OPDIM>>*>(
            static_cast<const SeparatedConvolution<double_complex, OPDIM>*>(ptr));
    }
};
}  // namespace archive

namespace magnetic {

/// e^{-i kappa x_b x_a} G_a(variance) e^{+i kappa x_b x_a} f along function axis a = 0 or 2 (1D), spectator b
inline Function<double_complex, 3> peierls_conv_1d(const Function<double_complex, 3>& f, const int axis,
                                                   const double variance, const int sb, const double kappa,
                                                   const bool leaves = false) {
    check_lowdim_defaults<1>(f, axis, "peierls_conv_1d");
    PeierlsGaussConvolution<1> op(f.world(), f.k(), {variance}, axis == 0 ? 1 : 2, 0, sb, kappa, leaves);
    return madness::apply(op, f);
}

/// 2D Gaussian on function axes (first, first+1), first = 0 or 1, the factor on axis first + ma modulated by
/// e^{-i kappa x_sb D}
inline Function<double_complex, 3> peierls_conv_2d(const Function<double_complex, 3>& f, const int first,
                                                   const double v0, const double v1, const int ma, const int sb,
                                                   const double kappa, const bool leaves = false) {
    check_lowdim_defaults<2>(f, first, "peierls_conv_2d");
    PeierlsGaussConvolution<2> op(f.world(), f.k(), {v0, v1}, first == 0 ? 1 : 2, ma, sb, kappa, leaves);
    return madness::apply(op, f);
}

}  // namespace magnetic


}  // namespace madness

#endif  // MADNESS_MRA_MAGNETIC_PEIERLS_H__INCLUDED
