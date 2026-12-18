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
/// exact.  The active factor of term j is a translation-invariant 1D kernel (ModulatedGaussianConvolution1D),
/// with q = kappa X and z = kappa h fixed per spectator box.  In the NS form the R blocks (children basis) take
/// the spectator in the children basis, one child at a time (its own centre and half width), the T blocks the
/// parent box.
#ifndef MADNESS_MRA_MAGNETIC_PEIERLS_H__INCLUDED
#define MADNESS_MRA_MAGNETIC_PEIERLS_H__INCLUDED

#include <madness/mra/magnetic_primitives.h>
#include <madness/mra/legendre.h>
#include <madness/world/worldhashmap.h>
#include <cmath>
#include <mutex>
#include <atomic>
#include <cstdlib>

namespace madness {
namespace magnetic {

/// 1D kernel in simulation coordinates: K(X) = sqrt(expnt/pi) e^{-expnt X^2} e^{-i q X} (2j+1) (-i)^j j_j(z X)
/// (sign = -1 flips the sign of X in the two modulating factors)
class ModulatedGaussianConvolution1D : public Convolution1D<double_complex> {
public:
    const double expnt, q, z;
    const int j;
    double_complex coeff;

    ModulatedGaussianConvolution1D(int k, double expnt, double q, double z, int j)
        : Convolution1D<double_complex>(k, k + 11, 0), expnt(expnt), q(q), z(z), j(j) {
        double_complex ij(1.0, 0.0);
        for (int i = 0; i < j; ++i) ij *= double_complex(0.0, -1.0);
        coeff = std::sqrt(expnt / constants::pi) * double(2 * j + 1) * ij;
    }

    /// always evaluate directly at the requested level (the kernel is no Gaussian, no two-scale recursion)
    Level natural_level() const override { return 0; }

    double_complex kernel(const double X) const {
        double b = 1.0;
        if (j > 0 || z != 0.0) {
            const double zx = z * X;
            b = std::sph_bessel(unsigned(j), std::abs(zx));
            if (zx < 0.0 && (j & 1)) b = -b;
        }
        const double th = -q * X;
        return coeff * std::exp(-expnt * X * X) * b * double_complex(std::cos(th), std::sin(th));
    }

    /// v_p = 2^{-n/2} int_{lx}^{lx+1} K(x 2^{-n}) phi_p(x - lx) dx, as GaussianConvolution1D::rnlp
    Tensor<double_complex> rnlp(Level n, const Translation lx) const override {
        const int twok = 2 * k;
        Tensor<double_complex> v(twok);
        const double s = std::pow(0.5, double(n));
        const double beta = expnt * s * s;
        const double osc = (std::abs(q) + std::abs(z)) * s;   // radians per unit of x
        long nbox = std::max(1L, long(std::ceil(2.0 * std::sqrt(beta))));
        nbox = std::max(nbox, long(std::ceil(osc / 1.5)));
        nbox = std::min(nbox, 200000L);
        const double h = 1.0 / nbox;
        double phix[2 * MAXK];
        for (long box = 0; box < nbox; ++box) {
            const double xlo = lx + box * h, xhi = xlo + h;
            const double xmin = (xlo <= 0.0 && xhi >= 0.0) ? 0.0 : std::min(std::abs(xlo), std::abs(xhi));
            if (beta * xmin * xmin > 55.0) continue;
            for (long i = 0; i < npt; ++i) {
                const double xx = xlo + h * quad_x(i);
                const double_complex ee = kernel(xx * s) * (quad_w(i) * h);
                legendre_scaling_functions(xx - lx, twok, phix);
                for (int p = 0; p < twok; ++p) v(p) += ee * phix[p];
            }
        }
        v.scale(std::pow(0.5, 0.5 * n));
        return v;
    }

    /// as GaussianConvolution1D::issmall: |modulation| <= 2, the Gaussian decides
    bool issmall(Level n, Translation lx) const override {
        if (lx == 0) return false;
        const double beta = expnt * std::pow(0.25, double(n));
        const auto ll = lx > 0 ? lx - 1 : lx + 1;
        return beta * ll * ll > 49.0;
    }
};

/// global cache of the modulated kernels, keyed by (k, expnt, q, z, j)
inline std::shared_ptr<ModulatedGaussianConvolution1D> modulated_gauss_1d(int k, double expnt, double q, double z,
                                                                         int j) {
    static ConcurrentHashMap<hashT, std::shared_ptr<ModulatedGaussianConvolution1D>> map;
    hashT key = hash_value(expnt);
    hash_combine(key, q);
    hash_combine(key, z);
    hash_combine(key, k);
    hash_combine(key, j);
    auto it = map.find(key);
    if (it != map.end()) return it->second;
    auto p = std::make_shared<ModulatedGaussianConvolution1D>(k, expnt, q, z, j);
    [[maybe_unused]] auto ins = map.insert(std::make_pair(key, p));
    return map.find(key)->second;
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

    PeierlsGaussConvolution(World& world, int k, const std::array<double, OPDIM>& variance, int particle, int ma,
                            int sb, double kappa)
        : baseT(world, plain_ops(k, sim_expnt(variance)), k), expnt(sim_expnt(variance)), ma(ma), sb(sb),
          kappa(kappa) {
        this->set_particle(particle);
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

    /// the modulated 1D kernel of term j for a spectator interval of centre X and half width h (user units)
    std::shared_ptr<ModulatedGaussianConvolution1D> modop(double X, double h, int j) const {
        return modulated_gauss_1d(this->get_k(), expnt[ma], kappa * X * width, kappa * h * width, j);
    }

    /// NS apply of one displacement on the full-rank (2k)^3 source coefficients; dest is the 3D destination key
    template <typename T>
    GenTensor<double_complex> apply2_lowdim_dest(const Key<3>& dest, const Key<OPDIM>& source,
                                                 const Key<OPDIM>& shift, const GenTensor<T>& coeff_in,
                                                 double tol, double /*tol2*/) const {
        static_assert(std::is_same_v<T, double_complex>, "PeierlsGaussConvolution: complex functions only");
        const int k = this->get_k();
        const Tensor<double_complex> c = coeff_in.full_tensor();
        MADNESS_ASSERT(c.dim(0) == 2 * k && c.ndim() == 3);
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
                for (int j = 0; j < nj; ++j) {
                    if (j > 0 && jbound(j, zx) * plainR < cut) break;   // the bound decreases with j once small
                    const ConvolutionData1D<double_complex>* m = modop(X, h, j)->nonstandard(n, lma);
                    if (m->Rnormf * plainR < cut) continue;
                    Tensor<double_complex> t = transform_dir(sub, N[j], sb);
                    acc += transform_dir(t, m->R, first + ma);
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
            for (int j = 0; j < nj; ++j) {
                if (j > 0 && jbound(j, zx) * plainT < cut) break;
                const ConvolutionData1D<double_complex>* m = modop(X, h, j)->nonstandard(n, lma);
                if (m->Tnormf * plainT < cut) continue;
                Tensor<double_complex> t = transform_dir(c0, N[j], sb);
                acc += transform_dir(t, m->T, first + ma);
            }
            result(s0) -= acc;
        }
        const double_complex fac = this->get_ops()[0].getfac();
        if (fac != double_complex(1.0, 0.0)) result.scale(fac);
        static const bool debug = std::getenv("MAD_PEIERLS_DEBUG") != nullptr;
        if (debug) {
            static std::atomic<int> count{0};
            if (count++ < 40) {
                const Tensor<double_complex> ref = this->apply2_lowdim_full(source, shift, c, tol).full_tensor();
                const std::vector<Slice> s0(3, Slice(0, k - 1));
                const ConvolutionData1D<double_complex>* m0 = modop(lo + wn * (lb + 0.5), 0.5 * wn, 0)->nonstandard(n, lma);
                const ConvolutionData1D<double_complex>* p0 = plain->muops[0].ops[ma];
                print("peierls blocks n", n, "lx", lma, "|R|", p0->Rnormf, "|T|", p0->Tnormf, "|dR|",
                      m0->R.size() && p0->R.size() ? (m0->R - p0->R).normf() : -1.0, "|dT|",
                      m0->T.size() && p0->T.size() ? (m0->T - p0->T).normf() : -1.0, "|mR|", m0->Rnormf, "|mT|", m0->Tnormf);
                print("peierls debug n", n, "shift", shift.translation()[0], "lb", lb, "|c|", c.normf(), "|ref|",
                      ref.normf(), "|res|", result.normf(), "|diff|", (ref - result).normf(), "|diff s0|",
                      (copy(ref(s0)) - copy(result(s0))).normf());
            }
        }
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
                                                   const double variance, const int sb, const double kappa) {
    check_lowdim_defaults<1>(f, axis, "peierls_conv_1d");
    PeierlsGaussConvolution<1> op(f.world(), f.k(), {variance}, axis == 0 ? 1 : 2, 0, sb, kappa);
    return madness::apply(op, f);
}

/// 2D Gaussian on function axes (first, first+1), first = 0 or 1, the factor on axis first + ma modulated by
/// e^{-i kappa x_sb D}
inline Function<double_complex, 3> peierls_conv_2d(const Function<double_complex, 3>& f, const int first,
                                                   const double v0, const double v1, const int ma, const int sb,
                                                   const double kappa) {
    check_lowdim_defaults<2>(f, first, "peierls_conv_2d");
    PeierlsGaussConvolution<2> op(f.world(), f.k(), {v0, v1}, first == 0 ? 1 : 2, ma, sb, kappa);
    return madness::apply(op, f);
}

}  // namespace magnetic


}  // namespace madness

#endif  // MADNESS_MRA_MAGNETIC_PEIERLS_H__INCLUDED
