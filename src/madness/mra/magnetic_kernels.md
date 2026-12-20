# Magnetic Green's-function kernels

Code in `src/madness/mra/magnetic_*.h`: four kernels for (T − E)⁻¹ of an electron in a uniform magnetic
field, one interface, two front ends (znemo, pymadness).

## Problem and conventions

The free Helmholtz kernel would leave the paramagnetic term (B/2)L_z and the diamagnetic term B²ρ²/8 on the
right-hand side, both growing with the field. The kernels invert the magnetic kinetic operator itself:

```
T_B = ½ (p + A)² = −½∇² + (B/2) L_z + (B²/8) ρ²,     A = (B/2)(−y, x, 0)
```

- Atomic units; B along +z; π = p + A, so the lowest Landau level has m ≤ 0.
- Gauge origin r = 0, the centre of the cell (move the nuclei to move it).
- inf spec T_B = |B|/2 (`MagneticKernel::bottom()`); every kernel requires E < |B|/2.

Each kernel is a Laplace transform of a heat kernel that factorizes exactly,

```
G(E) = (T − E)⁻¹ = ∫₀^∞ dτ e^{Eτ} e^{−τT},
```

evaluated as a trapezoid rule in ln τ (`MagneticKernel::tau_quadrature`): nodes from t_min to
t_max = −ln(eps)/(|B|/2 − E), the first with weight ½, and [0, t_min] added as t_min·(h/2)coth(h/2)·f.
Each node is a short product of Gaussian convolutions, phase factors and masks.

## Files

| File | Content |
|---|---|
| `magnetic_primitives.h` | Gaussian convolutions on one or two axes of a 3D function (low-dimensional apply), one-term anisotropic Gaussian operators (2D, 3D), the bilinear phase e^{iκx₀x₁} (refinement, multiplication, phase-aware truncation), splitting and Mehler coefficients, τ quadratures. |
| `magnetic_peierls.h` | Peierls-folded Gaussian convolutions (`peierls_conv_1d/2d`, `PeierlsGaussConvolution`, `ModulatedGaussianFamily`). |
| `magnetic_kernel.h` | `MagneticKernelParameters` (input block `magnetic_kernel`) and the interface `MagneticKernel` (`apply`, `bottom`, `absorbs_paramagnetic`, `absorbs_diamagnetic`, `gauge`, `vector_potential`, gauge transformations). |
| `magnetic_kernel_chain.h` | `MagneticKernelChain`: real-space splitting chain, symmetric or Landau gauge, Peierls-folded (default) or with phase products. |
| `magnetic_kernel_fourier.h` | `MagneticKernelFourier`: Fourier separation in y. |
| `magnetic_kernel_mehler.h` | `MagneticKernelMehler`: diamagnetic (harmonic-oscillator) kernel. |
| `magnetic_kernels.h` | Includes all; `make_magnetic_kernel(world, kind, B, params)`, `magnetic_kernel_names()`. |
| `test_magnetic_kernels.cc` | Unit test `mra_magnetic`; driver `mode=make / apply / compare`. |
| `chem/znemo.{h,cc}` | Front end: `kernel` in the `complex` block. |
| `pymadness/.../bind_magnetic.cpp`, `pymadness/examples/magnetic_kernels.py` | Python front end. |

Library changes the kernels rely on (`funcimpl.h`, `operator.h`, `mra.h`):

- Low-dimensional apply on full tensors (`SeparatedConvolution::norm_lowdim`, `apply2_lowdim_full`), the
  displacement loop continued outward while contributions are significant. Chain kernels.
- `hartree_product` / `project_out` with mixed dimensions (2D × 1D ↔ 3D). Fourier kernel.
- `do_apply_kernel3` calls `apply2_lowdim_dest` (destination key known) when the operator provides it, and
  `SeparatedConvolution`'s internals are protected. Peierls convolutions.

## The kernels

| `kind` | T_k | Gauge | Paramagnetic term | Origin |
|---|---|---|---|---|
| `chain_symmetric` | T_B | symmetric | in the kernel | `MagneticGreensFunction3D` (`hydrogen_magnetic_pymadness.py`) |
| `chain_landau` | T_B | Landau, A_L = (−By, 0, 0) | in the kernel | `Gop` of `h2p_landau.py --gauge landau` |
| `fourier` | T_B | symmetric | in the kernel | `MagneticGreen` (`magnetic_green.h`, branch `magnetic-fourier`, A. Armen) |
| `mehler` | −½∇² + B²ρ²/8 | symmetric | right-hand side | 3D form of `MehlerGreensFunction2D` (`landau_mehler_pymadness.py`) |

### Real-space chain (`chain_symmetric`, `chain_landau`)

The transverse heat kernel splits exactly at every τ:

```
e^{−τT⊥} = e^{−a π_y²} e^{−s π_x²} e^{−a π_y²},    a = tanh(Bτ/2)/(2B),  s = sinh(Bτ)/(2B)
```

Each factor e^{−cπ²} is a normalized Gaussian of variance 2c conjugated by a phase; the free z motion is merged
into the x convolution:

```
e^{−τT} f = e^{−iBxy/2} G_y(2a) [ e^{+iBxy} G_xz(2s, τ) [ e^{−iBxy} G_y(2a) [ e^{+iBxy/2} f ]]]
```

- Without its outer phases e^{∓iBxy/2} the bracket is the Landau-gauge propagator (χ = (B/2)xy,
  φ_L = e^{+iχ}φ_sym): `chain_landau` is the same code without the two outer phase multiplications.
- The chain is propagated incrementally, S_k = e^{−(τ_k−τ_{k−1})T} S_{k−1}, in sub-steps with
  |B|Δτ ≤ `max_btau`; adjacent y half-steps are merged; S carries the Landau zero point e^{|B|τ/2}.
- Beyond τ = `t_lll` = −ln(eps)/|B| only the free z motion is propagated (excited Landau levels below eps).
- Internal axis order (y, x, z) (`mapdim` at entry and exit): the y convolution is a 1D low-dimensional apply
  on axis 0, the x+z convolution a 2D one on axes (1, 2).

By default (`chain_peierls true`) every phase is folded into its convolution (next section). With
`chain_peierls false` the phases are applied as products:

**Phase products.** `mul_bilinear_phase` first refines the tree of f until a degree-(k−1) polynomial fits
e^{iκx₀x₁} to `phase_tolfac`·truncate_tol relative to the box norm, then multiplies the values (untruncated).
Boxes with norm below `phase_normfac`·truncate_tol are refined at most `phase_lowlevels` levels. Inside the
chain κ = ±B. At strong field this is the memory bottleneck: far low-norm boxes refine to box sizes ∝ 1/(|κ|R)
(cubic boxes, so along z as well), and the refined f and the product coexist.

### Peierls-folded chain (default, `chain_peierls true`)

Every conjugated convolution is one convolution with a phase-carrying kernel,

```
e^{−iκ x_b x_a} G_a e^{+iκ x_b x_a} = C_a(κ): convolution along a with g(D) e^{−iκ x_b D},   D = x_a − x_a′,
symmetric gauge:  e^{−τT} = C_y(B/2) C_x(−B/2) C_y(B/2)      (no outer phases)
Landau gauge:     e^{−τT} = G_y C_x(−B) G_y                  (π_y = p_y: plain y convolutions)
```

(`inner_chain_peierls`). The factor e^{−iκx_bD} is the Peierls phase e^{i∫A·dl} of the straight path from r′ to r
(x_b fixed), hence the name. No function is multiplied by a phase; the intermediates stay in the kernel's gauge.

- **Operator** (`PeierlsGaussConvolution<OPDIM>`, a `SeparatedConvolution` applied in the NS form like the
  low-dimensional apply). Per spectator box (centre X, half width h, x_b = X + ht) the projected phase is the
  finite Rayleigh sum

  ```
  P [g e^{−iκ x_b D}] P = Σ_{j=0}^{2k−2} [g(D) e^{−iκXD} (2j+1)(−i)^j j_j(κhD)] ⊗ N_j,   N_j(r,s) = ∫ φ_r φ_s P_j,
  ```

  exact because N_j = 0 for j > 2k−2. R blocks take the spectator in the children basis, T blocks in the parent box.
- **Blocks** (`ModulatedGaussianFamily`, key (k, exponent, q = κX, z = κh)): all orders j in one quadrature pass
  (`sph_bessel_all`: j_0 … j_J by one recurrence), k + 11 Gauss–Legendre points per subinterval of ≤ 8 rad of the
  modulation, subintervals where the Gaussian is below e^{−55} skipped; NS blocks without the SVD approximations
  of `Convolution1D`. Each (n, l) is built once (`call_once`, `ConcurrentHashMap`) and kept for the process.
- **Measured** (H atom, k = 10, thresh 1e−4, one `K.apply` on the converged orbital, 30 threads): B = 1000: 5.1 s
  first apply, 4.4 s with cached blocks, 3.0 GB; B = 2000: 6.6 s, 6.0 s, 3.3 GB. The phase chain needs 81–87 GB at
  B = 1000 and > 175 GB at B = 2000. znemo H, B = 1000, 2 iterations: equal kernel-consistent energy, total minus
  kernel-consistent energy +16 µEh (phase chain +4.45 mEh, phase noise in the kinetic energy).

### Fourier approach (`fourier`)

T_B = T⊥ − ½∂_z², and T⊥ separates in the y wavenumber q (Mehler factorization with frequency B in x per q):

```
U⊥ = e^{iBxy/2} (1/2π) ∫dq e^{iq(y−y')} g(x−X_q) N(x−x') g(x'−X_q) e^{−iBx'y'/2}
X_q = −q/B,  g = e^{−m u²},  N = √(c/π) e^{−c d²},  m = (B/2) tanh(Bτ/2),  c = B/(2 sinh Bτ)
```

1. f_L = e^{−iBxy/2} f (phase multiplication with the default `BilinearPhase` policy).
2. F_q(x, z) by Fourier projection in y (`project_out`).
3. Per q and node: x mask, 2D (x, z) Gaussian, x mask.
4. Σ_q e^{iqy} Ψ_q (`hartree_product`), then e^{+iBxy/2}.

- y is periodic with period P = 2π/`fourier_qstep`; modes in batches of `fourier_qbatch`; cost ∝ 2 qmax/qstep.
- `fourier_qmax` = max(|B|L/2, Q + |B| x_max/2), L = min(cell half width, r_ext). Q from the nuclear cusps: bare Vψ
  Q = (4S/floor)^{1/3} with floor = 79 µEh S^{0.75} (thresh/1e−4)^{0.69}; cusp-free (nemo)
  Q = [64S/(45·0.1 thresh)]^{1/5}; S = Σ_A min(2, Z_A) Z_A² ρ_A(0). Without nuclei |B|L/2 + 10.
- `fourier_rcut`, `fourier_rtaper`: y-extent r_ext = rcut + 3 rtaper of f and G f. The default rcut assumes the
  nuclei near the z axis.

### Mehler kernel (`mehler`)

T_HO = −½∇² + (B²/8)ρ², a 2D oscillator of frequency w = |B|/2 plus free z motion; its heat kernel is rank 1,

```
⟨r|e^{−τT_HO}|r'⟩ = (c/π)(2πτ)^{−1/2} g(ρ) e^{−c|ρ−ρ'|² − (z−z')²/2τ} g(ρ'),   g = e^{−mρ²},  m = (w/2) tanh(wτ/2),  c = w/(2 sinh wτ),
```

so each node is one 3D anisotropic Gaussian convolution between two masks. inf spec T_HO = |B|/2. On functions with
L_z = 0 it equals G_B; otherwise znemo adds (B/2)L_z φ to the right-hand side.

### Shared primitives

| Primitive | Policy | Used by |
|---|---|---|
| `mul_bilinear_phase`, `refine_for_phase` | `BilinearPhase`: tolfac 0.1, normfac 1, lowlevels 0, one recursive sweep; h1 > 0: phase-aware tolerance truncate_tol·max(h1_floor, 1/(1 + (h1 w)²)), w half the phase variation over the box | chain, fourier, gauge transformations |
| `truncate_phase` | truncation with the same phase-aware tolerance (`chain_phase_h1` > 0) | chain |
| `gauss_conv_1d`, `gauss_conv_2d` | normalized Gaussians on outer axes | chain |
| `peierls_conv_1d`, `peierls_conv_2d` | modulated Gaussians (see above) | Peierls chain |
| `gauss_product_operator<NDIM>` | unnormalized one-term operator, exponent floor 1e−10 | fourier (2D), mehler (3D) |
| `trapezoid_log` | step h, nodes from t_min to t_max | all |
| `splitting_coefficients`, `mehler_m`, `mehler_log_c` | stable for Bτ → 0 and Bτ → ∞ | all |

### Short proper times

There is no dedicated short-time limit: ∫₀^{t_min} e^{Eτ}e^{−τT}f dτ ≈ t_min·f, added unphased (chain:
`quad.tmin * a`). A component with T − E = κ is then weighted with t_min instead of (1 − e^{−κt_min})/κ, which
matters only for the cusp of a bare Vψ. The node formulas are closed forms at every τ; the special cases in
`splitting_coefficients` (|Bτ| < 1e−8) and `mehler_log_c` are B → 0 guards. At short τ the symmetric-gauge kernel is
the free Gaussian times the phase e^{i(B/2)(xy′−yx′)}: a short-time piece must keep it (the Peierls form does).

### Regularized right-hand side (nemo block, `ncf`)

With a real nuclear correlation factor R (`ncf`, default `(slater, 2.0)`; `(none, 1.0)` for bare orbitals) the
kernels act on F = ψ/R:

```
R⁻¹ (π²/2) R F = (π²/2) F + U₁·∇F + i U₁·A F + (U₂ − V) F,   U₁ = −∇R/R
```

G_B(E) is unchanged; the right-hand side is U₂F + U₁·∇F + iU₁·A F + (J − K)F (`Nuclear(ncf)`, `zeeman_R_comm` in the
kernel's gauge), with the metric R² in the Fock matrix and the energy; the kinetic matrix is
T_ij = ½ Σ_d ⟨R² w_id|w_jd⟩, w_d = (π_d + iU₁_d)F (`kinetic_pi_matrix`).

The right-hand side is then cusp-free, so t_min is not tied to the smoothing radius: `adapt_kernel_tmin` sets
t_min = max(lo²/4, √(2 eps/C)), C = max_i ⟨g_i|T − E_i|g_i⟩, re-evaluated every iteration (it may grow in the first
iteration only, and shrinks later when C grows), unless `tmin` is given.

## Using the kernels

### C++

```cpp
#include <madness/mra/magnetic_kernels.h>
FunctionDefaults<3>::set_cubic_cell(-L, L);      // cubic cell; k and thresh as usual
MagneticKernelParameters p;                      // or p(world, parser): the magnetic_kernel block
p.set_derived_values(B, FunctionDefaults<3>::get_thresh());   // + nuclei, cusp_free
auto K = make_magnetic_kernel(world, "chain_symmetric", B, p);
complex_function_3d g = K->apply(f, E);          // (T_k - E)^{-1} f, E < K->bottom()
```

### znemo: the `complex` block

- The kinetic, paramagnetic (except `mehler`) and diamagnetic terms are in the Green's function. The Fock matrix
  and the energy use ½⟨π_dφ_i|π_dφ_j⟩ in the kernel's gauge. The spin Zeeman term ±B/2 enters the energy argument
  of G and the total energy.
- Kernel energies E_i start from the Fock matrix and are updated by E − Re⟨Vψ|ψ − ψ̃⟩/‖ψ̃‖². An energy within
  10⁻³ of |B|/2 is replaced by |B|/2 − 0.05; with `landau_margin` > 0.05 all energies above |B|/2 − landau_margin
  are capped there. The range of G(E) along B, and the memory, grow as 1/√(2(|B|/2 − E)).
- `calc_info.json` gets `kernel` and `kernel_energy` (the kernel-consistent energy).

| Parameter | Default | Meaning |
|---|---|---|
| `physical_B` | 0 | field along z |
| `kernel` | `chain_symmetric` | `fourier`, `chain_symmetric`, `chain_landau`, `mehler` |
| `guess_lz` | `[]` | hcore guess: L_z of the occupied orbitals (α in order, β the first nβ; B along a linear molecule); empty: aufbau |
| `guess_slater_scale` | `[1, 2, 4]` | hcore guess in a field: exponents of the s and p_{−sgn B} Slater functions per nucleus, in units of √2 Z |
| `landau_margin` | 0.05 | cap of the kernel energies at \|B\|/2 − landau_margin (first iterations from a poor guess at strong field) |

The hcore guess diagonalizes the one-electron Hamiltonian of the solver (kernel gauge) in magnetically translated,
Landau-squeezed AOs of `aobasis` plus these Slater functions. Restarts follow the dft `restart` modes of moldft.
znemo uses truncate mode 1, initial level 2 and a Coulomb precision of 0.1·thresh. The smoothing radius of the
nuclear potential is c = [min(1e−3, eprec/2)/(0.65 Z⁵ g(|B|/Z²))]^{1/3},
g(β) = (1 + 0.2128β)(1 + 0.874 ln(1 + 0.3394β)).

### The `magnetic_kernel` block

`MagneticKernelParameters`. Derived values come from `set_derived_values(B, thresh, nuclei, cusp_free)` and can be
overridden.

| Parameter | Default | Meaning |
|---|---|---|
| `lo` | derived: min_A c_A (≤ 1) | smallest length scale |
| `eps` | derived: 10⁻³ thresh | precision of (T_k − E)⁻¹ |
| `tau_step` | derived: (4π/√h) e^{−π²/h} = eps | step h in ln τ |
| `tmin` | derived: lo²/4; znemo with ncf: adapted | proper-time cut-off |
| `t_lll` | derived: −ln(eps)/\|B\| | chain: free z motion only beyond |
| `max_btau` | 2 | chain: sub-steps with \|B\|Δτ ≤ max_btau |
| `chain_peierls` | true | chain: phases folded into the convolutions; false: phase products |
| `phase_tolfac` | 0.1 | phase-product chain: phase fit error below phase_tolfac·truncate_tol |
| `phase_normfac` | 1 | phase-product chain: refine only boxes with norm > phase_normfac·truncate_tol |
| `phase_lowlevels` | 0 | phase-product chain: levels allowed for boxes below the normfac cut |
| `chain_phase_h1`, `chain_phase_h1_floor` | 0, 0.01 | chain: phase-aware tolerances (0: off) |
| `fourier_qmax` | derived (see Fourier) | y-wavenumber window |
| `fourier_rcut`, `fourier_rtaper` | derived: 1.5 √(8 ln(1/thresh)/\|B\|), min(0.5, rcut/4) | y-extent of f and G f, window edge |
| `fourier_qstep` | derived: 2π/P, P = min(2 × cell width, 4 r_ext) | y-wavenumber step |
| `fourier_qbatch` | 64 | q modes per batch |

The `phase_*` parameters reach only the phase-product chain; the Fourier kernel and the gauge transformations use
the `BilinearPhase` defaults. `phase_normfac` = 0.1 reproduces the refinement before the norm cut-off was introduced
(the policy of the verification below); for the phase-product chain at B = 1000 the default 1 raised the total
energy by 2 Eh in the kinetic energy, while the kernel-consistent energy stayed close.

Example, triplet H₂ at B = 10, bond perpendicular to B:

```
dft
  k 10
  l 20
  nopen 2
  protocol [1e-4]
end
complex
  physical_B 10
  kernel chain_symmetric
end
geometry
  units atomic
  eprec 1e-6
  H  0.4 0.0 0.0
  H -0.4 0.0 0.0
end
```

### Python

```python
import pymadness as mad
p = mad.MagneticKernelParameters(max_btau=1)           # keyword arguments: any parameter
K = mad.make_magnetic_kernel(world, "chain_symmetric", 10.0, params=p)   # optional: thresh=, nuclei=, cusp_free=
g = K.apply(f, E)                                       # or K.apply([f1, f2], [E1, E2])
```

The primitives are bound as well: `mul_bilinear_phase` (with `tolfac`, `normfac`, `lowlevels`), `gauss_conv_1d/2d`,
`peierls_conv_1d/2d`, `set_lowdim_defaults_from_3d`. See `src/pymadness/examples/magnetic_kernels.py`.

## Verification

1. **Original implementations**, one G application, B = 10, E = 4, an off-axis Gaussian with its London phase,
   k = 8, thresh 1e−5, L = 20 (`test_magnetic_kernels mode=make/apply/compare`): fourier vs `MagneticGreen`
   6e−16; chain_symmetric and chain_landau vs a pure-Python chain 1.1e−12 and 1.2e−12. Measured with the earlier
   phase refinement (phase_normfac = 0.1).
2. **Kernels against each other** (`ctest -R mra_magnetic`, B = 2, thresh 1e−4; axial, m = −1 and off-axis
   Gaussians): fourier vs chain_symmetric, Landau (conjugated) vs symmetric, Mehler vs symmetric (m = 0) agree to
   1.7–6.2e−4 relative; the weak resolvent identity ⟨f|(T_B − E)Gf⟩ = ⟨f|f⟩ holds to 1e−6 to 3e−6.
3. **Peierls chain**: with κ = 0 the Peierls convolutions equal the plain Gaussians to 6e−10 (1D) and 4e−10 (2D);
   with κ = 5 they equal phase × convolution × phase to 4e−6 at thresh 1e−8. One K.apply on H at B = 100 against
   the phase chain at thresh 1e−5: 1.1e−3 at thresh 1e−4 (phase chain 2.3e−3, fourier 2.1e−3), 2.9e−4 at 1e−5.
4. **SCF**: triplet H₂ at thresh 1e−4 agrees with the original drivers to the thresh level (1e−5 to 1e−4 Eh), not
   bitwise (J, K, V and the SCF algorithm differ). Example B = 10, 90°, R = 0.8: kernel-consistent E_T 6.506523,
   reference scan 6.506437.

## References

Article repository notes: `magnetic_greens_function.md` (the Green's function and the gauge phase),
`magnetic_kernel_realspace_splitting.md` (the three-factor chain), `magnetic_kernels_common_origin.md` (fourier and
chain from one Mehler factorization), `mra_magnetic_scheme.md` (sub-steps, LLL shortcut, gauges),
`mehler_kernel_factorization.md`, `greens_function_approaches.md`, `resolvent_kernel_laplace.md`,
`h2_h2plus_field_scan.md` (SCF references). Fourier kernel: `magnetic/README.md` and
`magnetic/docs/parameters_physics.pdf` on branch `magnetic-fourier`.
