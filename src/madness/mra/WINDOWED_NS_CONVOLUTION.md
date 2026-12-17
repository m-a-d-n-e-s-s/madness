# Tail-Completed, Two-Threshold Windowed Non-Standard 3D Convolution in MADNESS

This document describes the mathematical formulation, data structures, parallel/distributed execution pipeline, `mTxmq` kernel lowering, verification suite, and benchmark performance of the **Tail-Completed, Two-Threshold Windowed Non-Standard (NS) 3D Convolution** implemented in `src/madness/mra/`.

---

## 1. Motivation & Design Overview

Applying isotropic 3D integral operators represented as sums of separated Gaussians—most notably the free-space Coulomb kernel $1/r$, the bound-state Helmholtz (BSH) kernel $e^{-\mu r}/(4\pi r)$, the Yukawa kernel $e^{-\mu r}/r$, and general multi-scale Gaussian sums—on deeply refined, unbalanced octrees presents two classical bottlenecks in standard multiwavelet NS form:

1. **Gibbs (`erf`) Interface Oscillations Across Coarse-to-Fine Jumps**: When a coarse leaf box abuts a finer subtree across a face, edge, or corner without 2:1 tree grading, extrapolating high-order Legendre polynomials *outside* the coarse leaf's support creates artificial boundary discontinuities. Convolving those discontinuities with sharp Gaussians induces spurious error-function (`erf`) oscillations that force unnecessary adaptive refinement in Molecular Orbitals (MOs) and lose up to 5–6 digits of precision at intermediate-to-large exponents.
2. **Deep-Tree Cusp Quadrature Cost**: Resolving an all-electron nuclear cusp of charge $Z$ to accuracy $\epsilon$ requires octree depths $n_{\max} \approx 20\text{--}26$ and $O(10^2)$ Gaussian exponents spanning $15+$ orders of magnitude. Sweeping every Gaussian across every tree level scales poorly with cusp depth and wastes work on levels where a Gaussian is either ultra-sharp ("spiky", acting as a local differential moment operator) or ultra-smooth ("diffuse", already resolved on coarser scales).

The Windowed NS algorithm resolves both bottlenecks simultaneously by enforcing **five invariants**:

- **Invariant 1 — Zero Exterior Polynomial Extrapolation**: Every virtual halo box $V$ at level $j$ is strictly a sub-box of an existing coarser real leaf $B \in \mathcal{L}$ ($\text{level}(B) < j$), prolonged *solely inside* $B$'s support one dyadic step at a time using exact two-scale Legendre filters $(h_0, h_1)$.
- **Invariant 2 — Two-Threshold Scale Separation & Constant Window Width $W$**: At tree level $j$, a Gaussian of simulation-cell exponent $\alpha_{\text{sim},p} = e^{2t_p}$ has dimensionless stiffness $\gamma_{p,j} = \alpha_{\text{sim},p} 4^{-j}$. It is active in 3D NS sum-factorization **only** inside a narrow scale window $j \in [j_0(p), j_1(p)]$ of constant width $W \approx 4\text{--}5$ levels bounded by an exact Plancherel diffuse threshold $\gamma_{\text{diff}}(k,\epsilon)$ and a closed-form spiky threshold $\gamma_{\text{spiky}}(k) = k^2(k+1)^2/30$ (floored at $172.8$ — the $k = 8$ stiffness — for $k < 8$ operators via `select_operator_gamma_spiky_override` so Gaussian boundary flux across leaf faces stays $< 10^{-11}$ and preserves two-scale KAIN subspace linearity while keeping $W = 4, M = 2$).
- **Invariant 3 — Overflow-Free Gauss–Christoffel Spiky Compression & Discrete Tail Completion**: All Gaussians spiky at leaf level $n$ ($n_{\text{spiky}}(p) \ge n$, including the analytic $p > p_{\text{tail}}$ cusp tail) are compressed via level-rescaled Stieltjes–Golub–Welsch quadrature into $Q_{\text{eff}} \le Q$ local Legendre moment operators $\bm{M}(\tilde{\gamma}_{n,q})^{\otimes 3}$ per leaf ($Q = 4$ for $k \le 6$, $Q = 5$ for $7 \le k \le 14$, and $\max(5, \lfloor(m_k + 4)/2\rfloor)$ with $m_k = \lfloor(k-1)/2\rfloor + 1$ for $k > 14$). At the opposite end ($\mu = 0$), the omitted $p < p_{\min}$ infrared tail is completed by matching exact discrete geometric moments $(M_0, M_1, M_2)$ with a single synthetic Gaussian plus a root $(0,0,0)$ constant shift $w_{\text{const}}$, eliminating Euler–Maclaurin tail bumps.
- **Invariant 4 — Exact Boundary-Halo Commutation (Theorem 3.1)**: When a Gaussian enters its NS window at base level $j_0(p)$, any coarser leaf $B$ ($\text{level}(B) < j_0(p)$) has *already* accumulated $p$'s local moment contribution inside Stage 2's Gauss–Christoffel leaf rule. Subtracting $W_p \bm{M}(\gamma_{p,j_0})^{\otimes 3} s_{\text{virt}}[V]$ on primary virtual halo boxes $V \in \partial\mathcal{H}_{j_0}^{(1,T)}$ before adjoint restriction cancels the interior polynomial contribution to machine precision while preserving exact smooth cross-interface flux.
- **Invariant 5 — Dyadic Scale-Locking ($\beta = 4^{1/M}$)**: Choosing quadrature spacing $\Delta t = \frac{\ln 2}{M}$ locks $\gamma_{p,j}$ to a universal table of $W \times M$ (`~10–35`) reference stiffnesses $\gamma_{\text{ref}}(w_{\text{eff}}, m)$ independent of tree depth $n_{\max}$, screening parameter $\mu$, and cubic cell width $L$.

---

## 2. Source Layout & Public Entry Points

### 2.1 File Map

| File | Role in Implementation |
| :--- | :--- |
| `windowed_quadrature.h` | Two-threshold solver (`compute_gamma_spiky`, `compute_gamma_diff`, `gamma_spiky_override`), parity-sparse `LegendreMomentOp` ($\bm{M}(\gamma)$ / $\bm{M}(\gamma)^{\mathsf{T}}$) with exact exterior-boundary 1D correction (`make_boundary_MT`, thread-safe `std::deque` GL cache) & `accumulate_gc_leaf_3d_boundary`, dyadic-locked `WindowedQuadraturePlan` (`Coulomb`, `BSH`, `YukawaRaw`, plus log-space overflow-safe & boundary-flux-capped off-grid `CustomGaussian`), precomputed remaining operator weight bounds `rem_weight_bounds_` ($W_{\text{rem}}(j)$) & scale-normalized $L_2$/$H^1$ subtree pruning bounds (`subtree_prune_op_bound`), discrete low/high tail completion, and level-rescaled Stieltjes–Golub–Welsch `GCLevelRule` compression |
| `windowed_ns_stencil.h` | 64-bit SplitMix64 `WindowedKeyHash` (`Level <= 62`), universal process-wide `(k, W, M, eps)` memoized `WindowedStencilCache1D` (plus `offgrid_entries_` for off-grid terms and `root_T0_by_term_` for ultra-diffuse $n_{\text{diff}} < 0$ terms), adaptive-bandwidth `StencilEntry1D` (`kMaxDispCap = 4`, runtime `max_disp = 2` for `k >= 6`, `3` for `k == 6 && eps < 5e-8`, `4` for `k < 6`, with `std::vector` per-slot arrays sized `2 * max_disp + 1` for `+0 B` overhead on `k >= 6`) storing transition blocks (`T`, `R`, `R_2k_to_k`, `R_k_to_2k`), contiguous `U_by_rank` 1D SVDs (`StencilSVD1D`), pure-wavelet `(0, d) -> d` bandwidth selector (`select_bw_4b2_wav`), and exact 3D NS sub-block/shell (`sh <= max_disp`), constant-wavelet (`const_wav_3d_norm`), and Theorem-3.1 constant-remainder (`const_T_rem_3d_norm`) norms |
| `windowed_ns_halo.h` | Dynamically-growing worker-thread slot registry (`WindowedThreadSlotRegistry` with RAII slot release and wait-free block-chunked `DynamicSlotArray` up to 65,536 slots), PaRSEC non-blocking task guard (`can_spawn_and_wait_parsec`), & native MADNESS task-model dispatch (`parallel_for_chunks`, `windowed_for_each_outer_tasks_if_heavy` over `madness::Range` + `WorldTaskQueue` / `tbb_arena`), 64-bit packed spatial key indexing (`j <= 20`, exact `Key<3>` fallback for `j > 20`), zero-mutation serial `TreeState::reconstructed` / `TreeState::compressed` ingestion (`WindowedSerialInputRange`) with bottom-up $L_2$/$H^1$-safe `subtree_d_tol` pruning, per-node operator-weighted Shell-1 (`node_mT_and_l1`, `node_m4b1`, `node_mRefine`) & outer-shell (`sh = 2..kMaxDispCap`, `sh_{s,4b1,refine}_thresh`, `h2_mT`, `h2_mLeaf`) halo gating with coarse-leaf Cauchy–Schwarz bounds (`max_s_leaf_linf`) and `m2 <= 1` preserved for `k >= 6`, ungraded (`dj >= 2`) leaf-boundary gating (`has_ungraded_child_toward`), slot-tagged multi-orbital `WindowedNSHaloExchange<T>` (`num_slots = B`, with dedicated `parent_masks_` Step-2 buffer isolated from Step-3 `halo_candidates_`), `WindowedNSHaloWorkspace` (serial & lockstep distributed `build_distributed_lockstep` / `assemble_output_nonstandard_lockstep`), single-pass interior `virt_cache` prolongation, bottom-up adjoint restriction, direct single-rank `assemble_output_reconstructed_serial`, and dynamic subtree promotion |
| `windowed_ns_sumfact.h` | Smooth loose-tolerance tightening (`tighten_loose_windowed_eps`), thread-safe pooled 64B-aligned uninitialized scratch (`UninitAlignedBuf`, `SumFactScratchLease`), FLOP-calibrated sweep grain (`compute_sumfact_sweep_grain`), pruned dual-direction 3D sweep graphs (`build_sumfact_graph_3d`), Tier-1 `mTxmq` (`libxsmm` JIT) + L1 `fast_transpose` + fused multi-term bandwidth-grouped `execute_sumfact_batch_3d` (`kMaxFusedTerms = 8`, `4 MiB` pencil cap, zero-delta `k >= 6` stack fast paths for `m_bw <= 2` / `m_cand <= 2` with dynamic `z_op_buf` and transient heap expansion for `k < 6`) & `execute_self_box_*_batch_3d`, exterior-boundary GC flux guard, exact Pass 4b `(s_in, d_in) = (s_in, 0) + (0, d_in)` linearity split (`shared_wav_cubes`), fused Theorem 3.1 `h1t_virts`, 3-tier source-norm bucketing with $O(N)$ bandwidth-equivalent merging (`merge_matching_norm_buckets`), `candidate_exceeds_tol` constant-subtracted screening with per-shell `sh = 2..m_cand` bounds, shared `WindowedOrbitalExecContext<T>`, per-function `truncate_mode`-preserving output factory allocations, and single-orbital / lockstep distributed `apply_windowed_ns_3d_batch_distributed<T>` |
| `windowed_convolution.h`, `windowed_convolution.cc` | `WindowedSeparatedConvolution<double,3>` (including `select_operator_gamma_spiky_override`, direct public `CustomGaussian` constructors, `set_eps_loc` plan/stencil refresh, and periodic-BC-guarded, `nonstandard_with_leaves`-safe `apply_pure_spiky_same_world` pure-GC fast path), factory functions (`WindowedCoulombOperator[Ptr]`, `WindowedBSHOperator[Ptr][3D]`, `WindowedYukawaOperator[Ptr]`, `WindowedGaussianOperator[Ptr]`), thread-safe plan/stencil cache, cached `MADNESS_WINDOWED_NS` opt-in & shared `try_get_cubic_cell_width_3d` helper, multi-plan max-bound distributed `prune_ex` compressed union-skeleton pre-pruning, alias-safe same-world/subworld destructive handle clearing, per-function `truncate_mode` propagation across single/batch/pruned outputs, `TreeState`-aware single-rank adaptive LPT task-queued & multi-rank lockstep batched vector `apply`, and opt-in `OT_G12`/`OT_BSH` `SeparatedConvolution` bridge |
| `src/madness/world/parsec.h`, `parsec.cc` | Thread-local RAII task-execution tracker (`ParsecRuntime::within_task()`) enabling nested PaRSEC callers to bypass blocking `Future::get` task spawns cleanly without starving fixed PaRSEC execution-stream pools (`world.h` and `worlddc.h` remain untouched vs. `origin/master`; all `Function` / `WorldObject` creation and destruction occurs strictly on the main thread) |
| `operator.h`, `mra.h`, `vmra.h`, `applyscreen.h` | Non-intrusive opt-in bridge (`SeparatedConvolution::enable_windowed_ns(bool)` and `MADNESS_WINDOWED_NS=1`, with per-operator `windowed_ns_mtx_` and single-pass `get_windowed_ns_op()` dispatch) strictly for `OT_G12` and `OT_BSH` scalar and unscreened vector `apply(...)` across all valid wavelet orders `k >= 1` (falling back to legacy whenever any active `screens` entry is provided in `vmra.h:2167-2181`), `OT_BSH` metadata population in `BSHOperatorPtr3D`, and empty-handle no-op serialization in `ApplyScreenHandle::serialize` (`applyscreen.h:51-54`) |
| `mraimpl.h` | Standalone `project_refine_op` fix (`else if` in `newspecialpts` filtering) eliminating $O(2^{\text{special\_level}})$ special-point list duplication on deep nuclear cusps, plus root-only leaf `(2k)^NDIM -> k^NDIM` restoration in `FunctionImpl::remove_internal_coefficients` (`mraimpl.h:1624-1637`) |
| `src/madness/chem/potentialmanager.h`, `src/madness/chem/potentialmanager.cc` | Origin-safe small-$u$ Taylor expansion ($r = 0$ `0/0 = NaN` fix), `-ffast-math`-safe exponent clamping, legacy `special_level` defaults (`15` Gaussian, `18` Fermi) preserved verbatim, and lazy opt-in (`special_level < 0`) cell-width-aware auto-selection in `special_level() const final` ($h \le 2/\xi_{\max}$, clamped to `[15/18, MAXLEVEL - 2]`) |
| `test_windowed_convolution.cc` | 4-Gate unit, unbalanced interface jump, 22–25 level nuclear cusp, sparse `vtransform` compressed-tree parity, heterogeneous batched `apply`, per-function `truncate_mode` preservation & `Dx(BSH)` wide-box accuracy, taskq-nested concurrent scalar/batch execution (`Gate 4f`), review-item regression checks (`Gate 4g`), Debug tombstone-safe live-object leak checks, and automated multi-rank MPI parity suite (CTest `FIXTURES_SETUP`/`FIXTURES_REQUIRED` `madness_windowed_convolution_parity` via `MAD_WINDOWED_WRITE_PARITY`/`MAD_WINDOWED_CHECK_PARITY` comparing 1-rank vs. 2-rank observables to `1e-13`, plus `--small`, `--full`, `--gate=1..4`, and `--write-parity`/`--check-parity` CLI overrides for `np = 4, 8, ...`) |
| `src/examples/large_exp_3d.cc` | Standalone 3D Gaussian convolution & octree inspection benchmark sweeping 41 kernel scales ($b \in [0.5, 5.50 \times 10^{11}]$) across diffuse, intermediate windowed, and ultra-spiky `pure-GC` regimes |
| `src/examples/hatom_sf_dirac.cc`, `src/examples/dirac-hatom.cc` | Relativistic hydrogenic Dirac example solvers (2-component spin-free eliminated Dirac with `BSHOperator3D` + `pVp` + `CoulombOperator`, and 4-component complex spinor Dirac with `BSHOperator<3>` + $c\,\boldsymbol{\alpha}\cdot\mathbf{p}$) instrumented with per-stage wall-clock timers, raw-vs-truncated octree leaf/node/max-depth diagnostics, Peak RSS tracking, and clean `mask.clear()` teardown before `finalize()` |
| `src/apps/dirac/` (`DFKramers.h`, `DF.h`, `DF.cc`, `test_dirac.cc`, `README.md`) | All-electron 4-component molecular Dirac–Hartree–Fock solver (`DFdriver`), updated with exact quaternionic time-reversal matrix assembly ($M_{21}^T = -M_{21}$), symplectic Kramers-paired eigenvector extraction & $Sp(d)$ polar cluster alignment, $2n \times 2n$ Löwdin $S^{-1/2}$ orthonormalization, real-weight Kramers-preserving `DFKainSolver` (`solve_real_kain_weights` with `SCF.cc`-matched conditioning and `U`-rotated subspace history), intermediate `0.1 * thresh` `BSHOperator3D` tightening prior to unbounded Dirac momentum differentiation (`apply_T`), collective-safe multi-rank spinor leaf/max-depth & RSS diagnostics (`DF.cc:2004-2021`), and updated `moldft` $\to$ `DFdriver` workflow documentation |

### 2.2 Usage & Runtime Configuration

1. **Direct C++ API (`windowed_convolution.h`)**:
   ```cpp
   auto pop = WindowedCoulombOperatorPtr(world, eps);               // 1 / r
   auto bop = WindowedBSHOperatorPtr(world, mu, eps);               // exp(-mu*r) / (4*pi*r)
   auto yop = WindowedYukawaOperatorPtr(world, mu, eps);            // exp(-mu*r) / r
   auto gop = WindowedGaussianOperatorPtr(world, coeff, expnt, eps); // sum_p coeff[p]*exp(-expnt[p]*r^2)

   real_function_3d V = apply(*pop, rho);                           // scalar real or complex
   vecfuncT Bpsi = apply(world, bop_ptrs, psi);                     // LPT-batched / MPI-lockstep vector apply
   ```
2. **Per-Operator Bridge on Legacy `SeparatedConvolution<double,3>`**:
   ```cpp
   SeparatedConvolution<double, 3> op = CoulombOperator(world, lo, eps);
   op.enable_windowed_ns(true);                                // delegates scalar & vector apply
   ```
3. **Global Environment Opt-In & Optional Tuning Knobs (Zero Application Code Changes)**:
   ```bash
   MADNESS_WINDOWED_NS=1 ./madqc --geometry=water
   ```
   When `MADNESS_WINDOWED_NS` is set to `1` (`true`/`on`/`yes`; `startup` gives every rank the value that rank 0 reads, so the ranks agree even if the launcher does not forward the variable) or `op.enable_windowed_ns(true)` is called, `SeparatedConvolution::get_windowed_ns_op()` (`operator.h`, guarded by a per-operator `windowed_ns_mtx_`) automatically delegates scalar `apply(op, f)` (`mra.h`) and unscreened batched `apply(world, op, vec_f)` / `apply(world, vec_ops, vec_f)` (`vmra.h`; falls back to legacy whenever any active `screens` entry is supplied) to `WindowedSeparatedConvolution<double, 3>` whenever `Q == double`, `NDIM == 3`, `f.k() == op.get_k()` (for all valid wavelet orders `k >= 1`, with adaptive stencil bandwidth `max_disp = 2` for `k >= 6` and up to `kMaxDispCap = 4` for `k < 6`), the simulation cell is cubic (`cw(0) == cw(1) == cw(2) > 0`) with free-space boundary conditions, and the operator is an unmodified, non-periodic, non-range-restricted `particle == 1` **`OT_G12`** ($\mu \ge 0$) or **`OT_BSH`** ($\mu \ge 0$, without `truncate_lowexp_gaussians`); all other operators (including `OT_SLATER`, `OT_F12`, `OT_GAUSS`, etc.) remain on the legacy code path, while isotropic 3D custom Gaussian sums are available directly via `WindowedSeparatedConvolution<double, 3>(world, coeff, expnt, eps, k)` / `WindowedGaussianOperatorPtr`.
   - `MADNESS_WINDOWED_MPI_BATCH_TILE` (default `16`, clamped to `[1, 256]`, likewise taken from rank 0): controls the number of distinct orbitals executed simultaneously in lockstep per MPI collective batch on `world.size() > 1` (can be lowered to e.g. `4` or `8` on memory-constrained nodes with very deep trees).
   - `MADNESS_WINDOWED_BATCH_WORKERS` (optional diagnostic override): overrides the adaptive single-rank outer task tile size `outer_batch_tile` (`N` when `max_nodes < 1,024`, `min(N, ThreadPool::size() + 1)` when `< 8,192`, `min(N, 4)` when `< 16,384`, `min(N, 2)` when `< 32,768`, and `1` when `>= 32,768`; under `HAVE_PARSEC`, `N` when `max_nodes < 1,024` on the top-level main thread and `1` otherwise).

---

## 3. Detailed Algorithm as Implemented

### 3.1 Two-Threshold Scale Separation, Boundary-Flux Floor & Loose-Tolerance Tightening (`windowed_quadrature.h`, `windowed_ns_sumfact.h`, `windowed_convolution.cc`)

Let $L > 0$ be the cubic simulation cell width (`FunctionDefaults<3>::get_cell_width()`), $\mu_{\text{sim}} = \mu_{\text{user}} L$, and $k$ be the Legendre scaling order on each octree box. In unit simulation coordinates $\bm{x} \in [0, 1]^3$, a 3D Gaussian convolution term $c_p e^{-\alpha_{\text{sim},p} \|\bm{x}-\bm{y}\|^2}$ with $\alpha_{\text{sim},p} = e^{2t_p}$ has physical 3D operator weight
$$W_p^{\text{scaled}} = \begin{cases} \text{op\_scale} \cdot c_p \left(\dfrac{\pi}{\alpha_{\text{sim},p}}\right)^{3/2}, & \text{Coulomb / YukawaRaw } (\text{op\_scale} = L^2) \text{ or BSH } (\text{op\_scale} = L^2 / (4\pi)), \\[6pt] c_{\text{user},p} \left(\dfrac{\pi}{\alpha_{\text{user},p}}\right)^{3/2}, & \text{CustomGaussian } (t_p = \frac{1}{2}\ln\alpha_{\text{user},p} + \ln L,\; c_{\text{sim},p} = L\,c_{\text{user},p}). \end{cases}$$
For dyadic terms, `c_sim` and `weight_sim` are evaluated with log-argument range guards `(-740, 705)` while Stage 2's level-$n$ GC rule computes level-rescaled weights $\widehat{W}_{p,n} = 4^n W_p^{\text{scaled}}$ directly from $u_{p,n} = \exp(2n\ln 2 - 2t_p)$ without forming $W_p^{\text{scaled}}$ first, preventing IEEE-754 `double` underflow/overflow at arbitrarily large $\alpha_{\text{sim},p}$ or deep cusp levels $n$.

At octree level $j$ (box width $2^{-j}$), dimensionless stiffness is $\gamma_{p,j} = \alpha_{\text{sim},p} 4^{-j} = e^{2t_p - 2j\ln 2}$. Two thresholds partition all scales:

1. **Spiky Threshold $\gamma_{\text{spiky}}(k)$ & Low-Order Boundary-Flux Floor (`compute_gamma_spiky`, `select_operator_gamma_spiky_override`)**:
   $$\gamma_{\text{spiky}}^{\text{interior}}(k) = \frac{k^2 (k + 1)^2}{30}, \qquad \gamma_{\text{spiky}}^{\text{op}}(k) = \begin{cases} 172.8, & k < 8, \\ \dfrac{k^2(k+1)^2}{30}, & k \ge 8. \end{cases}$$
   Whenever $\gamma_{p,n} \ge \gamma_{\text{spiky}}$ on a leaf box at level $n$, the Gaussian's action on smooth polynomial scaling coefficients reduces to the truncated asymptotic differential moment series $\bm{M}(\gamma_{p,n})^{\otimes 3}$.
   - **Why `select_operator_gamma_spiky_override(k)` floors $k < 8$ operators at $172.8$ ($k = 8$ stiffness, keeping compact window width $W = 4, M = 2$ = $8$ Gaussians/level)**: At $k = 6$ (loose SCF protocol `1e-4`), the interior Taylor remainder formula gives $\gamma_{\text{spiky}}^{\text{interior}}(6) = 58.8$, at which the Gaussian boundary flux $\frac{1}{2}\operatorname{erfc}(\sqrt{\gamma}\,d)$ escaping across a leaf face from the outermost 6-point Gauss–Legendre node ($d = 0.0338$) is still **$35.7\%$**, breaking two-scale Galerkin invariance across KAIN steps on large 3D clusters (`water20`). Flooring `cfg.gamma_spiky_override = 172.8` ($k = 8$ stiffness) suppresses boundary leakage below $10^{-11}$ while keeping `(W = 4, M = 2)` (`8` active Gaussians/level vs. `15` at `gamma_spiky = 270, M = 3`), cutting loose-protocol sum-factorization work by **$1.88\times$** with identical KAIN iteration counts and keeping `cfg.gamma_spiky_override == 0.0` default `WindowedQuadraturePlan` behavior untouched.

2. **Diffuse Threshold $\gamma_{\text{diff}}(k, \tau_{\text{diff}})$ (`WindowedQuadraturePlan::compute_gamma_diff`)**:
   `WindowedQuadraturePlan` evaluates `gamma_diff_ = compute_gamma_diff(cfg.k, tau_diff)` with $\tau_{\text{diff}} = 0.1\epsilon$ when $k \ge 8$ and $\epsilon \ge 5 \times 10^{-6}$ (and $\tau_{\text{diff}} = \epsilon$ otherwise, so $k \ge 8$ callers constructing operators at un-tightened `op.eps() == thresh` such as MPQC's `1e-5` on $L = 100$ Bohr retain a $10\times$ multi-term sub-octave margin without inflating window widths at $k = 6$ or $\epsilon \le 10^{-6}$), where `compute_gamma_diff(k, tol)` solves for the unique root of the exact spherical-Bessel / Plancherel wavelet projection bound:
   $$F_k(\gamma) = 2 \sup_{z > 0} \left[ e^{-z^2 / \gamma} \sqrt{\sum_{n=k}^{\infty} (2n + 1) j_n(z)^2} \right] = \text{tol}.$$
   - The tail ratio $S_k(z) = \sum_{n=k}^{\infty} (2n+1) j_n(z)^2 / \sum_{n=0}^{\infty} (2n+1) j_n(z)^2$ (where the denominator equals $1$ by Parseval's identity) is evaluated in `spherical_bessel_tail_sum(z, k)` via **Miller's backward recurrence** starting at $n_{\text{top}} = \max(k+30, \lceil z + 30 + 5 z^{1/3}\rceil)$ with $10^{-100}$ dynamic overflow rescaling, avoiding catastrophic cancellation as $z \to 0^+$.
   - `plancherel_bound_value(gamma, k)` brackets the global maximum around $z_{\text{peak}} \approx \sqrt{k\gamma/2}$ on a 40-interval log-grid $[ \ln z_{\text{peak}} - 3, \ln z_{\text{peak}} + 2.5 ]$ followed by 60 golden-section refinement steps.
   - `compute_gamma_diff(k, tol)` seeds from the closed-form double-factorial asymptotic root and runs 64 bisection steps in $\ln \gamma$, memoizing `(k, tol) -> gamma_diff` (up to `256` entries) in a static thread-safe cache.

3. **Loose-Threshold Screening Tightening (`tighten_loose_windowed_eps`) & Apply-Time Tolerance Flooring**:
   In loose multi-center SCF protocols (`thresh >= 1e-4` with `truncate_mode == 1` on wide boxes $L \gtrsim 100$ Bohr), `truncate_tol` does not scale down on coarse octaves. Whenever `eps > 2e-5` (and no explicit `eps_loc > 0` override is set), `tighten_loose_windowed_eps(eps)` tightens internal quadrature/stencil/screening tolerance smoothly to $\min(5\times 10^{-5},\, \max(2\times 10^{-5},\, 0.2\epsilon))$—mapping `1e-4 -> 2e-5` so Proposition 4.1 selects $M = 2$ (exact discretization error $1.85 \times 10^{-6}$, $54\times$ below $10^{-4}$) instead of $M = 3$ while leaving `eps <= 2e-5` (`1e-5`, `1e-6`, `1e-8`, ...) untouched. At apply time (`WindowedOrbitalExecContext`), when an operator was built with much tighter accuracy than the input function (`plan.eps() << eff_thresh`, e.g., SCF `coulop` built at `0.001 * thresh`), internal stencil screening floors `min_plan_tol = max(plan.eps(), 0.1 * eff_thresh)` before applying `tighten_loose_windowed_eps` (unless `eps_loc > 0` is explicitly specified).

4. **Remaining Fine-Scale Operator Weight Bounds (`rem_weight_bounds_`) & Scale-Normalized Subtree Pruning Bound (`subtree_prune_op_bound`)**:
   `WindowedQuadraturePlan::compute_rem_weight_bound(j)` precomputes the exact $L_1(\mathbb{R}^3)$ (Young $L_2 \to L_2$) operator norm bound for all windowed + compressed spiky terms still active on wavelet details at levels $\ge j$:
   $$W_{\text{rem}}(j) = \sum_{p :\, n_{\text{spiky}}(p) < j \le n_{\text{diff}}(p)} \lvert W_p^{\text{scaled}}\rvert + \sum_{q=1}^{Q_{\text{eff}}(j)} \lvert \widetilde{W}_{j,q}^{\text{scaled}}\rvert$$
   for $j \in [0, n_{\max} + 12]$ (`rem_weight_bound(level)`). Because $W_{\text{rem}}(j) = O((L \cdot 2^{-j})^2)$ decays quadratically with physical box size $h_{\text{user}} = L \cdot 2^{-j}$ without $O(L^2)$ root-level box-rescaling inflation, `subtree_prune_op_bound(j)` combines the $L_2 \to L_2$ bound $W_{L_2}(j) = W_{\text{rem}}(j) + \epsilon W_{\text{rem}}(0)$ with the exact user-space gradient ($L_2 \to H^1$) bound $W_{H^1}(j)$ ($h_{\text{user}}/\pi$ for BSH, $4 h_{\text{user}}$ for Coulomb/YukawaRaw) via $W_{\text{prune}}(j) = \max(W_{L_2}(j), W_{H^1}(j))$, enabling rigorous $L_2$- and $H^1$-safe compressed union-skeleton pruning in Stage 1a across arbitrary simulation box widths $L$.

For each quadrature term $p$, the transition levels are:
$$n_{\text{spiky}}(p) = \left\lfloor \frac{2t_p - \ln\gamma_{\text{spiky}}}{2\ln 2} \right\rfloor, \qquad n_{\text{diff}}(p) = \left\lfloor \frac{2t_p - \ln\gamma_{\text{diff}}(k, 0.1\epsilon)}{2\ln 2} \right\rfloor,$$
giving the active NS window $j \in [j_0(p), j_1(p)]$ with $j_0(p) = \max(0, n_{\text{spiky}}(p) + 1)$ and $j_1(p) = \min(n_{\max} - 1, n_{\text{diff}}(p))$ (note Stage 4(a) base injection at $j_0(p) = n_{\max}$ is also included when $n_{\text{spiky}}(p) + 1 = n_{\max} \le n_{\text{diff}}(p)$). For $j > n_{\text{diff}}(p)$, wavelet outputs vanish below $\epsilon$ and scaling outputs follow automatically from two-scale reconstruction of coarser levels.

---

### 3.2 Dyadic-Locked Quadrature, Tail Completion & Overflow-Free GC Compression (`WindowedQuadraturePlan`)

1. **Dyadic Scale-Locking (`select_oversampling_M`)**:
   Using the exponential substitution $t = \ln s$ in $\frac{e^{-\mu r}}{r} = \frac{2}{\sqrt{\pi}} \int_{-\infty}^{\infty} \exp\!\big(-e^{2t} r^2 - \frac{\mu^2}{4} e^{-2t} + t\big)\,dt$ with step size
   $$\Delta t = \frac{\ln 2}{M}, \qquad \beta = e^{2\Delta t} = 4^{1/M},$$
   the smallest integer $M \in [2, 8]$ is chosen so Proposition 4.1's trapezoidal discretization error $2/\sqrt{\cosh(\pi^2 / \Delta t)} \le 0.1\epsilon$ ($M = 2$ for $\epsilon \ge 2\times 10^{-5}$, $M = 3$ for $\epsilon \in [10^{-8}, 10^{-5}]$, $M = 4\text{--}5$ for tighter $\epsilon$). Decomposing $p = q_{\text{oct}} M + m$ with Euclidean residue $m \in \{0, \dots, M-1\}$ (`divmod_euclidean`), we precompute exact integer base offsets:
   $$s_{\text{base,spiky}}[m] = \left\lfloor \frac{m}{M} - \frac{\ln\gamma_{\text{spiky}}}{2\ln 2} \right\rfloor, \qquad s_{\text{base,diff}}[m] = \left\lfloor \frac{m}{M} - \frac{\ln\gamma_{\text{diff}}}{2\ln 2} \right\rfloor.$$
   Then $n_{\text{spiky}}(p) = q_{\text{oct}} + s_{\text{base,spiky}}[m]$ and $n_{\text{diff}}(p) = q_{\text{oct}} + s_{\text{base,diff}}[m]$ hold with **zero floating-point floor drift** across all octaves $q_{\text{oct}} \in \mathbb{Z}$, and at every active level $j \in [j_0(p), j_1(p)]$:
   $$\gamma_{p,j} = \gamma_{\text{ref}}(w_{\text{eff}}, m) = \exp\!\Big(2\ln 2 \big(\tfrac{m}{M} - (s_{\text{base,spiky}}[m] + 1 + w_{\text{eff}})\big)\Big), \qquad w_{\text{eff}} = j - (n_{\text{spiky}}(p) + 1) \in [0, W - 1],$$
   where $W = \max_{0 \le m < M}(s_{\text{base,diff}}[m] - s_{\text{base,spiky}}[m])$. Off-dyadic-grid terms (`on_dyadic_grid == false`, i.e., the $\mu = 0$ synthetic low-tail Gaussian and `CustomGaussian` user terms) precompute exact per-`(term_idx, level)` `StencilEntry1D` records in `WindowedStencilCache1D::offgrid_entries_` while sharing the identical two-threshold and GC machinery.

2. **Discrete Low-Tail Completion at $\mu = 0$**:
   On $[0, 1]^3$ ($r_{\max} = \sqrt{3}$), truncating the $t_p = p\Delta t$ sum cleanly at $p_{\min} = \lfloor \frac{1}{7\Delta t} \ln(\frac{525\sqrt{\pi}\epsilon_{\text{quad}}}{4 r_{\max}^7}) \rfloor$ ($\epsilon_{\text{quad}} = 0.1\epsilon$) leaves an infinite geometric series over $p < p_{\min}$ whose exact discrete moments in $r^2$ are:
   $$M_r = \frac{2\Delta t}{\sqrt{\pi}} \frac{e^{(2r+1) t_{p_{\min}}}}{\operatorname{expm1}((2r+1)\Delta t)}, \qquad r \in \{0, 1, 2\}.$$
   Matching $M_0, M_1, M_2$ exactly via a single off-grid Gaussian $\alpha_{\text{low}} = M_2 / M_1$, $c_{\text{low}} = M_1^2 / M_2$ plus a constant kernel shift $w_{\text{const,sim}} = M_0 - c_{\text{low}}$ (`w_const_scaled = op_scale * w_const_sim`) reproduces $1/r$ across the entire domain $[10^{-8}, \sqrt{3}]$ to $O(\epsilon_{\text{quad}})$ without any continuous-vs-discrete Euler–Maclaurin mismatch. For $\mu_{\text{sim}} > 0$, super-exponential decay $\exp(-\frac{1}{4}\mu_{\text{sim}}^2 e^{-2t_p})$ allows direct truncation at $p_{\min}$ with $w_{\text{const}} = 0$.

3. **High-$\alpha$ Cusp Completion & Level-Rescaled Stieltjes–Golub–Welsch Compression (`build_gc_rule_for_level`)**:
   Explicit dyadic terms are generated up to $p_{\text{tail}} = p_{\max} + 10M$, where $p_{\max} + 1$ is the first grid index spiky at $n_{\max}$. At each tree level $n \ge 0$ (precomputed lock-free for $0 \le n \le n_{\max} + 12$ and memoized on demand beyond):
   - For `Coulomb` / `BSH` / `YukawaRaw`, spiky terms ($n_{\text{spiky}}(p) \ge n$) have inverse stiffness $u_{p,n} = \gamma_{p,n}^{-1} = \exp(2n\ln 2 - 2t_p) \le \gamma_{\text{spiky}}^{-1}$ and level-normalized positive weights $\widehat{W}_{p,n} = \text{op\_scale}\cdot (2\pi\Delta t)\, u_{p,n}\, e^{-\mu_{\text{arg}}}$, completely free of floating-point underflow at arbitrary cusp depth $n$. When $\mu_{\text{sim}} = 0$ and $n_{\text{spiky}}(p_{\text{tail}}) \ge n$, the exact infinite geometric tail $p > p_{\text{tail}}$ is appended as a single remainder spike:
     $$\widehat{W}_{\text{rem},n} = \frac{\widehat{W}_{p_{\text{tail}},n}}{\beta - 1}, \qquad u_{\text{rem},n} = \frac{u_{p_{\text{tail}},n}}{\beta + 1}.$$
   - For `CustomGaussian`, if any spiky term has negative weight or at most $Q$ spiky terms exist at level $n$, exact uncompressed `GCNode`s are emitted directly (with $2t_p - 2n\ln 2$ clamped at $690.0$ so ultra-spiky $\gamma_{p,n}$ never overflows `double`); when $> Q$ positive spiky terms exist, they are compressed via the same Stieltjes–Golub–Welsch solver on $u_{p,n} = \exp(\max(-690.0, 2n\ln 2 - 2t_p))$.
   - Rescaling $s_i = u_i / u_{\max} \in (0, 1]$ and $w_i = \widehat{W}_i / \sum_l \widehat{W}_l$, discrete Stieltjes orthogonalization builds the $Q_{\text{eff}} \times Q_{\text{eff}}$ symmetric tridiagonal Jacobi matrix $\bm{J}$ (`select_gc_rank_Q`: $Q = 4$ for $k \le 6$, $Q = 5$ for $7 \le k \le 14$, $\max(5, \lfloor(m_k + 4)/2\rfloor)$ for $k > 14$), diagonalized via `madness::syev`. Eigenvalues $s_q$ and top eigenvector components $V_{0,q}^2$ yield $Q_{\text{eff}} \le Q$ compressed nodes $\tilde{\gamma}_{n,q} = (u_{\max} s_q)^{-1}$ and level-$n$ weights $\widetilde{W}_{n,q}^{\text{scaled}} = e^{-2n\ln 2}\widehat{W}_{n,q}$, each storing its precomputed $k \times k$ lower-triangular matrix $\bm{M}(\tilde{\gamma}_{n,q})^{\mathsf{T}}$.

4. **Parity-Sparse 1D Local Moment Operator (`LegendreMomentOp`)**:
   On orthonormalized Legendre polynomials $\tilde{\phi}_i(x) = \sqrt{2i+1}\,P_i(2x-1)$ on $[0, 1]$, the exact second-derivative operator has entries
   $$D_2(i, q) = \frac{1}{2}\sqrt{(2i+1)(2q+1)}\,(q - i)(i + q + 1) \quad \text{for } q > i,\; (q - i) \text{ even},$$
   and zero otherwise. `LegendreMomentOp` precomputes $\frac{1}{r!}\bm{D}_2^r$ for $0 \le r \le \lfloor(k-1)/2\rfloor$ and forms
   $$\bm{M}(\gamma) = \sum_{r=0}^{\lfloor(k-1)/2\rfloor} \gamma^{-r} \left(\frac{1}{r!}\bm{D}_2^r\right),$$
   storing its transpose `MT(in_deg, out_deg)` (`fill_MT_buffer` / `make_MT`) so 3D action $\bm{M}(\gamma)^{\otimes 3} s$ maps directly to a single allocation-free `fast_transform(s, MT, tmp, work)` call.

---

### 3.3 Universal 1D Stencil Cache & Exact 3D Sub-Block Norms (`windowed_ns_stencil.h`)

For dyadic-locked `Coulomb`, `BSH`, and `YukawaRaw` plans, `WindowedStencilCache1D` delegates to a process-wide thread-safe table (`get_or_build_universal_stencil_entries`, retaining up to `32` unique tables alongside `windowed_convolution.cc`'s `64`-entry plan+stencil cache) keyed solely by $(k, W, M, \epsilon, \gamma_{\text{ref}}(0,0), \gamma_{\text{ref}}(W-1,M-1))$, while precomputing `root_T0_by_term_` for ultra-diffuse terms ($n_{\text{diff}}(p) < 0$) and `offgrid_entries_` for off-grid terms. Consequently:
- Across all $40\text{--}300+$ `BSHOperatorPtr3D(mu_i)` constructions per molecular SCF run (where orbital energies $\varepsilon_i$ and $\mu_i = \sqrt{-2\varepsilon_i}$ change every iteration), **zero** 1D quadrature builds and **zero** LAPACK `dgesvd` calls occur after the initial $W \times M$ table construction (`< 0.5 ms`).
- Each `StencilEntry1D` chooses an adaptive stencil half-bandwidth `max_disp = (k < 6) ? 4 : ((k == 6 && eps < 5e-8) ? 3 : 2)` (capped at `kMaxDispCap = 4`, matching legacy `Displacements<3>::bmax_default() = 4`), queries `GaussianConvolution1DCache<double>::get(k, gamma_ref, 0, LatticeRange())->nonstandard(0, disp)` for $\text{disp} = l_{\text{target}} - l_{\text{source}} \in [-\text{max\_disp}, +\text{max\_disp}]$, and stores per-slot data in `std::vector` arrays sized `2 * max_disp + 1` (indexed `slot_index(disp) = disp + max_disp`, adding **0 bytes** on `k >= 6`):
  - Contiguous `(dim_in, dim_out)` matrices oriented directly for `mTxmq`: `T` $(k \times k)$, `R` $(2k \times 2k)$, `R_2k_to_k` $(2k \times k)$, and `R_k_to_2k` $(k \times 2k)$, plus static ceiling half-bandwidths `m_max_T` and `m_max_ns` (`base_tol = 1e-4 * eps`).
  - Exact 1D SVDs (`StencilSVD1D`) for all four block shapes, including **rank-major contiguous prefix matrices `U_by_rank[r]`** of shape `(d_in, r)` (`ldb == r` with zero column stride padding!) and exact Frobenius tail norms `tail_normf[r]` $= (\sum_{m \ge r} \sigma_m^2)^{1/2}$.
  - Exact 3D Frobenius norms via orthogonal block subtraction—e.g. for Pass 4b-1 (`(0, d) -> s`):
    $$\|\bm{R}_{2k \to k}(\bm{d})\big|_{(0,d)\to s}\|_F = \sqrt{\prod_{\alpha \in \{x,y,z\}} \|R_{2k\to k}(d_\alpha)\|_F^2 - \prod_{\alpha \in \{x,y,z\}} \|R_{ss}(d_\alpha)\|_F^2},$$
    analogously for `opnorm_T`, `opnorm_4b2_leaf` (`(s, 0) -> d`), `opnorm_4b2_int` (`(s, d) -> d`), and `opnorm_4b2_wav` (`(0, d) -> d`), aggregated into per-shell maxima `shell_max_*[sh]` and shell $L_2$ norms `shell_l2_*[sh]` for $\text{sh} = \|\bm{d}\|_\infty \in [0, \text{max\_disp}]$.
  - Exact 3D constant-scaling-field wavelet residual norm `const_wav_3d_norm[m_bw]` $= \|\bm{Q}^j (\sum_{\|\bm{d}\|_\infty \le m_{\text{bw}}} \bm{R}(\bm{d})^{\otimes 3} \bm{e}_{000})\|_F$ and Theorem-3.1 constant-field commutation remainder norm `const_T_rem_3d_norm[m_bw]` $= \|(\sum_{\|\bm{d}\|_\infty \le m_{\text{bw}}} \bm{T}(\bm{d})^{\otimes 3} - (\bm{M}(\gamma)^{\mathsf{T}})^{\otimes 3})\bm{e}_{000}\|_F$ for $m_{\text{bw}} \in [0, \text{max\_disp}]$.

---

### 3.4 Five-Stage Execution Pipeline, Subtree Pruning & Multi-Rank Lockstep Execution (`windowed_ns_halo.h`, `windowed_ns_sumfact.h`, `windowed_convolution.cc`)

Given one or a batch of input `Function<T, 3>` objects ($T \in \{\text{double}, \text{double\_complex}\}$):

#### Pure-Spiky (`pure-GC`) Fast Path (`apply_pure_spiky_same_world`)
Whenever every term in `plan` is spiky across the entire input tree ($n_{\text{spiky}}(p) \ge d_{\max}$, so there are zero active $\bm{T}^j$ or $\bm{\Gamma}^j$ terms and $w_{\text{const}} = 0$), `apply_pure_spiky_same_world` bypasses `make_nonstandard`, `WindowedNSHaloWorkspace`, `virt_cache`, and `result.reconstruct()` altogether: it evaluates the compressed leaf `GCLevelRule` (`fast_transform` + `aligned_axpy`) across leaf scaling cubes in parallel chunks and writes the result directly in `TreeState::reconstructed`.

#### Stage 1 — $L_2$/$H^1$-Pruned Active-Window Ingestion & Fine-Driven Virtual Halo (`WindowedNSHaloWorkspace`)
1. **Stage 1a (`WindowedOrbitalExecContext`, `WindowedSerialInputRange`) & Scale-Normalized Compressed Union-Skeleton Pruning**:
   - **Scale-Normalized $L_2$/$H^1$-Safe Compressed Subtree Screening (`subtree_prune_op_bound`, `subtree_d_tol`)**: In multi-center SCF (`SCF::compute_residual`), `Vpsi[i] -= transform(psi, fock, trantol)` is formed in `TreeState::compressed` without a subsequent `.truncate()`, causing every localized `Vpsi[i]` to inherit the deep nuclear-cusp octree union of *all* $N_{\text{MO}}$ orbitals (`~10^4` union nodes/MO vs `~10^3` active leaves). When `dynamic_refine == true`, Stage 1a queries `w_bound = plan.subtree_prune_op_bound(j)` ($\max(W_{\text{rem}}(j) + \epsilon W_{\text{rem}}(0),\, W_{H^1}(j))$, free of $O(L^2)$ root-level box-rescaling inflation) and sets the detail-norm threshold (`prune_tol = max(eff_tol, eff_thresh)`):
     $$\tau_{\text{sub}}(j) = \frac{0.02 \cdot \text{truncate\_tol}(\text{prune\_tol}, \text{Key}(j))}{w_{\text{bound}}(j)} \qquad (j \ge 2),$$
     bounding both $\|\delta(Gf)\|_2$ and $\|\nabla_{\text{user}}\delta(Gf)\|_2$ below $0.02\,\text{tol}$ on own-atom nuclear cusps while pruning zero-detail distant-atom union cusps ($j \ge 2$, never pruning $j \le 1$) whose cumulative wavelet detail norm squared $\sum_{U \subset T_v} \|d_U\|_F^2 \le \tau_{\text{sub}}(j)^2$.
   - **Single-Rank (`world.size() == 1`)**: Inputs in `TreeState::reconstructed`, `TreeState::compressed`, or `TreeState::nonstandard_with_leaves` are ingested **read-only with zero `WorldContainer` mutations** (with `apply_windowed_impl` and `apply_windowed_batch_impl` querying `compute_serial_max_tree_level(f)` rather than `max_local_depth()` so sparse `TreeState::compressed` trees with omitted leaf children resolve `plan.n_max()` against their true expanded depth):
     - `ingest_local_real_nodes_serial_reconstructed`: extracts leaf scaling cubes directly from `coeffs`, restricts internal scaling cubes bottom-up strictly over `[min_s_int_level, n_max_tree - 1]` (via $k^3$ `restrict_step_accumulate_3d` outside the $\Gamma$ window), and synthesizes `(2k)^3` `ns_in` tensors via `fast_transform(box_2k, cdata_.hgT, rn.ns_in, work_2k)` + `wavelet_octants_normf` strictly inside `[min_gamma_level, max_gamma_level]`.
     - `ingest_local_real_nodes_serial_compressed`: runs a bottom-up compressed subtree detail-norm pass (converting pruned `j >= 2` subtrees into leaves at their coarse scaling sum while safely preserving sparse `vtransform` internal nodes whose zero children or empty ancestors are absent from `coeffs`), then expands unpruned octree children top-down in parallel (`fast_transform(..., cdata_.hg)` / `prolong_step_3d`) and populates active-window internal scaling/NS tensors.
   - **Distributed MPI (`world.size() > 1`)**: For compressed inputs (`TreeState::compressed`) with `enable_dynamic_refinement`, `apply_windowed_batch_impl` counts internal vs. seed ($j \le 1$ or $\|d\|_F > \tau_{\text{sub}}(j)$) nodes in a single `gop.sum`, activates pre-pruning whenever `orig_int >= 32` and `seed_int <= 0.8 * orig_int` ($\ge 20\%$ union-skeleton reduction), and builds slim `TreeState::compressed` working copies across all `A_c` compressed orbitals via a coalesced ancestor notification (`prune_ex`, `1` send fence + `1` completion fence) *before* batched `reconstruct(false)` + `make_nonstandard(true, false)`, leaving caller inputs unmutated.
2. **Global Level-Norm Reduction & Coarse-Leaf Cauchy–Schwarz Bounds (`WindowedGlobalLevelStats`)**:
   - Per-node scaling cubes `s_in`, average coefficient `s000 = s_in(0,0,0)`, cancellation-free oscillatory norm squared `s_osc_norm2` $= \sum_{(i,l,m)\ne(0,0,0)} \lvert s_{\text{in}}(i,l,m)\rvert^2$ (`cblas::dot`), Legendre Cauchy–Schwarz leaf $L_\infty$ bound `max_s_leaf_linf` $= \lvert s_{000}\rvert + k^3 \|s_{\text{osc}}\|_F$, and internal pure wavelet norms `wavelet_octants_normf(ns_in, k)` (three disjoint slices `(s1,all,all)`, `(s0,s1,all)`, `(s0,s0,s1)` with zero `(2k)^3` copies) are reduced globally as **6 doubles per level** (`has_internal`, `max_s_real`, `max_s_leaf`, `max_s_leaf_linf`, `max_d_int`, `max_ns_int`) in a single coalesced `gop.max` across all $B$ orbitals.
   - `compute_coarse_leaf_above_bound(j)` then tightens the prolonged virtual scaling norm bound at level $j$:
     $$\text{max\_coarse\_leaf\_above}[j] = \max_{0 \le b < j} \min\!\Big(\text{max\_s\_leaf}[b],\; 2^{-1.5(j-b)} \,\text{max\_s\_leaf\_linf}[b]\Big), \quad \text{max\_s\_source}[j] = \max\big(\text{max\_s\_real}[j],\, \text{max\_coarse\_leaf\_above}[j]\big).$$
3. **Active Bandwidth & Per-Node Operator-Weighted Shell-1 / Outer-Shell Gating (`make_radii_builder`, `WindowedLevelRadii`)**:
   - Using `loc_tol_j = f_impl->truncate_tol(eff_tol, Key<3>(j))`, `tol_nn = 0.03 * loc_tol_j / sqrt(N_raw)` (`0.01` when `dynamic_refine == false`), and `tol_sh2 = 0.10 * loc_tol_j / sqrt(N_raw)` (`0.1 * tol_nn` when `dynamic_refine == false`), each candidate term in `raw_T_terms[j]` and `raw_gamma_terms[j]` selects active half-bandwidths `bw_T` $\in \{-1, 1 \dots \text{max\_disp}\}$, `bw_4b1` $\in \{-1, 0 \dots \text{max\_disp}\}$, `bw_leaf` $\in \{-1, 1 \dots \text{max\_disp}\}$ (**never `0`**, preserving `[-1,+1]^3` neighbor polynomial cancellation on all real-leaf, internal, and virtual scaling cubes), and pure-wavelet `bw_int = select_bw_4b2_wav(...)` $\in \{-1, 0 \dots \text{max\_disp}\}$ screened purely against `max_d_int`.
   - **Per-Node Operator-Weighted Shell-1 (`sh == 1`) & Outer-Shell (`sh = 2..kMaxDispCap`) Halo Gating**: To prevent neighbor-nucleus $-Z/r \cdot \psi_{\text{tail}}$ cusps on multi-center molecules (`Vpsi` in `Apply BSH`) from inheriting global cusp-driven halo radii, `WindowedLevelRadii` gates halo emission per node and per coarse-leaf bound using per-shell threshold arrays `sh_{s,4b1,refine}_thresh[sh]` (with `1e300` above each level's `max_disp`):
     - `node_mT_and_l1`: checks `s_normf > sh_s_thresh[sh]` descending from `m_max_T` down to `2`, else requires both the Theorem-3.1 constant-subtracted bound $\lvert s_{000}\rvert\,\text{sh1\_T\_const\_op} + \|s_{\text{osc}}\|_F\,\text{sh1\_T\_osc\_op} > \tau_{T,1}$ ($\tau_{T,1} = \text{loc\_tol\_j}/28.28$) and the Manhattan distance `l1 = |dx|+|dy|+|dz| in {1,2,3}` face/edge/corner bound `s_normf * sh1_T_l1_op[l1] > sh1_T_tol`.
     - `node_m4b1` & `node_mRefine`: gate Pass 4b-1 `kHaloH1Gamma` (`d_normf > sh_4b1_thresh[sh]` / `sh1_4b1_thresh`) and Pass 4b-2 `kHaloH1Refine` (`min(s_normf * sh1_refine_s_op, |s000| * sh1_refine_const_op + ||s_osc||_F * sh1_refine_osc_op) + d_normf * sh1_refine_d_op > 0.02 * refine_tol_j`, keeping `m2 <= 1` whenever `max_refine_cand_bw() <= 2` for bit-for-bit identical `k >= 6` trees while expanding `m2` up to `max_refine_cand_bw()` gated by `sh_refine_thresh[sh]` when `k < 6`).
     - `h2_mT` & `h2_mLeaf`: gate secondary `kHaloH2Ghost` completion radii (`{-1, 1..max_disp}`) using `max_coarse_leaf_above` against `sh1_s_T_thresh`, `sh1_s_leaf_thresh`, and `sh_s_thresh[sh]`, cutting `water9` `Apply BSH` virtual halo boxes per MO by **`3.22x` (`17,560` $\rightarrow$ `5,457`)** with 100% MPI rank invariance.
4. **Fine-Driven Halo Discovery, Graded `coulop` Refinement & Lockstep Prolongation (`virt_cache`)**:
   - Real nodes emit neighbor candidates tagged with bitmask flags `kHaloH1T` (Stage 4(a) $\bm{T}^{j_0}$ + Theorem 3.1 subtraction), `kHaloH1Gamma` (Pass 4b-1 `ds_corr`), `kHaloH1Refine` / `kHaloH1RefineLeafUngraded` (Pass 4b-2 wavelet promotion), and `kHaloH2Ghost` (read-only stencil completion).
   - **Ungraded (`dj >= 2`) Leaf-Boundary Gating & High-Precision Operator Override (`ungraded_leaf_refine_only`)**: Each internal node records an 8-bit `internal_child_mask` indicating which of its 8 children at $j+1$ are themselves internal ($\Delta j \ge 2$ jump). `ungraded_leaf_refine_only` is set to `(eff_thresh >= 1e-6) && !((k < 8) && (plan.eps() <= 0.01 * eff_thresh))`: on `Exchange` and `BSH` (`plan.eps() ~ eff_thresh`), Pass 4b-2 leaf promotion probes run only across genuine ungraded ($\Delta j \ge 2$) coarse-to-fine jumps, whereas when a high-precision Coulomb operator (`coulop` with `plan.eps() = 0.001 * thresh = 1e-7`) acts on a loose-threshold density (`k = 6, eff_thresh = 1e-4`), full graded `sh == 1` leaf refinement remains enabled so long-range $1/r$ potentials maintain full accuracy.
   - **Serial (`world.size() == 1`)**: `build_serial` runs two flattened lock-free parallel passes (`H1` discovery + `near_internal_4b1/4b2` marking, followed by `H2_Ghost` completion) over `kHaloChunkNodes = 16`-node slices using 64-bit packed coordinates `(lx << 42) | (ly << 21) | lz` at $j \le 20$.
   - **Lockstep Distributed MPI (`world.size() > 1`, `build_distributed_lockstep`)**: Across an entire tile of $B \le 16$ orbitals simultaneously, a single `WindowedNSHaloExchange<T>(world, B)` instance tags every message with `std::uint16_t slot` $\in [0, B-1]$ and executes **1 coalesced `gop.max` + 3–4 `world.gop.fence()` collectives for the entire $B$-orbital batch**: (1) coalesced 6-stat `gop.max`; (2) optional parent-mask exchange (`1` fence when `ungraded_leaf_refine_only` is active; skipped otherwise); (3) route `H1` `(slot, Key<3>, flags)` candidates (`1` fence); (4) walk parent chains per slot and send deduplicated `KeyQueryMsg` batches (`1` fence); (5) reply with read-only real leaf `s_in` and real internal `ns_in` tensors (`1` fence).
   - **Single-Pass Top-Down Prolongation (`populate_prolonged_virtual_and_sources`)**: Inserts intermediate virtual parents bottom-up ($j = n_{\max} \dots 2$) and prolongs each virtual box once top-down ($j = 1 \dots n_{\max}$) via `general_fast_transform` using octant filters `h_oct_[child_octant][axis]`, merging sorted `owned_real` and virtual entries in $O(N)$ and eagerly freeing `prolong_levels[sj]` per level.

#### Stage 2 — Cross-Level Flattened Leaf Gauss–Christoffel Pass
All owned real leaves ($B \in \mathcal{L}$ with $\|s_B\|_F > 0$) across $j = 0 \dots n_{\max}$ are flattened into a single vector `gc_leaves` and processed via `parallel_for_chunks`:
$$\hat{s}_B \mathrel{+}= \sum_{q=1}^{Q_{\text{eff}}(n)} \widetilde{W}_{n,q}^{\text{scaled}}\, \bm{M}(\tilde{\gamma}_{n,q})^{\otimes 3} s_B, \qquad n = \text{level}(B),$$
using per-slot L1-resident $k^3$ scratch cubes (`fast_transform` + `aligned_axpy`, zero heap allocations per leaf).

#### Stage 3 — Root ($j = 0$) Constant Low-Tail & Ultra-Diffuse Pass
On the rank owning root key `(0, {0,0,0})`:
1. If $w_{\text{const}}^{\text{scaled}} \ne 0$ ($\mu = 0$), adds $w_{\text{const}}^{\text{scaled}} \, s_{\text{in}}(0,0,0)$ directly to the $(0,0,0)$ Legendre constant mode `root_rn.s_out(0,0,0)`.
2. Applies $W_p^{\text{scaled}} (\bm{T}^0_{p,00})^{\otimes 3} s_0$ via `apply_single_box_1d_kronecker_3d` (`fast_transform` + `aligned_axpy` using `root_T0_transposed`) for every ultra-diffuse term with $n_{\text{diff}}(p) < 0$.

#### Fused Per-Level Execution of Stages 4(a) & 4(b) (`LevelInputReleaseGuard`)
Stages 4(a) and 4(b) execute in a **single fused level loop** `for (int j = 0; j <= n_max_tree; ++j)` inside `WindowedOrbitalExecContext::execute_local_stages_2_to_4` (100% rank-local, zero MPI communication!) so that as soon as level $j$ finishes its scaling and wavelet sweeps, `LevelInputReleaseGuard` invokes `ws.release_stage4_inputs_for_level(j)`—immediately freeing `ld.sources`, `ld.source_packed_keys`, `rn.s_in`, `rn.ns_in`, and `vn.s_virt` at level $j$ *before* level $j+1$ allocates any `(2k)^3` output cubes.

#### Stage 4(a) — Base Scaling Injection $\bm{T}^{j_0}$, Fused Multi-Term Batching & Fused Theorem 3.1 Halo Subtraction
At $j = 0$, any non-empty `active_T_terms[0]` applies `mat_T(0)` on the root box via `apply_single_box_1d_kronecker_3d`. For each level $j \in [1, n_{\max}]$ with non-empty `active_T_terms[j]`:
1. **3-Tier Source-Norm Bucketing, Bandwidth Merging & Fused Term Batching**: Active scaling sources passing `s_normf * max_T_single_op > 0.01 * loc_tol_j / 27` are partitioned into up to 3 disjoint sorted norm buckets (`> 0.02 M`, `> 1e-4 M`, `<= 1e-4 M`) and merged via `merge_matching_norm_buckets` whenever active bandwidths agree. Within each spatial target brick (`1,024` boxes, `run_sumfact_target_tiled_3d`), active terms sharing the same `select_active_1d_slots` half-bandwidth `eff_bw` $\in [1, \text{max\_disp}]$ (`svd_fac_T = 0.08`, `min_active_bw = 1`) are grouped and executed together in **`execute_sumfact_batch_3d`** (`kMaxFusedTerms = 8`, `4 MiB` `buf_x + buf_xy` cap), sharing a single `SumFactGraph3D` traversal and accumulating all `n_sub` Z-contractions directly into `tgt_out_ptrs[ti]` in L1 cache.
2. **Fused Theorem 3.1 Boundary-Halo Commutation Subtraction**: All active base terms at level $j$ are subtracted in a **single parallel dispatch** over `h1t_virts` ($V \in \partial\mathcal{H}_j^{(1,T)}$, strictly outside source-norm buckets), reusing each virtual box's L1-resident `s_virt` cube across every active $(p, j)$ term:
   $$\Delta\hat{s}_{\text{corr}}[V] \mathrel{-}= \sum_{p \in \mathcal{A}_T(j)} W_p^{\text{scaled}}\, \bm{M}(\gamma_{p,j})^{\otimes 3} s_{\text{virt}}[V].$$

#### Stage 4(b) — Non-Standard Wavelet Decoupling $\bm{\Gamma}^j$, Exact `(s, 0) + (0, d)` Linearity Split & Dynamic Output Refinement
Executed inside the fused level loop only at levels $j \in [0, n_{\max}-1]$ where `ld.global_has_internal == true` and `active_gamma_terms[j]` is non-empty:
1. **Shared Pure-Wavelet Cubes (`shared_wav_cubes`) & Pass 4b-1 (`2k -> k`, `(0, d^j) -> \hat{s}^j`, Cancellation-Free)**:
   - Level-scoped pure wavelet cubes `shared_wav_cubes` (`make_pure_wavelet_cube`) are materialized once for level $j$'s screened internal wavelet sources (`d_normf * max(max_4b1_single_op, max_4b2_wav_single_op) > 0.01 * loc_tol_j / 27`) and shared across both Pass 4b-1 and Pass 4b-2 before being freed at the end of level $j$.
   - Self-box terms (`eff_bw == 0`) are fused across all active terms in a single parallel pass via **`execute_self_box_2k_to_k_batch_3d`**; neighbor terms (`eff_bw in [1, max_disp]`) run grouped by bandwidth (`512`-target bricks) via **`execute_sumfact_batch_3d`**.
2. **Constant-Subtracted Refinement Candidate Pre-Screening (`candidate_exceeds_tol`)**:
   - Separates Shell 1 (`[-1,+1]^3`, 27 boxes) from outer shells ($\text{sh} \in [2, m_{\text{cand}}]$) and exploits constant polynomial cancellation around $c_0 = s_{000}(U)$ (`|c0| * eta_const_sh1 + ub_sh1_sub`) whenever all 27 `sh <= 1` slots exist in `ld.sources`, while adding rigorous worst-case per-shell bounds (`missing_sh1_s_bound`, `missing_sh_s_bound[sh]`) whenever `h2_mLeaf` clamped Shell-1 or outer-shell `H2_Ghost` sources, rejecting $>90\%$ of smooth valence jump candidates with 100% MPI rank invariance before allocating `(2k)^3` output cubes. To keep `k >= 6` memory zero-delta, `candidate_exceeds_tol` retains a `3.9 KiB` (`4 × 125`) stack buffer `K_stack` whenever `m_cand <= 2` and allocates a transient `std::vector<double>` only for `m_cand > 2` (`k < 6`).
3. **Pass 4b-2 Exact Linearity Split (`(s_in, d_in) = (s_in, 0) + (0, d_in)` -> $\hat{d}^j$)**:
   - By exact linearity of $\bm{R}$, internal nodes' `(s_in, 0)` scaling blocks are merged directly into the `k -> 2k` (`R_k_to_2k`) leaf/virtual sum-factorization graph (`3.43x` cheaper than `2k -> 2k`, `min_active_bw = 1`, never `0`, preserving exact neighbor polynomial cancellation across all real and virtual scaling boxes), while pure wavelet details `(0, d_in)` (`shared_wav_cubes`) flow through `R` (`2k -> 2k`) screened purely by `d_normf` via `select_bw_4b2_wav` (`min_active_bw = 0`, `svd_fac_G = 0.08`): self-box wavelet terms (`eff_bw == 0`) execute fused via **`execute_self_box_2k_to_2k_batch_3d`**, and neighbor wavelet/scaling terms (`eff_bw in [1, max_disp]`) execute grouped by bandwidth inside `256`-target bricks via **`execute_sumfact_batch_3d`**.
   - `zero_s0_octant` clears `[0..k)^3` on `ns_out` / `ns_virt_out`, and any boundary real leaf (`near_internal_4b2`) or `kHaloH1Refine` virtual node with `wavelet_octants_normf > truncate_tol(eff_thresh, key) * eff_refine_fac` sets `promoted_leaf = true` / `promoted = true`.
4. **Exact Shared-Tree Linearity Mode (`dynamic_refine == false`)**:
   - Replaces data-dependent level norms with `1.0`, tightens `svd_fac` from `0.08` to `0.003`, disables norm bucketing/source screening/subtree pruning/per-node halo gating, and skips output tree promotion so $\mathcal{G}$ is an exact linear map to machine precision on shared octrees.

#### Stage 5 — Direct Single-Rank Synthesis or Lockstep Multi-Rank Assembly & Per-Function `truncate_mode` Preservation
1. **Stage 5a (`assemble_output_reconstructed_serial` / `assemble_output_nonstandard_lockstep`) & Output Metadata Fidelity**:
   - **Per-Function `truncate_mode` Preservation**: Every output and pre-pruned `FunctionFactory<T, 3>(world).empty()` allocation across `apply_pure_spiky_same_world`, `apply_windowed_ns_3d`, and `apply_windowed_batch_impl` explicitly propagates `.truncate_mode(f.get_impl()->get_truncate_mode())` alongside `.k(k)` and `.thresh(eff_thresh)`, ensuring callers that configure per-function `truncate_mode` overrides (independently of `FunctionDefaults<3>::get_truncate_mode()`) never experience silent truncation-mode resets on operator outputs.
   - **Direct Single-Rank Reconstructed Synthesis (`assemble_output_reconstructed_serial`)**: When `world.size() == 1` and `!any_promoted`, restricts non-zero halo deltas bottom-up (`restrict_all_virtual_unpromoted`), frees `owned_virt`, and runs top-down two-scale synthesis (`fast_transform(..., cdata_.hg)` / `prolong_step_3d`) directly into `result` (`TreeState::reconstructed`), falling back to `assemble_output_nonstandard_tree` + `result.reconstruct()` only when dynamic promotions occurred.
   - **Lockstep Multi-Rank Assembly (`assemble_output_nonstandard_lockstep`)**: Across all $B \le 16$ orbitals in a distributed tile simultaneously, executes **1 coalesced `gop.sum` + 1–2 `world.gop.fence()` collectives**: (1) `gop.sum(promo_counts)` across all $B$ orbitals; (2) bottom-up local virtual restriction + coalesced `CoarseLeafDeltaMsg` / `VirtualSubtreeItemMsg` transport (`1` fence); (3) deterministic `(leaf_key, sort_tag_key)` accumulation per slot + optional remote `OutputNodeInsertMsg` fence (**strictly skipped when no orbital in the tile had promotions**), leaving `result[b]` in `TreeState::nonstandard_after_apply` for asynchronous `result[b].reconstruct(false)`.
2. **Stage 5b (`restore_windowed_ns_input_3d`)**:
   - On `world.size() == 1`, non-destructive `reconstructed`/`compressed`/`nonstandard_with_leaves` inputs were never modified and require zero work; on `world.size() > 1`, slim pre-pruned compressed copies are cleared while non-compressed inputs restore their original `TreeState` asynchronously before the final tile fence.

---

## 4. High-Performance Kernel, Memory & Parallel Execution Optimizations

### 4.1 100% Tier-1 `mTxmq` (`libxsmm` JIT `s_dense_table`) Lowering & Fused Multi-Term Batching

Every 3D tensor contraction in Stages 1–5 maps to MADNESS optimized tensor kernels with zero scalar C++ tensor loops:

| Stage / Operation | Kernel Lowering |
| :--- | :--- |
| Stage 1b Prolongation & Stage 5a Restriction / Synthesis | `general_fast_transform` (3 cyclic `mTxmq` passes) + `aligned_axpy` |
| Pure-GC Fast Path, Stage 2 Leaf GC (`Q_eff <= Q`) & Fused Stage 4(a) `-M(gamma)` | `fast_transform` (3 cyclic `mTxmq` passes) + `aligned_axpy` (single pass over `h1t_virts`) |
| Stage 3 & 4(a) Root (`j = 0`) | `fast_transform` + `aligned_axpy` (`apply_single_box_1d_kronecker_3d`) |
| Stage 4(b) Fused Self-Box (`m_bw == 0`, `2k -> k` & `2k -> 2k`) | `execute_self_box_*_batch_3d`: 6-step Tier-1 `mTxmq` Tucker contraction `(2k)^3 -> r^3 -> d_out^3` using `U_by_rank[r]` (`ldb == r`), or `general_fast_transform`/`fast_transform` when dense is faster |
| Stage 4(a) & 4(b) Fused Spatial 3D Sweeps (`m_bw in [1, max_disp]`) | `execute_sumfact_batch_3d` (`<= 8` terms/sub-batch): Tier-1 `mTxmq` + L1 `fast_transpose` + direct L1 Z-accumulation |

Inside `execute_sumfact_batch_3d` and `execute_self_box_*_batch_3d` (`windowed_ns_sumfact.h`), three low-level properties drive middle-of-tree and deep-cusp throughput:
1. **Guaranteed Tier-1 `s_dense_table` Dispatch & Exact FLOP Break-Even**: MADNESS's `mTxmq(dimi, dimj, dimk, c, a, b)` dispatches to its pre-JIT'd `libxsmm` `s_dense_table` kernel when `dimi <= 400`, `dimj <= 24`, and `dimk <= 24`. In `apply_slot_edge_1d` (`make_slot_op_1d`), 1D SVD (`U_by_rank[r]` of contiguous `(d_in, r)` with `ldb == r`, plus `SVT`) is selected iff `r * (d_in + d_out) < d_in * d_out` (`r == 1`, eliding the transpose completely!) or `5 * r * (d_in + d_out) < 4 * d_in * d_out` (`r >= 2`, using L1-resident `fast_transpose`); similarly, self-box Tucker SVD is used iff `20 * flops_svd < 17 * flops_dense` (`2k -> k`) or `r < max(1, floor(0.65 * 2k))` (`2k -> 2k`).
2. **Multi-Term Bandwidth Fusion (`kMaxFusedTerms = 8`, `4 MiB` Pencil Cap)**: Active quadrature terms at a given level sharing the same active stencil half-bandwidth `eff_bw` (`2*eff_bw + 1` displacements per axis) traverse the **exact same** `SumFactGraph3D` (`x`, `xy`, `z` CSR tables). Sub-batching up to `8` terms (subject to `(need_x_1 + need_xy_1) * sizeof(T) * n_sub <= 4 MiB` so all intermediate pencils stay inside L3 cache) parallelizes Sweep 1 over `n_sub * num_x` and Sweep 2 over `n_sub * num_xy`, while Sweep 3 parallelizes over `num_active_tgt` (`z_grain = max(1, ceil(base_z_grain / n_sub))`) and loops `s = 0 .. n_sub - 1` inside each target box `ti`, accumulating directly into `tgt_out_ptrs[ti]` while keeping it pinned in L1 cache in exact deterministic term order.
3. **Z-Sweep Weight Folding (Zero-Delta Stack Fast Path)**: Scaling a 64B-aligned copy of each term's `2 * m_bw + 1` active Z-sweep 1D factors by `weight[t]` once per sub-batch eliminates per-term $(2k)^3 N_{\text{tgt}}$ temporary Z-buffer zeroing and `aligned_axpy(4096)` memory traffic. `execute_sumfact_3d` keeps a `5`-slot (`22.5 KiB`) stack buffer `z_stack_buf` for `m_bw <= 2` (routing `m_bw > 2` to `scratch.z_op_buf`), and `execute_sumfact_batch_3d` sizes `scratch.z_op_buf` dynamically by `sub_cap * (2 * m_bw + 1) * slot_stride` (`+0 B` on `k >= 6`).

### 4.2 Dual-Direction Pruned 3D Sweep Graphs, Target-Brick Tiling, 64-Bit Packed Keys & Bounded Scratch

- **64-Bit Packed Spatial Coordinates (`windowed_ns_halo.h`)**: At any fixed tree level $j \le 20$ ($0 \le l_x, l_y, l_z < 2^{20} < 2^{21}$), spatial coordinates are packed into a single `uint64_t` `(lx << 42) | (ly << 21) | lz` whose unsigned `<` order matches `windowed_key_less` 1:1 (with automatic fallback to full `Key<3>` at $j > 20$).
- **Dual-Direction Graph Pruning (`build_sumfact_graph_3d`)**: Selects forward candidate generation when $\lvert\mathcal{D}_{\text{src}}\rvert \le \lvert\mathcal{D}_{\text{tgt}}\rvert$ (with secondary Z-edge direction check `nxy0 <= num_tgt`) and backward generation otherwise.
- **L3-Resident Spatial Target-Brick Tiling (`run_sumfact_target_tiled_3d`)**: Partitions target sets into contiguous spatial bricks (`1,024` target boxes for `k -> k`, `512` for `2k -> k`, and `256` for `2k -> 2k` and `k -> 2k`), building one pruned `SumFactGraph3D` per `(brick, eff_bw)` pair and evaluating fused term sub-batches on that brick before advancing.
- **Pooled 64-Byte-Aligned Uninitialized `SumFactScratch3D` Workspaces (`UninitAlignedBuf<T>` + `SumFactScratchLease<T>`)**: Uses 64B-aligned uninitialized storage (`kMaxParallelChunks = 128` slots) lazily allocated per worker-thread slot `cid` (`WindowedThreadSlotRegistry`), frees prior buffers *before* larger reallocations, and pools up to `min(128, ThreadPool::size() + 2)` instances trimmed at `2 MiB` per `buf_x`/`buf_xy` buffer.

### 4.3 Native MADNESS Task-Model Over-Decomposition (`madness::Range` + `WorldTaskQueue` / `tbb_arena`)

1. **Worker-Thread Slot Registry, PaRSEC Non-Blocking Task Guard, Main-Thread `WorldObject` Invariant & Over-Decomposed `madness::Range` Dispatch (`windowed_ns_halo.h`, `windowed_ns_sumfact.h`, `parsec.h`, `parsec.cc`)**:
   - `WindowedThreadSlotRegistry` + `ScopedWorkerSlot` decouple per-thread scratch storage (`O(N_threads)` up to `128` slots, with automatic overflow-slot acquisition across reentrant `Future::get` / `ThreadPool::await` task execution) from task count.
   - All `Function`, `FunctionFactory`, and `WorldObject` creation and destruction occurs strictly on the **main thread** (leaving `world.h` and `worlddc.h` untouched vs. `origin/master`); concurrent outer worker tasks execute only pre-allocated, `WorldObject`-free prepared kernels (`apply_windowed_ns_3d_prepared<T>`).
   - Under `HAVE_PARSEC`, tasks must never block on `Future::get` (`dowork=true` violates PaRSEC's `ES[0]` assertion while `dowork=false` starves fixed execution-stream pools when nested tasks wait on queued child `ForEachTask`s). `ParsecRuntime::within_task()` (`parsec.h`/`parsec.cc`) + `can_spawn_and_wait_parsec()` ensure only the top-level main thread outside any active MADNESS/TTG/PaRSEC task spawns tasks and drives `Future::get(true)`, while calls from inside any task execute inline without blocking.
   - `parallel_for_chunks` decomposes `[0, n_items)` into `kOverdecompPerThread * (ThreadPool::size() + 1)` (`4x` over-decomposition) fine-grained `madness::Range<std::size_t>` blocks (bounded below by `min_grain`, with 3D sum-factorization sweeps using FLOP-calibrated `compute_sumfact_sweep_grain` $\in [1, 16]$ targeting $\ge 48\text{k}$ FLOPs/block). Blocks execute via `world.taskq.for_each` + coarse split-leader `(blk & 3) == 0` `thread_purge()` on Pthreads/PaRSEC and `ThreadPool::tbb_arena->execute` + `tbb::parallel_for(madness::Range)` on Intel TBB, dynamically load-balancing across heterogeneous big.LITTLE (P/E) cores and dynamically clocked CPUs.
2. **Two-Priority `TreeState`-Aware Outer Orbital/Pair Queueing & Multi-Rank Lockstep Tiling (`windowed_convolution.cc`, `windowed_ns_sumfact.h`)**:
   - **Single-Rank / Subworld (`world.size() == 1`, including `MacroTaskExchangeRow` `ntile = 10` & `ApplyTask` `nfunc = 4`)**: Vector batches sort inputs in LPT (`node_counts` descending) order and tile outer task submission (`windowed_for_each_outer_tasks_if_heavy`: normal-priority `world.taskq.add` at the back of `DQueue`, or `tbb_arena` `parallel_for`) according to `outer_batch_tile`: all `N` for `max_nodes < 1,024`, `min(N, ThreadPool::size() + 1)` for `< 8,192`, `min(N, 4)` for `< 16,384`, `min(N, 2)` for `< 32,768`, and `1` for `>= 32,768` (under `HAVE_PARSEC`, `N` when `max_nodes < 1,024` on the top-level main thread and `1` otherwise; overridable via `MADNESS_WINDOWED_BATCH_WORKERS`). Only genuinely heavy outer tasks (`>= 32` internal nodes in `TreeState::compressed` or `>= 256` nodes otherwise) increment `g_unfinished_outer_tasks`, so sparse multi-center exchange tiles (`water9`, `water20`) where only 1–3 pair products overlap immediately spread inner `hipri` `ForEachTask`s across all threads instead of waiting on empty/distant pair trees.
   - **Distributed MPI (`world.size() > 1`)**: Distinct-input batches execute in lockstep tiles of `get_multi_rank_batch_tile()` orbitals (`16` by default, configurable in `[1, 256]` via `MADNESS_WINDOWED_MPI_BATCH_TILE`) through `apply_windowed_ns_3d_batch_distributed`, coalescing Stage 1b (`4–5` collectives) and Stage 5a (`2–3` collectives) across all $B$ orbitals in the tile while dispatching rank-local Stages 2–4 across `windowed_for_each_outer_tasks` in LPT order whenever `max_local_real < 512` (e.g., distributed `HF Exchange` pair batches) and running sequentially with full `4x` inner `madness::Range` over-decomposition on larger local trees.

---

## 5. Verification Results (`test_windowed_convolution.cc`, `test_dirac.cc` & Legacy MRA Suites)

`test_windowed_convolution` implements an adversarial 4-Gate verification matrix (`120` checks in `--full` mode, `70` checks in `--small` `np = 1` CTest mode / `69` checks on `np >= 2`):

1. **Gate 1 — Commutation, 3D GC Spectral Norm, Tail Quadrature & Deep Keys (`15 / 15 PASS`)**:
   - Scale-locked stiffness drift $\max \lvert\gamma_{\text{ref}}(w_{\text{eff}}, m) - \gamma_{p,j}\rvert / \gamma_{\text{ref}} = \mathbf{6.28 \times 10^{-15}} \le 10^{-13}$.
   - Theorem 3.1 exact boundary-halo commutation ($k \in \{6, 8, 10, 12\}$, level jumps $\Delta j \in \{1, 5, 15\}$): 1D Frobenius error $\mathbf{7.33 \times 10^{-16}}$, 3D tensor relative error $\mathbf{1.97 \times 10^{-14}}$, 3D partition-of-unity round-trip $\mathbf{3.29 \times 10^{-16}}$.
   - 3D Gauss–Christoffel spectral 2-norm error up to $n = 30$: $\mathbf{1.87 \times 10^{-14}}$ (Coulomb) and $\mathbf{1.68 \times 10^{-18}}$ (BSH).
   - Pointwise radial kernel error ($\epsilon = 10^{-9}$, $r \in [10^{-8}, \sqrt{3}]$): $\mathbf{3.18 \times 10^{-11}}$ (Coulomb, $L = 1, 8$, zero outer-tail bump) and $\mathbf{2.31 \times 10^{-12}}$ (BSH, $\mu = 0.5, 2.0$).
   - `WindowedKeyHash` & `WorldContainer` collision-free up to **`Level = 35`** (`665` extreme/midplane keys).

2. **Gate 2 — Unbalanced 3D Coarse-to-Fine Interface Jumps (`42 / 42 PASS`)**:
   - Frozen coarse octants (`level = 5`) directly abutting fine subtrees (`level = 8, 11, 15`, $\Delta j = 3, 6, 10$) across faces, edges, and corners on $L = 1$ and $L = 8$: global $L_2$ error **`2.19e-10 – 6.28e-10`**, face/edge/corner pointwise error **`2.19e-10 – 1.20e-8`**, zero `erf` interface ringing.

3. **Gate 3 — 22–25 Level All-Electron Slater Cusps, Sparse Compressed Trees & Batched Linearity (`51 / 51 PASS`)**:

   | Case | Octree Depth | Output $V$ Nodes | Global Rel $L_2$ Error | Cusp $\lvert V(\bm{R}_A)-Z\rvert / Z$ | Hartree $\lvert E_H - \frac{5}{16}Z\rvert / (\frac{5}{16}Z)$ |
   | :--- | :---: | :---: | :---: | :---: | :---: |
   | `Z=20, k=8, L=4` | `23` | `12,681` | `2.34e-09` | `2.87e-09` | `8.09e-11` |
   | `Z=20, k=10, L=4` | `22` | `4,873` | `2.68e-09` | `2.55e-10` | `4.22e-11` |
   | `Z=50, k=8, L=4` | `25` | `25,769` | `2.59e-09` | `2.91e-09` | `1.17e-10` |
   | `Z=50, k=10, L=4` | `24` | `7,273` | `2.66e-09` | `2.56e-10` | `3.27e-11` |
   | `Z=50, k=10, L=1` | `23` | `6,601` | `3.62e-10` | `2.57e-10` | `5.81e-11` |

   - Sparse `vtransform(..., 1e-4)` `TreeState::compressed` BSH parity vs `TreeState::reconstructed`: **`0.00e+00 – 2.09e-15 <= 1e-13`** with input `TreeState::compressed` preserved unmutated.
   - Shared-tree `Function<double_complex, 3>` linearity and heterogeneous 6-element batched vector `apply` vs scalar `apply` (including multi-tile `MADNESS_WINDOWED_MPI_BATCH_TILE=2` on 4 MPI ranks): **`0.000000e+00 <= 1e-13`**.

4. **Gate 4 — Fast-Math + TBB/Pthreads/PaRSEC + Multi-Rank MPI Parity, Task-Nested Concurrency & Large-Cell `truncate_mode = 0` Multi-Electron Regression (`120 / 120 PASS` full, `70 / 70 PASS` small `np = 1`, `69 / 69 PASS` small `np = 2`)**:
   - Full 4-Gate suite (`--full`) under `-march=native -ffast-math` + Intel TBB / MADNESS Pthreads / PaRSEC: **`120 / 120 PASSED, 0 FAILED`** (`70 / 70` in `--small` on `np = 1` and `69 / 69` on `np = 2` across Pthreads, PaRSEC, and TBB), with up to **`5.97x` Coulomb** & `3.40x`–`3.99x` BSH speedups on `Z = 30` depth-22 cusp, identical 1-rank vs. multi-rank output node counts (`7,689` and `7,625`), cross-operator relative $L_2$ diffs (`2.43e-8` and `3.58e-7`), and `0` leaked `FunctionImpl` or `WorldObject` instances.
   - **Gate 4d (`MPQC L=100, truncate_mode=0` Multi-Electron Coulomb & Compressed-State Parity)**: Evaluates `SeparatedConvolution(..., OperatorInfo(0.0, 1e-5, 1e-5, OT_G12))` via the `enable_windowed_ns(true)` bridge on a 10-electron ($1s^2 2s^2 2p^6$) Gaussian-nucleus Neon density on $[-50, +50]^3$ ($L = 100$ Bohr, $k = 8$, `thresh = 1e-5`, `truncate_mode = 0`) assembled via sparse `TreeState::compressed` `gaxpy` + `truncate()`. Verifies on both `np = 1` and `np = 2` MPI ranks that `TreeState::compressed` is preserved unmutated, $\lvert E_J^{\text{win}} - E_J^{\text{ref}}\rvert = \mathbf{1.06 \times 10^{-7}\text{ Ha}} \le 5 \times 10^{-6}\text{ Ha}$, and relative $\lVert V(\rho_{\text{comp}}) - V(\rho_{\text{rec}})\rVert_2 / \lVert V(\rho_{\text{rec}})\rVert_2 = \mathbf{4.03 \times 10^{-15}} \le 10^{-12}$.
   - **Gate 4e (`Wide-Box L=200, Per-Function truncate_mode=0 Preservation & Dx(BSH(rhs)) Accuracy`)**: On $[-100, +100]^3$ (width $200$ Bohr, $k = 8$, `thresh = 1e-5`) with global `FunctionDefaults<3>::set_truncate_mode(1)` while input functions carry per-function `truncate_mode == 0`, verifies on both `np = 1` and `np = 2` MPI ranks that both scalar and batched `WindowedBSHOperatorPtr` outputs preserve `truncate_mode == 0` and that tightening intermediate BSH to `0.1 * thresh` prior to unbounded spatial differentiation `Dx` matches exact analytical $\partial_x u$ (`3.34e-5 <= 5e-5`).
   - **Gate 4f (`Task-Queue-Nested Concurrent Prepared Apply & Main-Thread Batched Outer-Task Path`)**: Keeps 100% of `Function` / `FunctionFactory` / `WorldObject` creation and destruction strictly on the main thread (pre-allocating `n_nested = 8` output `Function<double, 3>` objects and preparing `rhs_tm0` via `prepare_windowed_ns_input_3d`), then submits `8` concurrent `world.taskq.add` worker tasks invoking `apply_windowed_ns_3d_prepared<double>` (zero `WorldObject` registrations inside tasks; directly exercising `ParsecRuntime::within_task()`, `can_spawn_and_wait_parsec()`, `WindowedThreadSlotRegistry`, `SumFactScratchLease`, and `parallel_for_chunks`) and also exercises the production main-thread batched outer-task path (`madness::apply(world, wbsh_op, std::vector<Function<double, 3>>(n_nested, rhs_tm0), false)`), verifying deadlock-free, race-free execution across **all three** task backends (Pthreads Debug+Fast, Intel TBB, and PaRSEC: `65 / 65` consecutive stress runs, `0` SIGSEGV / `0` deadlocks) and bitwise-exact `0.000000e+00 <= 1e-13` parity against `u_single`.
   - **Relativistic `test_dirac` Suite (`14 / 14 PASS` on `x86_64` and `aarch64`)**: Covers symplectic quaternionic Kramers diagonalization, 4-fold $2p_{3/2}$ quartet alignment, `DFKramers.RealKainWeightsGuardNoiseFloorStagnation` (real-weight KAIN conditioning and noise-floor history reset), and `DFNuclearFunctors.OriginSafeAndCellWidthScaleAware` (origin $r = 0$ finite evaluation and cell-width-scaled `special_level` across $W = 60\text{--}400$ Bohr).

---

## 6. Performance & Timing Results

All production benchmarks below were built with:
```bash
cmake -GNinja \
  -DMADNESS_TARGET_ARCH=native \
  -DMADNESS_RELAXED_MATH=fast \
  -DMADNESS_TASK_BACKEND=TBB \
  -DENABLE_TCMALLOC_MINIMAL=OFF \
  -DENABLE_GPERFTOOLS=OFF
```
and executed sequentially with **`mimalloc v3.5.3`** (`LD_PRELOAD=libmimalloc.so.3.5`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, Intel MKL `HAVE_MTXMQ`, `--dft="restart=none; save=false"`, `aobasis=3-21g` on `sr`).

### 6.1 `madqc` All-Electron Hartree–Fock 11-Structure Benchmark Suite (`1` MPI $\times$ `11` Threads, `mimalloc v3.5.3`)

- **Before**: `MADNESS_WINDOWED_NS=0` (legacy `SeparatedConvolution`)
- **After**: `MADNESS_WINDOWED_NS=1` (`WindowedSeparatedConvolution` for Coulomb, HF exchange, and BSH)
- Default `madqc --wf=scf` two-stage protocol: **`1e-4` (`k = 6`)** followed by **`1e-6` (`k = 8`)**, spanning single atoms ($Z = 10\text{--}38$), organic molecules (`c2h4`), and 3D water clusters $(\text{H}_2\text{O})_n$ up to **`water20`** ($60$ atoms, $100$ MOs, $L = 120.56$ Bohr).

#### End-to-End Summary (`11` Structures: `1.19x` Cumulative Speedup, `11 / 11` Fewer MO Boxes, `11 / 11` Lower Peak RSS)

| Structure | $N_{\text{MO}}$ | $E_{\text{tot}}$ Before (Ha) | $E_{\text{tot}}$ After (Ha) | $\lvert\Delta E\rvert$ (Ha) | Iters (`1e-4`+`1e-6`) Bef $\rightarrow$ Aft | Total Wall Bef (s) | Total Wall Aft (s) | Speedup | Final MO Boxes (`1e-6`) Bef $\rightarrow$ Aft | MO Box Change | Peak RSS Bef $\rightarrow$ Aft (MB) | RSS Change |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`water`** | 5 | -76.06793430 | -76.06793479 | `4.88e-7` | `8+2` $\rightarrow$ `8+2` | 25.8 | **15.0** | **1.72x** | 5,784 $\rightarrow$ **4,632** | **-19.9%** | 1,430 $\rightarrow$ **1,183** | **-17.3%** |
| **`water2`** | 10 | -152.14150118 | -152.14150246 | `1.28e-6` | `8+2` $\rightarrow$ `8+2` | 62.7 | **45.2** | **1.39x** | 14,008 $\rightarrow$ **11,752** | **-16.1%** | 2,336 $\rightarrow$ **1,869** | **-20.0%** |
| **`water5`** | 25 | -380.38040855 | -380.38041462 | `6.07e-6` | `8+2` $\rightarrow$ `8+2` | 233.5 | **206.2** | **1.13x** | 44,496 $\rightarrow$ **37,488** | **-15.7%** | 5,484 $\rightarrow$ **5,045** | **-8.0%** |
| **`water9`** | 45 | -684.69877329 | -684.69877629 | `3.00e-6` | `8+3` $\rightarrow$ `8+3` | 785.4 | **717.5** | **1.09x** | 86,384 $\rightarrow$ **82,384** | **-4.6%** | 11,779 $\rightarrow$ **11,037** | **-6.3%** |
| **`water20`** | 100 | -1521.28176475 | -1521.28177241 | `7.66e-6` | `10+3` $\rightarrow$ `10+3` | 2,981.7 | 3,076.4 | 0.97x\* | 242,432 $\rightarrow$ **234,136** | **-3.4%** | 28,148 $\rightarrow$ **26,336** | **-6.4%** |
| **`c2h4`** | 8 | -78.06952528 | -78.06952574 | `4.62e-7` | `8+2` $\rightarrow$ `8+2` | 50.6 | **34.4** | **1.47x** | 11,328 $\rightarrow$ **10,368** | **-8.5%** | 2,028 $\rightarrow$ **1,719** | **-15.2%** |
| **`ne`** | 5 | -128.54700003 | -128.54700036 | `3.33e-7` | `6+2` $\rightarrow$ `6+2` | 23.2 | **10.4** | **2.23x** | 4,328 $\rightarrow$ **3,688** | **-14.8%** | 1,337 $\rightarrow$ **1,007** | **-24.7%** |
| **`mg`** | 6 | -199.61453509 | -199.61453631 | `1.21e-6` | `5+2` $\rightarrow$ `5+2` | 29.3 | **13.4** | **2.19x** | 6,328 $\rightarrow$ **4,656** | **-26.4%** | 1,514 $\rightarrow$ **1,096** | **-27.6%** |
| **`ar`** | 9 | -526.81740404 | -526.81740803 | `3.99e-6` | `6+2` $\rightarrow$ `6+2` | 67.4 | **27.8** | **2.42x** | 12,664 $\rightarrow$ **7,880** | **-37.8%** | 2,093 $\rightarrow$ **1,372** | **-34.5%** |
| **`ca`** | 10 | -676.75807488 | -676.75807986 | `4.99e-6` | `5+3` $\rightarrow$ `5+2` | 109.0 | **31.0** | **3.52x** | 17,992 $\rightarrow$ **8,992** | **-50.0%** | 2,971 $\rightarrow$ **1,487** | **-50.0%** |
| **`sr`** | 19 | -3131.54555056 | -3131.54557463 | `2.41e-5` | `12+5` $\rightarrow$ `10+3` | 810.8 | **188.2** | **4.31x** | 42,600 $\rightarrow$ **21,400** | **-49.8%** | 6,763 $\rightarrow$ **3,048** | **-54.9%** |
| **TOTAL** | **242** | — | — | — | — | **5,179.4** | **4,365.5** | **1.19x** | 488,344 $\rightarrow$ **427,376** | **-12.5%** | — | **11 / 11 Lower** |

*\*On `water20` ($100$ MOs), flooring operator `gamma_spiky = 270.0` at $k = 6$ + $H^1$-safe union-skeleton pruning + graded `coulop` refinement eliminated the `25`-iteration KAIN residual stall (`4,800.8 s` $\rightarrow$ **`3,076.4 s`**, `1.56x` faster), converging cleanly in `10+3` iterations while outperforming Legacy in the production `1e-6, k = 8` protocol (`1,821.4 s` $\rightarrow$ **`1,661.5 s`**, `1.10x` faster) and saving **`-1.81 GB` (`-6.4%`) Peak RSS**.*

#### Protocol 1 Breakdown (`thresh = 1e-4, k = 6`)

| Structure | Iters Bef $\rightarrow$ Aft | Proto Span Bef $\rightarrow$ Aft (s) | Coulomb Bef $\rightarrow$ Aft (s) | HF Exchange Bef $\rightarrow$ Aft (s) | Apply BSH Bef $\rightarrow$ Aft (s) | MO Leaf Boxes Bef $\rightarrow$ Aft |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`water`** | `8` $\rightarrow$ `8` | 13.10 $\rightarrow$ **9.40** (**1.39x**) | 0.76 $\rightarrow$ **0.47** | 8.24 $\rightarrow$ **4.57** (**1.80x**) | 1.92 $\rightarrow$ 2.29 | 3,240 $\rightarrow$ 3,240 |
| **`water2`** | `8` $\rightarrow$ `8` | 29.80 $\rightarrow$ **27.40** (**1.09x**) | 1.15 $\rightarrow$ **0.85** | 20.09 $\rightarrow$ **16.48** (**1.22x**) | 4.19 $\rightarrow$ 5.82 | 6,696 $\rightarrow$ **6,664** |
| **`water5`** | `8` $\rightarrow$ `8` | 104.70 $\rightarrow$ 116.60 (0.90x) | 2.24 $\rightarrow$ **2.05** | 75.76 $\rightarrow$ 78.97 (0.96x) | 12.60 $\rightarrow$ 21.77 | 18,144 $\rightarrow$ **18,104** |
| **`water9`** | `8` $\rightarrow$ `8` | 258.50 $\rightarrow$ 309.10 (0.84x) | 3.67 $\rightarrow$ **3.57** | 196.86 $\rightarrow$ 221.31 (0.89x) | 25.07 $\rightarrow$ 52.08 | 34,472 $\rightarrow$ **34,424** |
| **`water20`** | `10` $\rightarrow$ `10` | 1,118.10 $\rightarrow$ 1,371.80 (0.82x) | 9.38 $\rightarrow$ 9.94 | 890.43 $\rightarrow$ 1,022.05 (0.87x) | 80.70 $\rightarrow$ 202.55 | 80,320 $\rightarrow$ **80,272** |
| **`c2h4`** | `8` $\rightarrow$ `8` | 24.40 $\rightarrow$ **20.40** (**1.20x**) | 1.08 $\rightarrow$ **0.78** | 16.34 $\rightarrow$ **11.49** (**1.42x**) | 3.22 $\rightarrow$ 4.41 | 5,760 $\rightarrow$ **5,696** |
| **`ne`** | `6` $\rightarrow$ `6` | 10.80 $\rightarrow$ **6.00** (**1.80x**) | 0.68 $\rightarrow$ **0.29** | 7.13 $\rightarrow$ **3.03** (**2.35x**) | 1.53 $\rightarrow$ **1.28** | 3,048 $\rightarrow$ 3,048 |
| **`mg`** | `5` $\rightarrow$ `5` | 11.60 $\rightarrow$ **7.30** (**1.59x**) | 0.52 $\rightarrow$ **0.25** | 8.03 $\rightarrow$ **4.03** (**1.99x**) | 1.42 $\rightarrow$ **1.39** | 3,888 $\rightarrow$ 3,888 |
| **`ar`** | `6` $\rightarrow$ `6` | 28.70 $\rightarrow$ **16.20** (**1.77x**) | 0.74 $\rightarrow$ **0.30** | 22.45 $\rightarrow$ **10.70** (**2.10x**) | 3.05 $\rightarrow$ **2.68** | 6,024 $\rightarrow$ 6,024 |
| **`ca`** | `5` $\rightarrow$ `5` | 28.40 $\rightarrow$ **16.60** (**1.71x**) | 0.60 $\rightarrow$ **0.30** | 22.36 $\rightarrow$ **11.12** (**2.01x**) | 2.88 $\rightarrow$ **2.52** | 6,736 $\rightarrow$ 6,736 |
| **`sr`** | `12` $\rightarrow$ `10` | 238.00 $\rightarrow$ **110.30** (**2.16x**) | 2.12 $\rightarrow$ **0.90** | 204.82 $\rightarrow$ **87.86** (**2.33x**) | 20.57 $\rightarrow$ **12.94** | 13,720 $\rightarrow$ 13,720 |

#### Protocol 2 Breakdown (`thresh = 1e-6, k = 8`: `11 / 11` Faster, `1.10x` – `7.67x`)

| Structure | Iters Bef $\rightarrow$ Aft | Proto Span Bef $\rightarrow$ Aft (s) | Proto Speedup | Coulomb Bef $\rightarrow$ Aft (s) | HF Exchange Bef $\rightarrow$ Aft (s) | Apply BSH Bef $\rightarrow$ Aft (s) | MO Leaf Boxes Bef $\rightarrow$ Aft |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`water`** | `2` $\rightarrow$ `2` | 11.39 $\rightarrow$ **4.51** | **2.53x** | 0.86 $\rightarrow$ **0.23** (**3.74x**) | 7.66 $\rightarrow$ **2.54** (**3.02x**) | 1.93 $\rightarrow$ **0.89** (**2.17x**) | 5,784 $\rightarrow$ **4,632** (-19.9%) |
| **`water2`** | `2` $\rightarrow$ `2` | 30.74 $\rightarrow$ **15.92** | **1.93x** | 1.41 $\rightarrow$ **0.51** (**2.76x**) | 22.60 $\rightarrow$ **10.77** (**2.10x**) | 4.32 $\rightarrow$ **2.48** (**1.74x**) | 14,008 $\rightarrow$ **11,752** (-16.1%) |
| **`water5`** | `2` $\rightarrow$ `2` | 123.34 $\rightarrow$ **84.55** | **1.46x** | 3.36 $\rightarrow$ **1.48** (**2.27x**) | 97.49 $\rightarrow$ **64.31** (**1.52x**) | 13.46 $\rightarrow$ **10.34** (**1.30x**) | 44,496 $\rightarrow$ **37,488** (-15.7%) |
| **`water9`** | `3` $\rightarrow$ `3` | 515.23 $\rightarrow$ **397.79** | **1.30x** | 9.08 $\rightarrow$ **4.52** (**2.01x**) | 407.27 $\rightarrow$ **308.01** (**1.32x**) | 69.12 $\rightarrow$ **57.38** (**1.20x**) | 86,384 $\rightarrow$ **82,384** (-4.6%) |
| **`water20`** | `3` $\rightarrow$ `3` | 1,821.38 $\rightarrow$ **1,661.45** | **1.10x** | 18.31 $\rightarrow$ **10.13** (**1.81x**) | 1,501.19 $\rightarrow$ **1,333.68** (**1.13x**) | 176.77 $\rightarrow$ 194.90 (0.91x) | 242,432 $\rightarrow$ **234,136** (-3.4%) |
| **`c2h4`** | `2` $\rightarrow$ `2` | 24.05 $\rightarrow$ **12.20** | **1.97x** | 1.16 $\rightarrow$ **0.39** (**2.97x**) | 17.51 $\rightarrow$ **7.97** (**2.20x**) | 3.49 $\rightarrow$ **1.97** (**1.77x**) | 11,328 $\rightarrow$ **10,368** (-8.5%) |
| **`ne`** | `2` $\rightarrow$ `2` | 11.14 $\rightarrow$ **3.22** | **3.46x** | 0.80 $\rightarrow$ **0.12** (**6.67x**) | 7.75 $\rightarrow$ **1.85** (**4.19x**) | 1.90 $\rightarrow$ **0.60** (**3.17x**) | 4,328 $\rightarrow$ **3,688** (-14.8%) |
| **`mg`** | `2` $\rightarrow$ `2` | 16.13 $\rightarrow$ **4.63** | **3.48x** | 0.91 $\rightarrow$ **0.14** (**6.50x**) | 11.82 $\rightarrow$ **2.88** (**4.10x**) | 2.48 $\rightarrow$ **0.81** (**3.06x**) | 6,328 $\rightarrow$ **4,656** (-26.4%) |
| **`ar`** | `2` $\rightarrow$ `2` | 36.70 $\rightarrow$ **9.93** | **3.70x** | 1.41 $\rightarrow$ **0.21** (**6.71x**) | 29.75 $\rightarrow$ **7.26** (**4.10x**) | 3.94 $\rightarrow$ **1.26** (**3.13x**) | 12,664 $\rightarrow$ **7,880** (-37.8%) |
| **`ca`** | `3` $\rightarrow$ `2` | 78.30 $\rightarrow$ **12.33** | **6.35x** | 2.74 $\rightarrow$ **0.25** (**10.96x**) | 61.74 $\rightarrow$ **9.16** (**6.74x**) | 10.75 $\rightarrow$ **1.51** (**7.12x**) | 17,992 $\rightarrow$ **8,992** (-50.0%) |
| **`sr`** | `5` $\rightarrow$ `3` | 568.60 $\rightarrow$ **74.10** | **7.67x** | 9.02 $\rightarrow$ **0.51** (**17.69x**) | 466.92 $\rightarrow$ **62.71** (**7.45x**) | 78.97 $\rightarrow$ **6.43** (**12.28x**) | 42,600 $\rightarrow$ **21,400** (-49.8%) |

#### Hybrid Multi-Rank Lockstep MPI + Threads (`4` MPI Processes $\times$ `MAD_NUM_THREADS=2`, `mimalloc v3.5.3`)

| Structure ($N_{\text{MO}}$) | Total Wall Bef $\rightarrow$ Aft (s) | Speedup | `1e-4` Span (Coul / K / BSH) Aft (s) | `1e-6` Span Bef $\rightarrow$ Aft (s) | `1e-6` Speedup (`BSH` Speedup) | Final MO Boxes 4-Rank (1-Rank) | Max Rank RSS Bef $\rightarrow$ Aft (MB) | Converged $E_{\text{tot}}$ Aft (Ha) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`water2`** (10) | 165.9 $\rightarrow$ **103.2** | **1.61x** | 52.40 (`1.75` / `21.90` / `13.13`) | 74.58 $\rightarrow$ **31.32** | **2.38x** (**2.06x**) | **11,752** (11,752) | 1,404.0 $\rightarrow$ 1,570.5\* | `-152.14150246` |
| **`c2h4`** (8) | 106.6 $\rightarrow$ **68.2** | **1.56x** | 33.10 (`1.33` / `13.67` / `8.15`) | 46.47 $\rightarrow$ **22.70** | **2.05x** (**2.06x**) | **10,368** (10,368) | 1,270.9 $\rightarrow$ **1,260.3** | `-78.06952574` |
| **`water5`** (25) | 512.6 $\rightarrow$ **387.4** | **1.32x** | 189.40 (`3.97` / `92.88` / `42.86`) | 262.63 $\rightarrow$ **151.00** | **1.74x** (**1.56x**) | **37,488** (37,488) | 2,454.6 $\rightarrow$ 2,943.3\* | `-380.38041462` |

*\*With default `MADNESS_WINDOWED_MPI_BATCH_TILE=16`, up to `16` orbitals share lockstep MPI halo/restriction barriers simultaneously (`16 + 9` tiles on `water5`), trading `~165–488 MB/rank` of transient batch workspace (`41.7%` below 1-rank `water5`'s `5,045 MB`) for `~20x` fewer global MPI fences and exact 1-rank vs. 4-rank leaf-box and `< 0.01` $\mu E_h$ energy invariance (tunable via `MADNESS_WINDOWED_MPI_BATCH_TILE`).*

#### 2-Node DGX ARMv9.2 big.LITTLE Cluster (`4` MPI $\times$ `8` Pthreads Across `2` $\times$ 20-Core Cortex-X925/A725 Nodes, `256 GB` RAM, `12` Structures Up to `water47`)

Executed across `dgx2` + `dgx` (`2` MPI ranks/node $\times$ `MAD_NUM_THREADS=8`, `--bind-to none`, GCC 13.3 `-mcpu=native -ffast-math`, `ARMPL`, `libxsmm` aarch64 JIT, system `glibc malloc`):

| Structure ($N_{\text{MO}}$) | Wall Bef $\rightarrow$ Aft (s) | End-to-End Speedup | `1e-6` Span Bef $\rightarrow$ Aft (s) | **`1e-6` Speedup** | `1e-6` `K` / `BSH` Aft (Bef) (s) | Final MO Boxes Bef $\rightarrow$ Aft | Max Host RSS Bef $\rightarrow$ Aft (MB) | $\Delta E$ ($\mu E_h$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`water`** (5) | 17.3 $\rightarrow$ **14.6** | **1.18x** | 5.50 $\rightarrow$ **3.50** | **1.57x** | **1.29** (2.21) / **0.68** (1.53) | 5,784 $\rightarrow$ **4,632** (-19.9%) | 1,937 $\rightarrow$ **1,773** | `-0.49` |
| **`water2`** (10) | 29.0 $\rightarrow$ **26.4** | **1.10x** | 10.10 $\rightarrow$ **7.50** | **1.35x** | **3.33** (5.18) / **1.33** (1.37) | 14,008 $\rightarrow$ **11,752** (-16.1%) | 2,632 $\rightarrow$ 2,766 | `-1.29` |
| **`water5`** (25) | 88.2 $\rightarrow$ 89.5 | 0.99x | 34.80 $\rightarrow$ **30.40** | **1.14x** | **20.19** (23.37) / 3.45 (3.23) | 44,496 $\rightarrow$ **37,496** (-15.7%) | 4,907 $\rightarrow$ **4,824** | `-6.13` |
| **`water9`** (45) | 258.4 $\rightarrow$ 260.0 | 0.99x | 135.20 $\rightarrow$ **123.90** | **1.09x** | **93.80** (99.70) / **14.22** (18.20) | 86,384 $\rightarrow$ **82,360** (-4.7%) | 9,262 $\rightarrow$ 9,597 | `-3.01` |
| **`water20`** (100) | 1,054.1 $\rightarrow$ 1,118.8 | 0.94x | 531.60 $\rightarrow$ **510.60** | **1.04x** | **418.22** (427.11) / **43.75** (51.67) | 242,184 $\rightarrow$ **234,104** (-3.3%) | 23,800 $\rightarrow$ **21,788** | `-7.79` |
| **`water47`** (235) | 5,456.6 $\rightarrow$ 5,869.9 | 0.93x | 2,209.70 $\rightarrow$ 2,261.80 | 0.98x | 1,939.64 (1,876.53) / 146.25 (144.78) | 654,912 $\rightarrow$ **634,960** (-3.0%) | 65,899 $\rightarrow$ **60,646** | `-19.98` |
| **`c2h4`** (8) | 22.0 $\rightarrow$ **20.1** | **1.09x** | 7.90 $\rightarrow$ **5.70** | **1.39x** | **2.80** (4.14) / **0.89** (1.44) | 11,328 $\rightarrow$ **10,368** (-8.5%) | 2,446 $\rightarrow$ 2,486 | `-0.46` |
| **`ne`** (5) | 13.3 $\rightarrow$ **10.2** | **1.30x** | 5.10 $\rightarrow$ **2.80** | **1.82x** | **1.14** (2.20) / **0.53** (1.22) | 4,152 $\rightarrow$ **3,688** (-11.2%) | 1,800 $\rightarrow$ **1,439** | `-0.29` |
| **`mg`** (6) | 14.4 $\rightarrow$ **11.0** | **1.31x** | 6.20 $\rightarrow$ **3.40** | **1.82x** | **1.45** (3.29) / **0.54** (1.10) | 6,672 $\rightarrow$ **4,656** (-30.2%) | 2,076 $\rightarrow$ **1,625** | `-1.34` |
| **`ar`** (9) | 26.5 $\rightarrow$ **16.9** | **1.57x** | 11.80 $\rightarrow$ **5.60** | **2.11x** | **2.89** (7.34) / **0.91** (1.63) | 12,992 $\rightarrow$ **7,752** (-40.3%) | 3,033 $\rightarrow$ **2,109** | `-4.39` |
| **`ca`** (10) | 34.6 $\rightarrow$ **17.4** | **1.99x** | 20.60 $\rightarrow$ **6.20** | **3.32x** | **3.42** (13.05) / **0.75** (3.54) | 15,768 $\rightarrow$ **9,048** (-42.6%) | 3,720 $\rightarrow$ **2,099** | `-3.58` |
| **`sr`** (19) | 228.6 $\rightarrow$ **80.4** | **2.84x** | 128.50 $\rightarrow$ **29.10** | **4.42x** | **21.54** (93.25) / **2.73** (21.68) | 42,296 $\rightarrow$ **21,424** (-49.3%) | 7,076 $\rightarrow$ **3,354** | `-22.13` |
| **CUMULATIVE** | 7,243.0 $\rightarrow$ 7,535.2 | 0.96x | **3,107.0 $\rightarrow$ 2,990.5** | **1.04x** | — | 1,140,976 $\rightarrow$ **1,062,240** (**-6.9%**) | 245.3 $\rightarrow$ **220.1 GB** (**-10.3%**) | — |

#### Hybrid GGA `B3LYP` Benchmark Suite (`--dft="xc b3lyp"`, `4` MPI $\times$ `8` Pthreads on 2-Node DGX ARM Cluster, `11` Structures Up to `water20`)

Because hybrid GGA `B3LYP` (`0.20` exact HF exchange + `Libxc` GGA density-gradient differentiation $\nabla\rho$, $\nabla\cdot(v_\sigma\nabla\rho)$) differentiates orbital densities spatially inside `XCOperator`, Legacy's coarse-to-fine Gibbs (`erf`) interface oscillations get amplified in `DFT potential` and `V*psi`. Eliminating Gibbs oscillations via Windowed NS accelerates **both** the integral operators (`Coulomb`, `HF Exchange`, `Apply BSH`) **and** the untouched GGA `DFT potential` pass (`11 / 11` faster at `1e-6`, `1.29x` faster even at `1e-4` on `water20`) while saving `-5.52 GB` / host (`-14.0%`) Peak RSS on `water20`:

| Structure ($N_{\text{MO}}$) | Iters Bef $\rightarrow$ Aft | Wall Bef $\rightarrow$ Aft (s) | **Speedup** | `1e-6` Span Bef $\rightarrow$ Aft (s) | **`1e-6` Speedup** | `1e-6` `K` / **`DFT pot`** / `BSH` Aft (Bef) (s) | Final MO Boxes Bef $\rightarrow$ Aft | Max Host RSS Bef $\rightarrow$ Aft (MB) | $\Delta E$ ($\mu E_h$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`water`** (5) | `8+2` $\rightarrow$ `8+2` | 26.5 $\rightarrow$ **17.9** | **1.48x** | 7.50 $\rightarrow$ **4.70** | **1.60x** | **1.40** (2.39) / **0.58** (0.62) / **1.08** (2.33) | 5,576 $\rightarrow$ **4,760** (-14.6%) | 2,143 $\rightarrow$ **2,111** | `-0.16` |
| **`water2`** (10) | `9+2` $\rightarrow$ `9+2` | 37.0 $\rightarrow$ **33.6** | **1.10x** | 12.70 $\rightarrow$ **9.20** | **1.38x** | **3.46** (5.86) / **0.92** (1.04) / **1.79** (2.24) | 13,832 $\rightarrow$ **12,240** (-11.5%) | 3,026 $\rightarrow$ 3,627 | `-0.62` |
| **`water5`** (25) | `8+3` $\rightarrow$ `8+3` | 129.7 $\rightarrow$ **126.0** | **1.03x** | 63.60 $\rightarrow$ **58.40** | **1.09x** | **35.88** (37.97) / **2.69** (3.09) / **8.52** (10.26) | 42,696 $\rightarrow$ **41,016** (-3.9%) | 7,868 $\rightarrow$ **6,944** (-11.7%) | `-0.79` |
| **`water9`** (45) | `9+3` $\rightarrow$ `9+3` | 311.2 $\rightarrow$ 325.9 | 0.95x | 158.80 $\rightarrow$ **146.20** | **1.09x** | **105.00** (108.91) / **4.01** (4.74) / **16.95** (23.20) | 93,352 $\rightarrow$ **90,872** (-2.7%) | 13,579 $\rightarrow$ **12,138** (-10.6%) | `-1.43` |
| **`water20`** (100) | `10+3` $\rightarrow$ `10+3` | 1,249.6 $\rightarrow$ 1,323.7 | 0.94x | 647.70 $\rightarrow$ **636.70** | **1.02x** | 488.87 (482.53) / **9.75** (11.19)\* / **62.79** (71.65) | 278,464 $\rightarrow$ **273,680** (-1.7%) | 39,407 $\rightarrow$ **33,887** (**-14.0%**) | `-5.08` |
| **`c2h4`** (8) | `8+2` $\rightarrow$ `8+2` | 26.8 $\rightarrow$ **24.2** | **1.11x** | 9.70 $\rightarrow$ **7.30** | **1.33x** | **2.82** (4.19) / **0.67** (0.80) / **1.62** (2.06) | 11,648 $\rightarrow$ **10,944** (-6.0%) | 2,909 $\rightarrow$ 3,563 | `-0.44` |
| **`ne`** (5) | `7+2` $\rightarrow$ `7+2` | 17.0 $\rightarrow$ **12.7** | **1.34x** | 6.00 $\rightarrow$ **3.50** | **1.71x** | **1.00** (2.27) / **0.42** (0.52) / **0.90** (1.67) | 4,264 $\rightarrow$ **3,688** (-13.5%) | 1,986 $\rightarrow$ **1,799** (-9.4%) | `-0.32` |
| **`mg`** (6) | `6+2` $\rightarrow$ `6+2` | 18.3 $\rightarrow$ **14.2** | **1.29x** | 7.40 $\rightarrow$ **4.40** | **1.68x** | **1.54** (3.30) / **0.47** (0.62) / **0.97** (1.50) | 6,928 $\rightarrow$ **5,040** (-27.3%) | 2,197 $\rightarrow$ **1,971** (-10.3%) | `-1.06` |
| **`ar`** (9) | `7+2` $\rightarrow$ `7+2` | 32.3 $\rightarrow$ **22.2** | **1.45x** | 14.00 $\rightarrow$ **7.00** | **2.00x** | **3.00** (7.55) / **0.63** (0.91) / **1.26** (2.29) | 15,512 $\rightarrow$ **8,120** (-47.7%) | 3,290 $\rightarrow$ **2,682** (-18.5%) | `-5.80` |
| **`ca`** (10) | `6+3` $\rightarrow$ `6+2` | 44.6 $\rightarrow$ **21.8** | **2.05x** | 26.80 $\rightarrow$ **7.40** | **3.62x** | **3.45** (13.05) / **0.67** (1.40) / **1.06** (7.87) | 10,336 $\rightarrow$ **9,600** (-7.1%) | 5,327 $\rightarrow$ **2,408** (-54.8%) | `+0.57` |
| **`sr`** (19) | `13+5` $\rightarrow$ `9+3` | 232.9 $\rightarrow$ **87.4** | **2.66x** | 141.20 $\rightarrow$ **32.00** | **4.41x** | **21.88** (89.62) / **1.37** (4.07) / **3.81** (33.37) | 33,288 $\rightarrow$ **22,032** (-33.8%) | 9,408 $\rightarrow$ **3,851** (-59.1%) | `-9.86` |
| **CUMULATIVE** | — | **2,125.9 $\rightarrow$ 2,009.6** | **1.06x** | **1,095.4 $\rightarrow$ 916.8** | **1.19x** | **668.3** (757.6) / **22.18** (29.00) / **100.75** (158.44) | 515,896 $\rightarrow$ **481,992** (**-6.6%**) | 168.0 $\rightarrow$ **139.8 GB** (**-16.8%**) | — |

*\*On `water20` at `1e-4 (k = 6)`, `DFT potential` also drops `24.36 s` $\rightarrow$ **`18.94 s` (`1.29x` faster)** (`55.59 s` $\rightarrow$ **`48.29 s`, `1.15x` faster** cumulative across all 11 structures).*

#### Allocator Reference: `tcmalloc_minimal` vs. `mimalloc v3.5.3` (`10` Structures, `1` MPI $\times$ `MAD_NUM_THREADS=11`)

Comparing `gperftools` `tcmalloc_minimal` against `LD_PRELOAD=libmimalloc.so.3.5` across the original 10-structure set (`water`, `water2`, `water5`, `water9`, `mg`, `ca`, `sr`, `c2h4`, `ne`, `ar`) demonstrated a uniform **`1.19x` – `1.29x` (`1.26x` cumulative: `1,393.4 s` $\rightarrow$ `1,108.1 s`)** wall-time speedup on `WindowedSeparatedConvolution` (`1.16x` cumulative on Legacy: `2,558.3 s` $\rightarrow$ `2,197.7 s`) by eliminating `tcmalloc_minimal`'s central-freelist spinlock contention during 11-thread TBB cross-thread `Tensor<double>` allocations/frees, while trading ~`23%–41%` higher arena page retention (`purge_delay = 1000 ms`, tunable via `MIMALLOC_PURGE_DELAY`).

---

### 6.2 3D Multi-Scale Gaussian Convolution & Octree Benchmark (`src/examples/large_exp_3d.cc`, `mimalloc v3.5.3`)

Extracted from `large_exp.cc::test6` on $[-11, +11]^3$ (`width = 22.0`, $k = 10$, `thresh = 1e-8`, `truncate_mode = 0`), convolving normalized 3D Gaussian $f(\bm{r}) = (a/\pi)^{3/2} e^{-a\lvert\bm{r}-\bm{r}_0\rvert^2}$ ($a = 16.0$, $\bm{r}_0 = (0.1, 0, 0)$, `652` input leaves on levels `[2..7]`, $h_{\text{user}} = 0.171875$) with $g_b(\bm{r}) = (b/\pi)^{3/2} e^{-b r^2}$ across `iscale = 0 .. 40` ($b = 2^{\text{iscale}-1} \in [0.5, 5.50 \times 10^{11}]$):

| `isc` | `userh/sig` | `expnt_b` | Window Regime | Exact Leaves | Bef Raw Leaves | Bef Trunc Leaves | Bef $L_2$ Err | Bef Time (ms) | Aft Raw Leaves | Aft Trunc Leaves | Aft $L_2$ Err | Aft Time (ms) | Raw Leaf Ratio | Speedup |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | `1.72e-1` | `5.00e-1` | `win[0..3]` | 176 | 512 | 176 | `1.44e-9` | 8.63 | 652 | **176** | `3.79e-8` | **7.22** | 0.79x | **1.20x** |
| 2 | `3.44e-1` | `2.00e+0` | `win[1..4]` | 344 | 904 | 344 | `2.32e-9` | 9.65 | **764** | **344** | `2.97e-8` | **8.19** | **1.18x** | **1.18x** |
| 4 | `6.88e-1` | `8.00e+0` | `win[2..5]` | 568 | 1,520 | 568 | `2.43e-9` | 11.77 | **792** | **568** | `1.71e-8` | 12.06 | **1.92x** | 0.98x |
| 6 | `1.38e+0` | `3.20e+1` | `win[3..6]` | 512 | 2,220 | 624 | `4.74e-8` | 19.80 | **652** | **512** | `8.16e-9` | **16.33** | **3.40x** | **1.21x** |
| 8 | `2.75e+0` | `1.28e+2` | `win[4..7]` | 596 | 2,640 | 1,100 | `8.86e-6` | 17.15 | **652** | **596** | `2.02e-8` | 17.90 | **4.05x** | 0.96x |
| 10 | `5.50e+0` | `5.12e+2` | `win[5..7]` | 652 | 2,864 | 1,268 | `1.56e-4` | 16.49 | **652** | **652** | `2.42e-8` | **14.08** | **4.39x** | **1.17x** |
| 12 | `1.10e+1` | `2.05e+3` | `win[6..7]` | 652 | 2,836 | 1,380 | `5.79e-4` | 15.46 | **652** | **652** | `2.55e-8` | **12.64** | **4.35x** | **1.22x** |
| 13 | `1.56e+1` | `4.10e+3` | `win[7..7]` | 652 | 2,892 | 1,380 | `7.74e-4` | 16.25 | **652** | **652** | `3.06e-8` | **7.42** | **4.44x** | **2.19x** |
| 14 | `2.20e+1` | `8.19e+3` | `win[7..7]` | 652 | 2,864 | 1,380 | `1.86e-3` | 16.75 | **652** | **652** | `2.70e-8` | **7.36** | **4.39x** | **2.27x** |
| 15 | `3.11e+1` | `1.64e+4` | `pure-GC` | 652 | 2,808 | 1,380 | `2.92e-3` | 16.04 | **652** | **652** | `2.96e-8` | **2.26** | **4.31x** | **7.11x** |
| 17 | `6.22e+1` | `6.55e+4` | `pure-GC` | 652 | 2,696 | 1,380 | `3.48e-3` | 15.97 | **652** | **652** | `2.56e-8` | **2.24** | **4.13x** | **7.14x** |
| 24 | `7.04e+2` | `8.39e+6` | `pure-GC` | 652 | 2,276 | 1,100 | `6.36e-4` | 14.05 | **652** | **652** | `2.54e-8` | **2.31** | **3.49x** | **6.09x** |
| 32 | `1.13e+4` | `2.15e+9` | `pure-GC` | 652 | 1,520 | 988 | `4.23e-5` | 11.31 | **652** | **652** | `2.54e-8` | **2.26** | **2.33x** | **5.00x** |
| 40 | `1.80e+5` | `5.50e+11` | `pure-GC` | 652 | 1,492 | 876 | `2.65e-6` | 9.26 | **652** | **652** | `2.54e-8` | **2.23** | **2.29x** | **4.15x** |
| **SUM / WORST (`0..40`)** | — | — | **41 scales** | **24,912** | **83,432** | **41,348** | **`3.48e-3`** | **550.47** | **27,320** | **24,912** | **`3.79e-8`** | **245.25** | **3.05x** | **2.24x** |

- **Zero Large-Exponent Loss of Precision**: Legacy `SeparatedConvolution` degrades to `3.48e-3` $L_2$ error once `userh/sigma > 1` (`iscale >= 6`), whereas `WindowedSeparatedConvolution` maintains **`2.14e-9 – 3.79e-8` $L_2$ error across all 41 scales** (`91,800x` lower worst-case error).
- **Exact Analytical Output Trees**: Legacy raw trees bloat up to `4.44x` (`2,892` vs `652` leaves) and retain `1,380` unprunable leaves (`+768` spurious `L7` interface boxes) even after `.truncate()`. Windowed NS matches the exact analytical truncated leaf count on **all 41/41 scales (`24,912` vs `24,912` total leaves)**.
- **Smooth Intermediate-to-Spiky Speedup**: Fused multi-term bandwidth batching, active-window read-only ingestion, direct `TreeState::reconstructed` output synthesis, and `pure-GC` execution accelerate `iscale = 13..14` (`win[7..7]`) to **`2.19x–2.27x`**, `iscale = 6..12` to **`1.17x–1.22x`**, and `iscale >= 15` (`pure-GC`) to **`3.97x–7.14x`** (`2.24x`–`2.55x` across the entire 41-scale sweep).

---

### 6.3 Deep 22-Level `Z = 30` Slater Cusp Micro-Benchmark (`depth = 22, eps = 1e-7, rho_nodes = 7,625`)

| Operator & Runtime Configuration | Legacy MADNESS | **Windowed NS** | **Speedup vs Legacy & Tree Compression** |
| :--- | :---: | :---: | :--- |
| `Coulomb` (`np = 1, TBB MAD_NUM_THREADS=4, mimalloc, -ffast-math`) | `2.234 s` (`18,313` nodes) | **`0.493 s` (`7,689` nodes)** | **`4.53x` faster** (**`-58.0%` output nodes**) |
| `BSH` (`mu = 1.0, np = 1, TBB MAD_NUM_THREADS=4, mimalloc, -ffast-math`) | `1.466 s` (`14,409` nodes) | **`0.431 s` (`7,625` nodes)** | **`3.40x` faster** (**`-47.1%` output nodes**) |
| `Coulomb` (`np = 4, TBB MAD_NUM_THREADS=2, mimalloc, -ffast-math`) | `3.427 s` (`18,313` nodes) | **`1.748 s` (`7,689` nodes)** | **`1.96x` faster** (**`-58.0%` output nodes**) |
| `BSH` (`mu = 1.0, np = 4, TBB MAD_NUM_THREADS=2, mimalloc, -ffast-math`) | `2.814 s` (`14,409` nodes) | **`1.526 s` (`7,625` nodes)** | **`1.84x` faster** (**`-47.1%` output nodes**) |

---

### 6.4 Relativistic $Z = 80$ Hydrogenic Dirac Solvers (`src/examples/hatom_sf_dirac.cc` & `src/examples/dirac-hatom.cc`)

Relativistic all-electron solvers at heavy nuclear charge ($Z = 80$, mercury-like hydrogenic ion, exact point-nucleus $1s_{1/2}$ Dirac–Coulomb energy $E_{\text{DC}} = -3532.19209293\text{ Ha}$, $\gamma = \sqrt{1 - (Z/c)^2} \approx 0.811906$) provide an extreme stress test for Gibbs (`erf`) interface noise because **unbounded spatial derivative operators are applied directly to integral-operator outputs on every iteration**:

1. **`hatom_sf_dirac`** (`src/examples/hatom_sf_dirac.cc`, 2-component spin-free / eliminated Dirac): Evaluates `phi_new = apply(BSH, rhs)`, differentiates `phi` twice via `pVp = D(D(phi) * V)` (`bspline1` derivatives), and applies `CoulombOperator` (`psimphi_new = apply(coulop, -pVp/(2\pi))`). Differentiating coarse-to-fine polynomial extrapolation (`erf`) artifacts around the steep $Z = 80$ potential amplifies high-frequency interface oscillations by $O(4^d)$, driving severe tree bloat in both `pVp` and subsequent `BSH`/`Coulomb` applies.
2. **`dirac-hatom`** (`src/examples/dirac-hatom.cc`, 4-component complex Dirac spinor): Scales the small spinor components by $c \approx 137.036$ prior to `BSHOperator<3>` (effectively truncating small-component BSH outputs at `thresh / 137`) and then applies $H_D = c\,\boldsymbol{\alpha}\cdot\mathbf{p} + \beta m c^2$ (`Hd(gvpsi)`), multiplying first derivatives of BSH interface noise by $c = 137.036$ and coupling them directly back into the large components (`spinor[0]` and the analytically-zero $m_j = +1/2$ component `spinor[1]`). Under Legacy NS (`MADNESS_WINDOWED_NS=0`), this triggers a runaway adaptive-refinement feedback loop across iterations.

All runs below were executed sequentially on `1` MPI process $\times$ `MAD_NUM_THREADS=11` (`10` TBB worker threads + main thread, `LD_PRELOAD=libmimalloc.so.3.5`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `600 s` per-run cap):

#### End-to-End Summary Across All $Z = 80$ Dirac Benchmarks

| Program & Configuration | Metric | Before (`WINDOWED_NS=0`) | **After (`WINDOWED_NS=1`)** | **Improvement** |
| :--- | :--- | ---: | ---: | :--- |
| **`hatom_sf_dirac`**<br>`Z=80, k=8, thresh=1e-6`<br>`L=0.5, rcut=1e-4` | Iterations (`rnorm < 1e-5`) | `16` (`7.08e-6`) | `16` (`6.61e-6`) | Identical convergence |
| | Converged Energy (Ha) | `-3531.844587` | `-3531.840623` | Finite-nuc (`rcut=1e-4`) |
| | **Total Wall Time** | `185.14 s` | **`28.13 s`** | **`6.58x` faster** (`8.43x` steady-state) |
| | `BSH_apply` Total / Steady | `35.51 s` (`2.64 s/it`) | **`1.96 s` (`0.107 s/it`)** | **`18.1x` / `24.7x` faster** |
| | `Coul_apply` Total / Steady | `73.67 s` (`5.71 s/it`) | **`5.71 s` (`0.362 s/it`)** | **`12.9x` / `15.8x` faster** |
| | `pVp` (`D(D(phi)*V)`) Total | `16.99 s` (`1.22 s/it`) | **`3.76 s` (`0.126 s/it`)** | **`4.52x` / `9.7x` faster** |
| | Raw `BSH` / `Coul` Leaves (Steady) | `50,576` / `64,856` | **`1,912` / `6,616`** | **`26.5x` / `9.8x` fewer raw leaves** |
| | Final `psi` / `phi` Leaves | `15,368` / `17,160` | **`1,992` / `1,544`** | **`7.7x` / `11.1x` smaller** |
| | **Peak RSS** | `9,796.5 MB` | **`3,634.6 MB`** | **`2.70x` lower (`-62.9%`)** |
| **`dirac-hatom` (Matched)**<br>`Z=80, k=8, thresh=1e-6`<br>`L=0.5, nucrad=1e-4, use_bsp=true` | Iterations (`maxiter=10`) | **Timed out in Iter 4 (`>600 s`)** | **`10 / 10` (`108.28 s`)** | **`>5.5x` total (`22.0x` at Iter 3)** |
| | Final Elec. Energy (Ha) | `-3531.7228` (at Iter 3) | **`-3531.747234`** (`res=5.7e-5`) | Smooth convergence |
| | Iter 3 Wall / `BSH_apply` | `233.40 s` / `113.31 s` | **`10.61 s` / `5.14 s`** | **`22.0x` / `22.1x` faster** |
| | 4-Spinor Leaf Sum (Peak obs.) | `344,992` (`d=15`, growing) | **`12,704` (`10,912` steady, `d=14`)** | **`31.6x` smaller vs steady** |
| | Raw `GVpsi` Leaf Sum (Iter 3) | `355,520` | **`34,360`** | **`10.3x` smaller** |
| | **Peak RSS** | `28,311.3 MB` (at Iter 3) | **`4,891.7 MB`** (all 10 iters) | **`5.79x` lower (`-82.7%`)** |
| **`dirac-hatom` (Deep Tree)**<br>`Z=80, k=7, thresh=1e-5`<br>`L=20, nucrad=1e-8` (`max_depth=30`) | Iterations (`maxiter=10`) | **Timed out in Iter 7 (`>600 s`)** | **`10 / 10` (`112.85 s`)** | **`>5.3x` total (`10.8x` at Iter 6)** |
| | Final Elec. Energy (Ha) | `-3532.191888` (at Iter 6) | **`-3532.191649`** (`res=7.7e-7`) | **`+0.44 mHa` vs exact point-DC** |
| | Iter 6 Wall / `BSH_apply` | `124.04 s` / `58.55 s` | **`11.50 s` / `4.44 s`** | **`10.8x` / `13.2x` faster** |
| | 4-Spinor Leaf Sum (Peak obs.) | `274,528` (`spinor[1]=87,432`) | **`17,376` (`14,304` steady, `d=23`)** | **`19.2x` smaller vs steady** |
| | Truncated `GVpsi` Leaf Sum | `155,488` (Iter 5) | **`11,744`** (steady) | **`13.2x` smaller** |
| | **Peak RSS** | `25,471.5 MB` (at Iter 6) | **`3,722.8 MB`** (all 10 iters) | **`6.84x` lower (`-85.4%`)** |

#### Per-Iteration Trajectory Highlights

1. **`hatom_sf_dirac` (`Z = 80, k = 8, thresh = 1e-6, L = 0.5, rcut = 1e-4`)**:
   Starting from identical over-refined guesses (`psi0 = 14,456` leaves at `d = 19`, `phi0 = 13,336` leaves at `d = 14`, `pVp_rhs = 7,752` leaves in Iter 0), Windowed NS collapses `psi` and `phi` by Iteration 2 down to their true physical support (**`1,800` and `1,480` leaves**), holding `phi_raw = 1,912` leaves (`BSH_apply = 0.104–0.108 s/iter`) and `pVp_rhs = 7,368–7,944` leaves (`Coul_apply = 0.341–0.389 s/iter`) flat through Iteration 15. Under Legacy NS, doubly-differentiating Iteration 0's `erf` boundary artifacts inflates `pVp_rhs` across iterations (`7,752` $\to$ `23,432` $\to$ `34,568` $\to$ `60,808` leaves), bloating `phi_raw` to `51,136` leaves (`26.7x` larger) and slowing steady-state iterations from `1.69 s` to `14.26–15.58 s`.

2. **`dirac-hatom` Matched (`k = 8, L = 0.5, nucrad = 1e-4, use_bsp = true`) & Deep-Tree Point-Like Nucleus (`k = 7, L = 20, nucrad = 1e-8`, `max_depth = 30`)**:
   - **Deep 30-Level `Key<3>` Execution**: At `L = 20` (`cell = 40 Bohr`) and `nucrad = 1e-8` (Gaussian nuclear exponent $\zeta = 9 \times 10^{16}$), `Hv` and `Vpsi` refine down to **`max_depth = 30`** (box width $40 \times 2^{-30} \approx 3.73 \times 10^{-8}\text{ Bohr}$), directly exercising `WindowedSeparatedConvolution`'s 64-bit `Key<3>` fallback path (`j > 20`) and overflow-free level-rescaled GC compression. Windowed NS completes all `10` iterations at `10.7–11.5 s/iter` (`3.72 GB` RSS), reaching `res = 7.71e-7` and `-3532.19164933 Ha` (`+4.44e-4 Ha` from exact point-nucleus Dirac–Coulomb).
   - **Analytically-Zero `spinor[1]` Diagnostic**: For the $1s_{1/2}$ ($m_j = +1/2$) ground state, $\psi_1$ (`spinor[1]`) is identically zero analytically; any non-zero tree nodes arise solely from numerical discretization/interface error coupled through $c\,\boldsymbol{\alpha}\cdot\mathbf{p}$. Under Legacy NS, `spinor[1]` explodes to **`87,432` leaves (`26.2M` complex coefficients)** in Iteration 5 (`k = 7`) and **`74,248` leaves (`38.0M` complex coefficients)** in Iteration 3 (`k = 8`) before hitting the `600 s` timeout. Under Windowed NS, `GVpsi_trunc[1]` stabilizes at **`72` leaves** (`norm = 2.4e-8` at `k = 8`, `4.9e-7` at `k = 7`) and `spinor[1]` remains flat at **`840` leaves (`k = 8`)** and **`1,992` leaves (`k = 7`, `d = 23`)** across all iterations.

---

### 6.5 All-Electron 4-Component Dirac–Hartree–Fock (`src/apps/dirac/DFdriver`) on `He`, `Be`, and `Ne` (Dedicated DGX Node, `1` Process $\times$ `10` Cortex-X925 Threads)

`DFdriver` solves the full 4-component Dirac–Hartree–Fock equations in `truncate_mode = 0` (`k = 8, thresh = 1e-6, small = 1e-5`, Gaussian nuclear charge distribution, `Krestricted` Kramers pairs, `kain`, `maxsub = 5`) starting from a converged non-relativistic Hartree–Fock `moldft` archive (`L = 50` Bohr, cubic cell width `100` Bohr). Every iteration evaluates `CoulombOperator` on real densities $\rho$ and complex 4-spinor exchange pair densities (both direct $(\psi_j^\dagger \psi_i)$ and time-reversed $(\bar{\psi}_j^\dagger \psi_i)$), and applies `BSHOperator3D` followed immediately by the Dirac kinetic operator $c\,\boldsymbol{\alpha}\cdot\mathbf{p} + \beta m c^2$ (`apply_T`).

*Note on Kramers-Restricted Quaternionic Fix (`DFKramers.h`, `DF.cc`)*: Prior to benchmarking `Ne` ($1s^2 2s^2 2p^6$), `DF::diagonalize` and `DF::orthogonalize_inplace` were fixed to enforce exact time-reversal skew-symmetry ($M_{21}^T = -M_{21}$), symplectic Kramers-paired eigenvector extraction $U(:, 2k+1) = \mathcal{K}_{\text{vec}} U(:, 2k)$ with $Sp(d)$ polar cluster alignment on multi-pair shells (such as Neon's 4-fold degenerate $2p_{3/2}$ quartet), and full $2n \times 2n$ Löwdin $S^{-1/2}$ orthonormalization enforcing $\langle\psi_i \mid \bar{\psi}_j\rangle = 0$.

Executed sequentially on a dedicated idle DGX ARMv9.2 node (`dgx`, `1` MPI process $\times$ `MAD_NUM_THREADS=10` = `9 + main = 10` threads pinned via `taskset -c 5-9,15-19` to the 10 homogeneous `3.90 GHz` Cortex-X925 performance cores, GCC 13.3 `-O3 -mcpu=native -ffast-math`, `ARMPL`, `libxsmm` aarch64 JIT):

#### End-to-End `DFdriver` Summary (`He`, `Be`, `Ne` — Literature Reference: Visscher & Dyall 1997)

| Atom ($N_{\text{pair}}$) | Criterion | Iters Bef $\rightarrow$ Aft | $E_{\text{DHF}}$ Before (Ha) | $E_{\text{DHF}}$ After (Ha) | Visscher & Dyall Ref (Ha) | Calc Time Bef $\rightarrow$ Aft (s) | **Speedup** | Final Spinor Leaves Bef $\rightarrow$ Aft | **Leaf Change** | Peak RSS Bef $\rightarrow$ Aft (MB) | **RSS Change** |
| :--- | :---: | :---: | ---: | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`he`** (`1`) | `edr` | `4` $\rightarrow$ `4` | `-2.8618131918` | **`-2.8618133750`** | `-2.86181334` | `15.00` $\rightarrow$ **`7.83`** | **`1.92x`** | `6,880` $\rightarrow$ **`3,552`** | **`-48.4%`** | `2,840.7` $\rightarrow$ **`1,306.2`** | **`-54.0%`** |
| **`be`** (`2`) | `edr` | `5` $\rightarrow$ `5` | `-14.5758909240` | **`-14.5758920620`** | `-14.5758923` | `41.63` $\rightarrow$ **`19.34`** | **`2.15x`** | `15,296` $\rightarrow$ **`7,808`** | **`-49.0%`** | `4,583.6` $\rightarrow$ **`2,143.5`** | **`-53.2%`** |
| **`ne`** (`5`) | `edr` | `8` $\rightarrow$ `8` | `-128.6919252400` | **`-128.6919346300`** | `-128.6919346` | `270.91` $\rightarrow$ **`115.68`** | **`2.34x`** | `57,712` $\rightarrow$ **`26,832`** | **`-53.5%`** | `14,323.1` $\rightarrow$ **`6,697.1`** | **`-53.2%`** |
| **TOTAL (`edr`)** | — | — | — | — | — | **`327.54` $\rightarrow$ `142.85`** | **`2.29x`** | **`79,888` $\rightarrow$ `38,192`** | **`-52.2%`** | — | **`> 2.1x` Lower** |
| **`he`** (`1`) | `bsh` | `4` $\rightarrow$ `4` | `-2.8618131918` | **`-2.8618133750`** | `-2.86181334` | `15.23` $\rightarrow$ **`7.44`** | **`2.05x`** | `6,880` $\rightarrow$ **`3,552`** | **`-48.4%`** | `2,862.8` $\rightarrow$ **`1,337.6`** | **`-53.3%`** |
| **`be`** (`2`) | `bsh` | `5` $\rightarrow$ `5` | `-14.5758909240` | **`-14.5758920620`** | `-14.5758923` | `42.47` $\rightarrow$ **`18.94`** | **`2.24x`** | `15,296` $\rightarrow$ **`7,808`** | **`-49.0%`** | `4,552.5` $\rightarrow$ **`2,168.1`** | **`-52.4%`** |

*(Step 1 `moldft --geometry=<atom> --dft="xc hf; restart=none"` on the same `1x10` Cortex-X925 configuration also accelerated `2.30 s` $\to$ **`1.90 s` (`1.21x`)** on `he`, `4.00 s` $\to$ **`3.50 s` (`1.14x`)** on `be`, and `13.30 s` $\to$ **`9.90 s` (`1.34x`)** on `ne`.)*

#### Stage-by-Stage `DFdriver` Wall Breakdown (`edr` Suite)

| Atom | `Apply BSH` (+`apply_T`) Bef $\rightarrow$ Aft (s) | `Exchange` (`K`) Bef $\rightarrow$ Aft (s) | `Coulomb` (`J`) Bef $\rightarrow$ Aft (s) | `Diagonalize` Bef $\rightarrow$ Aft (s) | `Energies` Bef $\rightarrow$ Aft (s) | `KAIN` + `Ortho` Bef $\rightarrow$ Aft (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`he`** | `4.48` $\rightarrow$ **`1.86`** (**`2.41x`**) | `1.62` $\rightarrow$ **`0.77`** (**`2.10x`**) | `1.17` $\rightarrow$ **`0.52`** (**`2.25x`**) | `2.54` $\rightarrow$ **`1.68`** (**`1.51x`**) | `2.89` $\rightarrow$ **`1.57`** (**`1.84x`**) | `0.65` $\rightarrow$ **`0.46`** (**`1.41x`**) |
| **`be`** | `13.62` $\rightarrow$ **`5.09`** (**`2.68x`**) | `5.69` $\rightarrow$ **`2.58`** (**`2.21x`**) | `2.48` $\rightarrow$ **`0.93`** (**`2.66x`**) | `6.42` $\rightarrow$ **`3.76`** (**`1.71x`**) | `7.76` $\rightarrow$ **`3.87`** (**`2.00x`**) | `1.97` $\rightarrow$ **`1.20`** (**`1.64x`**) |
| **`ne`** | `94.68` $\rightarrow$ **`34.89`** (**`2.71x`**) | `65.05` $\rightarrow$ **`25.71`** (**`2.53x`**) | `7.44` $\rightarrow$ **`3.03`** (**`2.46x`**) | `34.30` $\rightarrow$ **`17.96`** (**`1.91x`**) | `39.30` $\rightarrow$ **`18.84`** (**`2.09x`**) | `15.45` $\rightarrow$ **`7.84`** (**`1.97x`**) |

- **Simultaneous Speedup, 2x Tree/RSS Reduction & Sub-$\mu E_h$ Cusp Accuracy**: On `Ne`, `WindowedSeparatedConvolution` resolves the finite Gaussian nuclear cusp down to `depth = 18` via Stieltjes–Golub–Welsch spiky tail completion—reproducing Visscher & Dyall's `-128.6919346 Ha` benchmark to **`0.03–0.17` $\mu E_h$** (`-128.69193443 Ha`, **`110.73 s` = `2.45x` speedup**, **`26,016` leaves = `-54.9%`**, **`6,585.1 MB` RSS = `-54.0%`** after the `0.1 * eps` diffuse-threshold refinement, vs. `+9.4` $\mu E_h$ nuclear-cutoff error under Legacy `small = 1e-5`) and maintaining `1.3` nHa degeneracy across the $2p_{3/2}$ quartet (`-0.8482670063` / `-0.8482670076` Ha vs. `-0.8528296024` Ha on $2p_{1/2}$).

---

### 6.6 Downstream MPQC 4-Component Dirac–Hartree–Fock Validation (`mra::DiracSPSolver`, `Ne` Gaussian Nucleus on Dedicated DGX Node)

Downstream integration was verified against unmodified **MPQC 4** (`MPQC_MADCHEM=ON`, `MADNESS_TASK_BACKEND=Pthreads`) on the 10-electron Neon atom (`mra::DiracSPSolver`, X2C `ano-rcc-mb.1` LCAO starting guess, Gaussian nuclear charge distribution, `L = 50` $\to$ cubic cell $[-50, +50]^3$ of width `100` Bohr, $k = 8$, `eps = 1e-5`, `lo = 1e-5`, `small_component_factor = 50`, `truncate_mode = 0`, target `precision = 2e-5`).

Unlike `moldft` / `madqc` (which tighten `coulop` to `1e-3 * thresh` under `truncate_mode = 1`), MPQC constructs both `OT_G12` (`madness::OperatorInfo(0.0, lo, eps, OT_G12)`) and `BSHOperator3D` at **un-tightened `op.eps() == thresh` (`1e-5`)** under `truncate_mode = 0`, passes total densities $\rho$ and complex pair densities into `madness::apply` in `TreeState::compressed`, and applies unbounded 3D spatial derivatives (`make_T_phi`) directly to `BSHOperator3D` outputs. Tightening `WindowedQuadraturePlan`'s diffuse Plancherel cutoff from raw `compute_gamma_diff(k, eps)` to `compute_gamma_diff(k, 0.1 * eps)` (`[3, 3, 4]` $\to$ `[4, 4, 4]` sub-octave window levels at $k = 8, \epsilon = 10^{-5}$, keeping identical $M = 3$ and $W = 4$) eliminated the `+4.22e-5 Ha` Iteration 1 Coulomb energy bias without extra oversampling cost:

#### Iteration 1 Energy Breakdown (`eps = 1e-5`, Identical LCAO Starting Orbitals)

| Energy Component (Iter 1) | Legacy (`WINDOWED_NS=0`) | Windowed (`gamma_diff(k, eps)`) | $\Delta$ Before (Ha) | **Windowed (`gamma_diff(k, 0.1*eps)`)** | **$\Delta$ After (Ha)** |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Kinetic (`T`) | `130.21832397` | `130.21832392` | `-4.6e-8` | **`130.21832393`** | **`-4.0e-8`** |
| Nuclear (`e-n`) | `-313.97032725` | `-313.97032726` | `-7.8e-9` | **`-313.97032726`** | **`-6.8e-9`** |
| **Coulomb (`e-e`)** | `67.34650661` | `67.34654885` | `+4.22e-5` | **`67.34650239`** | **`-4.22e-6`**\* |
| Exchange (`K`) | `-12.27302985` | `-12.27303418` | `-4.33e-6` | **`-12.27302919`** | **`+6.63e-7`** |
| **Total Energy (Iter 1)** | `-128.67852652` | `-128.67848866` | `+3.79e-5` | **`-128.67853013`** | **`-3.60e-6`** |

*\*At `eps = 2e-6, lo = 1e-7`, Legacy Iteration 1 Coulomb shifts down to `67.34650515 Ha`, confirming that Legacy `GFit(eps=1e-5)` carried a `+1.5` to `+4.0e-6 Ha` radial fit error above exact $1/r$, whereas `WindowedSeparatedConvolution` matches exact $1/r$ to `< 1e-7 Ha` already at `eps = 1e-5`.*

#### Converged MPQC DHF Energies, Threshold Scaling & Performance (`dgx`, `1` Process $\times$ `10` Pinned Cortex-X925 Pthreads)

| MPQC Configuration | Mode | Iters | Converged $E_{\text{DHF}}$ (Ha) | $\Delta E$ vs. Legacy | HF Exchange Loop / Iter (s) | Total CPU Time (s) | Task Wall Time (s) | Peak RSS (MB) |
| :--- | :--- | :---: | ---: | :---: | :---: | :---: | :---: | :---: |
| **`ne_dhf.json`** (`eps=1e-5, lo=1e-5`) | Legacy (`NS=0`) | `6` | `-128.69192774` | — | `6.13 s` | `1,203.6` | `186.37` | `6,405` |
| **`ne_dhf.json`** (`eps=1e-5, lo=1e-5`) | **Windowed (`NS=1`)** | `6` | **`-128.69194835`** | **`-2.06e-5`** | **`3.18 s` (`1.93x`)** | **`905.5` (`-24.8%`)** | **`169.22`** | **`5,993`** |
| **Tight Check** (`eps=2e-6, lo=1e-7`) | Legacy (`NS=0`) | `8` | `-128.69192854` | — | `7.11 s` | — | `278.13` | — |
| **Tight Check** (`eps=2e-6, lo=1e-7`) | **Windowed (`NS=1`)** | `8` | **`-128.69193094`** | **`-2.40e-6`** *(Iter 1 $\Delta E_J = -1.24\text{e-}6$)* | **`3.75 s` (`1.90x`)** | — | **`261.27`** | — |

*(Under `truncate_mode = 0`, compact `ungraded_leaf_refine_only` BSH trees prior to `make_T_phi` exhibit smooth linear $O(\epsilon)$ convergence toward the exact limit: `-2.06e-5 Ha` at `eps = 1e-5`, shrinking $8.6\times$ to **`-2.40e-6 Ha`** at `eps = 2e-6` while accelerating the MRA HF exchange loop **`1.90x–1.93x`** and cutting end-to-end MPQC CPU time by **`24.8%`**.)*

---

### 6.7 Wide-Box Scaling & Threshold-Sensitivity Sweep (`moldft` + `DFdriver` on `Ne`, `L = 30 .. 200`, Cell Widths `W = 60 .. 400` Bohr)

To systematically isolate box-size and truncation-threshold effects observed in downstream large-cell DHF runs, `moldft` (nonrelativistic Hartree–Fock) + `DFdriver` (4-component Kramers-restricted Gaussian-nucleus Dirac–Hartree–Fock) were swept across seven cubic cells $[-L, +L]^3$ with $L \in \{30, 40, 50, 70, 100, 150, 200\}$ (full widths $W \in \{60, 80, 100, 140, 200, 300, 400\}$ Bohr) on a dedicated DGX node (`1` MPI process $\times$ `10` pinned Cortex-X925 threads via `taskset -c 5-9,15-19`), evaluating both `thresh = 1e-6` (`DFdriver` default) and `thresh = 1e-5` (MPQC threshold).

A high-precision continuum reference (`k = 10, thresh = 1e-7, small = 1e-8, L = 50`, CODATA-2022 $c = 137.035999177$, Gaussian nucleus $A = 20$) was first converged to establish the exact MADNESS continuum limit:
> **`E_DHF(exact) = -128.69193053 Ha`** (`T = +128.98234328`, `Vnuc = -311.76087771`, `J = +66.20975778`, `K = -12.12315388`; note the exact CODATA-2022 vs. CODATA-1986 speed-of-light shift on Ne is `+0.0205 μEₕ`—shifting the CODATA-1986 Gaussian-nucleus limit `-128.6919305477 Ha` to `-128.6919305272 Ha`, verified to 11 significant figures across Ne, Ar, and Kr in Section 6.9 below—rather than the `~4 μEₕ` difference to Visscher & Dyall 1997's `-128.6919346 Ha` table entry).

#### Algorithmic Findings & Fixes Uncovered by the Wide-Box / Threshold Sweep

1. **Unbounded Dirac Operator Amplification of Intermediate `BSH` Truncation (`DF.cc`)**:
   - In 4-component integral-equation DHF, `apply_BSH_new` applies scalar `BSHOperator3D` to `V*psi` and immediately applies the unbounded Dirac momentum operator $T = \frac{1}{c^2}(c\,\boldsymbol{\alpha}\cdot\mathbf{p} + \beta c^2 + \varepsilon)$ (`apply_T`).
   - Under `truncate_mode == 0`, truncating the intermediate scalar `BSH` output at `1.0 * thresh` introduces $O(\text{thresh})$ leaf-interface jumps that `apply_T` amplifies by $O(k/h)$, creating a systematic negative energy bias (`-2.7` to `-4.0 μEₕ` at `thresh = 1e-6`, growing to **`-47` to `-65 μEₕ`** at `thresh = 1e-5`) and inflating spinor leaf counts by `30%–40%` with spurious interface wavelets (this mechanism also explains why unmodified MPQC at `eps = 1e-5`, which applies `make_T_phi` directly to `1.0 * thresh` BSH outputs, exhibits an $O(\epsilon)$ `-20.6 μEₕ` shift).
   - Conversely, Legacy NS (`op_leaf_op`) stops refining `BSH` at `depth = 12–16` ($h \approx 0.004\text{--}0.02$ Bohr vs. Gaussian nuclear radius $R_{\text{rms}} \approx 5.67 \times 10^{-5}$ Bohr), under-resolving the nuclear cusp by `+2` to `+5.7 μEₕ` at `1e-6` and **`+106` to `+166 μEₕ`** at `1e-5`.
   - **Fix**: `apply_BSH_new` tightens the intermediate scalar `BSHOperator3D` step to `bsh_thresh = 0.1 * thresh` (`Vpsi[i].set_thresh(bsh_thresh)`) prior to `apply_T`, then restores `Vpsi[i].set_thresh(thresh)` before spinor truncation so `(occupieds[j] - temp_function)` is truncated at a consistent `thresh`. Similarly, `DF::make_gaussian_potential` projects $V_{\text{nuc}}$ at `vtol = min(1e-6, 0.1 * default_thresh)` and restores `potential.set_thresh(default_thresh)`.

2. **Kramers-Preserving Real-Weight KAIN Subspace Solver & Canonical Gauge Rotation (`DFKramers.h`, `DF.h`, `DF.cc`)**:
   - Pre-fix `DFdriver` used `XNonlinearSolver<std::vector<Fcwf>, std::complex<double>, ...>` with `cabsmax = 1000.0`, `rcondtol = 1e-8`, shallow `std::vector<Fcwf>` storage, and unrotated subspace history across `DF::diagonalize`. Near the MRA truncation noise floor (`Iter 8` on `L = 30` and `L = 40`), ill-conditioned complex KAIN weights caused `5x–15x` density-residual spikes (`dRho: 1.1e-5 -> 1.66e-4`, costing `2–3` extra SCF iterations) and `2,000x` Kramers spin-flip noise amplification (`orb2 ||2||: 2.0e-8 -> 4.05e-5` from imaginary weights mixing $i\psi$).
   - **Fix**: Replaced `XNonlinearSolver` with `DFKainSolver` + `solve_real_kain_weights`, solving the KAIN linear system over **real** inner products $Q_{ij} = \operatorname{Re}\langle u_i \mid r_j\rangle$ ($c_i \in \mathbb{R}$, preserving exact Kramers time-reversal pairing), enforcing `SCF.cc`-matched conditioning (`c.absmax() < 3.0`, escalating `rcond` from `1e-12` up to `0.01`, and resetting stale history to the latest iterate $c = [1.0]$ at the noise floor), deep-copying spinor vectors on insert/return, and rotating stored `ulist` and `rlist` vectors by $U$ inside `DF::diagonalize`.

3. **Origin-Safe & Cell-Width-Aware Finite Nuclear Potential Functors (`potentialmanager.h`, `potentialmanager.cc`)**:
   - `GaussianNuclearDensityPotentialFunctor::operator()` previously evaluated `erf(xi * r) / r` without an $r = 0$ guard (`0.0 / 0.0 = NaN` at the origin) and hardcoded `special_level_ = 15` (stopping initial projection at $h = 400 / 2^{15} = 0.0122$ Bohr on $W = 400$, `170x` coarser than the nuclear scale $1/\xi \approx 7.0 \times 10^{-5}$ Bohr).
   - **Fix**: Added an exact 4-term small-$u$ Taylor expansion for $\xi r < 10^{-4}$, `-ffast-math`-safe exponent clamping (`[-700, +700]`) in `FermiNuclearDensityFunctor`, and lazy opt-in (`special_level < 0`) cell-width-aware selection inside `special_level() const final` (resolving $h \le 2/\xi_{\max}$, clamped to `[15/18, MAXLEVEL - 2]`, explicitly opted into by `DF.cc` while preserving legacy `15`/`18` defaults for all other callers).

4. **Per-Function `truncate_mode` Propagation in `WindowedSeparatedConvolution` (`windowed_convolution.cc`, `windowed_ns_sumfact.h`)**:
   - Propagated `f.get_impl()->get_truncate_mode()` across all five `FunctionFactory<T, 3>(world).empty()` output and pruned-tree allocations.

#### 6.7.1 Nonrelativistic Hartree–Fock Across Box Sizes (`moldft`, `k = 8`, `1e-4 -> 1e-6`, `truncate_mode = 1`)

`moldft` uses MADNESS's default smoothed nuclear potential (`eprec = 1e-4`) and converges in `[6, 2] = 8` total SCF iterations across every box size in both modes:

| Box `L` (Width `W`) | Legacy `E_HF` (Ha) | Windowed `E_HF` (Ha) | `ΔE` (`WIN - LEG`) | Iters (`LEG` / `WIN`) | MO Leaves (`LEG` / `WIN`) | Wall Time (`LEG` / `WIN`) | Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `30` (`60`) | `-128.54699997` | `-128.54700031` | `-0.34 μEₕ` | `[6,2]` / `[6,2]` | `4,056` / **`3,368`** | `12.30 s` / **`9.30 s`** | **`1.32x`** |
| `40` (`80`) | `-128.54699998` | `-128.54700036` | `-0.38 μEₕ` | `[6,2]` / `[6,2]` | `4,216` / **`3,496`** | `12.80 s` / **`9.90 s`** | **`1.29x`** |
| `50` (`100`) | `-128.54700000` | `-128.54700037` | `-0.37 μEₕ` | `[6,2]` / `[6,2]` | `4,424` / **`3,688`** | `13.40 s` / **`9.90 s`** | **`1.35x`** |
| `70` (`140`) | `-128.54700001` | `-128.54700038` | `-0.37 μEₕ` | `[6,2]` / `[6,2]` | `4,504` / **`3,816`** | `14.30 s` / **`10.20 s`** | **`1.40x`** |
| `100` (`200`) | `-128.54700010` | `-128.54700037` | `-0.27 μEₕ` | `[6,2]` / `[6,2]` | `4,472` / **`4,008`** | `15.20 s` / **`10.40 s`** | **`1.46x`** |
| `150` (`300`) | `-128.54700009` | `-128.54700037` | `-0.28 μEₕ` | `[6,2]` / `[6,2]` | `4,584` / **`4,136`** | `16.10 s` / **`10.80 s`** | **`1.49x`** |
| `200` (`400`) | `-128.54700009` | `-128.54700037` | `-0.28 μEₕ` | `[6,2]` / `[6,2]` | `4,840` / **`4,328`** | `16.70 s` / **`11.40 s`** | **`1.46x`** |

- Across `L = 40..200`, `Windowed NS` varies by **`0.02 μEₕ`** (`L = 30` has a `+0.06 μEₕ` finite-boundary tail), uses `11%–17%` fewer MO leaves, and runs **`1.29x–1.49x` faster**.

#### 6.7.2 Relativistic 4-Component Gaussian-Nucleus DHF Across Box Sizes (`DFdriver`, `k = 8, thresh = 1e-6, small = 1e-5, truncate_mode = 0`)

| Box `L` (`W`) | Mode | Iters | `E_DHF` (Ha) | Error vs Exact (`-128.69193053`) | Spinor Leaves (`max depth`) | Peak RSS (MB) | Wall Time (s) | Speedup vs `LEG` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| **`30`** (`60`) | Legacy NS | `8` | `-128.69193006` | `+0.47 μEₕ` | `56,752` (`14`) | `13,932.8` | `263.87` | `1.00x` |
| | Windowed (Pre-Fix) | `10`\* | `-128.69193322` | `-2.69 μEₕ` | `24,704` (`18`) | `6,371.4` | `132.41` | `1.99x` |
| | **Windowed (Post-Fix)** | **`8`** | **`-128.69193083`** | **`-0.30 μEₕ`** | **`18,720` (`18`)** | **`7,664.6`** | **`122.85`** | **`2.15x`** |
| **`40`** (`80`) | Legacy NS | `8` | `-128.69193219` | `-1.66 μEₕ` | `57,968` (`14`) | `14,263.3` | `275.71` | `1.00x` |
| | Windowed (Pre-Fix) | `11`\* | `-128.69193437` | `-3.84 μEₕ` | `25,280` (`18`) | `6,485.1` | `162.10` | `1.70x` |
| | **Windowed (Post-Fix)** | **`8`** | **`-128.69193081`** | **`-0.28 μEₕ`** | **`18,672` (`18`)** | **`6,881.2`** | **`119.34`** | **`2.31x`** |
| **`50`** (`100`) | Legacy NS | `8` | `-128.69192555` | `+4.98 μEₕ` | `57,952` (`14`) | `14,455.3` | `276.17` | `1.00x` |
| | Windowed (Pre-Fix) | `8` | `-128.69193446` | `-3.93 μEₕ` | `26,512` (`18`) | `6,616.5` | `113.25` | `2.44x` |
| | **Windowed (Post-Fix)** | **`8`** | **`-128.69193091`** | **`-0.38 μEₕ`** | **`17,904` (`18`)** | **`6,620.5`** | **`117.54`** | **`2.35x`** |
| **`70`** (`140`) | Legacy NS | `8` | `-128.69192807` | `+2.46 μEₕ` | `56,800` (`15`) | `14,183.8` | `280.51` | `1.00x` |
| | Windowed (Pre-Fix) | `8` | `-128.69193337` | `-2.84 μEₕ` | `26,704` (`19`) | `6,704.1` | `117.11` | `2.40x` |
| | **Windowed (Post-Fix)** | **`8`** | **`-128.69193100`** | **`-0.47 μEₕ`** | **`20,256` (`19`)** | **`7,621.9`** | **`127.41`** | **`2.20x`** |
| **`100`** (`200`) | Legacy NS | `8` | `-128.69192484` | `+5.69 μEₕ` | `58,608` (`15`) | `14,765.8` | `288.67` | `1.00x` |
| | Windowed (Pre-Fix) | `8` | `-128.69193445` | `-3.92 μEₕ` | `27,360` (`19`) | `6,928.6` | `116.48` | `2.48x` |
| | **Windowed (Post-Fix)** | **`8`** | **`-128.69193094`** | **`-0.41 μEₕ`** | **`19,376` (`19`)** | **`7,314.6`** | **`123.86`** | **`2.33x`** |
| **`150`** (`300`) | Legacy NS | `8` | `-128.69192853` | `+2.00 μEₕ` | `58,640` (`16`) | `14,683.4` | `296.71` | `1.00x` |
| | Windowed (Pre-Fix) | `8` | `-128.69193384` | `-3.31 μEₕ` | `27,440` (`20`) | `6,962.2` | `128.39` | `2.31x` |
| | **Windowed (Post-Fix)** | **`8`** | **`-128.69193096`** | **`-0.43 μEₕ`** | **`21,760` (`20`)** | **`7,809.3`** | **`132.88`** | **`2.23x`** |
| **`200`** (`400`) | Legacy NS | `8` | `-128.69192498` | `+5.55 μEₕ` | `59,456` (`16`) | `15,197.7` | `311.47` | `1.00x` |
| | Windowed (Pre-Fix) | `8` | `-128.69193452` | `-3.99 μEₕ` | `28,960` (`20`) | `7,275.9` | `124.19` | `2.51x` |
| | **Windowed (Post-Fix)** | **`8`** | **`-128.69193090`** | **`-0.37 μEₕ`** | **`19,952` (`20`)** | **`7,312.4`** | **`129.22`** | **`2.41x`** |

*\*Pre-fix `L = 30` and `L = 40` experienced the Iteration-8 complex-KAIN residual jump (`dRho -> 5.08e-5` and `1.66e-4`). Post-fix converges monotonically in **`8` iterations on all 7 box sizes**, cuts spinor leaves by **`63%–69%` vs. Legacy NS** (`25%–32%` smaller than Pre-Fix Windowed NS), halves Peak RSS (`6.6–7.8 GB` vs. `13.9–15.2 GB`), runs **`2.15x–2.41x` faster**, and compresses the box-size spread across `L = 30..200` from `7.35 μEₕ` (Legacy) to **`0.19 μEₕ`** (`-128.69193081` to `-128.69193100 Ha`, within `0.28–0.47 μEₕ` of the `k=10, 1e-7` continuum limit).*

#### 6.7.3 Relativistic Threshold Sensitivity at `thresh = 1e-5` (`DFdriver`, `k = 8, truncate_mode = 0`)

| Box `L` (`W`) | Legacy NS `E_DHF` (Err vs Exact) | Windowed Pre-Fix `E_DHF` (Err vs Exact) | **Windowed Post-Fix `E_DHF` (Err vs Exact)** | Post-Fix Iters / Time (Speedup vs `LEG`) |
|---:|---:|---:|---:|---:|
| **`30`** (`60`) | `-128.69176427` (`+166.3 μEₕ`) | `-128.69199564` (`-65.1 μEₕ`) | **`-128.69192647` (`+4.1 μEₕ`)** | `6` it / `52.6 s` (**`1.32x`**) |
| **`40`** (`80`) | — | — | **`-128.69193834` (`-7.8 μEₕ`)** | `8` it / `71.6 s` |
| **`50`** (`100`) | `-128.69182424` (`+106.3 μEₕ`) | `-128.69198177` (`-51.2 μEₕ`) | **`-128.69193258` (`-2.1 μEₕ`)** | `6` it / `55.6 s` (**`1.47x`**) |
| **`70`** (`140`) | — | — | **`-128.69193544` (`-4.9 μEₕ`)** | `6` it / `55.2 s` |
| **`100`** (`200`) | `-128.69181856` (`+112.0 μEₕ`) | `-128.69197776` (`-47.2 μEₕ`) | **`-128.69193323` (`-2.7 μEₕ`)** | `6` it / `57.3 s` (**`1.59x`**) |
| **`150`** (`300`) | — | — | **`-128.69193713` (`-6.6 μEₕ`)** | `6` it / `58.9 s` |
| **`200`** (`400`) | `-128.69181986` (`+110.7 μEₕ`) | `-128.69197758` (`-47.1 μEₕ`) | **`-128.69193310` (`-2.6 μEₕ`)** | `6` it / `60.2 s` (**`1.65x`**) |

- At `thresh = 1e-5`, post-fix `Windowed NS` remains within **`2.1–7.8 μEₕ` (`0.2–0.8 × thresh`)** of the `1e-7` continuum limit across `L = 30..200`—**`10x–25x` more accurate than Pre-Fix Windowed NS** and **`20x–50x` more accurate than Legacy NS**.

---

### 6.8 PaRSEC Task-Backend Support, Multi-Center Performance Calibration & Unified 10-Thread DGX Reassessment

#### 6.8.1 PaRSEC Task-Backend Deadlock Diagnosis & Non-Blocking Fix (`parsec.h`, `parsec.cc`, `windowed_ns_halo.h`, `windowed_convolution.cc`)

When MADNESS or MPQC (TTG) was built with `-DMADNESS_TASK_BACKEND=PaRSEC`, invoking `WindowedSeparatedConvolution` could stall inside `Future::get`:
- Under PaRSEC, `Future::get(dowork=true)` calls `parsec_context_wait`, which is strictly legal **only** on the master execution stream `ES[0]` outside any active task (`!(ctx->flags & PARSEC_CONTEXT_FLAG_WAITING)`); calling `Future::get(dowork=false)` from inside an active MADNESS `PoolTaskInterface` task (such as `MacroTask` on `ES[0]` or a worker `ES[i]`, or an MPQC TTG task) spins in `my_usleep` without draining `es->next_task`, starving the fixed PaRSEC execution-stream pool whenever all streams wait on queued child `ForEachTask`s.
- **Minimal Non-Blocking Fix**:
  1. Added a zero-overhead thread-local RAII task-scope counter `ParsecRuntime::within_task()` inside `PoolTaskInterface::parsec_invoke` (`parsec.h`, `parsec.cc`).
  2. Added `can_spawn_and_wait_parsec()` (`windowed_ns_halo.h`), allowing `parallel_for_chunks` and `windowed_for_each_outer_tasks_if_heavy` to spawn tasks and call `Future::get(true)` **only** when `is_main_thread() && g_windowed_task_depth == 0 && !ParsecRuntime::within_task() && !(ctx->flags & PARSEC_CONTEXT_FLAG_WAITING)`; any nested/task caller executes inline without blocking.
  3. Kept all `Function` / `FunctionFactory` / `WorldObject` construction and destruction strictly on the main thread (leaving `world.h` and `worlddc.h` untouched vs. `origin/master`; see Section `6.11.7`), while concurrent worker tasks invoke only `WorldObject`-free prepared kernels (`apply_windowed_ns_3d_prepared<T>`, verified across Pthreads, TBB, and PaRSEC by `Gate 4f`).

#### 6.8.2 Multi-Center (`water9` / `water20`) Performance Diagnosis & Precision-Preserving Refinements

Per-stage instrumentation on `water9` (`1` process $\times$ `10` pinned Cortex-X925 threads) identified four compounding causes of unnecessary precision/work on multi-center localized-orbital SCF runs and resolved each without sacrificing guaranteed accuracy:

1. **Scale-Normalized Compressed Union-Skeleton Pruning (`subtree_prune_op_bound`)**:
   - Previously, `W_H1(j) = sqrt(W_rem(0) * W_rem(j))` included `W_rem(0) = O(L^2)` root-cell rescaling (`~2,900` on `water9` $L = 54$, `>14,000` on `water20` $L = 120.56$), driving `subtree_d_tol` down to `~10^{-10}` and retaining `7.2x` (`1e-4`) to `>12x` (`water20`) zero-detail distant-atom cusps from `vtransform` (`54,588` source boxes/MO on `water9`).
   - Replacing `W_H1(j)` with `subtree_prune_op_bound(j) = max(W_rem(j) + eps * W_rem(0), W_H1_user(j))` ($W_{H^1,\text{user}}(j) = h_{\text{user}}/\pi$ for BSH, $4 h_{\text{user}}$ for Coulomb with $h_{\text{user}} = L \cdot 2^{-j}$) and `0.02 * truncate_tol / w_bound` bounds both $\|\delta(Gf)\|_2$ and $\|\nabla_{\text{user}}\delta(Gf)\|_2 \le 0.02\,\text{tol}$ while cleanly pruning zero-detail cusps on distant centers.
2. **Exact Linearity Split `(s_in, d_in) = (s_in, 0) + (0, d_in)` in `Pass 4b` (`select_bw_4b2_wav`, `shared_wav_cubes`)**:
   - `Pass 4b-2` previously accounted for **`65%` of total operator time** (`198.0 s / 303.6 s` on `water9` `Coul_k8` and `36.1 s / 56.7 s` on `BSH_k8`) because internal nodes' `(s_in, d_in)` cubes ran through a `2k -> 2k` (`16 -> 16`, `3.43x` heavier than `k -> 2k`) graph with `bw_int >= bw_leaf` forced by $O(1)$ scaling norms even where $\|d_{\text{in}}\|_F$ was tiny.
   - Merging internal scaling blocks `(s_in, 0)` into the unified `k -> 2k` leaf/virtual graph and routing pure wavelets `(0, d_in)` (`shared_wav_cubes`, shared across Pass 4b-1 and Pass 4b-2) through `select_bw_4b2_wav` (`min_active_bw = 0`, screened purely by `max_d_int`) cut `water9` 1-iteration `Apply BSH` (`1e-4`) by **`3.17x`** (`6.19 s -> 1.95 s`, faster than Legacy's `2.09 s`).
3. **Calibrated Stencil/SVD Screening & Loose-Protocol (`k = 6, 1e-4`) Quadrature Sizing**:
   - Calibrated dynamic-refinement stencil screening from `tol_nn = 0.01 * loc_tol / sqrt(N_raw)`, `svd_fac = 0.025` (`25x–275x` tighter than Legacy `do_apply`'s `tol / 14.14 = 0.0707 * tol`) to `tol_nn = 0.03 * loc_tol / sqrt(N_raw)`, `tol_sh2 = 0.10 * loc_tol / sqrt(N_raw)`, and `svd_fac = 0.08`.
   - Set `select_operator_gamma_spiky_override(k < 8) = 172.8` ($k = 8$ stiffness, boundary leakage `< 10^{-11}`) and floored `tighten_loose_windowed_eps` at `2e-5` (`min(5e-5, max(2e-5, 0.2 * eps))` for `eps > 2e-5`), reducing `k = 6, 1e-4` active Gaussians/level from **`15` (`M = 3, W = 5`) to `8` (`M = 2, W = 4`, discretization error `1.85e-6`)** while scoping `0.1 * eps` diffuse margin to `(k >= 8 && eps >= 5e-6)`.
4. **`TreeState`-Aware Multi-Center Outer-Batch Scheduling (`windowed_for_each_outer_tasks_if_heavy`)**:
   - Set `outer_batch_tile = min(N, ThreadPool::size() + 1)` for `max_nodes < 8,192` (avoiding `[4, 4, 2]` wave splits on `10`-MO BSH tiles) and counted only outer tasks with `>= 32` compressed internal nodes (`>= 256` nodes otherwise) toward `g_unfinished_outer_tasks`, allowing all 10 threads to collaborate immediately on the 1–3 overlapping pair trees in sparse multi-center exchange tiles.

#### 6.8.3 Unified Dedicated 10-Thread DGX Benchmark Reassessment (`1` Process $\times$ `10` Cortex-X925 Threads, `taskset -c 5-9,15-19`)

All suites below were executed under uniform `1` MPI process $\times$ `10` pinned `3.90 GHz` Cortex-X925 threads (`taskset -c 5-9,15-19`, `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`) across `dgx` and `dgx2`:

##### A. `madqc` Hartree–Fock 11-Structure Suite (Native Pthreads)

| Structure | Iters (`Bef` $\to$ `New`) | Before Wall (s) | Prior After (s) | **New After (s)** | **Speedup vs Before** | Converged $E_{\text{tot}}$ New (Ha) | $\lvert\Delta E\rvert$ (Ha) | Peak RSS Bef $\to$ New (MB) |
| :--- | :---: | ---: | ---: | ---: | :---: | ---: | :---: | :---: |
| **`water`** | `8+2` $\to$ `8+2` | 15.80 | 13.80 | **12.10** | **1.31x** | `-76.06793482` | `5.2e-7` | 1,154 $\to$ 1,200 |
| **`ne`** | `6+2` $\to$ `6+2` | 13.40 | 9.50 | **9.10** | **1.47x** | `-128.54700039` | `3.8e-7` | 1,100 $\to$ **950** |
| **`mg`** | `5+2` $\to$ `5+2` | 16.80 | 12.10 | **11.50** | **1.46x** | `-199.61453635` | `1.3e-6` | 1,299 $\to$ **1,162** |
| **`ar`** | `6+2` $\to$ `6+2` | 38.20 | 25.00 | **21.70** | **1.76x** | `-526.81740820` | `4.3e-6` | 1,793 $\to$ **1,728** |
| **`ca`** | `5+3` $\to$ `5+2` | 57.30 | 23.50 | **20.00** | **2.86x** | `-676.75807989` | `2.4e-6` | 2,866 $\to$ **1,988** |
| **`c2h4`** | `8+2` $\to$ `8+2` | 30.60 | 30.00 | **26.40** | **1.16x** | `-78.06952577` | `5.0e-7` | 1,702 $\to$ 2,283 |
| **`water2`** | `8+2` $\to$ `8+2` | 39.20 | 36.40 | **36.40** | **1.08x** | `-152.14150250` | `1.3e-6` | 2,032 $\to$ 2,669 |
| **`sr`** (`Z=38`) | `11+5` $\to$ `10+3` | 411.40 | 153.50 | **133.20** | **3.09x** | `-3131.54557484` | `2.1e-5` | 6,326 $\to$ **2,974** |
| **`water5`** | `8+2` $\to$ `8+2` | 156.90 | 183.10 | **160.70** | **0.98x** | `-380.38041473` | `6.2e-6` | 5,059 $\to$ **4,906** |
| **`water9`** | `8+3` $\to$ `8+3` | 545.00 | 631.60 | **546.90** | **1.00x** | `-684.69877648` | `3.2e-6` | 10,626 $\to$ **9,857** |
| **`water20`** | `10+3` $\to$ `10+3` | 2,403.70 | 3,145.20 | **2,623.00** | **0.92x** | `-1521.28177280` | `8.1e-6` | 30,585 $\to$ **28,066** |

- **`water9` Sub-Timers**: Saved **`84.7 s`** vs. Prior After, reaching exact `1.00x` wall parity (`546.9 s` vs. `545.0 s`) with `-769 MB` lower Peak RSS and `-4.6%` fewer `1e-6` MO leaf boxes (`82,368` vs. `86,384`):
  - `1e-4` (`8` iters): `312.1 s -> 248.6 s` (Legacy `248.5 s`; `K`: `242.7 s -> 205.2 s` vs. `204.3 s`; `Apply BSH`: `39.0 s -> 13.5 s` vs. `15.1 s`).
  - `1e-6` (`3` iters): `312.4 s -> 291.3 s` (Legacy `289.7 s`; `K`: `256.7 s -> 243.4 s` vs. `237.6 s`; `Apply BSH`: `34.7 s -> 27.0 s` vs. `28.8 s`).
- **`water20` Sub-Timers**: Saved **`522.2 s` (`8.7 min`)** vs. Prior After (`3,145.2 s -> 2,623.0 s`) with **`-2.52 GB` lower Peak RSS** (`28.07 GB` vs. `30.59 GB`) and fewer `1e-6` MO leaf boxes (`234,200` vs. `242,224`):
  - `1e-4` (`10` iters): `1,695.9 s -> 1,299.1 s` (`Apply BSH`: `149.8 s -> 52.8 s` matching Legacy `51.5 s`; `K`: `1,424.0 s -> 1,126.6 s` vs. Legacy `1,024.3 s`).
  - `1e-6` (`3` iters): `1,429.3 s -> 1,304.2 s` (`Apply BSH`: `117.4 s -> 97.9 s`; `K`: `1,233.7 s -> 1,128.5 s` vs. Legacy `1,027.6 s`).
  - *(The remaining ~`8%` difference on `water20` `HF Exchange` arises from Windowed NS maintaining `W = 4, M = 2` (`8–12` localized Gaussians/level) to guarantee strictly local 1-ring halos without global coarse-tree completion, vs. Legacy's global 30-term fit averaging `~3–5` terms/level on smooth shallow $Z = 8$ valence pair products.)*

##### B. Relativistic 4-Component Dirac–Hartree–Fock (`moldft` + `DFdriver` & `MPQC`, Native Pthreads)

| Workload | Before (s) | Prior After (s) | **New After (s)** | **Speedup vs Before** | Converged Energy (Ha) | $\lvert\Delta E\rvert$ (Ha) | Peak RSS Bef $\to$ New (MB) |
| :--- | ---: | ---: | ---: | :---: | ---: | :---: | :---: |
| `moldft` `he` / `be` / `ne` | 2.30 / 4.00 / 13.40 | 1.90 / 3.50 / 9.50 | **1.90 / 3.30 / 8.60** | **1.21x–1.56x** | — | `< 1e-6` | 1,097 $\to$ **936** (`ne`) |
| `DFdriver` (`edr`) `he` (4 it) | 22.58 | 8.35 | **7.46** | **3.03x** | `-2.8618133423` | `1.2e-8` | 5,212 $\to$ **1,361** (`3.8x` less) |
| `DFdriver` (`edr`) `be` (5 it) | 66.89 | 20.28 | **19.11** | **3.50x** | `-14.5758917730` | `1.3e-8` | 8,722 $\to$ **2,212** (`3.9x` less) |
| **`DFdriver` (`edr`) `ne` (8 it)** | 463.18 | 119.33 | **115.31** | **4.02x** | `-128.6919316600` | `1.7e-6` | 24,869 $\to$ **7,135** (`3.5x` less) |
| `DFdriver` (`bsh`) `he` / `be` | 22.36 / 65.61 | 8.32 / 21.40 | **7.83 / 19.34** | **2.86x / 3.39x** | exact match | `1.3e-8` | 8,656 $\to$ **2,198** (`be`) |
| **`MPQC` `ne_dhf.json` (6 it)** | 186.89 (`1,298s` CPU) | 170.66 (`998s` CPU) | **171.13** (`1,015s` CPU) | **1.09x** (**1.28x** CPU) | `-128.6919592052` | `3.1e-5` | 6,264 $\to$ **5,933** |

##### C. PaRSEC Task Backend Suite (`-DMADNESS_TASK_BACKEND=PaRSEC`, `1p x 10t`)

| Workload (PaRSEC) | Before (s) | Prior After (s) | **New After (s)** | **Speedup vs Before** | $\lvert\Delta E\rvert$ (Ha) |
| :--- | ---: | ---: | ---: | :---: | :---: |
| `madqc` `water` | 19.20 | 21.30 | **18.10** | **1.06x** | `5.1e-7` |
| `madqc` `ne` | 16.30 | 14.20 | **12.50** | **1.30x** | `3.4e-7` |
| `madqc` `c2h4` | 37.40 | 44.30 | **38.10** | **0.98x** | `5.0e-7` |
| `madqc` `water2` | 47.30 | 55.40 | **46.80** | **1.01x** | `1.3e-6` |
| **`madqc` `sr` (`Z=38`)** | 719.90 | 249.50 | **220.50** | **3.26x** | `3.6e-6` |
| `DFdriver` (`edr`) `he` / `be` | 29.66 / 86.79 | 12.82 / 34.34 | **11.47 / 31.94** | **2.59x / 2.72x** | `1.3e-8` |
| `DFdriver` (`edr`) `ne` | 610.23 | 202.71 | **197.75** | **3.09x** | `1.6e-6` |
| `DFdriver` (`bsh`) `he` / `be` | 29.64 / 86.96 | 12.73 / 34.10 | **11.40 / 31.77** | **2.60x / 2.74x** | `1.3e-8` |

#### 6.8.4 Rebase onto `master`, Relaxed-Math Finiteness Integration (`PR #856`) & 2-Node DGX `water47` Reassessment

`pr-large-exponent-ops` was rebased onto `master` (`9914c902c`, incorporating upstream PRs `#847` `LBDeuxPmap`, `#849` `parsec-foreign-threads`, `#850` slice length, `#851/#852` nuclear density reach, `#853/#854` `size_t` / `>INT_MAX` RMI messages, and `#856` `-ffast-math`-safe IEEE-754 bit-level `madness::is_finite` / `madness::is_nan`):
- **Relaxed-Math Finiteness Integration (`misc.h`)**: Replaced `std::isfinite` and `std::numeric_limits<double>::infinity()` sentinels across `windowed_quadrature.h`, `operator.h`, `windowed_convolution.cc`, `test_windowed_convolution.cc`, and `test_dirac.cc` with `madness::is_finite` (plus explicit `mu_arg_huge` range flags), ensuring runtime parameter validation, operator-bridge guards, and test assertions remain active under `-DMADNESS_RELAXED_MATH=fast` (`-ffast-math` / `-ffinite-math-only`).
- **PaRSEC Foreign-Thread Compatibility (`parsec.cc`)**: Merged `ParsecRuntime::within_task()` cleanly alongside PR `#849`'s `non_parsec_thread_es_copy` per-foreign-thread execution streams.

##### 2-Node DGX Cluster `water5` & `water47` Reassessment (`4` MPI $\times$ `8` Pthreads Across `dgx2` + `dgx`, `235` MOs)

| Structure ($N_{\text{MO}}$) | Mode | Iters (`1e-4`+`1e-6`) | Total Wall (s) | `1e-4` Span (`Coul` / `K` / `BSH`) (s) | **`1e-6` Span (`Coul` / `K` / `BSH`) (s)** | Final MO Boxes (`1e-6`) | Max Host RSS (MB) | Converged $E_{\text{tot}}$ (Ha) |
| :--- | :--- | :---: | ---: | :---: | :---: | ---: | ---: | ---: |
| **`water5`** (`25`) | Rebased Before (`NS=0`) | `8+2` | `93.70` | `48.90` (`1.41` / `29.27` / `4.61`) | `35.10` (`1.36` / `23.75` / `3.03`) | `44,496` | `4,945.6` | `-380.38040855` |
| | Prior After (`NS=1`) | `8+2` | `89.50` | `54.70` (`1.98` / `34.58` / `10.24`) | `30.40` (`0.94` / `20.19` / `3.45`) | `37,496` | `4,824.0` | `-380.38041468` |
| | **Rebased After (`NS=1`)** | **`8+2`** | **`86.80` (`1.08x`)** | **`47.80`** (`1.78` / **`27.03`** / **`5.73`**) | **`29.40` (`1.19x`)** (**`0.82`** / **`19.62`** / `3.07`) | **`37,496` (`-15.7%`)** | **`4,812.1` (`-2.7%`)** | **`-380.38041475`** (`-6.2 μEₕ`) |
| **`water47`** (`235`) | Baseline Before (`NS=0`) | `14+3` | `5,456.60` | `3,186.50` (`8.85` / `2636.25` / `136.43`) | `2,209.70` (`10.41` / `1876.53` / `144.78`) | `654,912` | `65,899.0` | `-3575.06782624` |
| | Prior After (`NS=1`) | `14+3` | `5,869.90` (`0.93x`) | `3,601.10` (`22.74` / `2886.01` / `356.76`) | `2,261.80` (`9.95` / `1939.64` / `146.25`) | `634,960` | `60,646.0` | `-3575.06784622` |
| | **Rebased After (`NS=1`)** | **`14+3`** | **`5,484.30` (`1.00x`)** | **`3,249.00`** (`18.87` / `2688.47` / **`145.95`**) | **`2,172.70` (`1.02x`)** (**`8.59`** / **`1866.06`** / **`125.71`**) | **`635,008` (`-3.0%`)** | **`62,512.7` (`-5.1%`)** | **`-3575.06784685`** (`-20.6 μEₕ`) |

- On **`water47`** (`141` atoms, `470` electrons, `235` MOs), the multi-center refinements cut `MADNESS_WINDOWED_NS=1` wall time by **`385.6 s` (`6.4 min`)** (`5,869.9 s -> 5,484.3 s`, `1.00x` parity with Legacy `5,456.6 s`), accelerating `1e-4` `Apply BSH` by **`2.44x`** (`356.76 s -> 145.95 s`) and outperforming Legacy across all three operators in the `1e-6` production protocol (`2,172.7 s` vs. `2,209.7 s`) while saving **`-3.39 GB` (`-5.1%`) Peak Host RSS** and **`-3.0%` MO leaf boxes**.

---

### 6.9 Multi-Rank All-Electron 4-Component DHF Scaling Suite (`DFdriver` on `Ne`, `Ar`, and `Kr`, `k = 8..10`, `thresh = 1e-5..1e-8`, 36-Run Matrix)

To evaluate accuracy, convergence robustness, walltime scaling, and memory footprint across atomic number $Z \in \{10, 18, 36\}$ and four decades of precision (`thresh = 1e-5 .. 1e-8`), a 36-run `DFdriver` matrix was executed on a single exclusive 1 TiB Sapphire Rapids HBM node (`xm048`: `2` $\times$ Intel Xeon CPU Max 9468, `96` physical cores, `8` SNC-4 NUMA domains) using **`8` MPI ranks $\times$ `MAD_NUM_THREADS=10`** (`--map-by ppr:1:numa --bind-to numa`, `9` workers + `1` main + `1` RMI server + `1` MPI headroom = `12` cores/NUMA, zero oversubscription; GCC 11.2.0 `-O3 -DNDEBUG -march=native`, strict IEEE-754, OpenMPI 4.1.5, static sequential Intel MKL 2020.0.2, `libxsmm 2.1.0` `HAVE_MTXMQ`, Pthreads backend).

Each atom (`Ne` $A=20$, `Ar` $A=40$, `Kr` $A=84$; Gaussian nuclei `nucleus 0`, `L = 50` Bohr, `Krestricted`, `kain`, `maxsub 5`, `max_iter 40`, `dconv 1e-4`, `convergence_criteria energy_density_residual`) started from a shared converged `moldft` archive (`aobasis 3-21g`, `protocol [1e-4, 1e-6]`, `localize canon`) and swept 4 `(k, thresh)` pairs across 3 variants: `new` (`MADNESS_WINDOWED_NS=1`, `small 1e-5`), `old_s1e-5` (`MADNESS_WINDOWED_NS=0`, `small 1e-5`), and `old_s1e-7` (`MADNESS_WINDOWED_NS=0`, `small 1e-7`). Prior to the production sweep, an 8-line multi-rank collective bug in `src/apps/dirac/DF.cc:2004-2011` (calling collective `occupieds[j][c].size()` / `max_depth()` inside `if (world.rank() == 0)`, causing `MPI_ERR_TRUNCATE` after convergence on `nranks > 1`) was fixed by moving that accumulation loop above the `rank == 0` guard. Peak node RSS was measured by summing `/proc/<pid>/status` `VmRSS` across all 8 ranks at `1 s` cadence (reported in binary `GiB`, `1 GiB = 1024 MiB`, avoiding the `18x–56x` underreporting of `DF.cc:2014`'s rank-0-only `getrusage` when `LBDeuxPmap` leaves rank 0 lightly loaded).

#### End-to-End 36-Run Summary (`old_s1e-5` $\rightarrow$ `new`; `old_s1e-7` Matches `old_s1e-5` to `0` Leaves & `< 0.3 μEₕ`)

| Atom | `(k, thresh)` | Status / Iters (`old` $\rightarrow$ `new`) | Calc Time `old` $\rightarrow$ `new` (s) | **Speedup (Tot / Iter)** | Final Leaves `old` $\rightarrow$ `new` (Ratio) | `MaxD` (`old` $\rightarrow$ `new`) | Peak Node RSS `old` $\rightarrow$ `new` (GiB, Ratio) | Converged $E_{\text{DHF}}$ `new` (Ha) | $\Delta E$ vs. CODATA-2022 `old` $\rightarrow$ `new` ($\mu E_h$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | ---: | :---: |
| **`Ne`** | `(8, 1e-5)` | `OK(6)` $\rightarrow$ **`OK(6)`** | `106.8` $\rightarrow$ **`77.7`** | **`1.37x` / `1.40x`** | `21,664` $\rightarrow$ **`13,296`** (`1.63x`) | `14` $\rightarrow$ **`18`** | `10.1` $\rightarrow$ **`7.8`** (`1.29x`) | `-128.69194408` | `+36.80` $\rightarrow$ **`-13.55`** |
| (`Z=10`) | `(8, 1e-6)` | `OK(6)` $\rightarrow$ **`OK(6)`** | `196.7` $\rightarrow$ **`95.7`** | **`2.06x` / `2.10x`** | `81,296` $\rightarrow$ **`18,656`** (`4.36x`) | `16` $\rightarrow$ **`18`** | `25.7` $\rightarrow$ **`10.5`** (`2.43x`) | `-128.69193172` | `-3.15` $\rightarrow$ **`-1.19`** |
| | `(10, 1e-7)` | `OK(6)` $\rightarrow$ **`OK(6)`** | `331.2` $\rightarrow$ **`137.6`** | **`2.41x` / `2.48x`** | `78,480` $\rightarrow$ **`20,736`** (`3.78x`) | `16` $\rightarrow$ **`19`** | `52.2` $\rightarrow$ **`15.8`** (`3.30x`) | `-128.69193067` | `+0.03` $\rightarrow$ **`-0.14`** |
| | **`(10, 1e-8)`** | **`MAX_ITER(40)`** $\rightarrow$ **`OK(7)`** | `5,657.8` $\rightarrow$ **`216.4`** | **`26.15x` / `4.75x`** | `207,280` $\rightarrow$ **`30,992`** (`6.69x`) | `18` $\rightarrow$ **`19`** | `165.5` $\rightarrow$ **`25.1`** (**`6.60x`**) | **`-128.69193053`** | `+0.017` $\rightarrow$ **`-0.003`** |
| **`Ar`** | `(8, 1e-5)` | `OK(6)` $\rightarrow$ **`OK(6)`** | `247.0` $\rightarrow$ **`169.2`** | **`1.46x` / `1.49x`** | `50,736` $\rightarrow$ **`27,088`** (`1.87x`) | `15` $\rightarrow$ **`18`** | `22.9` $\rightarrow$ **`16.2`** (`1.42x`) | `-528.68382070` | `+123.90` $\rightarrow$ **`-58.15`** |
| (`Z=18`) | `(8, 1e-6)` | `OK(6)` $\rightarrow$ **`OK(6)`** | `463.4` $\rightarrow$ **`215.2`** | **`2.15x` / `2.20x`** | `172,368` $\rightarrow$ **`42,256`** (`4.08x`) | `17` $\rightarrow$ **`19`** | `69.4` $\rightarrow$ **`22.0`** (`3.16x`) | `-528.68376969` | `-18.89` $\rightarrow$ **`-7.14`** |
| | `(10, 1e-7)` | `OK(7)` $\rightarrow$ **`OK(7)`** | `985.0` $\rightarrow$ **`368.7`** | **`2.67x` / `2.73x`** | `181,056` $\rightarrow$ **`44,288`** (`4.09x`) | `17` $\rightarrow$ **`19`** | `134.6` $\rightarrow$ **`33.9`** (`3.98x`) | `-528.68376316` | `+0.43` $\rightarrow$ **`-0.61`** |
| | **`(10, 1e-8)`** | **`MAX_ITER(40)`** $\rightarrow$ **`OK(8)`** | `14,091.1` $\rightarrow$ **`567.1`** | **`24.85x` / `5.17x`** | `455,248` $\rightarrow$ **`63,728`** (`7.14x`) | `18` $\rightarrow$ **`20`** | `430.5` $\rightarrow$ **`45.5`** (**`9.46x`**) | **`-528.68376257`** | `-0.021` $\rightarrow$ **`-0.021`** |
| **`Kr`** | `(8, 1e-5)` | `OK(7)` $\rightarrow$ **`OK(7)`** | `835.6` $\rightarrow$ **`552.3`** | **`1.51x` / `1.53x`** | `137,488` $\rightarrow$ **`66,224`** (`2.08x`) | `16` $\rightarrow$ **`19`** | `62.4` $\rightarrow$ **`33.2`** (`1.88x`) | `-2788.8613390` | `+534.96` $\rightarrow$ **`-720.84`** |
| (`Z=36`) | `(8, 1e-6)` | `OK(7)` $\rightarrow$ **`OK(7)`** | `1,563.6` $\rightarrow$ **`698.8`** | **`2.24x` / `2.30x`** | `393,456` $\rightarrow$ **`99,856`** (`3.94x`) | `18` $\rightarrow$ **`19`** | `164.4` $\rightarrow$ **`55.0`** (`2.99x`) | `-2788.8606689` | `-198.34` $\rightarrow$ **`-50.74`** |
| | `(10, 1e-7)` | `OK(11)` $\rightarrow$ **`OK(9)`** | `4,485.4` $\rightarrow$ **`1,354.3`** | **`3.31x` / `2.78x`** | `392,352` $\rightarrow$ **`97,072`** (`4.04x`) | `17` $\rightarrow$ **`19`** | `347.5` $\rightarrow$ **`77.4`** (`4.49x`) | `-2788.8606201` | `+0.26` $\rightarrow$ **`-1.94`** |
| | **`(10, 1e-8)`** | **`OOM(it 5)`\*** $\rightarrow$ **`OK(11)`** | `4,521.8*` $\rightarrow$ **`2,324.6`** | **`>1.94x` / `5.07x`** | `1,313,824*` $\rightarrow$ **`145,728`** (`9.02x`) | `19*` $\rightarrow$ **`20`** | `968.8*` $\rightarrow$ **`122.1`** (**`>7.93x`**) | **`-2788.8606182`** | `+54.76*` $\rightarrow$ **`-0.04`** |

*\*Both `Kr (10, 1e-8)` legacy runs (`old_s1e-5` and `old_s1e-7`) were OOM-killed (`rc=137`, SIGKILL on rank 1 / rank 2) during Iteration 5 `Diagonalizing -> Applying Transformation` after `4,521.8 s` / `4,684.5 s` and `968.8 GiB` peak node RSS; Iteration 4 completed with `1,313,824` / `1,325,648` spinor leaves (`9.02x` / `9.10x` larger than `new`'s converged `145,728` leaves). Across all 12 `(atom, k, thresh)` pairs, `old_s1e-7` finished within `< 1.9%` walltime of `old_s1e-5` (`26.35x` Ne `1e-8`, `25.12x` Ar `1e-8`, `3.37x` Kr `1e-7`, `5.15x` per-iter Kr `1e-8` before OOM).*

#### Per-Iteration Stage Speedup (`old_s1e-5 / new`) & Direct vs. Cascading Cost Breakdown

| Atom | `(k, thresh)` | `Diag` | **`BSH`** | `KAIN` | `Ortho` | `Exch` | `Coul` | `Energies` | `LB` | **Mean Iter** | `BSH` % (`old` / `new`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Ne` | `(8, 1e-5)` $\rightarrow$ `(10, 1e-8)` | `1.22x` $\rightarrow$ `4.28x` | **`1.83x` $\rightarrow$ `6.73x`** | `1.19x` $\rightarrow$ `5.58x` | `1.18x` $\rightarrow$ `2.80x` | `1.37x` $\rightarrow$ `2.72x` | `1.25x` $\rightarrow$ `4.68x` | `1.21x` $\rightarrow$ `3.22x` | `0.66x` $\rightarrow$ `4.91x` | **`1.40x` $\rightarrow$ `4.75x`** | `30.9%–55.1%` / `23.6%–38.9%` |
| `Ar` | `(8, 1e-5)` $\rightarrow$ `(10, 1e-8)` | `1.27x` $\rightarrow$ `5.86x` | **`1.97x` $\rightarrow$ `7.24x`** | `1.27x` $\rightarrow$ `7.92x` | `1.27x` $\rightarrow$ `3.83x` | `1.47x` $\rightarrow$ `3.06x` | `1.20x` $\rightarrow$ `4.45x` | `1.29x` $\rightarrow$ `3.64x` | `0.88x` $\rightarrow$ `8.64x` | **`1.49x` $\rightarrow$ `5.17x`** | `29.1%–47.5%` / `22.1%–33.9%` |
| `Kr` | `(8, 1e-5)` $\rightarrow$ `(10, 1e-8)`\* | `1.34x` $\rightarrow$ `2.87x` | **`2.11x` $\rightarrow$ `8.10x`** | `1.30x` $\rightarrow$ `4.12x` | `1.33x` $\rightarrow$ `5.64x` | `1.47x` $\rightarrow$ `4.34x` | `1.25x` $\rightarrow$ `5.95x` | `1.34x` $\rightarrow$ `4.66x` | `2.00x` $\rightarrow$ `6.94x` | **`1.53x` $\rightarrow$ `5.07x`** | `23.7%–40.3%` / `17.2%–25.2%` |

#### Exact CODATA-2022 vs. CODATA-1986 Hellmann–Feynman Verification (from Converged `(10, 1e-8) new` Logs)

Evaluating the exact Dirac–Fock Hellmann–Feynman derivative $\frac{dE_{\text{DHF}}}{dc} = \frac{E_{\text{kin}}}{c} - 2c \sum_i n_i (\|\psi_{i,3}\|^2 + \|\psi_{i,4}\|^2)$ directly from the converged `(10, 1e-8) new` kinetic energies and small-component norms reconciles MADNESS (`DFParameters.h:126`, CODATA-2022 $c_{2022} = 137.03599917697017$) with the CODATA-1986 Gaussian-nucleus literature references ($c_{1986} = 137.0359895$, $\Delta c = +9.677 \times 10^{-6}$ a.u.) across a `260x` dynamic range:

| Atom | Lit1986 Ref (Ha) | $\frac{dE_{\text{DHF}}}{dc}$ (Ha/a.u.) | Predicted $\Delta E_c$ ($\mu E_h$) | CODATA-2022 Ref (Ha) | Observed `E_new - Lit1986` ($\mu E_h$) | **Residual `E_new - Lit2022` ($\mu E_h$)** | 11-Sig-Fig Print Rounding |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **`Ne`** | `-128.6919305477` | `+0.002120` | **`+0.0205`** | `-128.6919305272` | `+0.0177` | **`-0.0028`** | `±0.0050 μEₕ` |
| **`Ar`** | `-528.6837628150` | `+0.027474` | **`+0.2659`** | `-528.6837625491` | `+0.2450` | **`-0.0209`** | `±0.0050 μEₕ` |
| **`Kr`** | `-2788.8606235370` | `+0.556029` | **`+5.3807`** | `-2788.8606181563` | `+5.3370` | **`-0.0437`** | `±0.0500 μEₕ` |

#### Key Scientific & Engineering Findings

1. **100% Convergence vs. Legacy `erf` $\times$ `apply_T` Residual Floor & 1 TiB OOM**: All `12 / 12` `new` runs converged cleanly in **`1.89 h` (`113.6 min`) aggregate wall time**, whereas the `24` `old` runs consumed **`18.76 h`** and failed on `6 / 6` `(10, 1e-8)` runs. Under `old`, exterior polynomial extrapolation across ungraded octree jumps injects `erf` interface discontinuities that `apply_T` ($c^2 \approx 18,779$) amplifies into an irreducible BSH residual floor on `1s` (`1.06–1.87e-6` on Ne, `1.86–6.71e-6` on Ar), permanently blocking `max_bsh_residual <= 100 * thresh = 1.00e-6` for `33+` iterations (`MAX_ITER=40`) and adding `+2` stalled iterations even on `Kr (10, 1e-7)`. On `Kr (10, 1e-8)`, legacy valence/semi-core tree bloat drives live distributed octree nodes from `350k` $\to$ `2.76M` $\to$ `5.77M` $\to$ `13.04M` $\to$ `20.58–20.66M` across iters 1–4 before exhausting `968.8 GiB` during Iteration 5 `Diagonalizing -> Applying Transformation`, whereas `new` plateaus stably at `145,728` leaves / `2.57M` distributed nodes / `122.1 GiB`.
2. **Valence/Semi-Core Tree Bloat Drives Cascading Speedups & `28x–32x` Lower MPI Traffic**: At `(10, 1e-8)`, legacy tree bloat is worst on smooth outer/valence shells despite **shallower** `MaxD` (`Ne 2p1/2`: `8.59x`, `MaxD 14` vs. `17`; `Ar 3p1/2`: `10.38x`, `MaxD 14` vs. `17`; `Kr 3s1/2 / 4s1/2 / 4p1/2`: `11.23x / 10.35x / 10.06x`, `1–3` levels shallower). Eliminating this bloat via Windowed NS accelerates not only `BSH` (`1.83x–8.10x`, `10.95x` on Kr iter 4) but every downstream stage (`Exchange`, `Diag`, `KAIN`, `Coul`, `Ortho`, `Energies`, `LB`) and cuts systemwide MPI/RMI traffic **`31.9x`** on `Ne (10, 1e-8)` (`104.3` vs. `3,324.8 GiB`) and **`27.6x`** on `Ar (10, 1e-8)` (`271.0` vs. `7,487.8 GiB`). With `BSH` tamed, `Exchange` (`93.3 s/iter`, `47%` of iter time on `Kr 1e-8 new`) becomes the primary target for future heavy-atom optimization.
3. **Why `small = 1e-5` vs. `small = 1e-7` Is Negligible for Gaussian Nuclei**: Across all 12 pairs, `old_s1e-7` vs. `old_s1e-5` shows `0` leaf delta on all 11 completed runs, `< 1.9%` walltime difference, and `|ΔE_tot| <= 0.01 μEₕ` (Ne), `<= 0.02 μEₕ` (Ar), and `<= 0.20–0.30 μEₕ` (Kr) (from cancelling `±0.1`, `±1.5`, and `±42–58 μEₕ` shifts in `E_kin`/`E_nuc`), because legacy `GFit` at `small = 1e-5` already spans up to $\alpha_{\max} = 1.73\text{--}2.94 \times 10^{11}\text{ Bohr}^{-2}$—`330x–1,250x` sharper than physical Gaussian nuclear exponents $\alpha_{\text{nuc}} = \xi^2 \in \{5.21, 3.57, 2.35\} \times 10^8\text{ Bohr}^{-2}$ (which become *wider* as $A^{1/3}$ grows).
4. **Monotonic `10x–44x`/Decade Convergence & Second-Order `E_tot` Stationarity**: Relative to the CODATA-2022 limit, `new` converges strictly monotonically from below across all 4 thresholds (`Ne: -13.55 -> -1.19 -> -0.14 -> -0.003 μEₕ`; `Ar: -58.15 -> -7.14 -> -0.61 -> -0.021 μEₕ`; `Kr: -720.84 -> -50.74 -> -1.94 -> -0.044 μEₕ`) due to the non-variational $O(\text{thresh})$ ABGV derivative bias under `truncate_mode = 0`, whereas `old` exhibits large positive cusp under-resolution errors at `(8, 1e-5)` (`+36.8`, `+123.9`, `+535.0 μEₕ`) and sign-oscillating cancellation thereafter. Meanwhile, `dconv = 1e-4` permits substantial first-order virial relaxation between `E_kin` and `E_nuc` (`±87 μEₕ` Ne, `±1.3 mHa` Ar, `±64.5 mHa` Kr from iter 7 to iter 11) that cancels to `< 0.1 μEₕ` in `E_tot`.

---

### 6.10 Multi-Rank Downstream MPQC 4 DHF Scaling Suite (`mra::DiracSPSolver` on `Ne`, `Ar`, and `Kr`, 36-Run Matrix & Upstream MPQC `fence=false` Diagnosis)

To validate downstream multi-rank scaling and wavelet-order sensitivity in unmodified **MPQC 4** (`ValeevGroup/mpqc4` `master` @ `658d29b8`, `MPQC_MADCHEM=ON`, GCC 13.2.0, OpenMPI 4.1.6, sequential Intel MKL 2020.0.2, Libint2 `2.14.1` `ano-rcc-mb`, `MADNESS_TASK_BACKEND=Pthreads`, strict IEEE-754), a 36-run Gaussian-nucleus DHF matrix (`Ne` 14, `Ar` 14, `Kr` 8; `units: "2022CODATA"`, `L = 50`, `lo = 1e-5`, `small_component_factor = 50`, `truncate_mode = 0`, `property.precision = 2 * eps`) was executed on the same exclusive 1 TiB Sapphire Rapids HBM topology (`xm048` / `xm045`, `8` MPI ranks $\times$ `MAD_NUM_THREADS=10`, zero oversubscription), pairing `new` (`MADNESS_WINDOWED_NS=1`) against `old` (`MADNESS_WINDOWED_NS=0`) across default `Context::default_k(eps)` (`1e-5 -> 8`, `1e-6 -> 8`, `1e-7 -> 10`) and explicit `k = 6, 8, 10` overrides.

#### Multi-Rank MPQC `fence=false` Deadlock Diagnosis (Diagnostic-Only `eff_fence` Test Build, Reverted from MADNESS)

During the initial `Ar`/`Kr` multi-rank sweep, `4 / 18` `new` runs (`Ar 1e-6 k=8`, `Ar 1e-6 k=10`, `Kr 1e-6 k=10`, `Kr 1e-7 k=10`) aborted (`rc = 134`, `SIGABRT`) inside MPQC's `bsh_update` with `50–65` `!!MADNESS: Hung queue?` lines and `40–57` pending tasks per rank in `WorldTaskQueue::fence()`. Enlarging RMI buffers (`MAD_BUFFER_SIZE=16M, MAD_RECV_BUFFERS=128`, adding `+13–29 GiB` static RSS) still hung identically on both Kr `k=10` runs, isolating the true root cause: MPQC's `mpqc/math/mra/ops/arith.h:347-350` is the **only** `SeparatedConvolution` caller passing `fence = false` (incidentally masked under Legacy `mra.h:2508-2517`'s internal world fence). Under `MADNESS_WINDOWED_NS=1`, honoring `fence = false` leaves `restore_windowed_ns_input_3d(..., false)` and `result.reconstruct(false)` unfenced across concurrent component updates on `world.size() > 1`. A temporary diagnostic test build (used solely for Job `2483260` on the two retried Kr `k=10` runs) forced `eff_fence = fence || (world.size() > 1)` at exit and confirmed the root cause (`21 / 21` Kr `k=10` iterations converged cleanly with `0` warnings, default RMI buffers, and zero overhead). That diagnostic `eff_fence` override was **reverted from MADNESS** so MADNESS continues honoring callers' explicit `fence` argument while MPQC developers fix the unfenced `apply(..., fence=false)` caller in `arith.h:347-350`.

#### End-to-End 36-Run MPQC Summary (`36 / 36` Converged; Aggregate Task Time `7.28 h` `new` vs. `21.15 h` `old` = **`2.90x`**)

| Atom | Config (`eps, k`) | Iters (`old` $\rightarrow$ `new`) | Task Time `old` $\rightarrow$ `new` (s) | **Speedup (`old/new`)** | Peak Node RSS `old` $\rightarrow$ `new` (GiB, Ratio) | Key Stage Speedups (`BSH` / `T` / `K` / `sym`) | Converged $E_{\text{DHF}}$ `new` (Ha) | $\Delta E$ vs. CODATA-2022 `old` $\rightarrow$ `new` ($\mu E_h$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | ---: | :---: |
| **`Ne`** | `(1e-5, k=8 def)` | `6` $\rightarrow$ `6` | `365.7` $\rightarrow$ **`257.0`** | **`1.42x`** | `10.8` $\rightarrow$ `11.9` (`0.90x`) | `2.33x` / `1.00x` / `1.28x` / `0.86x` | `-128.69195921` | `+2.79` $\rightarrow$ `-28.68` |
| (`Z=10`) | `(1e-5, k=6 / k=10)` | `6/6` $\rightarrow$ `7/6` | `149.0/380.0` $\rightarrow$ **`148.5/294.4`** | **`1.00x` / `1.29x`** | `9.0/15.4` $\rightarrow$ `9.9/16.6` | `0.94x/1.84x` BSH | `-128.69193136` / `93357` | `-4.71/+9.90` $\rightarrow$ `-0.83/`**`-3.04`** |
| | `(1e-6, k=8 def / k=10)` | `8/8` $\rightarrow$ `8/8` | `842.0/656.1` $\rightarrow$ **`497.9/468.6`** | **`1.69x` / `1.40x`** | `16.7/18.9` $\rightarrow$ **`13.6`**/`20.0` (`1.23x`/`0.95x`) | `2.06x/2.10x` BSH | `-128.69193050` / `93150` | `-0.57/+0.73` $\rightarrow$ **`+0.03`**/`-0.97` |
| | `(1e-7, k=8 / k=10 def)` | `9/9` $\rightarrow$ `9/9` | `3,587.1/2,062.7` $\rightarrow$ **`974.6/690.7`** | **`3.68x` / `2.99x`** | `71.0/70.6` $\rightarrow$ **`19.6/23.2`** (**`3.63x`/`3.04x`**) | `3.13x` / `5.26x` / `2.22x` / `3.25x` (`k=10`) | **`-128.69193058`** | `-0.052` $\rightarrow$ **`-0.055`** (`k=10`) |
| **`Ar`** | `(1e-5, k=8 def)` | `6` $\rightarrow$ `6` | `812.3` $\rightarrow$ **`564.4`** | **`1.44x`** | `17.7` $\rightarrow$ `18.9` (`0.93x`) | `2.47x` / `0.95x` / `1.34x` / `0.86x` | `-528.68384432` | `-79.82` $\rightarrow$ `-81.77` |
| (`Z=18`) | `(1e-5, k=6 / k=10)` | `6/7` $\rightarrow$ `7/7` | `373.2/962.0` $\rightarrow$ **`338.5/731.9`** | **`1.10x` / `1.31x`** | `14.7/25.9` $\rightarrow$ `14.1/28.5` | `1.05x/1.89x` BSH | `-528.68372843` / `77608` | `-71.18/-77.89` $\rightarrow$ `+34.12/`**`-13.53`** |
| | `(1e-6, k=8 def / k=10)` | `8/8` $\rightarrow$ `8/8` | `2,292.8/1,516.0` $\rightarrow$ **`1,109.5/1,032.7`** | **`2.07x` / `1.47x`** | `40.1/34.5` $\rightarrow$ `36.2†/48.0†` (`~2.07x`/`~0.99x` def RMI) | `2.29x` / `2.33x` / `2.10x` / `2.47x` (`k=8`) | `-528.68376123` / `76592` | `-8.81/+0.58` $\rightarrow$ **`+1.32`**/`-3.37` |
| | `(1e-7, k=8 / k=10 def)` | `9/9` $\rightarrow$ `9/9` | `10,058.1/6,046.0` $\rightarrow$ **`2,253.3/1,655.4`** | **`4.46x` / `3.65x`** | `181.9/227.4` $\rightarrow$ **`36.1/47.7`** (**`5.04x`/`4.76x`**) | `3.49x` / `6.63x` / `2.91x` / `4.08x` (`k=10`) | **`-528.68376284`** | `+0.33` $\rightarrow$ **`-0.29`** (`k=10`) |
| **`Kr`** | `(1e-5, k=8 def)` | `7` $\rightarrow$ `7` | `2,639.5` $\rightarrow$ **`1,855.8`** | **`1.42x`** | `35.5` $\rightarrow$ `36.2` (`0.98x`) | `2.49x` / `0.90x` / `1.34x` / `1.00x` | `-2788.86042146` | `-1094.24` $\rightarrow$ `+196.69` |
| (`Z=36`) | `(1e-6, k=8 def / k=10)` | `11/10` $\rightarrow$ `10/10` | `9,533.9/5,826.1` $\rightarrow$ **`4,042.6/3,487.6`** | **`2.36x` / `1.67x`** | `117.5/86.2` $\rightarrow$ **`53.6/80.3`** (`2.19x`/`1.07x`) | `2.75x` / `2.90x` / `2.24x` / `2.73x` (`k=8`) | `-2788.86064843` / `66181` | `+19.90/+13.02` $\rightarrow$ `-30.27`/`-43.65` |
| | **`(1e-7, k=10 def)`** | `12` $\rightarrow$ **`11`** | `28,047.6` $\rightarrow$ **`5,813.7`** | **`4.82x`** | `788.6` $\rightarrow$ **`109.8`** (**`7.18x`**) | **`4.34x` / `9.67x` / `3.50x` / `6.51x`** | **`-2788.86062099`** | `-3.30` $\rightarrow$ **`-2.83`** |

*†`Ar 1e-6 k=8` and `k=10` `new` completed in the `MAD_BUFFER_SIZE=16M, MAD_RECV_BUFFERS=128` diagnostic job (`+16.8 / +13.0 GiB` static RMI buffer overhead over default-buffer peaks of `19.4 / 35.0 GiB`).*

#### Key MPQC Findings & Cross-Comparison with Sec 6.6/6.8.3 and `DFdriver` (Sec 6.9)

1. **Exact Cross-Architecture Energy Reproducibility & Steeper Multi-Rank Speedup**: On `Ne (8, 1e-5)`, `8`-rank Sapphire Rapids reproduces Sec 6.8.3's `1`-rank ARM DGX converged energies to all 11 digits (`old`: `-128.6919277369` vs. `-128.69192774`; `new`: `-128.6919592077` vs. `-128.6919592052`, `2.5 nHa`), while walltime speedup jumps from `1.09x` (`1` rank) to **`1.42x` (`8` ranks)** because Legacy `BSH` suffers heavy fine-grained RMI overhead (`48.6%` of `old` vs. `2.33x` faster coalesced halo `BSH` in `new`).
2. **Cascading Non-Convolution Speedups on Heavy Atoms**: At `Kr (10, 1e-7)`, eliminating Legacy `erf` tree bloat accelerates not only `BSH` (`4.34x`) and `K` (`3.50x`), but drives **`9.67x` faster `T` (`6,114 -> 633 s`)**, **`6.78x` faster `J`**, **`6.51x` faster `sym` (`3,837 -> 590 s`)**, and **`7.18x` lower Peak Node RSS (`788.6 -> 109.8 GiB`, saving `678.8 GiB`)**.
3. **$(k, \epsilon)$ Undersampling & $p$-vs-$h$ Crossover Already Passed at `eps = 1e-6`**: At `eps = 1e-5`, `k = 6` suffers `1–2 mHa` cancelling kinetic/nuclear component errors and late-SCF oscillation, while raising `k = 8 -> 10` shrinks unmodified MPQC's un-tightened `eps_bsh == eps` bias **`9.4x` on Ne** (`-28.68 -> -3.04 μEₕ`) and **`6.0x` on Ar** (`-81.77 -> -13.53 μEₕ`). At **`eps = 1e-6`**, **`k = 10` is strictly faster than MPQC's `default_k(1e-6) = 8` on all three atoms** for both `new` (`1.06x` Ne, `1.07x` Ar, `1.16x` Kr) and `old` (`1.28x`, `1.51x`, `1.64x`, saving `31.3 GiB` RAM on Kr).
4. **Cross-Comparison vs. `DFdriver` (Sec 6.9)**: Across all 9 shared default-`k` points, Kramers-restricted `DFdriver` with batched `vmra` calls is `3.3x–5.8x` faster than MPQC `new` (`Kr 1e-7`: `1,354` vs. `5,814 s`, `77.4` vs. `109.8 GiB`), while MPQC realizes an even larger `Windowed NS` gain at `1e-7` (`4.82x` time / `7.18x` RSS vs. `3.31x` / `4.49x` in `DFdriver`) because Legacy tree bloat multiplies across unbatched full-spinor operations.

---

### 6.11 Relaxed-Math (`-DMADNESS_RELAXED_MATH=fast`) Evaluation, PR `#861` Review & CI Fixes (`7b8a3c014`), and Post-Fix Verification

#### 6.11.1 `-DMADNESS_RELAXED_MATH=fast` vs. `strict` (`-DMADNESS_TARGET_ARCH=native`) Benchmarks

On identical exclusive 1 TiB Cache-mode Sapphire Rapids HBM nodes (`xm047` / `xm048`, `8` MPI ranks $\times$ `MAD_NUM_THREADS=10`, GCC 11.2.0 `-O3 -DNDEBUG -std=c++20 -march=native`, OpenMPI 4.1.5, sequential Intel MKL 2020.0.2, `HAVE_MTXMQ=ON`), we compared `MADNESS_RELAXED_MATH=fast` (which adds `-ffast-math`, flipping 9 GCC subflags including `-fcx-limited-range`, `-fassociative-math`, `-ffinite-math-only`, and `-fno-math-errno`) against `strict` across `water20 madqc` (`4` runs: `strict`/`fast` $\times$ `NS=1`/`0`) and `Ne`/`Ar` `DFdriver` (`20` runs: `new` `1e-5..1e-8` and `old_s1e-5`/`old_s1e-7` `1e-5..1e-7`, plus an `xm047` `strict` node-parity check at `77.15` vs. `xm048` `77.71 s` = `-0.72%`, exact energy and `13,296` leaves):

- **Complex 4-Component `DFdriver` (`20 / 20` Converged, `20 / 20` Exact 10-Digit Energy Matches, `0` Warnings)**:
  - **`new` (`NS=1`, `8` runs)**: **`1.047x–1.080x`** `calc_time` speedup (`geomean 1.066x`, aggregate `1,847.6 -> 1,728.9 s` = **`1.069x`**).
  - **`old` (`NS=0`, `12` runs)**: **`1.060x–1.125x`** `calc_time` speedup (`geomean 1.095x`, aggregate `4,686.1 -> 4,242.4 s` = **`1.105x`**).
  - **Per-Stage Mechanism (`strict / fast` geometric mean, `new` / `old`)**: **`KAIN` `1.430x` / `1.531x`** (up to `1.661x` on `Ar 1e-7 old`), **`Orthonormalizing` `1.166x` / `1.231x`**, **`Diagonalizing` `1.111x` / `1.146x`**, **`Energies` `1.114x` / `1.145x`**, and **`BSH` `1.079x` / `1.122x`**—driven by `-fcx-limited-range` eliminating libgcc `__muldc3`/`__divdc3` Annex G branch calls on `std::complex<double>` ops and `-fassociative-math` enabling AVX-512 complex vectorization. Meanwhile, **`Exchange` (`1.018x` / `1.016x`)** and **`Coulomb` (`1.021x` / `1.023x`)** shift only `~1–2%` because runtime-JITted libxsmm `mTxmq` kernels and MPI/RMI halo exchange are invariant to `-ffast-math`. Leaves were identical on `18 / 20` runs (`-16` leaves on `Ne`/`Ar` `1e-8 new`), with Peak Node RSS within `-2.3%..+4.2%`.
- **Real-Valued `water20 madqc` HF (`10+3` Iters, `0` Warnings)**:
  - External walltime shifted `392.48 -> 389.03 s` (**`1.009x`**, `ΔE = +0.16 μEₕ`) for `NS=1` and `317.72 -> 300.32 s` (**`1.058x`**, `ΔE = -0.0065 μEₕ`) for `NS=0`, while summing all non-overlapping SCF timers yields **`1.007x` (`365.85 -> 363.42 s`)** for `NS=1` and **`1.002x` (`281.76 -> 281.18 s`)** for `NS=0` (confirming real `double` HF compute kernels are libxsmm/RMI-dominated and gain `< 0.7%` from `-ffast-math`; the extra `NS=0` external delta came from startup/teardown variance).
  - *(Note on 8-rank `water20` `NS=1` vs. `NS=0` after rebase onto `master` PR `#855`: `hfex_apply_screen=true` default on `NS=0` accounts for `+8.6 s` in `HF exchange` [`153.68` vs. `145.08 s`], while 8-rank lockstep `Apply BSH` batching accounts for `+76.6 s` [`123.37` vs. `46.76 s`], even as `NS=1` retains `-3.4%` fewer `1e-6` MO boxes [`234,344` vs. `242,704`] and `-8.1 μEₕ` lower energy.)*

#### 6.11.2 PR `#861` Review Fixes & CI / Multi-Rank Resolution (`780663fda`, `46f1a97fe`, `7b8a3c014`)

After rebasing `pr-large-exponent-ops` onto `origin/master` (`96bbc9f47`), all 13 PR `#861` review items (2 already committed in `780663fda` [`DFKramers.h:346` `madness::is_finite(c)` KAIN guard] and `46f1a97fe` [`dirac-hatom.cc:789-795` collective hoist]; 1 intentionally declined `[3]` preserving explicit `fence` forwarding in `mra.h:2465`; 10 resolved in `7b8a3c014`) and all 4 CI/multi-rank failures were fixed in `7b8a3c014` (`11` files, `+816 / -171`):

1. **CI Fixes (`4 / 4`)**:
   - **Debug `WorldObject` Tombstones & Gate 4f Lifetime (`test_windowed_convolution.cc`)**: Count live `WorldObject` handles (`ptr_from_id<void>(id) != nullptr`) in Gate 4b/4b.2 and keep `nested_batch[idx]` alive until after `world.gop.fence()`.
   - **Empty `ApplyScreenHandle` Serialization (`applyscreen.h:51-54`)**: Changed unconditional throw to `MADNESS_CHECK_THROW(!screen_, ...)` so empty handles serialize as a 0-byte no-op on `mpirun -np 2 ./testsuite` (`apply_randomize=true`) while non-empty handles still throw.
   - **Multi-Rank Step 2 vs. Step 3 Halo Buffer Race (`windowed_ns_halo.h`)**: Added dedicated `parent_masks_` buffer (`recv_parent_masks` / `take_parent_masks`) on `WindowedNSHaloExchange<T>` for `build_distributed_lockstep` Step 2 (`0` extra fences; resolved Release `test_windowed_convolution_mpi2` Gate 4d `3.87e-7` error on macOS & Ubuntu down to `3.65e-15`–`4.11e-15`).
   - **Root-Only Leaf `remove_internal_coefficients` (`mraimpl.h:1624-1637`)**: Restored a root-only leaf's `(2k)^NDIM` coeff back to `k^NDIM` via `copy(root.coeff()(cdata.s0))` when transitioning from `nonstandard_with_leaves` back to `reconstructed` (fixes repeated `make_nonstandard(true) -> reconstruct()` cycles on `f ≡ const` under `np >= 2`).
2. **Review Items (`[4]–[13]` + Gate 4g Regressions)**:
   - `[4]` Exterior-boundary 1D GC correction (`LegendreMomentOp::make_boundary_MT` with reference-stable `std::deque` GL cache + per-axis `!is_per[d]` periodic BC guard) and `CustomGaussian` `n_spiky` boundary-flux cap (`0%` overhead on SCF orbitals vanishing on $\partial\Omega$); `[5]` max operator pruning bound across all plans sharing a compressed MPI batch input; `[6]`/`[13]` alias-safe destructive compressed pre-pruning and same-world/subworld caller handle clearing; `[7]` `set_eps_loc(tol)` plan/stencil cache refresh; `[8]` atomic `World::obj_id`; `[9]` dynamically-growing worker slot free-list + wait-free block-chunked `DynamicSlotArray` (up to `65,536` slots); `[10]` log-space ultra-diffuse `CustomGaussian` overflow guard; `[11]` `finalize()` in `large_exp.cc`; `[12]` `ENVIRONMENT "MAD_SMALL_TESTS=1"` on short CTest `test_windowed_convolution` entries; plus Gate 4g regression tests.

#### 6.11.3 Updated Verification Results (Live GitHub CI `30 / 30` Green + Local Debug/Release & `xm047` HBM Retest)

- **Live GitHub Actions CI on `7b8a3c014`**: **`30 / 30` PASSED** (`0` failing, `0` cancelled, `0` skipped) across `Self-hosted PR Build` (`short`, `long`, `qctest` for `GENTENSOR=OFF` & `ON`), `macos-latest` & `ubuntu-24.04` Debug/Release Threads (PR & Push), and all `16` `OneTBB` & `PaRSEC` jobs.
- **Local SLURM Correctness Suite (Sapphire Rapids HBM, `2520630` / `2520650` / `2520684`)**:
  - `build-debug` (`GENTENSOR=ON`, `assert`): `test_windowed_convolution` **`83/83`** (`np=1`, `65.3 s`) & **`82/82`** (`np=2`, `91.8 s`, Gate 4d `3.65e-15`), `test_apply_screen` PASS, `ctest -L short -R 'madness/test/mra'` **`42/42` PASS**.
  - `build-fast` (`Release`, `-ffast-math -march=native`): Step 6 `mpirun -np 2 -x MAD_NUM_THREADS=14 ./testsuite` (`NS=0`, full) **PASS (`49 s`)**, `test_windowed_convolution` **`83/83`** & **`133/133`** (`np=1`), **`82/82`** & **`132/132`** (`np=2`, Gate 4d `4.11e-15`), `ctest -L short -R 'madness/test/mra'` **`42/42` PASS**.
- **Post-Fix HBM Timing & Accuracy Retest (`xm047` Cache-mode 1 TiB HBM, Job `2520629`, `8` MPI $\times$ `10` threads, `16 / 16` Converged, `0` Warnings)**:

| Workload (`xm047` Cache-Mode HBM) | `NS` | `strict` (s) | `fast` Pre-Fix (s) | **`fast` Post-Fix (s)** | Post vs. Pre (`Δt%`) | `strict / Post` | Peak RSS Pre / Post (GiB) | Post Energy (Ha) (`ΔE` vs. Pre) |
| :--- |---:|---:|---:|---:|---:|---:|---:|---:|
| `water20` (`madqc`, `10+3` iters) | `1` | `392.48` | `389.03` | **`389.72`** | `+0.18%` | `1.007x` | `39.14` / `39.44` | `-1521.2817739956` (`-0.13 μEₕ`) |
| `water20` (`madqc`, `10+3` iters) | `0` | `317.72` | `300.32` | **`304.19`** | `+1.29%` | `1.044x` | `39.49` / `39.65` | `-1521.2817657425` (`+0.19 μEₕ`) |
| `DFdriver` `Ne (8, 1e-5)` / `(8, 1e-6)` | `1` | `77.71` / `95.70` | `74.19` / `89.38` | **`73.87` / `90.39`** | `-0.43%` / `+1.13%` | `1.052x` / `1.059x` | `7.8`/`7.8`, `10.5`/`10.4` | **EXACT** (`0.00e+00`) |
| `DFdriver` `Ne (10, 1e-7)` / `(10, 1e-8)` | `1` | `137.60` / `216.37` | `127.44` / `201.30` | **`131.03` / `206.36`** | `+2.82%` / `+2.51%` | `1.050x` / `1.049x` | `15.8`/`15.9`, `25.5`/`25.8` | **EXACT** (`0.00e+00`) |
| `DFdriver` `Ar (8, 1e-5)` / `(8, 1e-6)` | `1` | `169.22` / `215.22` | `160.66` / `202.71` | **`161.04` / `203.57`** | `+0.24%` / `+0.42%` | `1.051x` / `1.057x` | `15.8`/`15.9`, `21.8`/`21.7` | **EXACT** (`0.00e+00`) |
| `DFdriver` `Ar (10, 1e-7)` / `(10, 1e-8)` | `1` | `368.66` / `567.09` | `344.72` / `528.48` | **`349.86` / `539.75`** | `+1.49%` / `+2.13%` | `1.054x` / `1.051x` | `34.1`/`33.8`, `47.5`/`46.3` | **EXACT** (`0.00e+00`) |
| `DFdriver` `Ne` `old_s1e-5` (`1e-5..1e-7`) | `0` | `106.8`/`196.7`/`331.2` | `97.9`/`178.0`/`296.9` | **`97.9`/`178.8`/`296.4`** | `-0.18%..+0.43%` | `1.091x–1.118x` | `Post: 10.1/25.5/52.2` | **EXACT** (`0.00e+00`) |
| `DFdriver` `Ar` `old_s1e-5` (`1e-5..1e-7`) | `0` | `247.0`/`463.4`/`985.0` | `231.3`/`425.7`/`879.9` | **`230.2`/`425.5`/`882.7`** | `-0.48%..+0.32%` | `1.073x–1.116x` | `Post: 23.0/68.7/134.2` | **EXACT** (`0.00e+00`) |

*(All `14 / 14` post-fix `DFdriver` runs match both `strict` and pre-fix `fast` to all 10 printed energy digits with identical iteration counts, confirming zero accuracy or performance regression from the PR `#861` fixes.)*

#### 6.11.4 Second-Round PR `#861` Review Fixes (`D0–D7`) & Final Verification

Following the follow-up review by `@devreal` (`6322430688`), all 8 items (`D0–D7`) were implemented and verified:
- **`D0` (Commit History Hygiene)**: Stripped GitHub Copilot Autofix `Co-authored-by:` trailers from the two earlier Autofix commits so `origin/master..HEAD` contains zero AI trailers while preserving an identical code tree.
- **`D1` (`vmra.h:2167-2181`)**: `apply(world, op, f, screens)` checks `has_screen` via `std::any_of` and falls back to the legacy screened path whenever any active PR `#855` screen is supplied (empty `screens` retains Windowed NS); verified by Gate 4g `[D1]`.
- **`D2` (`potentialmanager.{h,cc}`, `DF.cc`, `test_dirac.cc`)**: Restored legacy `special_level` defaults (`15` Gaussian, `18` Fermi) for all unmodified callers, moved cell-width-aware auto-selection (`special_level < 0`) lazily into `special_level() const final` (eliminating stale construction-time cell capture), explicitly opted in (`-1`) in `DF.cc`, and verified defaults, lazy pre-`set_cubic_cell` adaptation, and explicit overrides in `test_dirac` (`14 / 14 PASS`).
- **`D3` (`windowed_convolution.cc`)**: Guarded `apply_pure_spiky_same_world` leaf tensor extraction with `windowed_halo_detail::extract_scaling_cube` for root-only `TreeState::nonstandard_with_leaves` `(2k)^3` tensors; verified by Gate 4g `[D3]` (`γ ∈ {1e4, 1e20}`).
- **`D4` & `D5` (`operator.h`, `windowed_convolution.cc`, `mra.h`, `vmra.h`, `large_exp_3d.cc`)**: Restricted the `SeparatedConvolution` opt-in bridge strictly to `OT_G12` and `OT_BSH` (updating `large_exp_3d.cc` to construct `WindowedSeparatedConvolution` directly and verifying in Gate 4g `[D4]`), cached `MADNESS_WINDOWED_NS` once per process, shared a single `try_get_cubic_cell_width_3d` helper, collapsed double eligibility checks in `mra.h`/`vmra.h` into single-pass `get_windowed_ns_op()` lookups, and replaced the global bridge mutex with a per-operator `mutable std::mutex windowed_ns_mtx_`.
- **`D6` (`world.h`, `worlddc.h`, `windowed_ns_halo.h`, `windowed_ns_sumfact.h`, `windowed_convolution.cc`)**: Deleted `SingleRankWorldObjLock` completely, kept `std::atomic<unsigned long> World::obj_id` in `world.h` (clarifying single-rank vs. multi-rank collective ordering), and guarded `WorldDCPmapInterface<keyT>::ptrs` with `ptrs_mutex` in `src/madness/world/worlddc.h` *(superseded in Section `6.11.7` by reverting `world.h` and `worlddc.h` completely to `origin/master` and refactoring Gate 4f so all `Function` / `WorldObject` operations remain strictly on the main thread, per `@evaleev` review comment `#4956739744`)*.
- **`D7` (`DF.cc`, `dirac-hatom.cc`, `hatom_sf_dirac.cc`)**: Fixed `ru_maxrss` unit conversion with `#ifdef __APPLE__` (bytes $\to$ MiB) vs. Linux (KiB $\to$ MiB) across all three files.
- **Verification (SLURM Job `2524145` on `xm013` [`FAILS = 0`] + companion suite `2524128` on `xm018`)**: `build-fast` `test_windowed_convolution` **`20 / 20` stress loop PASS** (`np=1`, every run `88/88`, `0` SIGSEGV), `138/138` (`np=1`, full), `87/87` & `137/137` (`np=2`, small/full); `build-debug` (`GENTENSOR=ON`, `assert`) `88/88` (`np=1`, small) & `87/87` (`np=2`, small); `test_dc`, `test_replication`, `test_world` (`np=2`, Debug & fast: `6 / 6 PASS`); `test_dirac` (`14 / 14 PASS`); `test_apply_screen` (Debug & fast PASS); `mpirun -np 2 -x MAD_NUM_THREADS=14 ./testsuite` (`NS=0`, full PASS); `large_exp_3d` (exact `652` leaves PASS); and 8-rank `DFdriver` Ne `(k=8, 1e-5, new)` (`-1.2869194408e+02 Ha`, `13,296` leaves EXACT PASS).

#### 6.11.5 Third-Round PR `#861` Finding (`@evaleev` `testbsh` Diagnosis, Native Adaptive `bmax = 4` Fix & Full `NS=0/1` MRA + HBM Verification)

Following `@evaleev`'s commit `02e4f9b18` (broadcasting `MADNESS_WINDOWED_NS` and `MADNESS_WINDOWED_MPI_BATCH_TILE` from rank 0 in `startup.cc` + `test_windowed_env.cc`) and comment `#issuecomment-7721920865` reporting `testbsh` failures at `k = 4..6` under `MADNESS_WINDOWED_NS=1`, exact numerical analysis separated two distinct causes:

1. **Why `k = 4, 5` Hit an Irreducible Floor (`2.0e-5` / `1.9e-6`) Independent of Refinement**:
   - Legacy `Displacements<3>::bmax_default()` (`displacements.h:121`) sums displacements out to `bmax = 4`, whereas the original fixed `StencilEntry1D::kMaxDisp = 2` (`windowed_ns_stencil.h`) truncated NS wavelet stencils $R(d)$ at $\lvert d\rvert \le 2$.
   - Direct evaluation of the omitted $\lvert d\rvert \ge 3$ 3D NS wavelet blocks shows peak single-term norms decaying `~10x` per order: **`k = 4`**: `1.07e-5` (`d=3 @ γ=1.00`) + `1.34e-6` (`d=4`), giving a coherent $M = 3$ sum of **`~1.8–2.0e-5`** peaking at $j = 7, 8$ ($3h \in [2.3, 4.7]$, matching the observed $r \approx 2\text{--}5$ excess) and $j = 9, 10$ Pass 4b-1 (`~10x` origin error); **`k = 5`**: `1.62e-6` $\to$ coherent floor **`~1.8–1.9e-6`**; **`k = 6`**: `2.50e-7` $\to$ **`~1.6–1.8e-7`** (`400x` below `1e-4` SCF `k = 6` protocol and `27x` below `testbsh` `qerr = 6.85e-6`); **`k = 7 / 8 / 10`**: `3.72e-8` / `4.82e-9` / `8.89e-11`.
2. **Why `k = 4, 5, 6` Exceed `2 * ferr` Even with an Exact Operator**:
   - At `L = 200`, `thresh = 1e-6`, `truncate_mode = 1`, `f = exp(-100 r^2)` is tiny (`ferr = 1.44e-6 / 1.02e-6 / 7.36e-7`) whereas `Qfunc()` spans $r \approx 1\text{--}12$ (~`100x` more boxes), so projecting and truncating exact `Qfunc()` itself incurs `qerr = 8.695e-6`, `4.542e-6`, and `6.850e-6` at `k = 4, 5, 6`. With native `bmax = 4`, Windowed NS strictly beats exact projection across **every** order `k = 4..12` (`opferr < qerr`), while producing a ~`2x` smaller tree; tightening global `dynamic_refine_factor` would unnecessarily bloat trees and slow down production SCF runs.
3. **Native Algorithmic Fix & Zero-Delta `k >= 6` Memory Guards (Zero Legacy Fallback)**:
   - **`windowed_ns_stencil.h`**: Renamed `kMaxDisp` $\to$ `kMaxDispCap = 4` (`kNumDisp = 9`), added runtime `entry.max_disp = (k < 6) ? 4 : ((k == 6 && eps < 5e-8) ? 3 : 2)` with `slot_index(disp) = disp + max_disp`, converted per-slot stencil arrays to `std::vector` sized `2 * max_disp + 1` (`+0 B` on `k >= 6`), and generalized 3D shell norms, `m_max_{T,ns}`, and all five `select_bw_*` selectors via descending `for (int sh = m_max; sh >= 2; --sh)` loops.
   - **`windowed_ns_halo.h`**: Replaced scalar `sh2_{s,4b1,refine}_thresh` with `std::array<double, kMaxDispCap + 1> sh_{s,4b1,refine}_thresh` and generalized `node_mT_and_l1`, `node_m4b1`, `node_mRefine`, `h2_mT`, and `h2_mLeaf`; kept `m2 <= 1` whenever `max_refine_cand_bw() <= 2` (bit-for-bit identical output trees on all `k >= 6`) while expanding `m2` up to `max_refine_cand_bw()` gated per shell by `sh_refine_thresh[sh]` when `k < 6`.
   - **`windowed_ns_sumfact.h`**: Accumulated per-shell `sh = 2..max_disp_lvl` thresholds in `make_radii_builder`; generalized `select_active_1d_slots`, `execute_self_box_*`, Z-weight folding, and `candidate_exceeds_tol` (`missing_sh_s_bound[sh]` / `mLeaf_h2_sh_clamped[sh]`) to `m_bw <= kMaxDispCap`; preserved three explicit zero-delta `k >= 6` memory guards (`execute_sumfact_3d` keeps 5-slot `22.5 KiB` `z_stack_buf` for `m_bw <= 2` and routes `m_bw > 2` to `scratch.z_op_buf`; `execute_sumfact_batch_3d` sizes `z_op_buf` by `2 * m_bw + 1`; `candidate_exceeds_tol` keeps `3.9 KiB` `K_stack` for `m_cand <= 2` and uses transient `K_heap` only for `m_cand > 2`).
   - **`windowed_convolution.h` & `operator.h`**: Retained native all-`k` (`k >= 1`) dispatch in `SeparatedConvolution::windowed_ns_enabled()` (no `k < 6` fallback!) and documented adaptive `max_disp` in `windowed_convolution.h`.
   - **`testbsh.cc` (refined `@evaleev` Option (a))**: Kept `opferr > 2 * ferr` untouched when `!op.windowed_ns_enabled()`; when `op.windowed_ns_enabled()` (all `k = 4..12` natively), projects & truncates `Qfunc()` to measure `qerr = qref.err(Qfunc())` and checks `opferr <= max(2 * ferr, 2 * qerr)`.
   - **`test_windowed_convolution.cc` (Gate 4g `[E1]`)**: Added direct native `k = 4` & `k = 5` `testbsh` (`mu = 1, L = 200, alpha = 100, thresh = 1e-6, tm = 1`) accuracy regression tests verifying bridge enabled, `opferr <= 1.5 * qerr`, and elimination of the `~10x` origin pointwise spike on both `np = 1` and `np = 2` (`94/94` & `144/144` on `np = 1`; `93/93` & `143/143` on `np = 2`).
   - **`test_apply_screen.cc` & `test_vectormacrotask.cc` (`NS=1` full-suite cleanliness)**: Added `P.enable_windowed_ns(false)` in `test_apply_screen.cc` (`test_shell_loop` & `main`, so it compares legacy screened vs. legacy unscreened rather than legacy screened vs. Windowed unscreened; windowed-operator screening fallback is directly tested in Gate 4g `[D1]`), and normalized `test_deferred` in `test_vectormacrotask.cc:473-476` by `std::max(1.0, norm2(universe, ref))` (matching `check_vector`/`:393` and `check`/`:418`, where `3.61e-9 / 1.22e5 = 2.95e-14` relative roundoff previously tripped an unnormalized `1e-9` absolute check).

##### Complete Verification Matrix (`build-debug GENTENSOR=ON`, `build-fast`, and `xm072` HBM Chemical Suite — Jobs `2526140`, `2526139`, `2526141`)

| Test Suite / Workload | `build-debug` (`GENTENSOR=ON`, `assert`, `2526140`, `xm074`) | `build-fast` (`Release`, `fast-math`, `native`, `2526139`, `xm078`) |
| :--- | :--- | :--- |
| `testbsh` **full** (`k=4..12`, `np=1,2`, `NS=0` & `NS=1`, native all-`k`) | **4 / 4 PASS** (`46 s`, `83 s`, `27 s`, `80 s`) | **4 / 4 PASS** — every `k=4..12` native Windowed NS beats exact projection (`opferr < qerr`: `k=4`: `8.645e-6 < 8.695e-6`, origin err `6.534e-6`; `k=5`: `4.526e-6 < 4.542e-6`, origin err `8.770e-7`; `k=6`: `6.848e-6 < 6.850e-6`; `k=7..12`: `8.45e-7 .. 8.95e-10`) |
| `testopdir` **full** (`np=1,2`, `NS=0` & `NS=1`) | **4 / 4 PASS** (`16 s`, `17 s`, `12 s`, `12 s`) | **4 / 4 PASS** |
| `test_windowed_convolution` (`small` / `full`, `np=1,2`, incl. native `k=4,5` Gate 4g `[E1]`) | **`94/94`** (`np=1`), **`93/93`** (`np=2`) PASS | **`94/94` & `144/144`** (`np=1`), **`93/93` & `143/143`** (`np=2`) PASS |
| `test_windowed_env` (`np=1,2`, from `02e4f9b18`) | **2 / 2 PASS** (`3 s`, `2 s`) | **2 / 2 PASS** (`1 s`, `2 s`) |
| `mpirun -np 2 -x MAD_NUM_THREADS=14 ./testsuite` (`NS=0` & `NS=1`, full) | *(covered in `ctest`)* | **2 / 2 PASS** (`13 s` / `13 s`) |
| `ctest -L short -R 'madness/test/mra'` (`MADNESS_WINDOWED_NS=0`) | **`46 / 46` PASS** (`1,096 s`) | **`46 / 46` PASS** (`352 s`) |
| `ctest -L short -R 'madness/test/mra'` (`MADNESS_WINDOWED_NS=1`) | **`46 / 46` PASS** (`1,113 s`) | **`46 / 46` PASS** (`320 s` — faster than `NS=0`!) |
| Examples & Dirac (`large_exp_3d`, `test_dirac` `14/14`, `hatom_sf_dirac` `NS=1`, `dirac-hatom` `Z=80 NS=1`) | — | **4 / 4 PASS** (`4 s`, `1 s`, `41 s`, `78 s`; `large_exp_3d` exact `652` leaves) |
| `water20 madqc` (`2526141`, `xm072` Flat-mode HBM, `8 × 10`, `NS=1 screen=true` / `NS=0` / `NS=1 screen=false`) | — | **3 / 3 PASS** (`765.1 s` / `626.4 s` / `849.4 s`; `D1` screened fallback saves `84.3 s` = `-9.9%` wall & `78.8 s` HFx; `E = -1521.2817753391` / `-1521.2817657349` / `-1521.2817738611 Ha`; `39.4 / 38.7 / 39.4 GiB`, zero regression) |
| `DFdriver` `Ne` (`2526141`, `xm072` Flat-mode HBM, `8 × 10`, `new` `1e-5..1e-8` + `old_s1e-5` `1e-5`) | — | **5 / 5 PASS** (**bit-for-bit exact** 10-digit energies `-128.69194408` / `-128.69193172` / `-128.69193067` / `-128.69193053` / `-128.69189373 Ha` & exact leaves `13,296` / `18,656` / `20,736` / `30,976` / `21,664`; `7.7 / 10.3 / 15.7 / 25.5 / 10.1 GiB`, `0` warnings) |

#### 6.11.6 Automated 1-Rank vs. 2-Rank CTest Parity Fixture (Follow-Up to `f4a311755`)

Following `@evaleev`'s commit `f4a311755` noting that `test_windowed_convolution`'s rank-parity check was previously a manual step not executed by CTest, 1-rank vs. 2-rank parity verification is now wired automatically into CTest:

- **`src/madness/mra/CMakeLists.txt`**: Sets `_wconv_parity_file` to `${CMAKE_CURRENT_BINARY_DIR}/test_windowed_convolution_parity.txt`, configures `madness/test/mra/test_windowed_convolution/run` with `ENVIRONMENT "MAD_SMALL_TESTS=1;MAD_WINDOWED_WRITE_PARITY=${_wconv_parity_file}"` and `FIXTURES_SETUP madness_windowed_convolution_parity`, and (under `if(ENABLE_MPI AND MPIEXEC_EXECUTABLE)`) configures `madness/test/mra/test_windowed_convolution_mpi2/run` with `ENVIRONMENT "MAD_SMALL_TESTS=1;MAD_WINDOWED_CHECK_PARITY=${_wconv_parity_file}"` and `FIXTURES_REQUIRED madness_windowed_convolution_parity` (retaining plain `MAD_SMALL_TESTS=1` in the non-MPI `else()` branch).
- **`src/madness/mra/test_windowed_convolution.cc`**: Reads `MAD_WINDOWED_WRITE_PARITY` / `MAD_WINDOWED_CHECK_PARITY` before the CLI loop (so explicit `--write-parity=` / `--check-parity=` flags still override for manual `np = 4, 8, ...` checks), broadcasts all `SuiteOptions` fields from rank 0 so every MPI rank agrees even if the launcher only forwards environment variables to rank 0, writes ledgers atomically via `.tmp` + `std::rename`, requires `!entries_.empty() && matched == entries_.size() && entries_.size() == ref.size()` plus finite relative differences (`tol = 1e-13`), and updates the Gate 4 header comment.
- **Verification (SLURM Job `2528441`, `xm072`, `11 / 11 PASS`, `FAILS = 0`)**:
  - `build-debug` (`GENTENSOR=ON`, `assert`): `ctest -V -R test_windowed_convolution`, `ctest -V -R test_windowed_convolution_mpi2` alone (confirming `FIXTURES_REQUIRED` auto-runs 1-rank setup), `ctest -V -j 4`, and `MADNESS_WINDOWED_NS=1` all **2/2 PASS (`95/95`, `matched = 13/13`, `max_rel_diff = 1.471046e-15 <= 1e-13`)**.
  - `build-fast` (`Release -ffast-math -march=native`): identical `4/4` CTest modes **2/2 PASS (`95/95`, `matched = 13/13`, `max_rel_diff = 1.554312e-15 <= 1e-13`)**, `--full` `np = 1 -> np = 2` **PASS (`145/145`, `matched = 34/34`, `max_rel_diff = 1.554312e-15`)**, CLI `--check-parity=` override **PASS (`95/95`)**, and negative tamper check (1 flipped entry in a scratch copy) cleanly caught (`[FAIL] val=9.980840e-01 <= 1e-13`, non-zero exit).

#### 6.11.7 Reverting `world.h` & `worlddc.h` to `origin/master`, Main-Thread Gate 4f Refactor & Three-Backend (Pthreads / TBB / PaRSEC) Verification

Following `@evaleev`'s inline review comment `#4956739744` on `src/madness/world/world.h:190` clarifying that high-level `apply` / `Function` / `WorldObject` / `World` operations must only be invoked on the main thread:

- **`src/madness/world/world.h` & `src/madness/world/worlddc.h`**: Completely reverted to `origin/master` (`0`-line diff vs. `origin/master`). `src/madness/world/parsec.h` and `parsec.cc` (`ParsecRuntime::within_task()`) remain intact to guard non-blocking PaRSEC task execution.
- **`src/madness/mra/test_windowed_convolution.cc` (Gate 4f)**: Refactored so 100% of `Function`, `FunctionFactory`, and `WorldObject` creation and destruction occurs strictly on the main thread (main-thread `prepare_windowed_ns_input_3d` + `nested_out[0..7]` allocation, `8` concurrent `world.taskq.add` worker tasks invoking `apply_windowed_ns_3d_prepared<double>`, `world.gop.fence()`, main-thread restore/reconstruct, plus the production main-thread batched outer-task `madness::apply(world, wbsh_op, std::vector<Function<double, 3>>(8, rhs_tm0), false)` path).

##### Three-Backend Verification Matrix (`65 / 65` Gate 4f Stress Runs, `0` SIGSEGV, `0` Deadlocks)

| Verification Check | Pthreads Debug (`2530899`, `xm078`) | Pthreads Fast (`2530899`, `xm078`) | Intel TBB (`2530973`, `xm048`) | PaRSEC (`2531201`, `xm038`, `PARSEC_MCA_bind_threads=0`) |
| :--- | :--- | :--- | :--- | :--- |
| Gate 4f `np = 1` `--small` stress loop | **5 / 5 PASS** (`95/95`, `527 s`) | **20 / 20 PASS** (`95/95`, `562 s`) | **20 / 20 PASS** (`95/95`, `576 s`) | **20 / 20 PASS** (`95/95`, `665 s`) |
| CTest 1v2 parity fixture (`NS=0` & `NS=1`) | **2/2 & 2/2 PASS** (`13/13`, `1.471e-15`) | **2/2 & 2/2 PASS** (`13/13`, `1.554e-15`) | **2/2 & 2/2 PASS** (`13/13`, `1.554e-15`) | **2/2 & 2/2 PASS** (`13/13`, `1.554e-15`) |
| `--full` `np = 1 -> np = 2` parity | — | **PASS** (`146/146` & `145/145`, `34/34`, `1.554e-15`) | **PASS** (`146/146` & `145/145`, `34/34`, `1.554e-15`) | **PASS** (`146/146` & `145/145`, `34/34`, `1.554e-15`) |
| `test_world`, `test_dc`, `test_replication` (`np = 1, 2`) | **6 / 6 PASS** | **6 / 6 PASS** | **6 / 6 PASS** | **6 / 6 PASS** |
| `testbsh` / `testopdir` (`NS=1`) & `test_windowed_env` (`np = 1, 2`) | *(covered in `2526140`)* | **46 / 46** `ctest -L short -R 'madness/test/mra'` (`NS=1`) PASS | **6 / 6 PASS** (`10 s`/`12 s`, `7 s`/`7 s`, `2 s`/`1 s`) | **6 / 6 PASS** (`12 s`/`16 s`, `6 s`/`8 s`, `2 s`/`1 s`; native `MAD_CHECK_BINDING` PASS) |
