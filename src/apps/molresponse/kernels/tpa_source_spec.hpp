/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#ifndef MOLRESPONSE_V3_KERNELS_TPA_SOURCE_SPEC_HPP
#define MOLRESPONSE_V3_KERNELS_TPA_SOURCE_SPEC_HPP

// ===========================================================================
// tpa_source_spec — the STATE-FREE two-photon residue source (P,Q) of the
// paper's compact form (eqs. tpa_fbar / tpa_zetabar / tpa_dbc /
// tpa_compact_P,Q), expressed as data over the declarative engine of
// kernels/source_spec.hpp.
//
// This is the promotion (source-unification step 3) of the assembly
// validated in tests/test_tpa_pq_vs_vbc.cpp: (P,Q) is built from the ground
// state and the two photon-leg responses (B,C) ONLY — no excited-state
// vector — and the 2PA moment is then the single contraction
//
//     S_bc ∝ <x^f|P^{BC}> + <y^f|Q^{BC}>            (eq:tpa_plain_master)
//
// The two-electron content reproduces the c-grouped production composition
// -(T1+T2+T3) of tpa::tpa_e3_residue to MRA precision (measured 3e-7,
// gated by tests/test_tpa_pq_vs_vbc.cpp); the optional one-electron content
// reproduces tpa::tpa_moment_residue_1e's per-ordering halves exactly.
//
// WHAT IT IS (2026-09-09, reports/2026-09-09_orientation_derivation): under
// the leg dictionary of source_spec.hpp ({bra,ket} = |ket><bra|) this builder
// is the ONE second-order source of the theory (Hurtado eq 19 = Parker eq 28 =
// Salek eq 68), the same object kernels/vbc.hpp builds, with one difference of
// bookkeeping: one call carries BOTH photon orderings (the (C,B) half is
// "family D" below), and the apply moves are not Q-projected (the occupied
// components are invisible to every 2n+1 contraction, whose left vector is
// virtual). Equality with vbc::compute_vbc up to Q-projection is gated by
// tests/test_vbc_spec_equivalence. The same source is the b1 argument for
// beta/Raman (quadratic_source below) and the residue source for 2PA.
//
// Term families, in the (validated) order they are summed, tagged with the
// equation's moves [M] occupied matrix, [A] apply, [L] pair density
// (P-channel shown, built from gamma^B = |x^B><phi| + |phi><y^B|, i.e. legs
// gamma_legs(x^B,y^B,phi) = {phi,x^B},{y^B,phi}; Q is the x<->y conjugate,
// i.e. gamma^B-dagger legs on y^C):
//
//  family B — the (B,C) half of [M] + [A]:
//      [M]  + Σ_k x^C_k <phi_k|F^B|phi_p>   built as the matrix of the daggered
//                                           operator, transposed (same numbers)
//      [A]  -   F^B x^C_p                   legs gamma_legs(x^B,y^B,phi)
//
//  family F — [L]  -g'[gamma_L^{BC} + gamma_L^{CB}] phi_p, leg by leg:
//      vv legs  |x^C><y^B|  and  |x^B><y^C|     [entry sign -]
//      oo legs -|z^{y^B x^C}><phi| and -|phi><z^{x^B y^C}|   [entry sign +]
//        z^{uv}_i = Σ_j phi_j <u_j|v_i>  (= -zeta of vbc::make_zeta), giving
//        K_ij = -<y_i^B|x_j^C> - (B<->C), Parker eq 24a.
//    Each leg is its own entry (own Coulomb density); pq_family_F_bundled
//    below is the one-entry equivalent.
//
//  family D — the (C,B) half of [M] + [A] (measured 2026-09-04: entry for
//    entry the image of family B under B<->C, via g'[gamma†] = (g'[gamma])†).
//    tpa_pq_spec_sym below exploits the identity (drops D, doubles B).
//
//  family 1e (optional, both orderings) — the v^B / v^C part of [A] and [M]:
//      - Q̂ v^B x^C_p  + Σ_k x^C_k <phi|v^B|phi>_kp     (+ the (C,B) image)
//    exactly tpa::tpa_moment_residue_1e's half(b,c) + half(c,b).
//
// Conventions: closed-shell factor 2 lives in each entry's Coulomb density;
// exchange is scaled by c_xc inside the engine (apply_gamma_raw). The √2
// eigenvector normalization stays at the contraction site, as in production.
// ===========================================================================

#include "source_spec.hpp"
#include "tags.hpp"
#include "tda.hpp"                       // ResponseGroundState
#include "../solvers/response_state.hpp" // ResponseStateXY<ClosedShell>

#include <madness/mra/mra.h>

#include <utility>
#include <vector>

namespace molresponse_v3::tpa {

using vecfuncT = std::vector<madness::real_function_3d>;

namespace pq_detail {

/// Σ_i a_i(r) b_i(r) with per-product truncation — the exact density builder
/// the validated (p,q) assembly used (test_tpa_pq_vs_vbc's vdot; NOT
/// madness::dot, whose truncation pattern differs at rounding level).
inline madness::real_function_3d
vdot(madness::World &world, const vecfuncT &a, const vecfuncT &b) {
  vecfuncT p(a.size());
  for (size_t i = 0; i < a.size(); ++i) p[i] = a[i] * b[i];
  truncate(world, p);
  return sum(world, p);
}

/// Occupied-space transfer block z^{uv}_i = Σ_j φ_j <u_j|v_i>
/// (eq:tpa_zetabar shape; transform convention of kernels/tpa.hpp).
inline vecfuncT
zblk(madness::World &world, const vecfuncT &phi,
     const vecfuncT &u, const vecfuncT &v) {
  return transform(world, phi, matrix_inner(world, u, v), true);
}

} // namespace pq_detail

/// Build the (P,Q) residue source spec for the photon pair (B,C):
/// channels[0] = P (contracts with x^f), channels[1] = Q (with y^f).
/// VB_op / VC_op are the raw one-electron perturbation operators of the two
/// photon legs; pass default-constructed Functions (or omit) to build the
/// TWO-ELECTRON part only (the object gated against tpa::tpa_e3_residue).
inline std::vector<source_spec::SourceSpec>
tpa_pq_spec(madness::World &world, const ResponseGroundState &g0,
            const ResponseStateXY<ClosedShell> &B,
            const ResponseStateXY<ClosedShell> &C,
            const madness::real_function_3d &VB_op = {},
            const madness::real_function_3d &VC_op = {}) {
  using namespace madness;
  using source_spec::apply_entry;
  using source_spec::occupied_matrix_entry;
  using pq_detail::vdot;
  using pq_detail::zblk;

  const vecfuncT &phi = g0.amo;
  const vecfuncT &xb = B.x_alpha, &yb = B.y_alpha;
  const vecfuncT &xc = C.x_alpha, &yc = C.y_alpha;

  // --- pair densities (closed-shell factor 2 IN the density) --------------
  // family B: the photon-B response density γ^B (truncated, as compute_g).
  real_function_3d rho_B = vdot(world, phi, xb);
  rho_B += vdot(world, phi, yb);
  rho_B.scale(2.0);
  rho_B.truncate();
  // family F: the four legs of D^{BC} (eq:tpa_dbc), one density per leg,
  // untruncated — matching the validated per-leg Coulomb builds.
  const vecfuncT z1 = zblk(world, phi, yb, xc);   // z^{y^B x^C}
  const vecfuncT z2 = zblk(world, phi, xb, yc);   // z^{x^B y^C}
  real_function_3d rho_cb = vdot(world, xc, yb);  rho_cb.scale(2.0);
  real_function_3d rho_bc = vdot(world, xb, yc);  rho_bc.scale(2.0);
  real_function_3d rho_z1 = vdot(world, z1, phi); rho_z1.scale(2.0);
  real_function_3d rho_z2 = vdot(world, phi, z2); rho_z2.scale(2.0);
  // family D: the C-leg density γ^C (untruncated, as the validated W build).
  real_function_3d rho_C = vdot(world, xc, phi);
  rho_C += vdot(world, yc, phi);
  rho_C.scale(2.0);

  source_spec::SourceSpec P, Q;

  // --- family B:  Σ_k x^C_k F̄^B_kp  -  g'[γ^{B†}] x^C  (P);  conjugate (Q)
  P.entries.push_back(occupied_matrix_entry(rho_B, {{xb, phi}, {phi, yb}},
                                            phi, xc, +1.0,
                                            /*transpose=*/true));
  P.entries.push_back(apply_entry(rho_B, {{phi, xb}, {yb, phi}},
                                  xc, -1.0, /*Q=*/false));
  Q.entries.push_back(apply_entry(rho_B, {{xb, phi}, {phi, yb}},
                                  yc, -1.0, /*Q=*/false));
  Q.entries.push_back(occupied_matrix_entry(rho_B, {{phi, xb}, {yb, phi}},
                                            phi, yc, +1.0,
                                            /*transpose=*/true));

  // --- family F:  -g'[D^{BC}] φ  (P)  /  -g'[D^{BC†}] φ  (Q), leg by leg
  P.entries.push_back(apply_entry(rho_cb, {{yb, xc}},  phi, -1.0, false));
  P.entries.push_back(apply_entry(rho_z1, {{phi, z1}}, phi, +1.0, false));
  P.entries.push_back(apply_entry(rho_bc, {{yc, xb}},  phi, -1.0, false));
  P.entries.push_back(apply_entry(rho_z2, {{z2, phi}}, phi, +1.0, false));
  Q.entries.push_back(apply_entry(rho_cb, {{xc, yb}},  phi, -1.0, false));
  Q.entries.push_back(apply_entry(rho_z1, {{z1, phi}}, phi, +1.0, false));
  Q.entries.push_back(apply_entry(rho_bc, {{xb, yc}},  phi, -1.0, false));
  Q.entries.push_back(apply_entry(rho_z2, {{phi, z2}}, phi, +1.0, false));

  // --- family D:  -g'[γ^{C†}] x^B + Σ_k x^B_k G^C_kp  (P);  conjugate (Q)
  P.entries.push_back(apply_entry(rho_C, {{phi, xc}, {yc, phi}},
                                  xb, -1.0, false));
  P.entries.push_back(occupied_matrix_entry(rho_C, {{phi, xc}, {yc, phi}},
                                            phi, xb, +1.0,
                                            /*transpose=*/false));
  Q.entries.push_back(apply_entry(rho_C, {{xc, phi}, {phi, yc}},
                                  yb, -1.0, false));
  Q.entries.push_back(occupied_matrix_entry(rho_C, {{xc, phi}, {phi, yc}},
                                            phi, yb, +1.0,
                                            /*transpose=*/false));

  // --- family 1e (optional): -Q̂ v x + Σ_k x_k <φ|v|φ>_kp, both orderings —
  // exactly tpa_moment_residue_1e's half(b,c) + half(c,b).
  if (VB_op.is_initialized()) {
    P.entries.push_back(apply_entry({}, {}, xc, -1.0, /*Q=*/true, VB_op));
    P.entries.push_back(occupied_matrix_entry({}, {}, phi, xc, +1.0,
                                              false, VB_op));
    Q.entries.push_back(apply_entry({}, {}, yc, -1.0, /*Q=*/true, VB_op));
    Q.entries.push_back(occupied_matrix_entry({}, {}, phi, yc, +1.0,
                                              false, VB_op));
  }
  if (VC_op.is_initialized()) {
    P.entries.push_back(apply_entry({}, {}, xb, -1.0, /*Q=*/true, VC_op));
    P.entries.push_back(occupied_matrix_entry({}, {}, phi, xb, +1.0,
                                              false, VC_op));
    Q.entries.push_back(apply_entry({}, {}, yb, -1.0, /*Q=*/true, VC_op));
    Q.entries.push_back(occupied_matrix_entry({}, {}, phi, yb, +1.0,
                                              false, VC_op));
  }

  return {std::move(P), std::move(Q)};
}

/// BUNDLED pair-density family F, as ONE entry (2026-09-07).
///
/// WHY: tpa_pq_spec emits family F as FOUR entries, one per leg of D^{BC},
/// each with its own density carrying the closed-shell factor 2. vbc.hpp's
/// gzeta emits the SAME physics as ONE entry: one combined density (factor 2
/// applied once, truncated) with all its legs attached. Both are correct --
/// the engine sums them -- but the four-entry form (a) convolves FOUR Coulomb
/// potentials where one suffices and (b) makes the intermediate norms
/// non-comparable with vbc's (measured: |P_F|/|V_gzeta| = 5.8-6.4, constant
/// across all 4 roots x 6 component pairs -- the fingerprint of an accounting
/// difference, not physics; the contractions differ only ~2x and the final
/// moments are unaffected).
///
/// The bundling is exact because g' is linear in the pair density and K is
/// linear in its (bra,ket): the per-entry signs are folded into the density
/// and into the z-blocks (z -> -z), leaving one entry of overall sign -1.
/// `truncate_density` = true reproduces vbc's truncation point (apples-to-
/// apples for norm comparison); false keeps the unbundled path's untruncated
/// densities (exact equality with the four-entry sum).
inline source_spec::SourceEntry
pq_family_F_bundled(madness::World &world, const ResponseGroundState &g0,
                    const ResponseStateXY<ClosedShell> &B,
                    const ResponseStateXY<ClosedShell> &C,
                    bool truncate_density) {
  using namespace madness;
  (void)g0;
  const vecfuncT &phi = g0.amo;
  const vecfuncT &xb = B.x_alpha, &yb = B.y_alpha;
  const vecfuncT &xc = C.x_alpha, &yc = C.y_alpha;
  // z-blocks with their sign folded in (the +1 entries become part of the
  // single -1 entry).
  vecfuncT zn1 = pq_detail::zblk(world, phi, yb, xc);
  vecfuncT zn2 = pq_detail::zblk(world, phi, xb, yc);
  scale(world, zn1, -1.0);
  scale(world, zn2, -1.0);
  real_function_3d rho = pq_detail::vdot(world, xc, yb);
  rho += pq_detail::vdot(world, xb, yc);
  rho += pq_detail::vdot(world, zn1, phi);
  rho += pq_detail::vdot(world, phi, zn2);
  rho.scale(2.0);
  if (truncate_density) rho.truncate();
  return source_spec::apply_entry(rho,
                                  {{yb, xc}, {yc, xb}, {phi, zn1}, {zn2, phi}},
                                  phi, -1.0, /*Q=*/false);
}

/// SYMMETRIZED residue source: P_sym = P^{BC} + P^{CB} (and Q_sym), built
/// via the family-D collapse (see family-D note above): family D of one
/// ordering equals family B of the other, so the two-ordering sum needs only
/// family B (signs doubled) of both orderings plus the D^{BC}/D^{CB} legs —
/// 12 two-electron entries instead of 16 (saves 4 exchange applies per
/// source). Implemented by post-processing tpa_pq_spec so the two builders
/// cannot drift: entries are taken from the validated per-ordering tables.
/// 1e entries are emitted ONCE (a single tpa_pq_spec call already carries
/// both orderings' 1e content). Gate: test_tpa_pq_vs_vbc gate 4 asserts
/// equality with tpa_pq_spec(B,C) + tpa_pq_spec(C,B) (2e part) at
/// summation-order precision.
inline std::vector<source_spec::SourceSpec>
tpa_pq_spec_sym(madness::World &world, const ResponseGroundState &g0,
                const ResponseStateXY<ClosedShell> &B,
                const ResponseStateXY<ClosedShell> &C,
                const madness::real_function_3d &VB_op = {},
                const madness::real_function_3d &VC_op = {}) {
  auto bc = tpa_pq_spec(world, g0, B, C, VB_op, VC_op);
  auto cb = tpa_pq_spec(world, g0, C, B);  // 2e only
  // per-channel entry layout (2e): [0,1]=family B, [2..5]=family F (D legs),
  // [6,7]=family D (dropped — equals the OTHER ordering's family B),
  // [8..]=1e (bc only).
  std::vector<source_spec::SourceSpec> sym(2);
  for (int ch = 0; ch < 2; ++ch) {
    auto &out = sym[static_cast<size_t>(ch)].entries;
    for (int i : {0, 1}) {                       // family B, both orderings, x2
      auto e = bc[static_cast<size_t>(ch)].entries[static_cast<size_t>(i)];
      e.sign *= 2.0;
      out.push_back(std::move(e));
      auto f = cb[static_cast<size_t>(ch)].entries[static_cast<size_t>(i)];
      f.sign *= 2.0;
      out.push_back(std::move(f));
    }
    for (int i : {2, 3, 4, 5}) {                 // family F, both orderings
      out.push_back(bc[static_cast<size_t>(ch)].entries[static_cast<size_t>(i)]);
      out.push_back(cb[static_cast<size_t>(ch)].entries[static_cast<size_t>(i)]);
    }
    for (size_t i = 8; i < bc[static_cast<size_t>(ch)].entries.size(); ++i)
      out.push_back(bc[static_cast<size_t>(ch)].entries[i]);   // 1e, once
  }
  return sym;
}

/// The quadratic source (P,Q) of eq:PQ as a response-shaped pair, for ANY
/// 2n+1 contraction: b1 = -(<x^A|P> + <y^A|Q>) in beta/Raman (A at omega_B+omega_C),
/// S = sqrt2 (<x^f|P> + <y^f|Q>) in 2PA. One call = both photon orderings, so
/// it replaces vbc::compute_vbc's (B,C)+(C,B) sum one-for-one, with identical
/// sign structure; in the static (x=y) limit the two coincide.
inline ResponseStateXY<ClosedShell>
quadratic_source(madness::World &world, const ResponseGroundState &g0,
                 const ResponseStateXY<ClosedShell> &B,
                 const ResponseStateXY<ClosedShell> &C,
                 const madness::real_function_3d &VB_op,
                 const madness::real_function_3d &VC_op);

/// Evaluate the (P,Q) spec into a response-shaped pair (x_alpha = P,
/// y_alpha = Q), truncated. With VB_op/VC_op supplied this is the FULL
/// state-free residue right-hand side of eq:tpa_compact_P/Q (1e + 2e); with
/// them omitted it is the two-electron part only, whose contraction
/// <x^f|P> + <y^f|Q> equals tpa_e3_residue / √2  (== -(T1+T2+T3)).
inline ResponseStateXY<ClosedShell>
assemble_tpa_pq(madness::World &world, const ResponseGroundState &g0,
                const ResponseStateXY<ClosedShell> &B,
                const ResponseStateXY<ClosedShell> &C,
                const madness::real_function_3d &VB_op = {},
                const madness::real_function_3d &VC_op = {}) {
  auto pq = source_spec::assemble_source(
      world, g0, tpa_pq_spec(world, g0, B, C, VB_op, VC_op));
  ResponseStateXY<ClosedShell> out;
  out.x_alpha = std::move(pq[0]);
  out.y_alpha = std::move(pq[1]);
  truncate(world, out.x_alpha);
  truncate(world, out.y_alpha);
  return out;
}

inline ResponseStateXY<ClosedShell>
quadratic_source(madness::World &world, const ResponseGroundState &g0,
                 const ResponseStateXY<ClosedShell> &B,
                 const ResponseStateXY<ClosedShell> &C,
                 const madness::real_function_3d &VB_op,
                 const madness::real_function_3d &VC_op) {
  return assemble_tpa_pq(world, g0, B, C, VB_op, VC_op);
}

} // namespace molresponse_v3::tpa

#endif // MOLRESPONSE_V3_KERNELS_TPA_SOURCE_SPEC_HPP
