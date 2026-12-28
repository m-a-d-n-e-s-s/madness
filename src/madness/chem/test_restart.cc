/// \file test_restart.cc
/// \brief the restart decision table, checked line by line
///
/// plan_restart() is a pure function of (mode, what is on disk, what the engine
/// can read, protocol, dconv, geometry, representation). That is the whole
/// reason it was factored out of SCF and Nemo: the decision table can be walked
/// exhaustively here with no MRA data, no SCF, no archive and no filesystem.

#include <madness/chem/RestartPlan.h>
#include <madness/world/MADworld.h>

#include <iostream>
#include <string>

using namespace madness;

namespace {

int failures = 0;
int checks = 0;

void check(const bool ok, const std::string& what) {
    ++checks;
    if (not ok) {
        ++failures;
        print("FAILED:", what);
    }
}

/// LiH, the geometry every archive in this test claims to hold
Molecule lih() {
    Molecule m;
    m.add_atom(0.0, 0.0, 0.0, 3.0, 3);
    m.add_atom(0.0, 0.0, 3.0, 1.0, 1);
    return m;
}

/// LiH with the H pushed out by 0.1 a0 -- a geometry optimization step
Molecule lih_displaced() {
    Molecule m;
    m.add_atom(0.0, 0.0, 0.0, 3.0, 3);
    m.add_atom(0.0, 0.0, 3.1, 1.0, 1);
    return m;
}

/// BeH2: a different molecule in the same directory
Molecule beh2() {
    Molecule m;
    m.add_atom(0.0, 0.0, 0.0, 4.0, 4);
    m.add_atom(0.0, 0.0, 2.5, 1.0, 1);
    m.add_atom(0.0, 0.0, -2.5, 1.0, 1);
    return m;
}

/// a version-5 archive header for LiH, converged as told
RestartMetadata converged_archive(const double thresh, const double dconv,
                                  const Representation rep = Representation::mo,
                                  const Molecule& mol = lih()) {
    RestartMetadata meta;
    meta.version = 5;
    meta.molecule = mol;
    meta.k = 6;
    meta.L = 20.0;
    meta.current_energy = -8.0;
    meta.converged_for_thresh = thresh;
    meta.converged_for_dconv = dconv;
    meta.representation = rep;
    return meta;
}

/// a version-4 archive: no representation and no converged_for_dconv recorded
RestartMetadata v4_archive(const double thresh) {
    RestartMetadata meta = converged_archive(thresh, 1.e10, Representation::unknown);
    meta.version = 4;
    return meta;
}

RestartSources with_archive(const RestartMetadata& meta, const bool ao = false,
                            const bool nw = false) {
    RestartSources disk;
    disk.restartdata_present = true;
    disk.meta = meta;
    disk.restartao_present = ao;
    disk.nwfile_named = nw;
    return disk;
}

RestartSources nothing(const bool ao = false, const bool nw = false) {
    RestartSources disk;
    disk.restartao_present = ao;
    disk.nwfile_named = nw;
    return disk;
}

const std::vector<double> ladder = {1.e-4, 1.e-6};
const double user_dconv = 1.e-4;

/// one row of the table
void expect(const std::string& name, const RestartMode mode, const RestartSources& disk,
            const RestartCapabilities& can, const RestartSource source,
            const bool iterate, const std::size_t start,
            const Molecule& requested = lih(),
            const Representation wanted = Representation::mo) {
    try {
        const RestartPlan plan =
                plan_restart(mode, disk, can, ladder, user_dconv, requested, wanted);
        check(plan.source == source, name + ": source is " +
                madness::to_string(plan.source) + ", expected " + madness::to_string(source));
        check(plan.iterate == iterate, name + ": iterate is " +
                std::to_string(plan.iterate) + ", expected " + std::to_string(iterate));
        if (iterate)
            check(plan.protocol_start == start, name + ": starts at rung " +
                    std::to_string(plan.protocol_start) + ", expected " + std::to_string(start));
    } catch (const std::exception& e) {
        check(false, name + ": threw unexpectedly");
    }
}

/// a row that must be refused rather than answered
void expect_throw(const std::string& name, const RestartMode mode,
                  const RestartSources& disk, const RestartCapabilities& can) {
    bool threw = false;
    try {
        plan_restart(mode, disk, can, ladder, user_dconv, lih(), Representation::mo);
    } catch (const MadnessException&) {
        threw = true;
    }
    check(threw, name + ": should have thrown, but returned a plan");
}

void test_helpers() {
    // first_rung_tighter_than: nullopt means the ladder is fully covered
    check(first_rung_tighter_than(ladder, 1.e10).value() == 0, "first rung: nothing achieved");
    check(first_rung_tighter_than(ladder, 1.e-4).value() == 1, "first rung: 1e-4 achieved");
    check(not first_rung_tighter_than(ladder, 1.e-6).has_value(), "first rung: 1e-6 achieved");
    // the 0.999 slack: a threshold that made a round trip through an archive and
    // came back a hair large must still count as covering its own rung
    check(not first_rung_tighter_than(ladder, 1.e-6 * 1.0005).has_value(),
          "first rung: 1e-6 achieved, within slack");

    check(compare_geometry(lih(), lih()) == GeometryMatch::same, "geometry: same");
    check(compare_geometry(lih(), lih_displaced()) == GeometryMatch::displaced,
          "geometry: displaced");
    check(compare_geometry(lih(), beh2()) == GeometryMatch::different_composition,
          "geometry: different composition");
    // the atom ORDER is part of the identity: the orbitals in an archive are
    // expanded about the atoms in the order that archive lists them
    Molecule hli;
    hli.add_atom(0.0, 0.0, 3.0, 1.0, 1);
    hli.add_atom(0.0, 0.0, 0.0, 3.0, 3);
    check(compare_geometry(lih(), hli) == GeometryMatch::different_composition,
          "geometry: permuted atoms are a different molecule");

    // pseudo-atom vs all-electron atom: must be different composition
    Molecule lih_ps;
    lih_ps.add_atom(0.0, 0.0, 0.0, 1.0, 3, true); // pseudo Li (Zeff=1)
    lih_ps.add_atom(0.0, 0.0, 3.0, 1.0, 1, false); // AE H
    check(compare_geometry(lih(), lih_ps) == GeometryMatch::different_composition,
          "geometry: all-electron vs pseudo-atom is different composition");
    check(compare_geometry(lih_ps, lih()) == GeometryMatch::different_composition,
          "geometry: pseudo-atom vs all-electron is different composition");

    // pseudo-atom with different effective charge Zeff: must be different composition
    Molecule lih_ps2;
    lih_ps2.add_atom(0.0, 0.0, 0.0, 2.0, 3, true); // pseudo Li with different Zeff
    lih_ps2.add_atom(0.0, 0.0, 3.0, 1.0, 1, false);
    check(compare_geometry(lih_ps, lih_ps2) == GeometryMatch::different_composition,
          "geometry: differing Zeff is different composition");

    // --restart_info should accept whatever the user types, including the chunk
    // suffix that tab completion appends
    check(restartdata_basename("he") == "he", "basename: bare prefix");
    check(restartdata_basename("he.restartdata") == "he", "basename: with .restartdata");
    check(restartdata_basename("he.restartdata.00000") == "he", "basename: with chunk suffix");
    check(restartdata_basename("dir/he.restartdata.00000") == "dir/he",
          "basename: path is preserved");
    check(restartdata_basename("restartdata") == "restartdata",
          "basename: a bare name that IS the suffix is left alone");

    check(restart_mode_from_string("auto") == RestartMode::automatic, "parse auto");
    check(restart_mode_from_string("read_only") == RestartMode::read_only, "parse read_only");
    for (const auto& name : restart_mode_names())
        check(madness::to_string(restart_mode_from_string(name)) == name,
              "mode round trip: " + name);
}

/// the keyval's allowed_values and this enum are two lists that must agree
///
/// They cannot be one list: CalculationParameters.h is included BY RestartPlan.h,
/// so the dependency cannot run the other way. This walks every spelling the
/// parser knows through the keyval and back, which catches a mode added to the
/// enum but not to the keyval. The reverse drift -- a spelling the keyval accepts
/// but the parser does not -- surfaces immediately and loudly as "unknown restart
/// mode" the first time anyone uses it.
void test_keyval_agrees_with_enum() {
    for (const auto& name : restart_mode_names()) {
        CalculationParameters param;
        bool ok = true;
        try {
            param.set_user_defined_value("restart", name);
        } catch (const std::exception&) {
            ok = false;
        }
        check(ok, "keyval accepts restart=" + name);
        if (ok) check(param.restart() == name, "keyval stores restart=" + name);
        if (ok) check(madness::to_string(restart_mode_from_string(param.restart())) == name,
                      "keyval round trips restart=" + name);
    }
    // and the list is actually constraining
    CalculationParameters param;
    bool rejected = false;
    try {
        param.set_user_defined_value("restart", std::string("1"));
    } catch (const std::exception&) {
        rejected = true;
    }
    check(rejected, "keyval rejects the retired boolean spelling `restart 1`");

    check(CalculationParameters().restart() == "auto", "restart defaults to auto");
}

void test_automatic() {
    const auto moldft = RestartCapabilities::all();
    const auto nemo = RestartCapabilities::restartdata_only();
    const auto A = RestartMode::automatic;

    expect("auto, empty directory", A, nothing(), moldft,
           RestartSource::initial_guess, true, 0);

    // fully converged: hand back what is on disk, do not solve anything
    expect("auto, converged archive", A, with_archive(converged_archive(1.e-6, 1.e-4)), moldft,
           RestartSource::restartdata, false, 1);

    // converged only through the first rung: resume at the second, which is the
    // whole point -- rung 0 is not repeated
    expect("auto, archive at 1e-4", A, with_archive(converged_archive(1.e-4, 1.e-3)), moldft,
           RestartSource::restartdata, true, 1);

    // right thresh, but never converged in dconv (this is every v4 archive)
    expect("auto, thresh met but dconv unknown", A, with_archive(v4_archive(1.e-6)), moldft,
           RestartSource::restartdata, true, 1);

    // dconv is relaxed to the final rung: a user asking for dconv 1e-12 on a
    // 1e-6 ladder cannot demand tighter than the representation supports
    {
        const RestartPlan plan = plan_restart(A, with_archive(converged_archive(1.e-6, 1.e-6)),
                moldft, ladder, 1.e-12, lih(), Representation::mo);
        check(not plan.iterate, "auto: dconv is relaxed to the final rung");
    }

    // a file that cannot be parsed is a damaged archive, not an empty directory
    {
        RestartSources disk = nothing();
        disk.restartdata_present = true;   // present, but meta stayed nullopt
        const RestartPlan plan = plan_restart(A, disk, moldft, ladder, user_dconv,
                                              lih(), Representation::mo);
        check(plan.source == RestartSource::initial_guess, "auto, corrupt: falls back");
        check(plan.warn, "auto, corrupt: reports the unusable file");

        disk.restartao_present = true;
        const RestartPlan plan2 = plan_restart(A, disk, moldft, ladder, user_dconv,
                                               lih(), Representation::mo);
        check(plan2.source == RestartSource::restartao, "auto, corrupt: prefers the AO file");
        check(plan2.warn, "auto, corrupt with AO: still reports it");
    }

    // nemo orbitals are F = psi/R; moldft must not read them as psi
    expect("auto, nemo archive for moldft", A,
           with_archive(converged_archive(1.e-6, 1.e-4, Representation::nemo), true), moldft,
           RestartSource::restartao, true, 0);
    expect("auto, moldft archive for nemo", A,
           with_archive(converged_archive(1.e-6, 1.e-4, Representation::mo)), nemo,
           RestartSource::initial_guess, true, 0, lih(), Representation::nemo);

    // a v4 archive records no representation. Rejecting all of them would break
    // every archive written before the field existed, so "unknown" is accepted.
    expect("auto, v4 archive is representation-agnostic", A,
           with_archive(v4_archive(1.e-6)), nemo,
           RestartSource::restartdata, true, 1, lih(), Representation::nemo);

    // a geometry optimization step: through the AO expansion, which is
    // re-centred on the new nuclei, or from scratch if there is none
    expect("auto, geometry moved", A,
           with_archive(converged_archive(1.e-6, 1.e-4), true), moldft,
           RestartSource::restartao, true, 0, lih_displaced());
    expect("auto, geometry moved, no AO file", A,
           with_archive(converged_archive(1.e-6, 1.e-4)), moldft,
           RestartSource::initial_guess, true, 0, lih_displaced());

    // a different molecule in the same directory. The AO file is indexed by the
    // same atoms, so it is no better -- and this is not a fault to warn about.
    {
        const RestartPlan plan = plan_restart(A,
                with_archive(converged_archive(1.e-6, 1.e-4), true), moldft, ladder,
                user_dconv, beh2(), Representation::mo);
        check(plan.source == RestartSource::initial_guess, "auto, other molecule: fresh start");
        check(not plan.warn, "auto, other molecule: not a fault");
    }

    // eprec changes the nuclear potential, so a converged archive at a different
    // eprec is a good guess for a different Hamiltonian -- iterate, do not trust
    // its convergence. Reprojecting cannot repair this the way it repairs k.
    {
        RestartMetadata meta = converged_archive(1.e-6, 1.e-4);
        meta.eprec = 1.e-4;
        const RestartPlan same = plan_restart(A, with_archive(meta), moldft, ladder,
                user_dconv, lih(), Representation::mo, 1.e-4);
        check(not same.iterate, "auto: matching eprec keeps the convergence claim");

        const RestartPlan diff = plan_restart(A, with_archive(meta), moldft, ladder,
                user_dconv, lih(), Representation::mo, 1.e-6);
        check(diff.iterate, "auto: differing eprec re-converges");
        check(diff.source == RestartSource::restartdata,
              "auto: differing eprec still uses the orbitals as a guess");

        // 0 on either side means "not recorded", which is not a mismatch
        const RestartPlan unknown = plan_restart(A, with_archive(meta), moldft, ladder,
                user_dconv, lih(), Representation::mo, 0.0);
        check(not unknown.iterate, "auto: unknown requested eprec is not a mismatch");
        const RestartPlan unknown2 = plan_restart(A,
                with_archive(converged_archive(1.e-6, 1.e-4)), moldft, ladder, user_dconv,
                lih(), Representation::mo, 1.e-6);
        check(not unknown2.iterate, "auto: unrecorded archive eprec is not a mismatch");
    }

    // The functional is the Hamiltonian just as eprec is: an `xc=lda` run in a
    // directory holding a converged `xc=hf` archive must NOT skip the SCF and
    // report the HF energy. The orbitals are still the best guess available.
    {
        RestartMetadata meta = converged_archive(1.e-6, 1.e-4);
        meta.xc = "hf";
        const RestartPlan same = plan_restart(A, with_archive(meta), moldft, ladder,
                user_dconv, lih(), Representation::mo, 0.0, "hf");
        check(not same.iterate, "auto: matching xc keeps the convergence claim");

        const RestartPlan diff = plan_restart(A, with_archive(meta), moldft, ladder,
                user_dconv, lih(), Representation::mo, 0.0, "lda");
        check(diff.iterate, "auto: a different functional re-converges");
        check(diff.source == RestartSource::restartdata,
              "auto: a different functional still uses the orbitals as a guess");
        // the convergence CLAIM is dropped, but not the precision the orbitals are
        // represented at: they are accurate functions of the wrong operator, so
        // there is nothing to gain from reprojecting them back down to rung 0
        check(diff.protocol_start == 1,
              "auto: a different functional resumes at the archive's precision");

        // an empty string on either side is "not recorded", not a mismatch
        const RestartPlan unknown = plan_restart(A, with_archive(meta), moldft, ladder,
                user_dconv, lih(), Representation::mo, 0.0, "");
        check(not unknown.iterate, "auto: unknown requested xc is not a mismatch");
        const RestartPlan unknown2 = plan_restart(A,
                with_archive(converged_archive(1.e-6, 1.e-4)), moldft, ladder, user_dconv,
                lih(), Representation::mo, 0.0, "lda");
        check(not unknown2.iterate, "auto: unrecorded archive xc is not a mismatch");
    }

    // the same for the nuclear correlation factor: two nemo runs in one directory
    // that differ only in `ncf` solve different Hamiltonians under the same
    // representation tag, so the representation check cannot catch them
    {
        RestartMetadata meta = converged_archive(1.e-6, 1.e-4, Representation::nemo);
        meta.ncf = "slater:2.000000";
        const RestartPlan same = plan_restart(A, with_archive(meta), nemo, ladder,
                user_dconv, lih(), Representation::nemo, 0.0, "", "slater:2.000000");
        check(not same.iterate, "auto: matching ncf keeps the convergence claim");

        const RestartPlan diff = plan_restart(A, with_archive(meta), nemo, ladder,
                user_dconv, lih(), Representation::nemo, 0.0, "", "slater:1.000000");
        check(diff.iterate, "auto: a different ncf re-converges");
        check(diff.source == RestartSource::restartdata,
              "auto: a different ncf still uses the orbitals as a guess");
    }

    // Hamiltonian mismatch: pure_ae, psp_calc, and psp_file
    {
        RestartMetadata meta = converged_archive(1.e-6, 1.e-4);
        meta.molecule.parameters.set_user_defined_value("pure_ae", true);
        meta.molecule.parameters.set_user_defined_value("psp_calc", false);

        Molecule req_ps = lih();
        req_ps.parameters.set_user_defined_value("pure_ae", false);
        req_ps.parameters.set_user_defined_value("psp_calc", true);

        const RestartPlan diff_ae = plan_restart(A, with_archive(meta), moldft, ladder,
                user_dconv, req_ps, Representation::mo);
        check(diff_ae.iterate, "auto: pure_ae mismatch re-converges");
        check(diff_ae.source == RestartSource::restartdata,
              "auto: pure_ae mismatch still uses orbitals as guess");
        check(not diff_ae.archive_same_hamiltonian,
              "auto: pure_ae mismatch flagged as different Hamiltonian");

        // psp_calc mismatch
        Molecule req_calc = lih();
        req_calc.parameters.set_user_defined_value("pure_ae", true);
        req_calc.parameters.set_user_defined_value("psp_calc", true);
        const RestartPlan diff_calc = plan_restart(A, with_archive(meta), moldft, ladder,
                user_dconv, req_calc, Representation::mo);
        check(diff_calc.iterate, "auto: psp_calc mismatch re-converges");
        check(not diff_calc.archive_same_hamiltonian,
              "auto: psp_calc mismatch flagged as different Hamiltonian");

        // psp_file mismatch
        RestartMetadata meta_psp = converged_archive(1.e-6, 1.e-4);
        meta_psp.molecule.parameters.set_user_defined_value("pure_ae", false);
        meta_psp.molecule.parameters.set_user_defined_value("psp_calc", true);
        meta_psp.molecule.parameters.set_user_defined_value("psp_file", std::string("gth.xml"));

        Molecule req_pbe = lih();
        req_pbe.parameters.set_user_defined_value("pure_ae", false);
        req_pbe.parameters.set_user_defined_value("psp_calc", true);
        req_pbe.parameters.set_user_defined_value("psp_file", std::string("gth_pbe.xml"));

        const RestartPlan diff_file = plan_restart(A, with_archive(meta_psp), moldft, ladder,
                user_dconv, req_pbe, Representation::mo);
        check(diff_file.iterate, "auto: psp_file mismatch re-converges");
        check(not diff_file.archive_same_hamiltonian,
              "auto: psp_file mismatch flagged as different Hamiltonian");
    }

    // nwchem, when there is nothing better and the engine can read it
    expect("auto, nwchem file named", A, nothing(false, true), moldft,
           RestartSource::nwchem, true, 0);
    expect("auto, nwchem named but unreadable by nemo", A, nothing(false, true), nemo,
           RestartSource::initial_guess, true, 0, lih(), Representation::nemo);
    // restartdata wins over both
    expect("auto, restartdata beats nwchem and ao", A,
           with_archive(converged_archive(1.e-4, 1.e-3), true, true), moldft,
           RestartSource::restartdata, true, 1);

    // An archive holding fewer orbitals than requested (virtuals added on
    // restart) is a guess for the missing ones, however converged it is; one
    // holding as many or more is used as it stands.
    {
        auto short_archive = [](const std::size_t nmo) {
            RestartSources disk = with_archive(converged_archive(1.e-6, 1.e-4));
            disk.nmo_alpha = nmo;
            return disk;
        };
        auto plan_for = [&](const RestartMode mode, const std::size_t nmo) {
            return plan_restart(mode, short_archive(nmo), moldft, ladder, user_dconv, lih(),
                                Representation::mo, 0.0, "", "", 7);
        };
        const RestartPlan fewer = plan_for(A, 5);
        check(fewer.source == RestartSource::restartdata, "auto, short archive: reads the archive");
        check(fewer.iterate, "auto, short archive: iterates");
        check(fewer.protocol_start == 1, "auto, short archive: at the archive's rung");
        check(fewer.archive_nmo_alpha == 5, "auto, short archive: records the archive's count");
        check(fewer.why.find("missing virtuals") != std::string::npos,
              "auto, short archive: says why");
        check(not plan_for(A, 7).iterate, "auto, archive with the requested count: no iterations");
        check(not plan_for(A, 9).iterate, "auto, archive with more orbitals: no iterations");
        check(plan_for(A, 0).iterate == false, "auto, archive count unknown: not treated as short");

        const RestartPlan iterate = plan_for(RestartMode::iterate, 5);
        check(iterate.source == RestartSource::restartdata and iterate.iterate and
              iterate.protocol_start == 1, "iterate, short archive: continues from the archive");

        bool threw = false;
        try {
            plan_for(RestartMode::read_only, 5);
        } catch (const MadnessException&) { threw = true; }
        check(threw, "read_only, short archive: refused");
        check(not plan_for(RestartMode::read_only, 7).iterate, "read_only, full archive: accepted");
    }

    // what the plan tells freeze_occupied about the archive
    {
        const RestartPlan good = plan_restart(A, with_archive(converged_archive(1.e-4, 1.e-3)), moldft,
                                              ladder, user_dconv, lih(), Representation::mo, 0.0, "hf");
        check(good.archive_converged and good.archive_same_hamiltonian,
              "auto, converged archive: converged for this Hamiltonian");
        const RestartPlan never = plan_restart(A, with_archive(converged_archive(1.e10, 1.e10)), moldft,
                                               ladder, user_dconv, lih(), Representation::mo);
        check(never.source == RestartSource::restartdata and not never.archive_converged,
              "auto, archive that never converged: read, but not converged");
        RestartMetadata lda = converged_archive(1.e-6, 1.e-4);
        lda.xc = "lda";
        const RestartPlan other = plan_restart(A, with_archive(lda), moldft, ladder, user_dconv, lih(),
                                               Representation::mo, 0.0, "hf");
        check(other.source == RestartSource::restartdata and other.iterate and
              other.archive_converged and not other.archive_same_hamiltonian,
              "auto, xc mismatch: re-converged, flagged as another Hamiltonian");
    }
}

void test_explicit_modes() {
    const auto moldft = RestartCapabilities::all();
    const auto nemo = RestartCapabilities::restartdata_only();

    // none ignores everything, however good it is
    expect("none, converged archive present", RestartMode::none,
           with_archive(converged_archive(1.e-6, 1.e-4), true), moldft,
           RestartSource::initial_guess, true, 0);
    // ... except that `none` plus an nwfile is contradictory, since with an nwfile
    // the AO basis itself comes from that file and there is no atomic guess left
    expect_throw("none together with nwfile", RestartMode::none, nothing(false, true), moldft);
    // for nemo the nwfile is ignored entirely, so there is nothing to contradict
    expect("none with nwfile, engine ignores nwchem", RestartMode::none,
           nothing(false, true), nemo, RestartSource::initial_guess, true, 0, lih(),
           Representation::nemo);

    // read_only respects the user even when the archive is worse than requested:
    // warn and hand back the stale energy rather than second-guessing
    expect("read_only, converged archive", RestartMode::read_only,
           with_archive(converged_archive(1.e-6, 1.e-4)), moldft,
           RestartSource::restartdata, false, 1);
    {
        const RestartPlan plan = plan_restart(RestartMode::read_only,
                with_archive(converged_archive(1.e-3, 1.e-2)), moldft, ladder, user_dconv,
                lih(), Representation::mo);
        check(not plan.iterate, "read_only, unconverged archive: still no iterations");
        check(plan.stale_energy == -8.0, "read_only: carries the archive's energy");
        check(plan.warn, "read_only, unconverged archive: warns");
        check(plan.why.find("NOT to the requested") != std::string::npos,
              "read_only, unconverged archive: says so");
    }
    {
        const RestartPlan plan = plan_restart(RestartMode::read_only,
                with_archive(converged_archive(1.e-6, 1.e-4)), moldft, ladder, user_dconv,
                lih(), Representation::mo);
        check(not plan.warn, "read_only, converged archive: no warning");
    }

    // iterate is honoured even on an archive that already looks done -- the
    // final rung is re-verified rather than skipped
    expect("iterate, converged archive", RestartMode::iterate,
           with_archive(converged_archive(1.e-6, 1.e-4)), moldft,
           RestartSource::restartdata, true, 1);
    expect("iterate, archive at 1e-4", RestartMode::iterate,
           with_archive(converged_archive(1.e-4, 1.e-3)), moldft,
           RestartSource::restartdata, true, 1);

    expect("ao, file present", RestartMode::ao, nothing(true), moldft,
           RestartSource::restartao, true, 0);
    expect("nwchem, file named", RestartMode::nwchem, nothing(false, true), moldft,
           RestartSource::nwchem, true, 0);

    // An explicitly named source that is not there must stop the run. Falling
    // back silently burns hours: someone resuming a long calculation would get a
    // fresh one instead, and only the wall clock would say so.
    expect_throw("iterate, nothing on disk", RestartMode::iterate, nothing(), moldft);
    expect_throw("read_only, nothing on disk", RestartMode::read_only, nothing(), moldft);
    expect_throw("ao, no AO file", RestartMode::ao, nothing(), moldft);
    expect_throw("nwchem, no file named", RestartMode::nwchem, nothing(), moldft);
    expect_throw("ao, engine cannot read it", RestartMode::ao, nothing(true), nemo);
    expect_throw("nwchem, engine cannot read it", RestartMode::nwchem,
                 nothing(false, true), nemo);
    {
        // present but unparseable is also a refusal, not a fallback
        RestartSources disk = nothing();
        disk.restartdata_present = true;
        expect_throw("iterate, corrupt archive", RestartMode::iterate, disk, moldft);
    }
    // an explicit mode will not read the wrong kind of orbital either
    {
        RestartSources disk =
                with_archive(converged_archive(1.e-6, 1.e-4, Representation::nemo));
        bool threw = false;
        try {
            plan_restart(RestartMode::iterate, disk, moldft, ladder, user_dconv, lih(),
                         Representation::mo);
        } catch (const MadnessException&) { threw = true; }
        check(threw, "iterate, nemo archive for moldft: refused");
    }

    // read_only mode refuses different composition (including pseudo-atom mismatch)
    {
        RestartSources disk = with_archive(converged_archive(1.e-6, 1.e-4));
        Molecule req_ps;
        req_ps.add_atom(0.0, 0.0, 0.0, 1.0, 3, true);
        req_ps.add_atom(0.0, 0.0, 3.0, 1.0, 1, false);
        bool threw = false;
        try {
            plan_restart(RestartMode::read_only, disk, moldft, ladder, user_dconv,
                         req_ps, Representation::mo);
        } catch (const MadnessException&) { threw = true; }
        check(threw, "read_only: AE archive with pseudo-atom request is refused");
    }
}

void test_single_rung_ladder() {
    // A one-rung protocol is common (every deck that writes `protocol [1e-4]`).
    // protocol_start must stay in range for it.
    const std::vector<double> one = {1.e-4};
    const auto moldft = RestartCapabilities::all();
    const RestartPlan a = plan_restart(RestartMode::automatic,
            with_archive(converged_archive(1.e-4, 1.e-4)), moldft, one, 1.e-4, lih(),
            Representation::mo);
    check(a.protocol_start == 0, "single rung, converged: rung 0");
    check(not a.iterate, "single rung, converged: no iterations");

    const RestartPlan b = plan_restart(RestartMode::automatic,
            with_archive(converged_archive(1.e-2, 1.e-2)), moldft, one, 1.e-4, lih(),
            Representation::mo);
    check(b.protocol_start == 0, "single rung, unconverged: rung 0");
    check(b.iterate, "single rung, unconverged: iterate");
}

void test_serialization() {
    // The plan is broadcast, so it has to survive a round trip through an
    // archive. A field forgotten in serialize() would let ranks disagree about
    // where the orbitals come from, and ranks that disagree hang.
    RestartPlan plan;
    plan.mode = RestartMode::read_only;
    plan.source = RestartSource::restartao;
    plan.iterate = false;
    plan.protocol_start = 3;
    plan.stale_energy = -8.25;
    plan.warn = true;
    plan.why = "a reason";
    plan.archive_nmo_alpha = 5;
    plan.archive_converged = true;
    plan.archive_same_hamiltonian = true;

    const std::size_t bufsize = 4096;
    std::vector<unsigned char> buf(bufsize);
    {
        archive::BufferOutputArchive ar(buf.data(), bufsize);
        ar & plan;
    }
    RestartPlan copy;
    {
        archive::BufferInputArchive ar(buf.data(), bufsize);
        ar & copy;
    }
    check(copy.mode == plan.mode, "serialize: mode");
    check(copy.source == plan.source, "serialize: source");
    check(copy.iterate == plan.iterate, "serialize: iterate");
    check(copy.protocol_start == plan.protocol_start, "serialize: protocol_start");
    check(copy.stale_energy == plan.stale_energy, "serialize: stale_energy");
    check(copy.warn == plan.warn, "serialize: warn");
    check(copy.why == plan.why, "serialize: why");
    check(copy.archive_nmo_alpha == plan.archive_nmo_alpha, "serialize: archive_nmo_alpha");
    check(copy.archive_converged == plan.archive_converged, "serialize: archive_converged");
    check(copy.archive_same_hamiltonian == plan.archive_same_hamiltonian,
          "serialize: archive_same_hamiltonian");
}

/// The geometry parameters of a molecule saved before a key existed: the
/// same set with that key left out, as the older code wrote it.
struct OlderGeometryParameters : Molecule::GeometryParameters {
    explicit OlderGeometryParameters(const Molecule::GeometryParameters& current)
        : Molecule::GeometryParameters(current) {}
    void drop(const std::string& key) { parameters.erase(key); }
};

void test_molecule_saved_before_psp_file() {
    // A restart file written before `psp_file` was registered holds a molecule
    // whose parameter set has no such key. Reading it must give the default
    // ("none"), and the restart check that compares pseudopotential files must
    // not fail on it. A saved parameter with a non-default value must survive
    // the read, so filling in the missing key cannot reset the others.
    Molecule old = lih();
    OlderGeometryParameters parameters(old.parameters);
    parameters.set_user_defined_value<bool>("no_orient", true);
    parameters.drop("psp_file");
    old.parameters = parameters;

    const std::size_t bufsize = 1 << 16;
    std::vector<unsigned char> buf(bufsize);
    {
        archive::BufferOutputArchive ar(buf.data(), bufsize);
        ar & old;
    }
    Molecule read;
    {
        archive::BufferInputArchive ar(buf.data(), bufsize);
        ar & read;
    }
    bool readable = false;
    try {
        readable = read.parameters.psp_file() == "none";
    } catch (const std::exception&) {}
    check(readable, "a molecule saved without psp_file reads it as none");
    check(read.parameters.no_orient(), "a saved non-default parameter survives the read");

    try {
        const auto moldft = RestartCapabilities::all();
        const RestartPlan plan = plan_restart(RestartMode::automatic,
                with_archive(converged_archive(1.e-6, 1.e-4, Representation::mo, read)),
                moldft, ladder, user_dconv, lih(), Representation::mo);
        check(plan.source == RestartSource::restartdata,
              "an archive saved without psp_file is still read");
    } catch (const std::exception& error) {
        check(false, std::string("an archive saved without psp_file: ") + error.what());
    }
}

}  // namespace

int main(int argc, char** argv) {
    World& world = initialize(argc, argv);

    test_helpers();
    test_keyval_agrees_with_enum();
    test_automatic();
    test_explicit_modes();
    test_single_rung_ladder();
    test_serialization();
    test_molecule_saved_before_psp_file();

    if (world.rank() == 0) {
        print("");
        print("test_restart:", checks - failures, "of", checks, "checks passed");
        print(failures == 0 ? "test_restart passed" : "test_restart FAILED");
    }

    finalize();
    return failures == 0 ? 0 : 1;
}
