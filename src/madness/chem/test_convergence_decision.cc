// Unit tests for the convergence decision module. Plain values only: no World,
// no MPI, no solver. Each block checks one rule of the module.
#include <madness/chem/ConvergenceDecision.h>
#include <madness/misc/misc.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {
using namespace madness::iteration;
int failures = 0;
void check(bool ok, const std::string& message) {
    if (!ok) { ++failures; std::cerr << "FAILED: " << message << '\n'; }
}
// Requires an invalid_argument whose message contains every given fragment.
template <class F> void rejects(F&& call, const std::vector<std::string>& fragments, const std::string& message) {
    try { call(); check(false, message + " (no error)"); }
    catch (const std::invalid_argument& error) {
        for (const auto& fragment : fragments)
            check(std::string(error.what()).find(fragment) != std::string::npos,
                  message + " (message lacks '" + fragment + "': " + error.what() + ")");
    }
}
bool near(double a, double b) { return std::abs(a - b) <= 1e-15 * std::max(1.0, std::abs(b)); }

const Protocol coarse{1e-4, 6}, fine{1e-6, 8};

// A ground-state-like model: three defaults, kinetic on request.
ModelMetrics ground() {
    return {{Metric::bsh_residual, {Support::supported, true, 1e-4, LimitRule::plain, {}}},
            {Metric::density_change, {Support::supported, true, 1e-4, LimitRule::plain, 7.0}},
            {Metric::energy_change, {Support::supported, true, 1e-5, LimitRule::plain, {}}},
            {Metric::kinetic_change, {Support::supported, false, 1e-5, LimitRule::plain, {}}}};
}
// A driven-response-like model: scaled BSH and density, energy not applicable.
ModelMetrics driven() {
    return {{Metric::bsh_residual, {Support::supported, true, 5e-4, LimitRule::scaled, {}}},
            {Metric::density_change, {Support::supported, true, 5e-4, LimitRule::scaled, {}}},
            {Metric::energy_change, {Support::not_applicable, false, {}, LimitRule::plain, {}}},
            {Metric::kinetic_change, {Support::supported, false, {}, LimitRule::plain, {}}}};
}
// The ground-state rule: unwritten BSH and density targets follow the level,
// factor * max(tau, 1e-4); energy and kinetic change only when written.
ModelMetrics scf(double natom) {
    return {{Metric::bsh_residual, {Support::supported, true, 1e-4, LimitRule::plain, {}, true}},
            {Metric::density_change, {Support::supported, true, 1e-4, LimitRule::plain, std::max(5.0, natom), true}},
            {Metric::energy_change, {Support::supported, false, 1e-5, LimitRule::plain, {}}},
            {Metric::kinetic_change, {Support::supported, false, 1e-5, LimitRule::plain, {}}}};
}
const ResolvedCriterion* find(const ResolvedSettings& s, Metric metric) {
    for (const auto& c : s.criteria) if (c.metric == metric) return &c;
    return nullptr;
}

const ExpectedTask task{"scf", "ctx", {"ground"}};
IterationMetrics bsh_only(double value, std::size_t iteration = 1, Protocol protocol = fine) {
    return {{"scf", protocol, iteration, "ctx"},
            {{"ground", {}, {{Metric::bsh_residual, MetricValue::measured(value)}}}}};
}
ResolvedSettings bsh_settings(double target, Protocol protocol = fine, std::size_t cap = 5) {
    Request r; r.targets[Metric::bsh_residual] = target; r.max_updates = cap;
    return resolve(r, {{Metric::bsh_residual, {Support::supported, false, {}, LimitRule::plain, 0.0}}}, protocol, true);
}
MetricCheck one(const ResolvedCriterion& c, const MetricValue& value) {
    return check_metric(c, value, std::nullopt, {"scf", fine, 1, "ctx"});
}
} // namespace

int main() {
    // ---- Resolving criteria ----
    {
        const auto s = resolve({}, ground(), fine, true);
        check(s.criteria.size() == 3 && find(s, Metric::bsh_residual) && find(s, Metric::density_change)
                  && find(s, Metric::energy_change) && !find(s, Metric::kinetic_change),
              "no written targets: criteria are exactly the defaults");
        check(near(find(s, Metric::bsh_residual)->requested, 1e-4) && near(find(s, Metric::energy_change)->requested, 1e-5),
              "default targets are used when nothing is written");
        const auto d = resolve({}, driven(), coarse, true);
        check(d.criteria.size() == 2 && !find(d, Metric::energy_change), "driven defaults: BSH and density only");
    }
    {
        Request r; r.targets[Metric::kinetic_change] = 3e-5;
        const auto s = resolve(r, ground(), fine, true);
        check(s.criteria.size() == 4 && find(s, Metric::kinetic_change) && near(find(s, Metric::kinetic_change)->requested, 3e-5),
              "written target for a supported non-default metric adds it");
        r.targets[Metric::bsh_residual] = 2e-4;
        check(near(find(resolve(r, ground(), fine, true), Metric::bsh_residual)->requested, 2e-4), "written target replaces the default");
    }
    {
        auto m = ground(); m.erase(Metric::kinetic_change);
        Request r; r.targets[Metric::kinetic_change] = 1e-5;
        rejects([&] { resolve(r, m, fine, true, "ground state"); }, {"kinetic_change", "ground state"},
                "target for a metric absent from the model is unsupported");
        m[Metric::kinetic_change].support = Support::unsupported;
        rejects([&] { resolve(r, m, fine, true, "ground state"); }, {"kinetic_change", "not supported", "ground state"},
                "target for an unsupported metric names metric and application");
    }
    {
        // A written target for a not-applicable metric is reported, not judged.
        Request r; r.targets[Metric::energy_change] = 1e-6; r.max_updates = 5;
        const auto s = resolve(r, driven(), fine, true, "driven response");
        check(s.criteria.size() == 2 && !find(s, Metric::energy_change)
                  && s.not_applicable == std::vector<Metric>{Metric::energy_change},
              "not-applicable target is not a criterion and is listed as not applicable");
        auto unscaled = s; for (auto& c : unscaled.criteria) c.rule = LimitRule::plain;
        IterationMetrics m{{"scf", fine, 1, "ctx"}, {{"ground", {}, {}}}};
        const auto d = decide(unscaled, task, {1, 1, true}, m, true);
        bool reported = false;
        for (const auto& c : d.checks)
            reported = reported || (c.metric == Metric::energy_change && c.result == CheckResult::not_applicable);
        check(reported && d.action == Action::update, "not-applicable row is reported and never blocks or passes");
        check(resolve({}, driven(), fine, true).not_applicable.empty(), "nothing written: nothing reported");
    }
    {
        auto m = ground(); m.at(Metric::energy_change).default_target.reset();
        rejects([&] { resolve({}, m, fine, true); }, {"energy_change"}, "default criterion with no target is an error");
        Request r; r.targets[Metric::energy_change] = 1e-6;
        check(near(find(resolve(r, m, fine, true), Metric::energy_change)->requested, 1e-6),
              "a written target supplies a default criterion that has no default");
    }
    for (double bad : {-1.0, std::numeric_limits<double>::infinity(), madness::runtime_quiet_nan()}) {
        Request r; r.targets[Metric::bsh_residual] = bad;
        rejects([&] { resolve(r, ground(), fine, true); }, {"bsh_residual"}, "invalid target rejected");
        Request f; f.floor_factor = bad;
        rejects([&] { resolve(f, ground(), fine, true); }, {"floor_factor"}, "invalid user floor factor rejected");
        auto m = ground(); m.at(Metric::bsh_residual).floor_factor = bad;
        rejects([&] { resolve({}, m, fine, true); }, {"bsh_residual"}, "invalid model floor factor rejected");
    }
    rejects([&] { resolve({}, ground(), {0.0, 6}, true); }, {"protocol"}, "invalid protocol rejected");
    rejects([&] { resolve({}, {}, fine, true); }, {"no convergence criteria"}, "a model with no criteria is an error");

    // ---- Defaults that follow the level (the legacy SCF rule) ----
    {
        // Ladder [1e-3]: one coarse final level; up to 5 atoms the factor is 5.
        const auto one = resolve({}, scf(3), {1e-3, 6}, true);
        check(one.criteria.size() == 2 && !find(one, Metric::energy_change) && !find(one, Metric::kinetic_change),
              "level defaults: BSH and density only; energy is not required unless written");
        check(near(find(one, Metric::bsh_residual)->effective, 5e-3)
                  && near(find(one, Metric::density_change)->effective, 5e-3),
              "[1e-3]: targets 5e-3 and 5e-3");
        // Ladder [1e-4].
        const auto single = resolve({}, scf(3), coarse, true);
        check(near(find(single, Metric::bsh_residual)->effective, 5e-4)
                  && near(find(single, Metric::density_change)->effective, 5e-4), "[1e-4]: targets 5e-4");
        // Ladder [1e-4, 1e-6]: 5e-4 at both levels, since max(1e-6, 1e-4) = 1e-4.
        const auto first = resolve({}, scf(3), coarse, false), last = resolve({}, scf(3), fine, true);
        for (const auto& s : {first, last})
            check(near(find(s, Metric::bsh_residual)->effective, 5e-4)
                      && near(find(s, Metric::density_change)->effective, 5e-4), "[1e-4, 1e-6]: 5e-4 at both levels");
        check(near(find(last, Metric::bsh_residual)->floor, 5e-6), "the floor still follows tau");
        // More than five atoms: the density factor is natom.
        check(near(find(resolve({}, scf(7), coarse, true), Metric::density_change)->effective, 7e-4)
                  && near(find(resolve({}, scf(7), coarse, true), Metric::bsh_residual)->effective, 5e-4),
              "seven atoms: density 7 * max(tau, 1e-4), residual unchanged");
        // A written floor factor moves the floor, not the default.
        Request strict; strict.floor_factor = 0.0;
        const auto zero = resolve(strict, scf(3), coarse, true);
        check(near(find(zero, Metric::bsh_residual)->effective, 5e-4) && find(zero, Metric::bsh_residual)->floor == 0.0,
              "convergence.floor_factor does not change the level default");
    }
    {
        // Written targets are judged as written: floored at an intermediate
        // level, kept at the final level, never replaced by the default.
        Request r; r.targets[Metric::bsh_residual] = 1e-6; r.targets[Metric::energy_change] = 1e-7;
        const auto mid = resolve(r, scf(3), coarse, false), end = resolve(r, scf(3), fine, true);
        check(near(find(mid, Metric::bsh_residual)->effective, 5e-4), "intermediate: a written target is floored");
        check(near(find(end, Metric::bsh_residual)->effective, 1e-6), "final: a written target is kept as written");
        check(near(find(end, Metric::density_change)->effective, 5e-4), "an unwritten metric keeps its level default");
        check(find(end, Metric::energy_change) && near(find(end, Metric::energy_change)->effective, 1e-7)
                  && end.criteria.size() == 3, "a written energy change becomes a criterion");
        Request loose; loose.targets[Metric::bsh_residual] = 1e-2;
        check(near(find(resolve(loose, scf(3), fine, true), Metric::bsh_residual)->effective, 1e-2),
              "a written target above the default is kept as written");
    }

    // ---- The floor ----
    {
        // Intermediate level: the floor raises BSH and density targets.
        const auto c = *find(resolve({}, ground(), fine, false), Metric::bsh_residual); // 1e-4 vs 5e-6
        check(near(c.floor, 5e-6) && near(c.effective, 1e-4), "target above the floor is unchanged");
        Request r; r.targets[Metric::bsh_residual] = 1e-6;
        const auto raised = *find(resolve(r, ground(), fine, false), Metric::bsh_residual);
        check(near(raised.requested, 1e-6) && near(raised.floor, 5e-6) && near(raised.effective, 5e-6),
              "intermediate: a target below the floor becomes the floor");
        Request equal; equal.targets[Metric::bsh_residual] = 0.625; // 5 * 0.125, exact in binary
        const auto at_floor = *find(resolve(equal, ground(), {0.125, 6}, false), Metric::bsh_residual);
        check(at_floor.floor == 0.625 && at_floor.effective == 0.625, "a target equal to the floor is kept");
        Request below; below.targets[Metric::bsh_residual] = 0.5;
        check(find(resolve(below, ground(), {0.125, 6}, false), Metric::bsh_residual)->effective == 0.625,
              "a target just below the floor is raised");
    }
    {
        // Final level: the request is judged as written; the floor is only reported.
        Request r; r.targets[Metric::bsh_residual] = 1e-6; r.max_updates = 5;
        const ModelMetrics bsh{{Metric::bsh_residual, {Support::supported, false, {}, LimitRule::plain, {}}}};
        const auto s = resolve(r, bsh, fine, true);
        const auto& c = *find(s, Metric::bsh_residual);
        check(near(c.effective, 1e-6) && near(c.floor, 5e-6), "final level: written target kept, floor reported");
        const auto fin = decide(s, task, {1, 1, true}, bsh_only(4e-6), true);
        check(fin.action == Action::update && fin.checks[0].limit && near(*fin.checks[0].limit, 1e-6),
              "final level: a value between target and floor is unmet");
        const auto mid = decide(resolve(r, bsh, fine, false), task, {1, 1, true}, bsh_only(4e-6), false);
        check(mid.action == Action::finish_protocol && near(*mid.checks[0].limit, 5e-6),
              "intermediate level: the same value meets the floor");
    }
    {
        // Energy and kinetic change have no floor at any level.
        Request r; r.targets[Metric::energy_change] = 1e-9; r.targets[Metric::kinetic_change] = 1e-9;
        for (bool final_level : {false, true}) {
            const auto s = resolve(r, ground(), coarse, final_level);
            for (auto metric : {Metric::energy_change, Metric::kinetic_change})
                check(find(s, metric)->floor == 0.0 && find(s, metric)->effective == 1e-9,
                      "energy and kinetic targets are never floored");
        }
        check(has_floor(Metric::bsh_residual) && has_floor(Metric::density_change)
                  && !has_floor(Metric::energy_change) && !has_floor(Metric::kinetic_change),
              "only BSH residual and density change have a floor");
    }
    {
        auto m = ground();
        const auto app = resolve({}, m, fine, false);
        check(near(find(app, Metric::density_change)->floor, 7e-6), "application factor overrides the shared default");
        check(near(find(app, Metric::bsh_residual)->floor, shared_floor_factor * 1e-6) && shared_floor_factor == 5.0,
              "shared default factor is 5");
        Request r; r.floor_factor = 2.0;
        const auto user = resolve(r, m, fine, false);
        check(near(find(user, Metric::density_change)->floor, 2e-6) && near(find(user, Metric::bsh_residual)->floor, 2e-6),
              "user factor overrides application and shared factors");
        r.floor_factor = 0.0;
        check(near(find(resolve(r, m, fine, false), Metric::bsh_residual)->floor, 0.0), "a zero user factor is allowed");
    }
    {
        Request r; r.targets[Metric::bsh_residual] = 1e-5;
        const auto at_coarse = *find(resolve(r, ground(), coarse, false), Metric::bsh_residual);
        const auto at_fine = *find(resolve(r, ground(), fine, false), Metric::bsh_residual);
        check(near(at_coarse.floor, 5e-4) && near(at_fine.floor, 5e-6)
                  && near(at_coarse.effective, 5e-4) && near(at_fine.effective, 1e-5),
              "the same request at two thresholds gives two floors");
    }

    // ---- Limits ----
    {
        ResolvedCriterion plain{Metric::bsh_residual, 1e-3, 0.0, 1e-3, LimitRule::plain};
        const auto equal = one(plain, MetricValue::measured(1e-3));
        check(equal.result == CheckResult::met && equal.limit && near(*equal.limit, 1e-3)
                  && near(equal.absolute, 1e-3) && equal.relative == 0.0,
              "plain: value equal to T is met; relative recorded as zero");
        check(one(plain, MetricValue::measured(std::nextafter(1e-3, 1.0))).result == CheckResult::unmet,
              "plain: value just above T is unmet");
        check(one(plain, MetricValue::measured(5e-4, 100.0)).limit == 1e-3, "plain ignores any measured scale");
    }
    {
        ResolvedCriterion scaled{Metric::bsh_residual, 1e-3, 0.0, 1e-3, LimitRule::scaled};
        const auto zero = one(scaled, MetricValue::measured(1e-3, 0.0));
        check(zero.result == CheckResult::met && zero.limit && near(*zero.limit, 1e-3)
                  && near(zero.absolute, 1e-3) && near(zero.relative, 1e-3) && zero.scale && *zero.scale == 0.0,
              "scaled, scale 0: limit T; relative recorded as T");
        check(one(scaled, MetricValue::measured(std::nextafter(1e-3, 1.0), 0.0)).result == CheckResult::unmet,
              "scaled, scale 0: just above T is unmet");
        const auto large = one(scaled, MetricValue::measured(0.05, 99.0));
        check(large.result == CheckResult::met && large.limit && near(*large.limit, 0.1), "scaled, large scale: T*(1+scale)");
        check(one(scaled, MetricValue::measured(0.1 + 1e-12, 99.0)).result == CheckResult::unmet, "scaled: above T*(1+scale) is unmet");
        auto derived = MetricValue::measured(0.002);
        derived.evidence.components = {{"x", 0.002, 1.0}, {"y", 0.001, 3.0}};
        const auto from_evidence = one(scaled, derived);
        check(from_evidence.scale && *from_evidence.scale == 3.0 && near(*from_evidence.limit, 4e-3),
              "scaled: the scale may come from the application's evidence");
    }
    {
        ResolvedCriterion scaled{Metric::bsh_residual, 1e-3, 0.0, 1e-3, LimitRule::scaled};
        const auto missing = one(scaled, MetricValue::measured(1e-9));
        check(missing.result == CheckResult::unmet && missing.reason == "scale_unavailable" && !missing.limit,
              "scaled with unavailable scale is unmet with a reason, never plain");
        auto bad = MetricValue::measured(1e-9); bad.scale = Scale::measured(-1.0);
        check(one(scaled, bad).result == CheckResult::invalid, "scaled with an invalid scale is invalid");
    }
    {
        ResolvedCriterion plain{Metric::bsh_residual, 1.0, 0.0, 1.0, LimitRule::plain};
        for (const auto& value : {MetricValue::unavailable("nope"), MetricValue::invalid("bad"),
                                  MetricValue::not_applicable("na"), MetricValue::measured(-1.0),
                                  MetricValue::measured(madness::runtime_quiet_nan())})
            check(one(plain, value).result != CheckResult::met, "unavailable or invalid measurement is never met");
        ResolvedCriterion density{Metric::density_change, 1.0, 0.0, 1.0, LimitRule::plain};
        check(one(density, MetricValue::measured(0.0)).reason == "comparison_unavailable",
              "a change metric without a valid comparison is not met");
    }

    // ---- The decision ----
    {
        const auto s = bsh_settings(1e-3, fine, 5);
        const auto met = bsh_only(1e-4);
        auto d = decide(s, task, {1, 1, true}, met, false);
        check(d.action == Action::finish_protocol && d.reason == "intermediate_criteria_met" && d.checkpoint,
              "all met at an intermediate level finishes the level");
        d = decide(s, task, {1, 1, true}, met, true);
        check(d.action == Action::complete && d.reason == "final_criteria_met", "all met at the final level completes");
    }
    {
        const auto s = bsh_settings(1e-3, fine, 3);
        const auto unmet = bsh_only(1.0, 3);
        const auto mid = decide(s, task, {3, 3, true}, unmet, false);
        const auto fin = decide(s, task, {3, 3, true}, unmet, true);
        check(mid.action == Action::finish_protocol && mid.reason == "iteration_limit", "cap at intermediate finishes the level");
        check(fin.action == Action::stop && fin.reason == "iteration_limit", "cap at final stops");
        const auto below = decide(s, task, {2, 2, true}, bsh_only(1.0, 2), true);
        check(below.action == Action::update && below.reason == "criteria_unmet" && !below.checkpoint, "unmet below cap updates");
        auto cadence = s; cadence.checkpoint_interval = 2;
        check(decide(cadence, task, {2, 2, true}, bsh_only(1.0, 2), true).checkpoint, "update on the cadence checkpoints");
    }
    {
        const auto s = bsh_settings(1e-3, fine, 5);
        for (bool final_level : {true, false}) {
            const auto d = decide(s, task, {1, 1, false}, bsh_only(0.0), final_level);
            check(d.action == Action::stop && d.reason == "invalid_state", "invalid state stops, whatever the measurements");
        }
        auto other_task = bsh_only(0.0); other_task.info.task_id = "other";
        auto other_level = bsh_only(0.0); other_level.info.protocol = coarse;
        auto other_context = bsh_only(0.0); other_context.info.context_id = "other";
        for (const auto& m : {other_task, other_level, other_context}) {
            const auto d = decide(s, task, {1, 1, true}, m, true);
            check(d.action == Action::stop && d.reason == "iteration_context_mismatch", "foreign task/level stops with context reason");
        }
        const auto d = decide(s, task, {2, 2, true}, bsh_only(0.0, 1), true);
        check(d.action == Action::stop && d.reason == "iteration_context_mismatch", "foreign iteration stops with context reason");
        auto stranger = bsh_only(0.0); stranger.states[0].id = "someone";
        check(decide(s, task, {1, 1, true}, stranger, true).reason == "subject_membership_mismatch", "foreign subject stops");
    }
    {
        // Sweep inputs: no outcome is ever a stall, and every action is one of four.
        const auto s = bsh_settings(1e-3, fine, 4);
        for (std::size_t n = 0; n <= 5; ++n)
            for (double value : {0.0, 1e-3, 1.0, 1e3})
                for (bool final_level : {true, false})
                    for (bool valid : {true, false}) {
                        const auto d = decide(s, task, {n, n, valid}, bsh_only(value, n), final_level);
                        check(d.reason.find("stall") == std::string::npos
                                  && (d.action == Action::update || d.action == Action::finish_protocol
                                      || d.action == Action::complete || d.action == Action::stop),
                              "no input produces a stall outcome");
                    }
    }

    // ---- Change metrics and their comparison ----
    {
        // Density change at the final level, plain 1e-3; the solve is at update 2.
        const IterationInfo now{"scf", fine, 2, "ctx"};
        const Comparison earlier{"scf", fine, 1, "ground"};
        ResolvedCriterion density{Metric::density_change, 1e-3, 0.0, 1e-3, LimitRule::plain};
        auto value = MetricValue::measured(1e-4);
        check(check_metric(density, value, earlier, now).result == CheckResult::met,
              "a valid subject-level comparison is accepted");
        auto own = value; own.comparison = earlier;
        check(check_metric(density, own, std::nullopt, now).result == CheckResult::met,
              "a valid per-metric comparison is accepted");
        auto other_task = earlier; other_task.task_id = "other";
        auto other_level = earlier; other_level.protocol = coarse;
        auto same_iteration = earlier; same_iteration.iteration = 2;
        auto later_iteration = earlier; later_iteration.iteration = 3;
        auto no_subject = earlier; no_subject.subject.clear();
        for (const auto& bad : {other_task, other_level, same_iteration, later_iteration, no_subject}) {
            check(check_metric(density, value, bad, now).reason == "comparison_unavailable",
                  "a mismatched subject-level comparison is rejected");
            auto per_metric = value; per_metric.comparison = bad;
            check(check_metric(density, per_metric, earlier, now).reason == "comparison_unavailable",
                  "a mismatched per-metric comparison is rejected, even with a valid subject-level one");
        }
        // Fix: a comparison from another level is rejected whatever its iteration.
        for (std::size_t iteration : {0, 1, 5}) {
            const Comparison coarser{"scf", coarse, iteration, "ground"};
            check(check_metric(density, value, coarser, now).reason == "comparison_unavailable",
                  "a comparison from another protocol level is rejected");
            check(check_metric(density, value, coarser, {"scf", fine, 0, "ctx"}).reason == "comparison_unavailable",
                  "the first update at a level cannot compare with the level before");
        }
        // Energy change uses the same rule.
        ResolvedCriterion energy{Metric::energy_change, 1e-6, 0.0, 1e-6, LimitRule::plain};
        check(check_metric(energy, MetricValue::measured(1e-7), earlier, now).result == CheckResult::met
                  && check_metric(energy, MetricValue::measured(1e-7), Comparison{"scf", coarse, 1, "ground"}, now)
                             .reason == "comparison_unavailable",
              "energy change: same level accepted, another level rejected");
        // Through decide: the subject comparison of a state reaches the check.
        Request r; r.targets[Metric::density_change] = 1e-3; r.max_updates = 5;
        const ModelMetrics model{{Metric::density_change, {Support::supported, false, {}, LimitRule::plain, 0.0}}};
        const auto s = resolve(r, model, fine, true);
        IterationMetrics m{now, {{"ground", earlier, {{Metric::density_change, MetricValue::measured(1e-4)}}}}};
        check(decide(s, task, {2, 2, true}, m, true).action == Action::complete, "decide: a valid comparison completes");
        m.states[0].comparison = Comparison{"scf", coarse, 1, "ground"};
        check(decide(s, task, {2, 2, true}, m, true).action == Action::update,
              "decide: a comparison from another level does not complete");
    }

    // ---- All criteria and all subjects must be met ----
    {
        Request r; r.targets[Metric::bsh_residual] = 1e-3; r.targets[Metric::energy_change] = 1e-6; r.max_updates = 5;
        const ModelMetrics model{{Metric::bsh_residual, {Support::supported, false, {}, LimitRule::plain, 0.0}},
                                 {Metric::energy_change, {Support::supported, false, {}, LimitRule::plain, {}}}};
        const auto s = resolve(r, model, fine, true);
        const ExpectedTask two{"scf", "ctx", {"a", "b"}};
        const auto state = [](const std::string& id, double bsh, double energy) {
            return StateMetrics{id, Comparison{"scf", fine, 0, id},
                                {{Metric::bsh_residual, MetricValue::measured(bsh)},
                                 {Metric::energy_change, MetricValue::measured(energy)}}};
        };
        const auto run = [&](double a_bsh, double a_e, double b_bsh, double b_e) {
            return decide(s, two, {1, 1, true},
                          IterationMetrics{{"scf", fine, 1, "ctx"}, {state("a", a_bsh, a_e), state("b", b_bsh, b_e)}},
                          true);
        };
        const auto all = run(1e-4, 1e-7, 1e-4, 1e-7);
        check(all.action == Action::complete && all.checks.size() == 4, "every criterion of every subject met: complete");
        check(run(1.0, 1e-7, 1e-4, 1e-7).action == Action::update, "one subject, one criterion unmet: update");
        check(run(1e-4, 1e-7, 1e-4, 1.0).action == Action::update, "the other subject, the other criterion unmet: update");
        check(run(1e-4, 1.0, 1.0, 1e-7).action == Action::update, "each subject meets a different criterion: update");
        check(run(1.0, 1.0, 1e-4, 1e-7).action == Action::update, "one subject met entirely, the other not: update");
        // A duplicate subject is rejected, even when the expected set matches.
        IterationMetrics dup{{"scf", fine, 1, "ctx"}, {state("a", 0.0, 0.0), state("b", 0.0, 0.0), state("a", 0.0, 0.0)}};
        const auto d = decide(s, two, {1, 1, true}, dup, true);
        check(d.action == Action::stop && d.reason == "duplicate_subject", "a duplicate subject is rejected");
    }

    // ---- Progress: the cap and the cadence ----
    {
        // A resumed solve: 2 updates in this run, 4 at the level in all.
        const auto s = bsh_settings(1e-3, fine, 3);
        const auto unmet = [](std::size_t n) { return bsh_only(1.0, n); };
        auto d = decide(s, task, {2, 4, true}, unmet(2), true);
        check(d.action == Action::update, "the cap counts updates in this run (main_updates), not at the level");
        d = decide(s, task, {3, 4, true}, unmet(3), true);
        check(d.action == Action::stop && d.reason == "iteration_limit", "the cap is reached by main_updates");
        auto cadence = s; cadence.checkpoint_interval = 4;
        check(decide(cadence, task, {2, 4, true}, unmet(2), true).checkpoint,
              "the cadence counts updates at the level (updates_at_protocol)");
        cadence.checkpoint_interval = 2;
        check(!decide(cadence, task, {2, 5, true}, unmet(2), true).checkpoint,
              "off the cadence of updates_at_protocol: no save, whatever main_updates is");
        // Fix: a resumed run does not save before its own first update.
        cadence.checkpoint_interval = 4;
        check(!decide(cadence, task, {0, 4, true}, unmet(0), true).checkpoint,
              "a resumed run does not save at its iteration 0");
        check(decide(cadence, task, {0, 4, true}, bsh_only(1e-4, 0), true).checkpoint,
              "a resumed run that completes at iteration 0 still saves its endpoint");
        // main_updates may not exceed updates_at_protocol.
        d = decide(s, task, {2, 1, true}, unmet(2), true);
        check(d.action == Action::stop && d.reason == "iteration_context_mismatch",
              "main_updates above updates_at_protocol is rejected");
        // Converging on the last allowed update completes; it does not stop.
        d = decide(s, task, {3, 3, true}, bsh_only(1e-4, 3), true);
        check(d.action == Action::complete && d.reason == "final_criteria_met",
              "converged on the last allowed update: complete, not stop");
    }

    // ---- The measured scale ----
    {
        auto energy = MetricValue::measured(1e-6);
        energy.evidence.current = -3.0; energy.evidence.previous = -2.0;
        auto e = measurement_scale(Metric::energy_change, energy);
        check(e.status == Availability::measured && e.value && *e.value == 3.0,
              "energy scale: the larger magnitude of current and previous");
        auto kinetic = MetricValue::measured(1e-6);
        kinetic.evidence.current = 1.5; kinetic.evidence.previous = 4.0;
        e = measurement_scale(Metric::kinetic_change, kinetic);
        check(e.status == Availability::measured && e.value && *e.value == 4.0, "kinetic scale from its evidence");
        auto density = MetricValue::measured(1e-6);
        density.evidence.current_norm = 2.0; density.evidence.previous_norm = 2.5;
        e = measurement_scale(Metric::density_change, density);
        check(e.status == Availability::measured && e.value && *e.value == 2.5,
              "density scale: the larger of the two norms");
        auto half = MetricValue::measured(1e-6); half.evidence.current = 1.0;
        check(measurement_scale(Metric::energy_change, half).status == Availability::unavailable,
              "energy scale without the previous value is unavailable");
        auto given = energy; given.scale = Scale::measured(7.0);
        check(*measurement_scale(Metric::energy_change, given).value == 7.0, "a measured scale is taken as given");
    }

    // ---- Metric names ----
    for (auto metric : {Metric::bsh_residual, Metric::density_change, Metric::energy_change, Metric::kinetic_change})
        check(metric_from_name(metric_name(metric)) == metric, "metric_from_name(metric_name(m)) == m");
    rejects([] { metric_from_name("residual"); }, {"residual"}, "an unknown metric name is rejected");

    // ---- Saved states ----
    {
        const auto saved = bsh_only(1e-4, 7);
        const auto loose = bsh_settings(1e-3, fine);
        const auto completion = saved_completion(loose, task, saved, true);
        check(completion && completion->action == Action::complete && completion->reason == "saved_metrics_satisfy_request",
              "saved measurements meeting the current limits complete at the final level");
        check(!saved_completion(loose, task, saved, false), "saved measurements at an intermediate level return nothing");
        const auto tight = bsh_settings(1e-5, fine);
        check(!saved_completion(tight, task, saved, true), "met an older, looser request but not the current one: nothing");
        auto foreign = saved; foreign.info.task_id = "other";
        check(!saved_completion(loose, task, foreign, true), "invalid saved measurements return nothing");
        check(completion && !completion->checkpoint, "a saved completion does not ask for a save");
    }

    if (failures == 0) std::cout << "test_convergence_decision passed\n";
    return failures == 0 ? 0 : 1;
}
