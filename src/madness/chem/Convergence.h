#pragma once

// Convergence: measure, resolve once per level, decide every iteration, and
// one loop that runs them for any solver.
//
//   the solver measures   -> Measured   (values per state, or none with a reason)
//   resolve(...)          -> Limits     (once per level: target or default, floor)
//   decide(...)           -> Verdict    (value <= limit for every state and limit)
//   solve_level / solve   -> the loop: measure, decide, observe, update
//
// Pure: no World, MPI, MRA or files. The solver owns its history and its
// failures; saving belongs to the caller (see ADOPTING.md).
#include <madness/misc/misc.h>

#include <algorithm>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace madness::convergence {

// WHAT can be measured.
enum class Metric : std::uint8_t { bsh_residual, density_change, energy_change, kinetic_change };

inline const char* metric_name(Metric metric) {
    switch (metric) {
    case Metric::bsh_residual: return "bsh_residual";
    case Metric::density_change: return "density_change";
    case Metric::energy_change: return "energy_change";
    case Metric::kinetic_change: return "kinetic_change";
    }
    throw std::invalid_argument("unknown convergence metric");
}

inline Metric metric_from_name(const std::string& name) {
    for (auto metric : {Metric::bsh_residual, Metric::density_change, Metric::energy_change, Metric::kinetic_change})
        if (name == metric_name(metric)) return metric;
    throw std::invalid_argument("unknown convergence metric: " + name);
}

// WHEN: the protocol level. Intermediate levels raise limits to the floor;
// the final level judges the targets as written.
struct Level {
    double thresh = 0.0;
    int k = 0;
    bool final = true;
};

// One measured quantity of one state. No value: it could not be measured, and
// `reason` says why (for the output only). A missing value is never met.
struct Measurement {
    Metric what = Metric::bsh_residual;
    std::optional<double> value;
    std::string reason;
};

// One state of the solution and its measurements.
struct StateValues {
    std::string id;
    std::vector<Measurement> values;
};

// What measure returns: who measured, at which level, and each state's values,
// in the solver's order. `who` and `when` are labels for printing, history and restart.
// `stopped` is set when the solver cannot go on from this state (NaN,
// divergence): the iteration is still decided and recorded, then the level
// ends with that reason. It does not throw.
struct Measured {
    std::string who;
    Level when;
    std::vector<StateValues> states;
    std::string stopped;
};

// Only the targets the user wrote.
struct Targets {
    std::map<Metric, double> written;
};

// The solver's policy.
struct Defaults {
    // Required metrics and their default limit at a level (used when no target is written).
    std::map<Metric, std::function<double(const Level&)>> required;
    // Metrics this solver can measure; a written target outside this set is an input error.
    std::set<Metric> measurable;
    // How this solver defines each metric, e.g. "relative: combined residual / combined norm".
    // Printed with the limits and saved with the measurements.
    std::map<Metric, std::string> definition;
    double floor_factor = 5.0;
};

// The floor applies to the metrics that track the representation's resolution.
inline bool has_floor(Metric metric) {
    return metric == Metric::bsh_residual || metric == Metric::density_change;
}

// The limit one metric is held to at a level.
struct Limit {
    Metric what = Metric::bsh_residual;
    double value = 0.0;
};

// Targets, defaults and level into limits; once per level. Throws on bad input.
inline std::vector<Limit> resolve(const Targets& targets, const Defaults& defaults, const Level& level,
                                  const std::string& who = "this solver") {
    const auto fail = [&](const std::string& what) { throw std::invalid_argument(what + " (" + who + ")"); };
    const auto usable = [](double x) { return madness::is_finite(x) && x >= 0.0; };
    if (!madness::is_finite(level.thresh) || level.thresh <= 0.0 || level.k <= 0) fail("invalid protocol level");
    if (!usable(defaults.floor_factor)) fail("invalid floor factor");
    for (const auto& [metric, target] : targets.written) {
        const std::string key = std::string("convergence.") + metric_name(metric);
        if (!usable(target)) fail(key + " must be finite and not negative");
        if (defaults.measurable.count(metric) == 0) fail(key + " is not measured by " + who);
    }
    std::set<Metric> selected;
    for (const auto& [metric, f] : defaults.required) selected.insert(metric);
    for (const auto& [metric, target] : targets.written) selected.insert(metric);
    std::vector<Limit> limits;
    for (const auto metric : selected) {
        const auto written = targets.written.find(metric);
        double value = 0.0;
        if (written != targets.written.end()) value = written->second;
        else {
            const auto& f = defaults.required.at(metric);
            if (!f) fail(std::string("no default for ") + metric_name(metric));
            value = f(level);
            if (!usable(value)) fail(std::string("invalid default for ") + metric_name(metric));
        }
        if (!level.final && has_floor(metric)) value = std::max(value, defaults.floor_factor * level.thresh);
        limits.push_back({metric, value});
    }
    if (limits.empty()) fail("no convergence criteria");
    return limits;
}

// One comparison, kept for the iteration table and the history.
struct Check {
    std::string state;
    Metric what = Metric::bsh_residual;
    std::optional<double> value;
    double limit = 0.0;
    bool met = false;
    std::string reason; // the measurement's reason when it has no value; "invalid_value" for NaN or < 0
};

struct Verdict {
    std::vector<Check> checks;
    bool converged = false; // every state meets every limit (and there is at least one check)
};

// Compares every state against every limit. Nothing else.
inline Verdict decide(const Measured& measured, const std::vector<Limit>& limits) {
    Verdict verdict;
    std::set<std::string> seen;
    for (const auto& [state, values] : measured.states) {
        if (!seen.insert(state).second) throw std::invalid_argument("state " + state + " reported twice");
        std::map<Metric, const Measurement*> by_metric;
        for (const auto& m : values)
            if (!by_metric.emplace(m.what, &m).second)
                throw std::invalid_argument("state " + state + " reports " + metric_name(m.what) + " twice");
        for (const auto& limit : limits) {
            Check check{state, limit.what, std::nullopt, limit.value, false, {}};
            const auto found = by_metric.find(limit.what);
            if (found == by_metric.end()) check.reason = "not_measured";
            else if (!found->second->value) {
                check.reason = found->second->reason.empty() ? "not_measured" : found->second->reason;
            } else {
                check.value = found->second->value;
                if (!madness::is_finite(*check.value) || *check.value < 0.0) check.reason = "invalid_value";
                else check.met = *check.value <= limit.value;
            }
            verdict.checks.push_back(std::move(check));
        }
    }
    verdict.converged = !verdict.checks.empty();
    for (const auto& check : verdict.checks) verdict.converged = verdict.converged && check.met;
    return verdict;
}

// WHO: the contract a solver implements. It measures and updates; it never
// judges convergence itself. On NaN or divergence it reports `stopped` with a
// reason instead of throwing.
struct ConvergingSolver {
    virtual ~ConvergingSolver() = default;
    virtual std::string name() const = 0;
    virtual Defaults defaults() const = 0;
    virtual Measured measure(const Level& level) = 0;
    virtual void update() = 0;
};

enum class Outcome : std::uint8_t { converged, iteration_limit, stopped };

inline const char* outcome_name(Outcome outcome) {
    switch (outcome) {
    case Outcome::converged: return "converged";
    case Outcome::iteration_limit: return "iteration_limit";
    case Outcome::stopped: return "stopped";
    }
    return "unknown";
}

// How one level ended.
struct LevelResult {
    Level level;
    Outcome outcome = Outcome::iteration_limit;
    std::size_t updates = 0; // updates made at this level
    Verdict verdict;         // the last one
    std::string reason;      // why the solver stopped (Outcome::stopped)
};

// Called after every decision, before any update: print and record here.
using Observer = std::function<void(const Measured&, const Verdict&, std::size_t updates)>;

// One level: measure, decide, observe; stop when converged, when the solver
// reports it cannot go on, or after `max_updates` updates (zero: evaluate once
// and judge).
inline LevelResult solve_level(ConvergingSolver& solver, const std::vector<Limit>& limits, const Level& level,
                               std::size_t max_updates, const Observer& observe = {}) {
    LevelResult result{level, Outcome::iteration_limit, 0, {}, {}};
    for (;;) {
        const auto measured = solver.measure(level);
        result.verdict = decide(measured, limits);
        if (observe) observe(measured, result.verdict, result.updates);
        if (!measured.stopped.empty()) {
            result.outcome = Outcome::stopped;
            result.reason = measured.stopped;
            return result;
        }
        if (result.verdict.converged) { result.outcome = Outcome::converged; return result; }
        if (result.updates >= max_updates) return result;
        solver.update();
        ++result.updates;
    }
}

// The protocol loop, the same for every solver. An intermediate level that
// reaches its cap moves on; a stopped level ends the protocol. The last result
// says how the solve ended.
inline std::vector<LevelResult> solve(ConvergingSolver& solver, const Targets& targets,
                                      const std::vector<Level>& protocol, std::size_t max_updates,
                                      const Observer& observe = {}) {
    std::vector<LevelResult> results;
    const auto defaults = solver.defaults();
    for (const auto& level : protocol) {
        results.push_back(solve_level(solver, resolve(targets, defaults, level, solver.name()), level,
                                      max_updates, observe));
        if (results.back().outcome == Outcome::stopped) break;
    }
    return results;
}

} // namespace madness::convergence
