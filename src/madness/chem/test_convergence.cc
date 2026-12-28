// Convergence.h: resolve, decide and the loop, on plain values and a toy solver.
#include <madness/chem/Convergence.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using namespace madness::convergence;

namespace {
int failures = 0;
void check(bool ok, const std::string& what) {
    if (!ok) { ++failures; std::cout << "FAIL: " << what << "\n"; }
}
template <class F> bool throws(F&& f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
double limit_of(const std::vector<Limit>& limits, Metric m) {
    for (const auto& l : limits) if (l.what == m) return l.value;
    return -1.0;
}

Defaults scf_like() {
    Defaults d;
    // the legacy rule: 5 * max(thresh, 1e-4)
    d.required[Metric::bsh_residual] = [](const Level& l) { return 5.0 * std::max(l.thresh, 1e-4); };
    d.measurable = {Metric::bsh_residual, Metric::energy_change};
    d.definition[Metric::bsh_residual] = "absolute: largest orbital residual";
    d.definition[Metric::energy_change] = "absolute: |E_n - E_n-1|";
    return d;
}

void resolution() {
    const Level coarse{1e-4, 6, false}, fine{1e-6, 8, true};
    auto d = scf_like();
    auto limits = resolve({}, d, fine);
    check(limits.size() == 1 && std::abs(limit_of(limits, Metric::bsh_residual) - 5e-4) < 1e-15,
          "default follows the level");
    Targets t; t.written[Metric::bsh_residual] = 1e-5;
    check(std::abs(limit_of(resolve(t, d, fine), Metric::bsh_residual) - 1e-5) < 1e-18,
          "final level judges the written target");
    check(std::abs(limit_of(resolve(t, d, coarse), Metric::bsh_residual) - 5e-4) < 1e-15,
          "intermediate level raises the target to the floor");
    t.written[Metric::energy_change] = 1e-9;
    limits = resolve(t, d, coarse);
    check(std::abs(limit_of(limits, Metric::energy_change) - 1e-9) < 1e-20, "no floor on the energy change");
    Targets bad; bad.written[Metric::density_change] = 1e-5;
    check(throws([&] { resolve(bad, d, fine, "scf"); }), "a target the solver cannot measure is an input error");
    Targets negative; negative.written[Metric::bsh_residual] = -1.0;
    check(throws([&] { resolve(negative, d, fine); }), "negative target refused");
    check(throws([&] { resolve({}, Defaults{}, fine); }), "no criteria refused");
    check(throws([&] { resolve({}, d, Level{0.0, 6, true}); }), "invalid level refused");
    // The floor never applies at the final level, whatever the factor.
    Defaults wide = d; wide.floor_factor = 20.0;
    Targets tight; tight.written[Metric::bsh_residual] = 1e-7;
    for (double thresh : {1e-4, 1e-6, 1e-8}) {
        check(std::abs(limit_of(resolve(tight, wide, {thresh, 8, true}), Metric::bsh_residual) - 1e-7) < 1e-22,
              "final level: the floor never raises the target");
        check(std::abs(limit_of(resolve(tight, wide, {thresh, 8, false}), Metric::bsh_residual) - 20.0 * thresh) < 1e-18,
              "intermediate level: the floor is factor x thresh");
    }
}

void decisions() {
    const std::vector<Limit> limits{{Metric::bsh_residual, 1e-4}, {Metric::energy_change, 1e-6}};
    Measured m{"toy", {1e-4, 6, true}, {}, {}};
    m.states = {{"a", {{Metric::bsh_residual, 5e-5, {}}, {Metric::energy_change, 1e-7, {}}}},
                {"b", {{Metric::bsh_residual, 5e-5, {}}, {Metric::energy_change, 1e-7, {}}}}};
    auto v = decide(m, limits);
    check(v.converged && v.checks.size() == 4, "every state meets every limit");
    m.states[1].values[1] = {Metric::energy_change, std::nullopt, "no_previous_iteration"};
    v = decide(m, limits);
    check(!v.converged && v.checks[3].reason == "no_previous_iteration", "missing value never met; reason kept");
    m.states[1].values.pop_back();
    v = decide(m, limits);
    check(!v.converged && v.checks[3].reason == "not_measured", "unreported metric never met");
    m.states[1].values = {{Metric::bsh_residual, std::numeric_limits<double>::quiet_NaN(), {}},
                          {Metric::energy_change, 1e-7, {}}};
    v = decide(m, limits);
    check(!v.converged && v.checks[2].reason == "invalid_value", "NaN never met");
    m.states[1].values = {{Metric::bsh_residual, 5e-5, {}}, {Metric::bsh_residual, 5e-5, {}}};
    check(throws([&] { decide(m, limits); }), "a metric reported twice is an error");
    m.states[1] = {"a", {{Metric::bsh_residual, 5e-5, {}}, {Metric::energy_change, 1e-7, {}}}};
    check(throws([&] { decide(m, limits); }), "a state reported twice is an error");
    Measured ordered{"toy", {1e-4, 6, true}, {{"root_2", {}}, {"root_10", {}}}, {}};
    v = decide(ordered, limits);
    check(v.checks.front().state == "root_2", "checks keep the solver's order of states");
    check(!decide(Measured{}, limits).converged, "nothing measured is not converged");
    // Restart: judge the requested states. A requested root with no saved
    // measurements is present with no values, so the set does not converge.
    Measured saved{"toy", {1e-6, 8, true}, {}, {}};
    saved.states = {{"root_0", {{Metric::bsh_residual, 1e-6, {}}, {Metric::energy_change, 1e-8, {}}}},
                    {"root_1", {}}};
    check(!decide(saved, limits).converged, "a requested state with no saved values does not converge");
}

// x -> x / 2 each update; residual |x|, energy x^2. The solver owns its
// history: the energy change is reported only against an earlier iteration
// at the same level.
struct Toy : ConvergingSolver {
    double x = 1.0;
    std::optional<double> previous_energy;
    std::optional<Level> previous_level;
    int measures = 0, updates = 0;
    bool explode = false;
    std::string name() const override { return "toy"; }
    Defaults defaults() const override {
        Defaults d = scf_like();
        d.required[Metric::energy_change] = [](const Level& l) { return l.thresh; };
        return d;
    }
    Measured measure(const Level& level) override {
        ++measures;
        if (explode) return {name(), level, {{"ground", {{Metric::bsh_residual, std::nullopt, "diverged"}}}}, "diverged"};
        const bool same_level = previous_level && previous_level->thresh == level.thresh && previous_level->k == level.k;
        if (!same_level) previous_energy.reset();
        Measured m{name(), level, {}, {}};
        const double energy = x * x;
        Measurement change{Metric::energy_change, std::nullopt, "no_previous_iteration"};
        if (previous_energy) change = {Metric::energy_change, std::abs(energy - *previous_energy), {}};
        m.states.push_back({"ground", {{Metric::bsh_residual, std::abs(x), {}}, change}});
        previous_energy = energy;
        previous_level = level;
        return m;
    }
    void update() override { ++updates; x /= 2.0; }
};

void loop() {
    {
        Toy toy;
        const std::vector<Level> protocol{{1e-2, 6, false}, {1e-4, 8, true}};
        std::size_t observed = 0;
        auto results = solve(toy, {}, protocol, 50, [&](const Measured&, const Verdict&, std::size_t) { ++observed; });
        check(results.size() == 2 && results.back().outcome == Outcome::converged, "converges over two levels");
        check(results[1].updates >= 1, "a new level makes at least one update before a change counts");
        check(observed == std::size_t(toy.measures), "observer sees every decision");
    }
    {
        Toy toy;
        auto r = solve_level(toy, resolve({}, toy.defaults(), {1e-8, 8, true}), {1e-8, 8, true}, 3);
        check(r.outcome == Outcome::iteration_limit && r.updates == 3 && toy.updates == 3, "the cap stops the level");
    }
    {
        Toy toy;
        auto r = solve_level(toy, resolve({}, toy.defaults(), {1e-8, 8, true}), {1e-8, 8, true}, 0);
        check(r.updates == 0 && toy.measures == 1, "zero updates: evaluate once and judge");
    }
    {
        Toy toy;
        const std::vector<Level> protocol{{1e-12, 6, false}, {1e-1, 8, true}};
        auto results = solve(toy, {}, protocol, 2);
        check(results[0].outcome == Outcome::iteration_limit && results[1].outcome == Outcome::converged,
              "an intermediate level at its cap moves on");
    }
    {
        // A diverged state does not throw: it is decided and recorded, the
        // level ends as stopped, and no later level runs.
        Toy toy; toy.explode = true;
        std::size_t observed = 0;
        auto results = solve(toy, {}, {{1e-4, 6, false}, {1e-6, 8, true}}, 10,
                             [&](const Measured&, const Verdict& v, std::size_t) { ++observed; check(!v.converged, "nothing converged"); });
        check(results.size() == 1 && results[0].outcome == Outcome::stopped && results[0].reason == "diverged",
              "a diverged state stops the level and the protocol, with its reason");
        check(toy.updates == 0 && observed == 1, "the stopping iteration is still recorded, and nothing is updated");
    }
}
} // namespace

int main() {
    resolution();
    decisions();
    loop();
    std::cout << (failures ? "test_convergence FAILED" : "test_convergence passed") << "\n";
    return failures ? 1 : 0;
}
