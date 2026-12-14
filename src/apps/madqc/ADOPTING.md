# Adopting the shared convergence and restart modules

This guide is for the owner of a solver that madqc runs (`nemo`, `cis`, `oep`,
`mp2`, `cc2`) who wants it to use the same convergence, restart and results
code as the ground state (`--wf=scf`) and the response (`--wf=response`). It is
also the place to start when reviewing that code. Read it in order; the
worked example in section 5 shows every piece in real code.

The modules arrive over several pull requests. This guide describes all of
them as they stand when the series is complete, so some of the files it names
may not exist yet in the tree you are reading.

## 1. What the shared design is

- **The user states an accuracy; the protocol is how to get there.** The
  convergence targets (`convergence.bsh_residual`, `convergence.density_change`,
  ...) say how converged the answer must be. The protocol (`protocol [1e-4,
  1e-6]`) is the sequence of numerical precisions the solver climbs to reach it.
- **One run folder is one calculation: one geometry and one model.**
  Everything a run produces lives in that folder, and a tighter accuracy can be
  asked for later in the same folder.
- **A saved state is a node folder.** Each solved thing (the ground state, a
  driven response state, a set of excited roots) is saved in its own folder
  under `states/`, with its functions, a description of what it is, and its
  per-iteration history.
- **Whether to restart is decided at launch, from what is saved.** Nothing
  stores a "converged" flag. At launch the saved measurements are judged again
  against today's request, and the run reuses, resumes or starts fresh.
- **One results file reports everything**: `results.json` at the top of the run
  folder, with one entry per application, and `summary.txt` beside it.

The split of responsibility is strict: **the application measures, the shared
module judges.** The application keeps its functions, its update (KAIN, step
restriction) and its comparison history. The module turns targets, measurements
and the protocol level into a decision, and never touches a function.

## 2. The words

- **Restart**: starting from this run's own saved state in `states/`.
- **Seed**: starting functions that came from somewhere else (Dalton, NWChem,
  another run's restart file), used only when the input names them with
  `seed`. A seed is never called a guess.
- **Guess**: the starting functions the solver builds itself (the atomic guess)
  when there is neither a saved state nor a seed.
- **Protocol level**: one entry of the protocol, a threshold `tau` and the
  polynomial order `k` that goes with it. The last entry is the final level.
- **Run folder**: one calculation, meaning one geometry and one model (method,
  functional, charge and spin, pseudopotentials). The accuracy is what the run
  asks for, and it can be tightened later in the same folder: the saved state
  is judged again and resumed. A different geometry or model needs its own
  folder.
- **Iteration**: within one solve, the number of updates made at the current
  protocol level; iteration 0 is the state before the first update.
  (task, protocol level, iteration) identifies the state being judged
  (`IterationInfo` in `IterationMetrics.h`).
- **Node**: one saved state inside a run folder, one folder under `states/`.
  The ground state is a node, and each response state is a node.

## 3. What adopting gives an application

- **Restart decided at launch.** `plan_restart` (`LadderPlanner.h`) re-judges
  the saved measurements against the current request. A saved state that meets
  it is reused without iterating; one that does not is resumed with a fresh
  iteration allowance; a finished intermediate level is never redone. There is
  no stored "converged" flag to go stale when the request changes.
- **A results file and summary that say what did not converge.** Every value
  carries the worst measured convergence of the states it came from, each state
  carries `status` (`complete` or `unconverged`), and `summary.txt` opens with
  what is not complete.
- **The shared input checks.** Targets must be finite and not negative; a target
  for a metric the application does not support is an error naming the
  application, and one it marks not applicable is reported as such; retired
  keys fail with a message saying what replaced them.
- **The same convergence rule as every other solver** (section 6), written down
  once in `ConvergenceDecision.h` and unit-tested there.

## 4. The four things an application supplies

All types are in `namespace madness::iteration`, in
`src/madness/chem/IterationMetrics.h` and `ConvergenceDecision.h` unless noted.

**a. What it measures each iteration.** After evaluating the state it is about
to update, the application fills an `IterationMetrics`: the iteration
(`IterationInfo`) and, for each subject (`StateMetrics`, e.g. `"ground"` or one
excited root), a `MetricValue` per metric. There are four metrics:

```cpp
enum class Metric : std::uint8_t { bsh_residual, density_change, energy_change, kinetic_change };
```

A `MetricValue` is `measured(value, scale)`, `unavailable(reason)`,
`not_applicable(reason)` or `invalid(reason)`. A change metric (all but the
residual) also names the earlier iteration it was compared with (`Comparison`). The
first iteration after a start or a level change has no comparison: report it
as unavailable, never as zero. Each metric also gets a written definition (what
is measured, over which functions, with which weights and reduction), stored
with the history so a reader knows what the numbers mean.

**Measurements describe the state before the update**: evaluate, measure,
decide, then update. A residual of the previous update is not a measurement of
this state.

**b. Its default targets and floors.** A `ModelMetrics` maps each metric to a
`ModelMetric`:

```cpp
struct ModelMetric {
    Support support = Support::unsupported;  // supported, not_applicable, unsupported
    bool default_criterion = false;          // always a criterion for this solver
    std::optional<double> default_target;    // used when the user wrote no target
    LimitRule rule = LimitRule::plain;       // plain: v <= T; scaled: v <= T * (1 + scale)
    std::optional<double> floor_factor;      // overrides the shared default (5)
    bool default_follows_level = false;      // unwritten target = factor * max(tau, default_target)
};
```

**c. What it saves as a state, and what identifies its model.** The application
writes its functions into the node's `archive/` folder in its own format, and
fills a `NodeDescription` (`NodeArchive.h`). Its `settings` must hold everything
that has to match for a saved state to be reused: the molecule and the model
(functional, occupations, external fields, solvent, ...), and never tolerances,
iteration limits or output controls. A changed setting means the saved state
belongs to a different calculation.

**d. What it reports as results.** One entry in `results.json`, written with
`write_results_entry` (`RunFiles.h`): its properties, the resolved final-level
`targets` (`results_targets`), and the measured metrics of each state it used
(`state_metrics`). Each property names the states it came from; the module
turns that into the property's `convergence`.

## 5. A worked example: the ground-state solver

The ground state (`SCF`, run by madqc's `--wf=scf`) is the first adopter.

**a. Measurements: `SCF::measure_iteration` (`SCF.cc`).** The residual is the
maximum over all iterated alpha and beta orbitals of `||psi_i - G(psi)_i||_2`,
with each orbital's norm kept as evidence for the scale. The density change is
the L2 change of each spin density, reduced by the maximum. Energy and kinetic
change are absolute differences. Each has a comparison only when the previous
state is an earlier iteration of the same solve at the same level:

```cpp
ground.metrics[Metric::bsh_residual] = maximum_residual(std::move(components));
const bool comparable = previous && previous->info.task_id == info.task_id &&
    previous->info.context_id == info.context_id && previous->info.protocol == info.protocol &&
    previous->info.iteration < info.iteration;
...
ground.metrics[Metric::density_change] = maximum_field_change({
    field(state.alpha_density, comparable ? &previous->alpha_density : nullptr),
    field(state.beta_density, comparable ? &previous->beta_density : nullptr)}, comparison);
```

`SCF::iteration_metric_definitions` writes the definitions. Restricted SCF
compares the one-spin density in both slots, not the total density.

**b. Defaults and floors: `SCF::iteration_model` (`SCF.cc`).**

```cpp
constexpr double legacy_dconv = 1e-4;
const ModelMetric residual{Support::supported, true, legacy_dconv, LimitRule::plain, {}, true};
...
const double density_factor = std::max(shared_floor_factor, double(molecule.natom()));
return {{Metric::bsh_residual, residual},
        {Metric::density_change, {Support::supported, true, legacy_dconv, LimitRule::plain, density_factor, true}},
        {Metric::energy_change, {Support::supported, false, 1e-5, LimitRule::plain, {}}},
        {Metric::kinetic_change, {Support::supported, false, 1e-5, LimitRule::plain, {}}}};
```

Residual and density change are always criteria and follow the level; energy
and kinetic change are measured and become criteria only when written. A
frozen-occupied solve (virtuals) marks the three change metrics not applicable.

**c. Saved state and model identity: `SCFCheckpoint` (`SCFCheckpoint.{h,cc}`).**
It binds the SCF to `states/ground_state/` (or `states/virtuals/`). Its
`settings` come from `scf_scientific_settings` (`SCFScientificSettings.cc`),
which takes every `dft` parameter and removes only a known list of
non-scientific ones (tolerances, iteration limits, plotting, output). A
parameter added later therefore counts as part of the model until someone
decides otherwise. `same_scf_model` compares two settings for reuse. The
archive is the usual SCF restart file (`scf.restartdata`), written by all ranks
into a staging folder and then moved into the node in one save. `plan` calls
`plan_restart`; `control` hands the solve its resolved settings and an observer
that saves when the decision asks for a checkpoint.

**d. Results: `report` in `SCFRun.cc`.** It writes the `ground_state` entry:
`total_energy`, `orbital_energies`, `energy_components`, the resolved targets,
where the run started (`start`), and the saved node's metrics with a `status`.
Properties are `complete` only when the solve met the request.

**What it took.** Over the nine SCF-specific files (`SCF.{h,cc}`, `SCFRun.*`,
`SCFCheckpoint.*`, `SCFScientificSettings.*`, `SCFInput.h`), about 2,600 lines
added and 480 removed against upstream. About 1,000 of the added lines are
`SCF.{h,cc}`, mostly the loop reshaped to evaluate, measure, decide and then
update. The new driver and binding files are about 1,500 lines. The SCF tests
add another 2,000. Most of that size is the SCF's own restart cases (frozen
virtuals, orbital step-down, seeds); a solver without them needs much less.

## 6. The convergence rule

`resolve` turns the request and the model into one target per criterion for a
given level; `decide` applies them to one iteration.

- **The criteria** are the model's default criteria plus every metric with a
  written target.
- **A written target is judged as written.** At an intermediate level the
  effective target is the larger of the written target and the floor. At the
  final level it is the written target; if that is below the floor, the run
  says so once at launch (`write_targets_below_floor`), and still judges the
  target as written.
- **The floor** is `floor_factor x tau`, for the residual and the density change
  only. The factor is 5 unless the model sets its own (the SCF density uses
  `max(5, natom)`) or the input writes `convergence.floor_factor`.
- **An unwritten target follows the level**, at every level including the
  final one:
  - ground state: residual `5 x max(tau, 1e-4)`, density change
    `max(5, natom) x max(tau, 1e-4)`;
  - response: `5 x max(tau, 100 x finest threshold)` for each metric the solver
    requires (driven states: residual and density change, scaled rule; excited
    states: residual, density change and excitation-energy change, plain rule).
- **Energy change** (ground state) is always reported and is required only
  when written. Excited states require the excitation-energy change, as above.
- **The comparison is `value <= limit`.** Plain: limit = T. Scaled: limit =
  T x (1 + scale), with the scale the application measured (for the residual
  the largest current function norm, for the density change the larger of the
  current and previous density norms). An unavailable or invalid measurement
  never meets a target, and a scaled check without a scale is unmet.
- **The decision.** All criteria met: `complete` at the final level,
  `finish_protocol` at an intermediate one. Iteration limit reached: `stop` at
  the final level, `finish_protocol` at an intermediate one. Otherwise `update`.
  There is no stall exit. A limit of zero is allowed: the state is evaluated
  once and judged, with no update.

The response measures, per state: the residual as the maximum over its stored
functions (X and Y, both spins) of the raw fixed-point residual before KAIN;
the density change as the L2 change of the kernel-induced density
(`4 sum phi x` static, `2 sum phi x` TDA, `2 sum phi (x + y)` full, for a real
closed shell).

These defaults reproduce the earlier behaviour: the old SCF engine check
(residual and density change against `5 x max(tau, dconv)`, never the energy)
and the old response rule. They are interim; measured defaults are later work.
Some things do differ from the old code on purpose:
- The shared response residual is the per-function maximum, where the old one
  was the combined norm `sqrt(sum_i ||r_i||^2)`. Since
  `max <= combined <= sqrt(N) x max`, no constant converts one into the other.
- Measurements describe the state before the update. The old SCF compared the
  previous update's residual.
- Excited states now require the residual; the old rule only reported it.
- The comparison is `<=`; the old SCF and excited-state checks used `<`.
- Under the scaled rule the relative coefficient is the target itself at every
  level; the old driven-response coefficient grew with `max(tau, dconv)`, so
  relative limits at coarse levels differ.

## 7. On disk

```
<run>/
  <input file>
  results.json           every value, with its convergence (section 8)
  summary.txt            the same, as text; what is not complete comes first
  timings.json           one entry per launch
  states/
    ground_state/        one node
      description.json
      history.jsonl
      archive/           the application's functions
    virtuals/
    response/<state>/    driven states; response/excited-<model>/ for a root set
  seeds/
    ground_state/        a seed: same layout, kind "seed", never written by a solve
```

- **`description.json`** is what a restart needs, and only measurements, never
  verdicts: `kind`, the `protocol` level it was saved at,
  `updates_at_protocol`, `settings` (the model, section 4c), `metrics` (the
  saved state's measurements), `lineage` (what it was computed from, e.g. the
  ground state for a response, or the seed it started from), `saved_at`,
  `code_version`, `level_finished` (informational; it never decides reuse) and
  `details` (the application's own facts about its archive).
- **`history.jsonl`** has one JSON line per launch (time, code version,
  processes, threads) and one per decision: the iteration, every measurement, the
  decision and every check with its target and limit (`history_row` in
  `IterationHistory.h`). It is appended to and never rewritten.
- **A save is made safe by writing aside, then swapping** (`Node::save`). The
  new archive goes into `archive.new` and the description into
  `description.json.tmp`. Renaming the description to `description.json.new`
  is the commit point; then the old archive is moved aside and the new one into
  place. An interrupted save is finished or discarded the next time the node is
  read, so a node always holds one consistent pair. Rank 0 does the file work;
  `RootCoordination.h` makes every rank see its errors.

## 8. The results file

Water at `protocol [1e-4, 1e-6]` with no target written (abridged; the
convergence values are illustrative):

```json
{
  "version": 7,
  "provenance": {"code_version": "...", "launched_at": "...", "mpi_processes": 4, ...},
  "calculations": [
    {
      "calculation_id": "ground_state",
      "application": "moldft",
      "protocol": {"threshold": 1e-06, "k": ...},
      "targets": {"bsh_residual": 0.0005, "density_change": 0.0005},
      "convergence": {"bsh_residual": 0.00021, "density_change": 0.00013, "energy_change": 3.4e-07},
      "properties": {
        "total_energy": {"units": "hartree", "value_type": "real", "value": -76.0681766866904, "status": "complete"}
      },
      "state_metrics": {
        "ground_state": {"protocol": {...}, "updates": 4, "status": "complete",
                         "subjects": {"ground": {"values": {...}, "availability": {}}}}
      }
    }
  ]
}
```

- **One entry per application**, keyed by `calculation_id`. Each application
  replaces its own entry and leaves the others alone. Register a new one in
  `results_json_applications()` (`Applications.hpp`).
- **A property** has `units`, `value_type`, then `value` (or `values`, one item
  per frequency or root, each with the keys that say what it belongs to), and
  `status`: `complete`, `partial` or `unavailable`, with an `availability`
  saying why a value is missing.
- **`convergence`** is the worst measured value of each targeted metric (plus
  the energy change) over the states a value came from, to three significant
  figures. When every value of an entry comes from one state, as for the ground
  state, the entry carries one `convergence` and its properties none.
- **`targets`** are the final-level targets as `resolve` produced them.
- **`status`** on each entry of `state_metrics` is `complete` when the saved
  measurements meet the current request at the final level (the same test a
  restart makes), otherwise `unconverged`. A failed calculation gets an entry
  with `"status": "failed"` and an `error`.
- **`run`** (response only) gives the `stop_reason` and lists `unconverged`
  states and `dropped_work`.

The full description, including derived quantities and `summary.txt`, is
`src/apps/molresponse/docs/guides/results_file.md` (that file arrives with a
later pull request; it is not in this one).

## 9. A checklist for adopting

1. **Write your metric definitions.** For each of the four metrics: supported
   or not, over which functions, weights, reduction, units, scale. Decide what
   a subject is (one per state, one per root).
2. **Reshape the loop** so each iteration evaluates the state, measures it,
   calls `decide`, saves if `decision.checkpoint`, and only then updates.
   Keep comparison history in the solver and drop it at each level change.
3. **Write `ModelMetrics`.** Start from defaults that reproduce your current
   stopping rule, so results do not move on adoption.
4. **Build the request** from the input: written `convergence.*` targets,
   `convergence.floor_factor`, the iteration limit, `checkpoint.every_iterations`
   (`scf_iteration_request` in `SCFInput.h` is the pattern). Refuse your old
   tolerance keys with a message naming the new ones.
5. **Write the node binding**: the folder, `settings` that identify your model,
   the archive write and read, `plan_restart` at launch.
6. **Append history rows** (`history_row`, `append_history`) at every decision.
7. **Write your results entry** with `write_results_entry`, and register the
   application in `results_json_applications()`.
8. **Test it.**
   - `resolve`/`decide` on your model with hand-made measurements (as
     `test_convergence_decision.cc` does for the module itself).
   - A short solve that stops on the expected iteration with the old defaults.
   - Restart: a run stopped by its iteration limit resumes; a converged run is
     reused without iterating; a changed model starts fresh (`test_restart` and
     the SCF checkpoint tests are the pattern).
   - Your `src/examples/qc` cases pass unchanged against their references.

## 10. What stays the same until you adopt

Nothing breaks. An application that has not adopted the modules keeps its own
iteration, its own convergence keys (`econv`, `dconv`, `convergence_criteria`)
and its own output (`calc_info.json` and its restart files), and madqc runs it
as before. madqc refuses the new `convergence.*` keys in a `dft` block it does
not own, so a deck cannot ask such a solver for something it does not do.

## 11. For Nemo specifically

`cis`, `oep`, `mp2` and `cc2` all start from the Nemo ground state, so adopting
Nemo's ground state carries the others most of the way: their reference becomes
a node with a model identity and measured convergence that their own steps can
read. Their own iterations can adopt later, one at a time.

Nemo iterates regularized functions `F_i`, with physical orbitals
`psi_i = R F_i`. Its owner decides:

1. **The residual.** Nemo today uses the RMS over orbitals of
   `||F_i - G(F)_i||` (`bsh_norm = norm2(world, residual) / sqrt(nemo.size())`
   in `Nemo::solve`), without `R` or occupations. The shared reduction is the
   maximum over functions. Is the maximum of the regularized residual the
   intended metric, or should it be the physical one?
2. **The density change.** Nemo compares `R^2 sum_i |F_i|^2` with unit weights,
   which for closed shells is one spin density. It is computed from the
   orbitals after the update, while the energy and residual describe the state
   before. Which spin and occupation cases are supported, with which weights,
   and the measurement moved before the update as the shared contract requires?
3. **The kinetic quantity.** `ke0 = ke + <rho, U1.U1>` in `Nemo::compute_energy_regularized`
   already includes the closed-shell factor and the nuclear correlation factor
   correction. Is `|ke0 - ke0_previous|` the kinetic change to report?
4. **The default criteria.** Nemo's current check uses `convergence_criteria`,
   default `bsh_residual` and `total_energy`: residual `< dconv` and energy
   change `< econv`, with no factor 5. At intermediate levels `SCFProtocol` uses
   `dconv = max(dconv, min(1e-3, 0.1 x sqrt(tau)))`. Should the Nemo model
   reproduce this as its interim default (as the SCF model reproduces the old
   SCF rule), or take the SCF's residual-and-density default?
5. **Nuclear response (CPHF)** is a separate later step: its residual is tested
   as `rms / ||xi||` together with a Hessian-row change below `1e-2`, and it has
   no per-solve outcome yet.
