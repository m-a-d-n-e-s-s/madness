# Adopting the shared convergence and restart modules

This guide is for the owner of a solver that madqc runs (`nemo`, `cis`, `oep`,
`mp2`, `cc2`) who wants it to use the same convergence, restart and results
code as the ground state (`--wf=scf`) and the response (`--wf=response`). It is
also the place to start when reviewing that code. Read it in order.

The modules arrive over several pull requests. This guide describes them as
they stand when the series is complete, so some of the files it names may not
exist yet in the tree you are reading. The convergence module itself,
`src/madness/chem/Convergence.h`, comes first.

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
  under `states/`, with its functions, a record of what it is, and its
  per-iteration history.
- **Whether to restart is decided at launch, from what is saved.** Nothing
  stores a "converged" flag. At launch the saved measurements are judged again
  against today's request, and the run reuses, resumes or starts fresh.
- **One results file reports everything**: `results.json` at the top of the run
  folder, with one entry per application, and `summary.txt` beside it.

Convergence is three steps and one loop:

```
the solver measures   -> Measured   values per state, or none with a reason
resolve(...)          -> limits     once per level: the target or default, raised to the floor
decide(...)           -> Verdict    every state, every limit: value <= limit
solve_level / solve   -> the loop   measure, decide, record, update
```

**The solver measures; the module only compares.** The solver keeps its
functions, its update (KAIN, step restriction), its history and its failures.
The module turns targets, defaults and the level into limits, compares
measurements with them, and never touches a function.

## 2. The words

- **Solution**: what one solver is responsible for. It has one or more
  **states**: the ground state has one, a driven response one per perturbation
  and frequency, an excited-state solve one per requested root. Every state of
  a solution is held to the same limits.
- **Restart**: starting from this run's own saved state in `states/`.
- **Seed**: starting functions that came from somewhere else (Dalton, NWChem,
  another run's restart file), used only when the input names them with
  `seed`. A seed is never called a guess.
- **Guess**: the starting functions the solver builds itself (the atomic guess)
  when there is neither a saved state nor a seed.
- **Level** (`Level`): one entry of the protocol, a threshold `thresh` and the
  polynomial order `k`, and whether it is the final one.
- **Run folder**: one calculation, meaning one geometry and one model (method,
  functional, charge and spin, pseudopotentials). The accuracy can be
  tightened later in the same folder: the saved state is judged again and
  resumed. A different geometry or model needs its own folder.
- **Iteration**: within one solve, the number of updates made at the current
  level; iteration 0 is the state before the first update.
- **Node**: one saved state inside a run folder, one folder under `states/`.

## 3. The module: `Convergence.h`

Everything is in `namespace madness::convergence`. It is header-only and pure:
no World, MPI, MRA or files.

```cpp
enum class Metric { bsh_residual, density_change, energy_change, kinetic_change };

struct Level       { double thresh; int k; bool final; };
struct Measurement { Metric what; std::optional<double> value; std::string reason; };
struct StateValues { std::string id; std::vector<Measurement> values; };
struct Measured    { std::string who; Level when; std::vector<StateValues> states; std::string stopped; };

struct Targets  { std::map<Metric, double> written; };             // only what the user wrote
struct Defaults {                                                   // the solver's policy
    std::map<Metric, std::function<double(const Level&)>> required; // default limit at a level
    std::set<Metric> measurable;                                    // anything else written is an input error
    std::map<Metric, std::string> definition;                       // how this solver defines each metric
    double floor_factor = 5.0;
};
struct Limit { Metric what; double value; };
std::vector<Limit> resolve(const Targets&, const Defaults&, const Level&, const std::string& who);

struct Check   { std::string state; Metric what; std::optional<double> value; double limit; bool met; std::string reason; };
struct Verdict { std::vector<Check> checks; bool converged; };
Verdict decide(const Measured&, const std::vector<Limit>&);

struct ConvergingSolver {
    virtual std::string name() const = 0;
    virtual Defaults defaults() const = 0;
    virtual Measured measure(const Level&) = 0;
    virtual void update() = 0;
};
LevelResult solve_level(ConvergingSolver&, const std::vector<Limit>&, const Level&, std::size_t max_updates, const Observer& = {});
std::vector<LevelResult> solve(ConvergingSolver&, const Targets&, const std::vector<Level>&, std::size_t max_updates, const Observer& = {});
```

`test_convergence.cc` exercises all of it with a toy solver.

## 4. The rule

- **The criteria** are the solver's required metrics plus every metric with a
  written target. A written target for a metric outside `measurable` is an
  input error naming the solver.
- **A written target is judged as written at the final level.** At an
  intermediate level the limit is the larger of the target (or default) and
  the **floor**, `floor_factor x thresh`, for the residual and the density
  change only. **The floor never applies at the final level.** Each solver sets
  its own factor; 5 unless it says otherwise.
- **An unwritten target** is the solver's default at that level
  (`Defaults::required`), e.g. the ground state's `5 x max(thresh, 1e-4)`.
- **The comparison is `value <= limit`.** There is no scaled rule: a solver
  that wants a relative measure divides before it reports (the driven
  response reports its residual relative to the size of the response).
- **A missing value is never met.** Its `reason` is carried into the `Check`
  for the output. A NaN or negative value is never met (`invalid_value`).
- **Converged** means every state meets every limit, and there is at least one
  check.
- **The loop** (`solve_level`) measures, decides, calls the observer, and stops
  on `converged` or after `max_updates` updates (zero: evaluate once and judge).
  An intermediate level that reaches its cap moves on; `solve` runs every level
  in turn. A solver that reports `stopped` (rule 2) ends the level and the
  protocol, with its reason. There is no stall exit.

## 5. Four rules for the solver

The module does not police these; the solver keeps them.

1. **History is yours.** A change metric is compared only with an earlier
   iteration of the same solve at the same level. Otherwise leave the value
   empty with a reason (`"no_previous_iteration"`). A run that has just loaded
   a saved state therefore makes one update before any change can count.
   Excited states match roots by overlap before comparing; a root without a
   match reports its changes empty, with the reason.
2. **Failure is yours, and it is reported, not thrown.** On NaN or divergence
   the solver sets `Measured::stopped` with the reason. The iteration is still
   decided and recorded; then the level ends as `stopped` with that reason, and
   no later level runs. The other states of a calculation carry on: a diverged
   response state stops that state only.
3. **On restart, judge what was requested.** Build the saved `Measured` with
   every state the request asks for, leaving states that were never saved
   empty, then `decide(saved, resolve(targets, defaults, final level))`. Five
   roots requested with three saved does not converge, so the solution resumes.
   A value saved under another `definition` counts as missing.
4. **Saving belongs to the caller.** When to checkpoint (end of a level, every
   N updates) is the I/O code's rule, not the module's.

## 6. A worked example: the ground state

- **Measurements.** The residual is the maximum over the iterated orbitals of
  `||psi_i - G(psi)_i||`; the density change is the L2 change of each spin
  density, reduced by the maximum; energy and kinetic change are absolute
  differences against the previous iteration at the same level.
- **Defaults.** Residual and density change are required:
  `5 x max(thresh, 1e-4)` and `max(5, natom) x max(thresh, 1e-4)`, the old
  `dconv` rule. Energy and kinetic change are measurable and become criteria
  only when written. A frozen-occupied solve (virtuals) measures only the
  residual.
- **The driven response** reports the residual relative to the size of the
  response, `sqrt(sum ||r_i||^2) / sqrt(sum ||x_i||^2)`, and the absolute change
  of the induced density; its default limit is `100 x` the finest threshold,
  and it sets its own floor factor. Excited states add the change of the
  excitation energy.

These defaults reproduce the earlier behaviour and are interim.

## 7. On disk

```
<run>/
  <input file>
  results.json           every value, with its convergence (section 8)
  summary.txt            the same, as text; what is not complete comes first
  timings.json           one entry per launch
  states.json            every saved state with its record, for information only
  states/
    ground_state/        one node
      history.jsonl
      archive/           the application's functions
        record.cbor      the node's record: what a restart reads
    virtuals/
    response/<state>/    driven states; response/excited-<model>/ for a root set
  seeds/
    ground_state/        a seed: same layout, kind "seed", never written by a solve
```

- **What the code reads, and what is for people:** see the madqc README,
  section "What the code reads, and what is for people".
- **`archive/record.cbor`** (the node record, `NodeDescription`, in binary CBOR
  with a format name and version) is what a restart needs, and only
  measurements, never verdicts: `kind`, the `protocol` level it was saved at,
  `updates_at_protocol`, `settings` (what identifies the model: the molecule, functional, occupations, fields; never tolerances), `metrics` (the
  saved state's measurements), `lineage` (what it was computed from, e.g. the
  ground state for a response, or the seed it started from), `saved_at`,
  `code_version`, `level_finished` (informational; it never decides reuse) and
  `details` (the application's own facts about its archive). One record per
  node, never one per archive writer file. `madqc --states=<run>` shows every
  node's record without changing the folder.
- **`history.jsonl`** has one JSON line per launch (time, code version,
  processes, threads) and one per decision: the iteration, every measurement, the
  decision and every check with its target and limit (`history_row` in
  `IterationHistory.h`). It is appended to and never rewritten.
- **A save is made safe by writing aside, then swapping** (`Node::save`). The
  application writes its functions into `archive.new/`, then the record goes
  into `archive.new/record.cbor.tmp`. Renaming it to `archive.new/record.cbor`
  is the commit point; then the old archive is moved aside and the new one into
  place. An `archive.new/` without its record is discarded the next time the
  node is read, and one with it is finished, so a node always holds functions
  and a record from the same save. A node folder saved before the record moved
  into the archive (`description.json` beside `archive/`) is not read. Rank 0 does the file work;
  `RootCoordination.h` makes every rank see its errors.

## 8. The results file

Water at `protocol [1e-4, 1e-6]` with no target written (abridged; the
convergence values are illustrative):

```json
{
  "version": 8,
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

1. **Write your metric definitions.** For each of the four metrics: measurable
   or not, over which functions, weights, reduction and units, and a one-line
   `definition` label. Decide what a state is (one per orbital set, one per
   root).
2. **Implement `ConvergingSolver`**, or keep your loop and call `decide` from
   it: evaluate the state, `measure`, `decide`, record, and only then `update`.
   Keep comparison history in the solver and drop it at each level change.
3. **Write `defaults()`.** Start from defaults that reproduce your current
   stopping rule, so results do not move on adoption.
4. **Build the targets** from the input: the written `convergence.*` keys, the
   iteration limit, `checkpoint.every_iterations`. Refuse your old tolerance
   keys with a message naming the new ones.
5. **Write the node binding**: the folder, `settings` that identify your model,
   the archive write and read, and the restart judgement (rule 3) at launch.
6. **Record every decision** in the node's history.
7. **Write your results entry** with `write_results_entry`, and register the
   application in `results_json_applications()`.
8. **Test it.**
   - `resolve`/`decide` on your defaults with hand-made measurements (as
     `test_convergence.cc` does for the module).
   - A short solve that stops on the expected iteration with the old defaults.
   - Restart: a run stopped by its iteration limit resumes; a converged run is
     reused without iterating; a changed model starts fresh.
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
