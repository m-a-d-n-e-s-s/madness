# Agent Instructions for MADNESS

Canonical guidance for coding agents working on this repo. For installing
dependencies and walking through a first build, see `INSTALL.md`. This file
covers what an agent needs beyond that: the source layout, how tests are
organized, and the project-specific gotchas that are easy to get wrong.

`CLAUDE.md` is a symlink to this file; there is no vendor-specific variant.

**How to use this file.** Treat it as a starting map, not authority. The code is the source of truth — when this file disagrees with what `grep`/`Read` show you, trust the code and flag the discrepancy so this file can be updated.

_Last reviewed against master:_ 2026-11-24.

## Platforms

MADNESS targets POSIX only — Linux and macOS on x86-64, ARM64, and IBM
Power. Windows is not supported. Do not add `#ifdef _WIN32` branches, path
handling that assumes backslashes, or dependencies that are Windows-only.
POSIX facilities (`pthread`, `mmap`, `fork`, `dlopen`, `sys/stat.h`, …) may
be used directly without feature detection beyond the existing
`HAVE_*` macros.

## Source tree

- `src/madness/world` — parallel runtime, a.k.a. **MADWorld** (tasks, futures, MPI wrappers).
- `src/madness/tensor` — dense tensors and BLAS/LAPACK wrappers.
- `src/madness/mra` — multiresolution analysis (`Function<T,NDIM>`, operators).
- `src/madness/chem` — electronic-structure building blocks (SCF, XC, …).
- `src/madness/misc`, `src/madness/external` — utilities, bundled deps.
- `src/apps/*` — end-user applications (`moldft`, `nemo`, `cc2`, `mp2`, …).
- `src/examples`, `src/pymadness` — samples and Python bindings.

## Build directories

Prefer reusing an existing out-of-tree build directory over creating a new
one from scratch, so you don't re-pay CMake configure time. Common local
conventions are `cmake-build-{debug,release,relwithdebinfo}` and `build*`.
If several exist side-by-side, check their
cached CMake options (`grep … CMakeCache.txt`) — configure state often
diverges between them.

Check whether `ninja` is available (`which ninja`). When available, always
prefer configuring CMake with the Ninja generator (`cmake -G Ninja ...`) and
building with `ninja`, as it scales much better across cores and is significantly
faster than `make`.

For focused iteration, these scope flags drop rebuild time substantially:

- `-DMADNESS_BUILD_MADWORLD_ONLY=ON` — build only the runtime, skipping
  `tensor`/`mra`/`chem`/`apps`. Right for work confined to `src/madness/world`.
- `-DMADNESS_BUILD_LIBRARIES_ONLY=ON` — build the libraries, skip `src/apps`.
  Right for changes to numerical layers when you don't need `moldft`/`nemo`/
  `cc2`.

## Tests

Tests live next to the sources they exercise and are registered through
`add_unittests(component sources libs labels)` (see
`cmake/modules/AddUnittests.cmake`). The macro emits:

- one CTest entry per source file at `madness/test/<component>/<name>/run`,
  with `<name>` derived from the source filename, and
- a per-component `madness/test/<component>/build` entry that builds the
  unit-test targets on demand.

Both entries carry the `labels` passed to the macro. There is no filename
convention — most test sources follow `test*.cc` / `test_*.cc` by habit,
but the macro accepts any source name (e.g. `src/madness/mra/interp3.cc`,
`src/examples/periodic/erfcr.cc`).

The `check-short-madness` target runs everything labeled `short` or `medium`
via `ctest -L "short|medium"`. To run a subset without the full suite:

```
ctest -L short -R "madness/test/mra"         # all mra tests in the short set
ctest -R "madness/test/mra/test_cloud/run"   # a single test by name
```

**Do not pass `-j` to ctest.** Each test sizes its own thread pool from
`MAD_NUM_THREADS`, which defaults to every core, so ctest's `-j` multiplies
that instead of dividing the machine between tests: `-j 2` on a 12-core host
is ~24 workers on 12 cores, and `-j 4` is ~48. Nothing fails outright — the
suite just crawls, and the slower tests then blow their timeouts and are
reported as failures that vanish on a serial re-run. If you need parallelism,
pin `MAD_NUM_THREADS` so that `-j` times that value still fits the machine.

Each test is also a normal binary under
`<build-dir>/<path-of-source-dir>/<name>` (mirroring the source tree, so
`src/madness/mra` tests land at `<build-dir>/src/madness/mra/<name>`, and
`src/examples/periodic` tests at `<build-dir>/src/examples/periodic/<name>`)
and can be invoked directly for debugging.

When testing, be careful to not oversubscribe either memory or cores.
MADNESS uses spin locks for fine-grain mutual exclusion and
oversubscribed cores can cause exponential slowdown.  Manage the
number of simultaneously running processes and restrict the number of
threads used by MADNESS via the environment variable MAD_NUM_THREADS
(if unset all available cores are used), and note if running with MPI
that each process has an additional communication thread which also
needs a dedicated core. Be aware that if /tmp is memory mounted then
building in /tmp also consumes RAM.  Finally, do not set MAD_NUM_THREADS
less than 2 since verifying thread safety is a key part of testing.

### QC example decks (`qctest`)

`src/examples/qc/` holds complete, CI-verified `madqc` calculations — one
directory per case: the input deck, a one-line `run.sh`, a declarative
`check.json` of result keys plus tolerances, and a `reference/` run. They are
registered with `add_qctest(<case> madqc "qctest;<tier>;applications")`
(`cmake/modules/AddQCTests.cmake`) and driven by `bin/run_qctest.py`.

**Read a deck from there before writing a madqc input by hand** — those decks
provably ran, unlike prose documentation of parameter knobs.
`src/examples/qc/README.md` indexes the cases and records the deck gotchas
(`protocol` ladder vs. fixed `k`, per-workflow group blocks, …).

```
ctest -L qctest                                   # all cases
ctest -L qctest -LE verylong                      # skip the expensive ones
cmake --build . --target check-qctest-madness
```

Each case also carries a cost tier, measured not guessed: `short` < 10 s,
`medium` < 30 s, `long` < 2 min, `verylong` beyond. `short` and `medium` run as
part of `check-short-madness`, so those two tiers are a budget on every CI run —
keep slow calculations out of them.

Adding a case needs no code: four data files and one `add_qctest` line.
References are regenerated with `bin/run_qctest.py --case <dir> --update`, which
is a numerical claim and needs justifying in the commit message — not a way to
make a red test green.

### Smoke test

`testsuite` in `src/madness/mra` is the broad numerical-library regression
harness. From a configured build directory:

```
ninja testsuite
./src/madness/mra/testsuite
```

Success: the program prints `testsuite passed:  true` and exits 0. For the
MPI variant:

```
MAD_NUM_THREADS=2 mpiexec -np 2 ./src/madness/mra/testsuite
```

### moldft smoke

```
ninja moldft
./src/apps/moldft/moldft --geometry=water --dft="xc=lda"
```

Exit code 0 on success. Reference inputs for regression checks are in
`src/apps/moldft/tests/*.in`.

## Project-specific gotchas

- **BLAS must be sequential.** MADNESS owns parallelism via its own task
  pool; a threaded BLAS inside a task oversubscribes cores. Use
  single-threaded MKL, Accelerate, or OpenBLAS-serial.
- **Static libs are the default because ASLR is assumed.** Building shared
  libs on a system without ASLR requires
  `-DMADNESS_ASSUMES_ASLR_DISABLED=ON`. Do not flip `BUILD_SHARED_LIBS`
  casually.
- **MPI is required by default.** `-DENABLE_MPI=OFF` is rarely used but
  still supported and maintained — in that mode `stubmpi.h` stands in for
  the subset of MPI that `SafeMPI` uses. Any new code that reaches for MPI
  must go through `SafeMPI` / `World::mpi` (see runtime invariants below)
  so this path continues to compile.
- **`-DENABLE_NEVER_SPIN=ON`** is a workaround for VMs/containers where
  spinlocks burn CPU. Leave it off on bare metal.
- **`-DENABLE_GENTENSOR=ON`** swaps in a compressed-tensor code path used
  for 6D work (MP2, CC2). Off by default and tested in only one CI cell,
  so changes in the tensor layer should be checked with it on when
  relevant.
- **`-DENABLE_DFTD3=ON`** (default) links `simple-dftd3` for the `dispersion`
  keyword. The usual source is conda-forge, whose build drags in conda's
  threaded OpenBLAS and OpenMP runtimes — which collides with the
  sequential-BLAS rule above. Export `OPENBLAS_NUM_THREADS=1` /
  `OMP_NUM_THREADS=1`, or build without it. Absent the library everything
  compiles and runs unchanged; only a deck that actually asks for a
  correction aborts.
- **`-DENABLE_PCM=ON`** (off by default) provides the `pcm` solvation model via
  PCMSolver. It is looked for as a CMake config package, then via `FindPCM`,
  and finally *fetched and built from source* (`MADNESS_FETCH_PCMSOLVER`,
  default ON) — so asking for PCM at all is opt-in, but once asked for it does
  not need a preinstalled library. The source build pulls in a Fortran compiler,
  Boost headers and zlib, plus `enable_language(Fortran)` — deliberately only on
  that path, and only after `external/lapack.cmake` has run, since MADNESS
  otherwise probes Fortran symbols from C and keeps the language disabled.
  Upstream v1.3.0 is unmaintained and needs patching to build with current
  toolchains; the patches live in `cmake/patches/pcmsolver-v1.3.0.cmake` and
  fail loudly rather than silently no-op if the pinned tag moves.

## Runtime & deployment

These are concerns for launch scripts and performance tuning, not the source
itself — and they are largely undiscoverable by reading the code.

### Task backend

`-DMADNESS_TASK_BACKEND={Pthreads,TBB,PaRSEC}` (CMake, default `Pthreads`):

- **Pthreads** — MADNESS's own pool. Pick this when you need execution on
  just the main thread; TBB and PaRSEC always spawn at least one worker.
- **PaRSEC** — preferred for production. Disable PaRSEC's own thread
  binding or it will fight the launcher:
  `export PARSEC_MCA_bind_threads=0`.
- **TBB** — Intel TBB task pool; autodetected when available.

### Thread count and the comm thread

Whenever `nranks > 1`, each rank spawns a dedicated MADNESS communication
thread **in addition to** the `MAD_NUM_THREADS` workers. MPI implementations
typically want a core for their own progress thread too, so the budget is:

- Comm-heavy workloads (MRA integral operators, TA tensor contractions):
  `MAD_NUM_THREADS = hwthreads_per_rank − 2` (one hwthread each for the
  MADNESS and MPI comm threads).
- Small ranks (≈16 hwthreads) or light comm: `... − 1` is usually fine —
  the two comm threads co-exist on one core without meaningful contention.
- Never oversubscribe.

### Rank pinning

For MRA workloads, pin each rank to an L3 slice (or NUMA domain on systems
without L3-sized domains). Launch flags are deployment-specific:

- OpenMPI: `mpirun --map-by l3cache` or `--map-by numa`.
- Other MPI vendors: flags vary, some lack pinning entirely.
- SLURM: `--cpu-bind` / `--distribution` rather than the MPI flags.

Document the chosen command with the application, not here.

### Communication buffers

One-sided sends/receives use fixed-size buffers; 2-sided is supported but
much slower, so the 1-sided path should fit the common message.

- `MAD_BUFFER_SIZE` (env var, bytes) — default `3*512*1024` ≈ 1.5 MiB,
  defined at `src/madness/world/worldrmi.h`.
- MRA rule of thumb: a tree-node payload is
  `sizeof(T) · (2k)^NDIM + metadata`. The default comfortably holds
  several nodes at typical `k ≤ 10, NDIM ≤ 3`; raise it for larger `k`,
  6D work, or TiledArray-style bulk tensor transfers.
- MPI vendors have their own eager/rendezvous cutoffs (MVAPICH in
  particular) — consult vendor docs when tuning comm perf.

### Comm thread polling

The communication thread polls MPI for incoming messages. After a poll that
finds none it sleeps. The kernel may end a sleep late by up to the thread's
timer slack (50 us by default on Linux), and usually does, so even the
shortest sleep typically takes about 50 us, which adds up to that much
latency to a message that arrives meanwhile.

By default the thread sleeps after every empty poll, because with some MPI
implementations constant polling slowed or stopped progress. Two opt-in
settings trade a busier communication thread for lower latency; measure
before relying on either, they have been tried on one application only (16
ranks on one node, shared-memory transport).

- `MAD_BACKOFF_SPIN_US` (env var, microseconds) — default 0 (off). After a
  message arrives the thread polls without sleeping for this long, so a
  stream of messages is served without sleep latency and an idle rank still
  sleeps. `1000` was within 1-2% of never sleeping in that test.
- `MAD_BACKOFF_US` (env var, microseconds, 0 to 100) — default 5. The
  requested length of the sleep. `0` means never sleep: the thread occupies
  a core for the whole run, so use it only when each rank has a core to
  spare for it.
- `bin/linux_timerslack.py <ns> <command> [arguments...]` (Linux only) runs a
  command with the given timer slack, e.g.
  `mpiexec -n 16 linux_timerslack.py 1 ./program`. It shortens the sleeps that
  remain, in every thread of the process, at the cost of more wakeups and
  system CPU time. It needs no change to how the thread polls, so it is the
  one to try where constant polling is a problem.

### Apple Silicon + Homebrew OpenMPI

Homebrew's OpenMPI on Apple M-series links HWLOC, which probes hardware
via OpenCL and crashes at startup if launched outside `mpiexec`. Either:

- Always launch via `mpiexec`, even for `-np 1`, or
- `export HWLOC_COMPONENTS=darwin,no_os,-opencl` to skip the OpenCL probe.

## Coding conventions

### Error handling

MADNESS ships several macros with distinct intent (`madness_exception.h`).
Pick by *why* you're checking, not by what's short to type:

- **`MADNESS_CHECK(cond)` / `MADNESS_CHECK_THROW(cond, msg)`** — always-on
  checks: state-machine preconditions, collective-ordering requirements,
  user input validation. Use these for invariants that must hold in release
  builds.
- **`MADNESS_ASSERT(cond)`** — debug-only, expensive invariants. Its runtime
  behavior (throw / abort / std::assert / disabled) depends on the
  `ASSERTION_TYPE` CMake variable; release builds often compile these out.
  Do **not** use for checks that must run in production.
- **`MADNESS_EXCEPTION(msg, value)`** — explicit throw sites (unreachable
  branches, unsupported configurations). Not a conditional.
- **`MADNESS_ASSERT_NOEXCEPT`** — use inside `noexcept` functions where a
  throwing `MADNESS_ASSERT` would call `std::terminate`.

### Floating-point finiteness and `-ffast-math`

MADNESS supports `-DMADNESS_RELAXED_MATH=fast` (`-ffast-math`), which is enabled
in self-hosted Release CI and implies `-ffinite-math-only`, `-fno-signed-zeros`,
`-fassociative-math`, and `-ffp-contract=fast`. Follow these rules whenever
writing or reviewing numerical, I/O, or test code:

- **Never use `std::isnan`, `std::isinf`, `std::isfinite`, or `std::fpclassify`,
  and never use IEEE self-comparison or negated-comparison idioms** (`x != x`,
  `!(x == x)`, `!(x < tol)`). Under `-ffinite-math-only`, compilers fold these
  to compile-time `false`/`true` constants without inspecting the value. Never
  suppress `-Wtautological-constant-compare` or `-Wnan-infinity-disabled` with
  pragmas — those warnings mean the check is a no-op.
- **Always use `madness::is_finite(x)` and `madness::is_nan(x)`** from
  `<madness/misc/misc.h>` (overloaded for `float`, `double`, and
  `std::complex<T>`, plus `madness::is_finite(const Tensor<T>&)` in
  `<madness/tensor/tensor.h>`), which inspect IEEE-754 bit patterns via
  `std::bit_cast`. To test specifically for `+/-Inf`, write
  `!madness::is_finite(x) && !madness::is_nan(x)`.
- **Check vectors/tensors elementwise (`madness::is_finite(tensor)`) rather than
  after `std::max` or `Tensor::absmax` reductions.** `std::max(acc, x)` returns
  `acc` when `x` is `NaN` even in strict IEEE-754, so `absmax()` on
  `[0.1, NaN, ...]` returns finite `0.1`, and on AArch64 `-ffast-math` lowers
  `max` to `fmaxnm`, which drops a leading `NaN` too.
- **Guard iterative solver and optimizer values, residuals, and line-search
  evaluations** with `madness::is_finite` before convergence (`std::abs(de) < etol`)
  or divergence (`r > explosion_guard`) tests, so a `NaN` from a diverged step
  cannot fold into false convergence or slip past `r > guard`.
- **Never serialize potentially non-finite floats directly into
  `nlohmann::json`.** `nlohmann::json` is header-only and guards its Grisu2
  serializer (`dump_float`) with `std::isfinite(x)`, which folds away under
  `-ffast-math` and writes corrupt numeric literals instead of `null`. Emit
  `madness::is_finite(v) ? json(v) : json(nullptr)` explicitly, and guard
  nullable reads (`j.contains(k) && j[k].is_number()`) because
  `j.value(k, 0.0)` throws `type_error.302` when `j[k]` is `null`.
- **Materialize test `NaN` inputs with `madness::runtime_quiet_nan<T>()`**
  (`<madness/misc/misc.h>`) rather than `std::nan("")` or
  `std::numeric_limits<T>::quiet_NaN()`, which compilers constant-fold across
  conditionals under `-ffast-math`.

### CMake harness

MADNESS is designed to be consumed by parent projects both as an installed
package *and* as a subproject (via `FetchContent` / `add_subdirectory`, e.g.
from TiledArray and MPQC). Maintain both invariants when editing CMake.

- **No generic target names.** `check`, `doc`, `unittests`, `applications`
  would collide with a parent project's targets. Define subproject-scoped
  targets with `add_custom_target_subproject(madness <name> …)` from
  `cmake/modules/AddCustomTargetSubproject.cmake`; it creates `<name>-madness`
  and hooks it into `<name>` if the parent already defined it.
- **Use the `add_mad_*` wrappers**, not raw `add_library` / `add_executable`.
  `add_mad_library` / `add_mad_hdr_library` / `add_mad_executable` apply
  project-wide include paths, install rules, and the
  `$<BUILD_INTERFACE:…>` / `$<INSTALL_INTERFACE:…>` generator expressions
  that make targets consumable from both build and install trees.
- **Consumable from both install tree and build tree.** Preserved via
  `install(EXPORT madness …)` plus
  `export(EXPORT madness FILE ${PROJECT_BINARY_DIR}/madness-targets.cmake)`
  in the top-level `CMakeLists.txt`, and the genex pair in `add_mad_library`.
  Breaks in either path (missing install rules on new targets, hard-coded
  paths outside the genex) are silent regressions for downstream consumers.
- **Optional dependencies follow the `FindOrFetch*` pattern** (e.g.
  `FindOrFetchCereal.cmake`, `FindOrFetchPARSEC.cmake`): try `find_package`
  first, fall back to `FetchContent`. Harness mantra: use preexisting deps
  when available, build from source otherwise — except for the most basic
  (MPI, BLAS), which must be found on the system.
- **Component libraries** (`MADworld`, `MADmra`, `MADtensor`, `MADchem`, …)
  are the public link targets. The aggregate `madness` library is composed
  from per-component object libraries (`MADworld-obj`, etc.), which (a) lets
  downstream projects pull a lean subset via `MADNESS_BUILD_MADWORLD_ONLY` /
  `MADNESS_BUILD_LIBRARIES_ONLY`, and (b) lets developers build a single
  component quickly without its prerequisites — useful for shorter build
  tests during iteration.
- **`CMAKE_FIND_NO_INSTALL_PREFIX=ON`** is set as a safety net so
  `find_package` doesn't pick up a stale installed copy during development.
- **Internal warning policy lives on the `madness_internal_warnings` INTERFACE
  target** (`cmake/modules/MADNESSWarnings.cmake`), linked PRIVATE-ly to
  `MAD*-obj` object libraries by `add_mad_library` and to in-tree executables
  by `add_mad_executable`. The PRIVATE scope is load-bearing: it keeps
  warning flags out of `INTERFACE_COMPILE_OPTIONS` on the exported MAD*
  targets so downstream consumers don't inherit them, and the target itself
  is not installed/exported. Add new warning-related flags here, not to
  individual targets. `-DMADNESS_WERROR=ON` (default OFF, on in CI) attaches
  `-Werror` to this target.

### Commit messages

Write plain commit messages describing the change. **Do not append
`Co-Authored-By: …` trailers crediting AI tooling** (Claude, Copilot,
Codex, etc.). This project does not credit tooling in commit metadata —
the same way it doesn't credit the editor, compiler, or the vast body
of prior work the tooling was trained on.

## Consumer-facing invariants

MADNESS is consumed by external projects — TiledArray leans on the parallel
runtime (`src/madness/world`), MPQC leans on MRA (`src/madness/mra`). When
editing in either area, preserve these invariants; they are not enforced at
compile time and breakage surfaces far downstream.

### Runtime (`src/madness/world`)

- `madness::initialize` must bracket all `World` / MPI use; `madness::finalize`
  mirrors it. Creating a `World` or submitting tasks outside that window is
  undefined.
- `World` lifetimes must nest — destroy in reverse creation order.
- `WorldObject` and `WorldContainer` require collective construction: every
  rank in the enclosing `World` must create the same object in the same order.
- Active-message handlers (`World::am`) run on runtime threads and must not
  block waiting on further tasks or collective ops; post continuations instead.
- **MPI is initialized at `MPI_THREAD_MULTIPLE`** — the only level tested
  today, and required because tasks can spawn further (possibly remote)
  tasks. This also constrains MPI-implementation choice: some MPI stacks
  have performance cliffs under `THREAD_MULTIPLE`.
- **Use `SafeMPI` / `World::mpi` for every MPI call; never raw `MPI_*`.**
  Three reasons: automated error checking; optional serialization fallback
  when the MPI implementation is not reliably thread-safe; and the
  `ENABLE_MPI=OFF` build replaces MPI with `stubmpi.h`, which only declares
  the subset of MPI that `SafeMPI` uses — raw MPI calls won't compile there.
- **Never call MPI blocking collectives.** They park the calling thread
  outside the task scheduler and can deadlock progress. Use MADNESS global
  ops (`World::gop`) — non-blocking, composable with the runtime, and they
  serialize user types via `madness::archive`.
- `madness::archive` is the public serialization extension point — downstream
  code teaches `Future`, `WorldContainer`, and AM payloads to transport custom
  types by specializing archive traits, not by reaching into internals.
- Outside tasks and the main thread, assume nothing in the runtime is
  thread-safe unless the header documents it.
- **Prefer explicit `World&` parameters** over `World::get_default()` in any
  new API. TiledArray builds with `-DMADNESS_DISABLE_WORLD_GET_DEFAULT=ON`
  to surface code that implicitly assumes the default World; MADNESS itself
  is laxer, but APIs written to accept an explicit `World&` work in both
  settings. App-level code may use the default where it is clearly the top
  level.

### MRA (`src/madness/mra`)

- `madness::startup(world, argc, argv, quiet)` is the **MRA** initializer —
  loads twoscale coefficients, autocorrelation data, and populates
  `FunctionDefaults`. It must be called after `madness::initialize` and
  before constructing any `Function<T,NDIM>` or MRA operator. Runtime-only
  (MADWorld) code does not need it.
- `Function<T,NDIM>` is a **shallow-copy handle** to a distributed
  implementation — Python-like reference semantics, *not* copy-on-write.
  `Function b = a;` shares the impl; mutations through `b` are observed
  through `a`.
- `Function` operations enqueue **async** tasks. Results are not observable
  until an implicit fence (an observing op such as `norm2`, `trace`, `inner`)
  or an explicit `world.gop.fence()`.
- `Function` carries a `TreeState` (`reconstructed`, `compressed`,
  `nonstandard`, `redundant`, …). Many operations assert on state — use
  `change_tree_state` / `reconstruct` / `compress` rather than assuming.
- Prefer the vectorized forms in `src/madness/mra/vmra.h`
  (`std::vector<Function>` arithmetic, `apply`, inner products, …) over
  hand-written loops over individual `Function`s — this is the canonical
  idiom and the overhead is negligible.
- `FunctionDefaults<NDIM>` is process-global mutable state (`k`, `thresh`,
  cell, boundary conditions). Set it before constructing any `Function<NDIM>`;
  changing it mid-run will not retroactively update existing functions.
- `SeparatedConvolution` operators are tied to a specific `k`, box size, and
  threshold — reuse one across `Function`s built with different defaults and
  results are undefined.
- Drive mutation from tasks or the main thread; don't mutate `Function`s
  from arbitrary user threads.
- **Checkpointing.** `Function::save` / `Function::load` go through
  `ParallelOutputArchive` / `ParallelInputArchive` (binary fstream under the
  hood). `FunctionDefaults<NDIM>` must match between save and load — same
  cell, `k`, `thresh`, and boundary conditions — or `load` throws. There
  is no migration path.

For API depth, see the Doxygen groups rather than restating signatures here.

## Lint

A `.clang-tidy` configuration is checked in. Run `clang-tidy` against
changed translation units before finishing non-trivial C++ edits.

## Debugging aids

- Memory profiling of `FunctionImpl` objects is always available via
  `MemoryMeasurer::measure_and_print(world)`.
- `-DENABLE_MEM_STATS=ON` and `-DENABLE_TENSOR_INSTANCE_COUNT=ON` provide
  coarser, always-on counters for leak hunting (see `INSTALL.md`).

## Reviewing a PR

Guidance for agents doing PR review — focused on regressions CI won't
catch because its matrix is narrow. Flag these; don't nitpick style
(`.clang-tidy` is the source of truth).

- **Raw MPI calls.** Anything added outside `SafeMPI` / `World::mpi`
  breaks `-DENABLE_MPI=OFF` and bypasses error checking / thread-safety
  serialization.
- **Blocking MPI collectives** (`MPI_Barrier`, `MPI_Allreduce`, …).
  Push toward `World::gop`.
- **Implicit default World.** `World::get_default()` in library code
  breaks downstream builds (notably TiledArray's
  `-DMADNESS_DISABLE_WORLD_GET_DEFAULT=ON`). Push for an explicit
  `World&` parameter.
- **Non-collective construction** of `WorldObject` / `WorldContainer`,
  or any code path where ranks can diverge on construction order.
- **Threaded-BLAS assumptions** (parallel loops around `gemm`, relying
  on BLAS threading for speed).
- **`Function` mutation from user threads** (not tasks or the main
  thread) or mis-handled `TreeState` preconditions.
- **Checkpoint-format breaks.** Any change to what `Function::save`
  writes, or to `FunctionDefaults` fields consumed by `load`, is a
  silent compat break — call it out.
- **Tensor-layer changes without GENTENSOR coverage.** CI only tests
  one GENTENSOR cell; ask the author to verify with
  `-DENABLE_GENTENSOR=ON` locally if the change could affect the
  compressed-tensor path.
- **`-ffast-math`-unsafe finiteness/NaN checks.** Flag any use of
  `std::isnan`, `std::isinf`, `std::isfinite`, `std::fpclassify`, `x != x` /
  `!(x == x)`, `std::nan` / `quiet_NaN()`, `NaN`-swallowing `std::max` /
  `Tensor::absmax` reductions, or unguarded non-finite `nlohmann::json` float
  serialization; push for `madness::is_finite`, `madness::is_nan`, and
  `madness::runtime_quiet_nan` (`<madness/misc/misc.h>`).

## Documentation

Developer API docs are generated by Doxygen and published at
<https://m-a-d-n-e-s-s.github.io/madness/api-doc/>. User-facing docs live at
<https://madness.readthedocs.io/en/latest/>.
