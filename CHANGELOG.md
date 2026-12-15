# Changelog

## Unreleased

- **Heat-loss tables are `fpv` tables with the axis `H_NORM`**, as Mallard's table format
  specifies them (its section 5.4, mallard#1904); the tag `fpv-h` is retired, and Mallard and
  `chemtab check` refuse it. In the input, `table.model = "fpv"` with `source.heat_loss` levels
  replaces `table.model = "fpv-h"`, which is now an error that says so; `source.heat_loss` has no
  default levels. Regenerate an `fpv-h` table from its flamelet store. `chemtab check` checks
  `H_NORM` on `fpv` and `fpi` tables, with `SL` and `DELTA_L` on `(Z, SZ)`.
- `run`, `check` and `info` no longer say Mallard does not read `fpi` tables, which it reads since
  mallard#1794. They say which extensions Mallard does not run yet: a pressure axis `P`, and
  `H_NORM` until Mallard's solver couples the enthalpy to the table.
- `chemtab run` prints at most one or two facts per line: tolerance and memory limit on their own
  lines, errors as `value / limit` (`0.43% / 1%`), branches by name, per-field errors in aligned
  columns, and the off-table check's diagnosis as labeled rows. The getting-started page explains
  off-table states: flamelets held out of the table to test it.
- Theory: a page on the FPV and FPI models, what each assumes and tabulates and when to use which,
  how a table is assembled from the states to the written file, and the pressure axis; the
  presumed-PDF section now derives the beta PDF from S_Z, its limits, the exact integration over
  piecewise-linear flamelets and what is convolved; the heat-loss page adds H_MIN, the delta PDF in
  H_NORM and the check between levels.

- A heat-loss table's `H_MIN` is `H_MAX` less the mean enthalpy defect of the deepest level, so
  `H_MIN <= H_MAX` at every node, also where the levels coincide (Z = 0 and 1, S_Z = 1) and the two
  means, computed apart, could round either way: on macOS such a table failed Mallard's format
  check with `H_MAX < H_MIN at some node`.
- chemtab's logo and wordmark: the README opens with the wordmark (light and dark), and the docs
  site has the logo in its header, a favicon, and a home page hero with the wordmark, as on
  Mallard's.
- **The default `ch4-air` table meets its 1% tolerance at 574 MiB** instead of stopping at the
  8 GiB memory limit with a 3.9 GiB table at 2.5% (#95). Between the table's columns, where a field
  changes by more than the tolerance within the tolerance of `LAMBDA`, its interpolation error is
  now measured as a shift in `LAMBDA`: on the unstable branch near where `C` folds back, CO
  oxidizes while `C` barely changes, in a step that moves from column to column and steepens
  without bound toward the fold, which no grid of shared `LAMBDA` nodes resolves at a fixed
  `LAMBDA`. Along `LAMBDA`, for fields that are not that steep, and when the off-table check
  places the grid again, the error is measured as before. The `h2-air` table shrinks from 124 to
  113 MiB, and `tolerance = 3e-3` now reaches it.
- **`table.memory_limit` defaults to half the memory available** when the build starts (Linux's
  available memory within the cgroup's limit, macOS's free, inactive and speculative pages)
  instead of a fixed 8 GiB. `run` shows the limit, and the warning when the grid stops before it
  says what to change.
- **The default `ch4-air` table builds in about 2 minutes instead of 4**, the same table bit for bit.
  The grid's placement keeps each (Z, SZ)'s beta-PDF weights and remap plan from one grid to the
  next, follows each block's remap indices for every field, and computes the shift of a moving
  front only where it can change an interval's side of a third of the tolerance or a field's
  largest error: grid and table take 47 s instead of 2m29s. `counterflow_zspace` solves the
  off-table flamelets in up to 4 processes (11 s instead of 34 s), the same flamelets.
- Installation instructions use uv throughout (`uv tool install`, `uv pip install`); pip is no longer offered.
- **Structured output, in Mallard's style.** `chemtab run` prints a header (version, input,
  mechanism), the case in aligned rows (source, axes, streams, progress variable, species, grid,
  output), a row per flamelet as it is solved (branch, chi_st, T_max, Newton iterations, elapsed;
  for premixed flames phi, S_L, T_max), a row per grid iteration (nodes, memory, error), the table,
  the off-table check, and a summary: the table's size, error against the tolerance, peak memory
  and a phase timing table. Warnings, such as a grid stopped by the memory limit, go to stderr as
  `warning: ...`. `chemtab check` and `chemtab info` print the same sections.
- `chemtab run -q` prints only warnings, errors and the result; `-v` adds the solvers' debug
  messages.
- The library reports its progress through Python `logging` (`chemtab.progress`) instead of a
  `log` callback: `api.build`, `api.run`, `fpv.build` and `fpv.place` no longer take `log`.
- Docs: the tutorials are part of Get started (Installation, 1. A first S-curve, 2. A methane
  table), as on Mallard's site; `/tutorial/` redirects to the methane tutorial.

## 0.1.0

The first release on PyPI: `uv tool install chemtab` or `pip install chemtab`.

chemtab builds chemistry tables for CFD in [Mallard](https://github.com/MatthewBonanni/mallard)'s
table format from a TOML input file: `chemtab init` writes an input, `chemtab run` solves the
states, builds the table, writes it and checks it, and `chemtab check` and `chemtab info` inspect
tables. Everything is also available from Python (`chemtab.api`).

**Models** (`table.model`):

- `fpv`: flamelet/progress-variable tables on Z, S_Z and Λ, with beta presumed
  PDFs in Z. Every flamelet of the S-curve is kept; where the progress variable folds back, it
  is adjusted to rise along the S-curve.
- `fpv-h`: FPV with prescribed heat loss, on a normalized-enthalpy axis.
- `fpi`: flame-prolongation of ILDM from premixed flames, on FPV's axes.
- An optional pressure axis: a list of pressures solves the source at each.

**Sources** (`source.type`):

- `counterflow_zspace`: chemtab's steady flamelet solver in mixture-fraction space, tracing the
  burning, unstable and extinguished branches by arc-length continuation.
- `counterflow_cantera`: Cantera's counterflow diffusion flames along the same branches, with
  unity-Lewis, mixture-averaged or multicomponent transport.
- `precomputed`: flamelets from chemtab's store, FlameMaster, Cantera, CSV or HDF5 files.
- `premixed_cantera`: Cantera's free premixed flames over the equivalence ratio, to the
  flammability limits.

**Tables**: error-controlled grids placed to a tolerance on every field, within a memory limit, or
fixed grids; float64 or float32 fields; Saghafian's thermodynamics, transport, the source of the
progress variable, the heat release rate and any species; the input file and the versions of
everything that made the table recorded in it. Every run reports each field's interpolation error
and an off-table check against flamelets the table was not built from. A resumable flamelet store
makes reruns and interrupted runs cheap.

**Mechanisms**: FFCM-2 is bundled (methane and C0-C4 fuels); any Cantera mechanism works.

### Known limitations

- `counterflow_cantera` on methane (FFCM-2): the off-table check fails
  ([#89](https://github.com/MatthewBonanni/chemtab/issues/89)), the unstable branch stops early
  near χ_st = 0.47 1/s ([#91](https://github.com/MatthewBonanni/chemtab/issues/91)), and
  its off-table flames take about 15 times as long as traced ones, so the build takes about 10 h
  ([#90](https://github.com/MatthewBonanni/chemtab/issues/90)). The `ch4-air` preset uses
  `counterflow_zspace` and is not affected.
- Pressure axis: methane tables over 0.5-4 atm miss the in-between pressure by up to 3.35% where
  the progress variable labels the states, so they fail the off-table check there
  ([#85](https://github.com/MatthewBonanni/chemtab/issues/85), following
  [#81](https://github.com/MatthewBonanni/chemtab/issues/81)).
- Mallard reads `fpv` and `fpi` tables but not yet heat-loss tables, which chemtab still tags
  `fpv-h`; `fpi` flame speeds are about 1% fast from coarsely refined premixed flames
  ([#92](https://github.com/MatthewBonanni/chemtab/issues/92)).
- Steady flamelets only: no unsteady flamelets, radiation or zero-dimensional sources yet
  ([#60](https://github.com/MatthewBonanni/chemtab/issues/60),
  [#50](https://github.com/MatthewBonanni/chemtab/issues/50),
  [#61](https://github.com/MatthewBonanni/chemtab/issues/61)).
