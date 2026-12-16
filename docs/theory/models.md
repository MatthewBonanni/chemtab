# FPV and FPI

Both models tabulate one-dimensional laminar flames and look them up in a turbulent flow by the
mean mixture fraction \(\tilde Z\), its normalized variance \(S_Z\) and the normalized progress
variable \(\Lambda\). They differ only in the flames: counterflow diffusion flamelets for FPV,
freely propagating premixed flames for FPI. Everything after the source, from the fields to the
written table, is one pipeline (`chemtab.fpv.build`), and the models differ in one object,
`chemtab.fpv.Ordering`: which states a column holds and in what order \(C\) rises through them.

## The control variables

The progress variable is a weighted sum of mass fractions, \(C = \sum_k w_k Y_k\) (`table.progress_variable`;
by default \(Y_{H_2O}\) without carbon and \(Y_{CO_2} + Y_{CO} + Y_{H_2O} + Y_{H_2}\) with it,
`chemtab.states.default_progress_variable`). In each \((\tilde Z, S_Z)\) column the table stores
the least and largest mean \(C\), `C_MIN` and `C_MAX`, and the fields on

\[
\Lambda = \frac{\tilde C - C_\mathrm{MIN}(\tilde Z, S_Z)}{C_\mathrm{MAX}(\tilde Z, S_Z) - C_\mathrm{MIN}(\tilde Z, S_Z)} \in [0, 1],
\]

so that the axis spans each column's own range of \(C\), which shrinks to nothing at the streams and
as \(S_Z \to 1\). A solver transports \(\tilde Z\), the variance (or a model of it) and \(\tilde C\),
and locates \(\Lambda\) from \(\tilde C\) with the column's bounds ([Remap to Λ](tables.md#remap-to)).

| Model | Flames | Axes | Λ = 0 | Λ = 1 |
|---|---|---|---|---|
| `fpv` | the S-curve of counterflow diffusion flamelets, all three branches, and the mixing solution | `Z`, `SZ`, `LAMBDA` | the streams mixed without reacting | the burning end of the S-curve, the smallest \(\chi_{st}\), nearest equilibrium |
| `fpv` with heat loss | the same at several levels of heat loss | `Z`, `SZ`, `H_NORM`, `LAMBDA` | each level's least \(C\) | each level's largest \(C\) |
| `fpi` | a freely propagating premixed flame at each \(Z\) within the flammability limits; outside them the limit flame mixed with the pure stream | `Z`, `SZ`, `LAMBDA` | the unburnt mixture | the burnt end of the flame |

A table takes a leading `P` axis when the source is solved at several pressures
([Pressure](#pressure)), and an `H_NORM` axis from heat-loss levels
([Enthalpy deficit](#enthalpy-deficit)).

## FPV

The flamelet/progress-variable model ([Pierce and Moin, 2004](../references.md#pierce2004);
[Ihme and Pitsch, 2008](../references.md#ihme2008)) assumes the reaction zones are thin compared
with the turbulence, so that the local structure in \(Z\) is that of a steady laminar diffusion
flamelet ([Theory](flamelets.md)). One \(\chi_{st}\) can have up to three flamelets, one per
branch, so the flamelets are labeled by their progress variable instead of \(\chi_{st}\), which lets the table hold the extinguished and unstable branches and represent
extinction and reignition. The states are every flamelet of the S-curve (`counterflow_zspace`,
`counterflow_cantera` or `precomputed`) and the mixing solution, which the model adds
(`chemtab.fpv.with_mixing`): \(Y\) and \(h\) linear in \(Z\) between the streams. They are
ordered along the S-curve (`chemtab.fpv.s_curve_order`): the mixing solution, the extinguished
branch as \(\chi_{st}\) falls, the unstable branch as it rises, the burning branch as it falls.
Each flamelet is a row of the manifold, one state at every node of \(Z\). The cost of the label is
[the single-valuedness limit](tables.md#the-single-valuedness-limit): where \(C\) folds back along
the S-curve, no \((Z, C)\) table can hold both states.

## FPI

Flame prolongation of ILDM ([Gicquel et al., 2000](../references.md#gicquel2000)) tabulates
premixed flames instead. The `premixed_cantera` source solves a freely propagating flame (Cantera's
`FreeFlame`) of the streams mixed at each equivalence ratio \(\phi\), which puts the flame at
\(Z = \phi Z_{st} / (1 - Z_{st} + \phi Z_{st})\), continuing in \(\phi\) from the stoichiometric
flame out to the flammability limits it reaches ([user guide](../guide/fpi-tables.md#the-flames)).
Each flame is resampled onto shared levels of its own progress, the cumulative \(|\mathrm{d}C|\)
from the unburnt end normalized to 1 at the burnt end, so that state \(k\) of the source is level
\(k\) of every flame. Where \(Z\) is outside the limits, each level of the limit flame is mixed at
constant enthalpy with the pure stream to the node's \(Z\) (`chemtab.fpi.close`), so every state of
the table is a real one.

The roles of rows and columns are thus swapped relative to FPV. A column of the manifold at one
\(Z\) is one flame, ordered by its progress (`chemtab.fpi.order`), and a row is one level of
progress across every flame. The \(\beta\)-PDF average over \(Z\) at a fixed row then mixes the
states at the same level of progress of the flames at neighboring \(\phi\). The model assumes the
flow burns as premixed flames do: the structure normal to the flame is that of a one-dimensional
freely propagating flame at the local \(Z\), not a diffusion flamelet.

FPI also tabulates each flame's speed `SL` and thermal thickness
`DELTA_L` \(= (T_b - T_u) / \max |\mathrm{d}T/\mathrm{d}x|\) on \((Z, S_Z)\), averaged over the
same \(\beta\) PDF; outside the limits `SL` is 0 and `DELTA_L` the limit flame's.

## Which to use

- **FPV** for non-premixed and partially premixed flames, where the reaction zone sits near
  \(Z_{st}\) and strain controls extinction and reignition: jet flames, bluff-body and swirl
  burners fed with separate fuel and oxidizer. Add heat-loss levels (`source.heat_loss`) where heat loss to walls or by radiation
  changes the temperature at a given \((Z, C)\) ([Heat loss](heat-loss.md)).
- **FPI** for premixed and stratified flames, where the reaction zone propagates through a
  mixture of nearly uniform \(Z\) within the flammability limits, and wherever the model needs the
  laminar flame's speed and thickness: a thickened-flame (TFLES) closure scales the thickening and
  the efficiency with \(\delta_L\) and \(s_L\), which only the `fpi` table holds, at every \(Z\).
  Mallard's TFLES takes the thinnest flame's \(\delta_L\) and the fastest flame's \(s_L\) from the
  table unless `les.combustion.delta_L` or `s_L` sets them.

## How a table is assembled

`chemtab.api.build` runs the same steps for every model:

1. **States.** The source solves its states at each pressure (and each heat-loss level), and the
   model closes them: the mixing solution for FPV, the mixing columns outside the limits for FPI.
   The states are ordered so that \(C\) rises along each column (`Ordering.order`).
   [FPV](#fpv), [FPI](#fpi), [the flamelets](flamelets.md).
2. **Fields per state.** At every node of every state, the Saghafian model's fields and the
   chosen mass fractions, from Cantera at the state and its pressure (`chemtab.manifold.state_fields`).
   [The fields of each state](tables.md#the-fields-of-each-state).
3. **β-PDF convolution.** Every field, \(C\) included, is averaged over a \(\beta\) PDF in \(Z\)
   at each \((\tilde Z, S_Z)\) node of the table, row by row, exactly for fields linear between the
   source's nodes. [Presumed PDF](tables.md#presumed-pdf).
4. **Remap to Λ.** In each \((\tilde Z, S_Z)\) column, the mean \(C\) of the rows, in the order of
   step 1, is adjusted where it folds back so that it rises (`chemtab.remap.plan`), normalized
   to \(\Lambda\) by its least and largest value, and every field is interpolated linearly in it to
   the \(\Lambda\) nodes. [Remap to Λ](tables.md#remap-to).
5. **Grid placement.** Each axis not fixed by `table.grids` is refined until every controlled
   field's interpolation error, the multilinear lookup against steps 3 and 4 at the midpoints of
   every interval and at every flamelet along \(\Lambda\), is within `table.tolerance` of its range
   (`chemtab.fpv.place`). New \(Z\) nodes are the source's nodes, where they exist. The \(Z\),
   \(S_Z\) and \(\Lambda\) nodes are shared by every pressure and heat-loss level.
   [The table's grid](../guide/fpv-tables.md#the-tables-grid).
6. **Off-table check.** The table's \(T_0\), looked up at \(S_Z = 0\) and each state's own \(Z\)
   and \(C\), is compared with states the table never saw: those the source solves between its
   states, between pressures and between heat-loss levels, and, for FPV, every flamelet at its true
   \(C\).
   While it misses 0.5% of the peak temperature where \(C\) labels the states, the grid is placed
   again at a tolerance scaled by \(\max(0.25,\ 0.8 \times 0.005 / e)\) for the error \(e\), up
   to 4 times, and the best table kept. [The single-valuedness limit](tables.md#the-single-valuedness-limit),
   [FPI's check](../guide/fpi-tables.md#the-off-table-check).
7. **Write.** The table is written to HDF5 in Mallard's format at `table.precision`, each field
   computed from the manifold as it is written, and the file is checked against the format.
   [What the table holds](../guide/fpv-tables.md#what-the-table-holds).

The table holds the flamelets, not its fields: each field is evaluated from the states, the
\(\beta\)-PDF weights and the remap when it is read (`chemtab.fpv.Tabulated`), so the build's memory
grows with the number of nodes, not of fields.

## Pressure

A list of pressures, `source.pressure = [...]`, solves the source independently at each: a separate
S-curve per pressure, with its own extinction, folds and range of
\(C\), on the same nodes of \(Z\) and from the same streams. Each pressure's states become a manifold
of their own, with fields evaluated at that pressure (`chemtab.fpv.build`), convolved and remapped
as above. The grid is placed once for all of them: the \(Z\), \(S_Z\) and \(\Lambda\) nodes are
shared, and the error placed against is the largest over the pressures (`chemtab.fpv.measure`).
The pressures become a leading axis `P` (transform `log`), with `C_MIN` and `C_MAX` on
\((P, Z, S_Z)\).

A lookup at pressure \(p\) interpolates linearly in \(\ln P\) (`chemtab.table.Table.lookup`):
`C_MIN` and `C_MAX` first, at \((\ln p, \tilde Z, S_Z)\), then \(\Lambda\) from \(\tilde C\) with
them, then the field multilinearly on \((\ln P, \tilde Z, S_Z, \Lambda)\). Between two pressures the
table is therefore a blend at fixed \(\Lambda\), not at fixed \(C\) or fixed \(\chi_{st}\), of two
flamelets that may lie on different branches: extinction moves with pressure, so one \(\Lambda\) is
a different place on each pressure's S-curve.

The off-table check measures that blend. Besides each pressure's own states, it solves the source
once more at the geometric mean of the widest interval of \(P\) and compares the lookup there with
every state of that S-curve, telling folds of \(C\) apart against that S-curve's own states
(`chemtab.api.build`). A finer grid cannot lower the error between pressures; when the check fails
there, `run` says the pressures are too far apart.
The [user guide](../guide/fpv-tables.md#several-pressures) gives the size of this error for
methane: at 0.5, 1, 2 and 4 atm, up to 2.9% of the peak temperature at 0.71 atm where \(C\) labels
the states, which halving the interval in \(\ln P\) lowers only to 2.3%. There is no PDF in
pressure: the table is looked up at the local (mean) pressure.

## Enthalpy deficit

Heat loss is added the same way pressure is, as independent S-curves, one per level
\(f\) of `source.heat_loss`, each with the enthalpy \(h_\mathrm{ad}(Z) - f h_s(Z)\). Unlike the
pressures, the levels become a bounds axis, `H_NORM`, between `SZ` and `LAMBDA`, located from the
mean enthalpy as \(\Lambda\) is from \(\tilde C\), with a \(\delta\) PDF in it. Each level is
convolved and remapped on its own, so `C_MIN` and `C_MAX` are on \((Z, S_Z, H_\mathrm{norm})\).
[Heat loss](heat-loss.md) derives the levels and the axis.
