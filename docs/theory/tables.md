# From flamelets to a table

An FPV table ([Pierce and Moin, 2004](../references.md#pierce2004);
[Ihme and Pitsch, 2008](../references.md#ihme2008)) stores the flamelets' state as a function of the
mean mixture fraction \(\tilde Z\), its normalized variance \(S_Z\) and the normalized progress
variable \(\Lambda\). This page details the steps of [the build](models.md#how-a-table-is-assembled)
for the S-curve: the flamelets and their order, their fields, their means over a presumed PDF, the
remap from the flamelets' label to \(\Lambda\), and the check of the single-valuedness this
needs. An FPI table goes through the same steps with premixed flames in place of the S-curve
([FPI](models.md#fpi)).

## The flamelets and their label

The flamelets are the S-curve's, all three branches ([Theory](flamelets.md)), and the mixing
solution, which closes the table at \(C = 0\). The table keeps every one of them. The progress
variable is a weighted sum of mass fractions, \(C = \sum_k w_k Y_k\), by default \(Y_{H_2O}\) without
carbon and \(Y_{CO_2} + Y_{CO} + Y_{H_2O} + Y_{H_2}\) with it. chemtab orders the flamelets along the
S-curve itself, from its labels: the mixing solution, the extinguished branch as \(\chi_{st}\)
falls, the unstable branch as it rises, and the burning branch as it falls. Along this order the
flamelets heat up and \(C\) rises, overall. No single number labels the order: \(\chi_{st}\) turns
back at extinction and at the unstable branch's lower turning point, and \(C_{st}\), the flamelet's
\(C\) at \(Z_{st}\), can fold back too. On the unstable branch of the `ch4-air` preset (FFCM-2, 201
nodes), \(C_{st}\) falls to 0.134 at \(\chi_{st}\) = 0.48 1/s, rises to 0.146 at 0.16 1/s and then
falls again, so that three unstable flamelets, near 1.0, 0.3 and 0.09 1/s, at 1372, 1295 and 1256 K,
share \(C_{st}\) = 0.140.

The usual methane progress variables do no better at other \(Z\). For the `ch4-air` preset on 201
nodes, along the S-curve and at the \(Z\) nodes at \(S_Z = 0\) (of 120 burning and unstable
flamelets; the frozen flamelets of the extinguished branch and the mixing solution, which share
\(C = 0\), are not counted), \(C\) of these many flamelets is no larger than that of one before
them on the S-curve:

| \(C\) | \(C_{st}\) along the S-curve | flamelets per column, largest | median |
|---|---|---|---|
| \(Y_{CO_2} + Y_{CO}\) | rises 13 times, first at 0.40 1/s | 63 | 48 |
| \(Y_{CO_2} + Y_{CO} + Y_{H_2O} + Y_{H_2}\) (the preset's) | rises 15 times, first at 0.46 1/s | 73 | 51 |
| \(Y_{CO_2} + Y_{H_2O}\) | monotone | 51 | 46 |

\(Y_{CO_2} + Y_{H_2O}\) is monotone at \(Z_{st}\) but not elsewhere: on the rich side the slowest
burning flamelets, nearest equilibrium, hold less \(CO_2\) and \(H_2O\) than faster ones.
[The single-valuedness limit](#the-single-valuedness-limit) says what this costs.

![Every flamelet of the ch4-air preset's table](../images/fold-s-curve-light.svg#gh-light-mode-only)
![Every flamelet of the ch4-air preset's table](../images/fold-s-curve-dark.svg#gh-dark-mode-only)

Example, the `ch4-air` preset: peak temperature and \(C_{st}\) of every flamelet of its table
against \(\chi_{st}\). Each marker is one solved flamelet: burning (circles, solid), unstable
(squares, dashed) and extinguished (triangles, dotted) branches. All 142 are in the table.

## The fields of each state

At each node of each flamelet, chemtab evaluates the fields of the `fpv` model with Saghafian's
compressible thermodynamics ([Saghafian et al., 2015](../references.md#saghafian2015)), in which
the solver recovers temperature and pressure from the tabulated state and its own internal
energy through

\[
\gamma(T) = \gamma_0 + a_\gamma (T - T_0), \qquad
e = e_0 + \int_{T_0}^{T} \frac{R}{\gamma(T') - 1}\, \mathrm{d}T'
  = e_0 + \frac{R}{a_\gamma} \ln\left(1 + \frac{a_\gamma (T - T_0)}{\gamma_0 - 1}\right).
\]

\(T_0\), \(e_0\), \(R = c_p - c_v\) and \(\gamma_0 = c_p / c_v\) come from Cantera at the state;
\(a_\gamma\), the slope of \(\gamma\) in \(T\) at fixed composition, is exact from the NASA polynomials:

\[
a_\gamma = \frac{\partial}{\partial T}\frac{c_p}{c_v} = -\frac{R}{c_v^2}\frac{\mathrm{d} c_v}{\mathrm{d} T},
\qquad \frac{\mathrm{d} c_v}{\mathrm{d} T} = \frac{\mathrm{d} c_p}{\mathrm{d} T} = \sum_k Y_k \frac{\mathrm{d} c_{p,k}}{\mathrm{d} T}.
\]

The optional exponents complete the model: \(\mu \propto T^{a_\mu}\) and
\(\kappa / c_p \propto T^{a_{\kappa/c_p}}\), by central differences in \(\ln T\), and the source's
activation temperature \(T_A = T^2\, \partial \ln \dot\omega_C / \partial T\) at fixed density and
composition, zero where \(\dot\omega_C\) vanishes or changes sign within the difference.

## Presumed PDF

A table cell holds a filtered (LES) or averaged (RANS) state, over which \(Z\) fluctuates. chemtab
presumes the joint PDF of the mixture fraction and the flamelet label:

\[
\tilde P(Z, \lambda) = \beta(Z;\, \tilde Z, S_Z)\; \delta(\lambda - \lambda^*),
\]

with \(\lambda\) the flamelet (a place on the S-curve, or a level of progress through FPI's flames;
on an `fpv-h` table also its heat-loss level, and on a `P` axis its pressure, each a \(\delta\)).
The PDF factors, so \(Z\) and the label are taken as statistically independent, and the label does
not fluctuate within the cell. The mean of a field \(\phi\) is then the flamelet's \(\phi(Z)\)
averaged over the \(\beta\) PDF alone:

\[
\tilde\phi(\tilde Z, S_Z, \lambda^*) = \int_0^1 \phi(Z; \lambda^*)\, \beta(Z;\, \tilde Z, S_Z)\, \mathrm{d}Z .
\]

This is done for every field of every state, before the remap: `T0`, `E0`, `R`, `GAMMA0`, `A_GAMMA`,
`RHO0`, `MU`, `KAPPA`, `CP`, the source `OMEGA_C`, `HRR`, the exponents and the mass fractions, and
\(C\) itself, which gives each flamelet's \(\tilde C\) at \((\tilde Z, S_Z)\) and so its
\(\Lambda\) ([below](#remap-to)). The table's source is the mean of the source,
\(\tilde{\dot\omega}_C = \int \dot\omega_C\, \tilde P\, \mathrm{d}Z\), not the source at the mean
state, which is what makes it a closure of the mean reaction rate; likewise every other field,
`GAMMA0` and `RHO0` included, is the mean of the field, with the same weights. `fpi`'s `SL` and
`DELTA_L`, and `fpv-h`'s enthalpy bounds, are averaged the same way (`chemtab.fpv.integrate`).
The table records this in its `pdf` attribute: `beta` on `Z`, `delta` on `LAMBDA` (and `H_NORM`).

**The \(\beta\) distribution.** The variance \(\widetilde{Z''^2}\) is bounded by
\(\tilde Z (1 - \tilde Z)\), its value when \(Z\) is only ever 0 or 1, so the table's axis is the
normalized variance

\[
S_Z = \frac{\widetilde{Z''^2}}{\tilde Z (1 - \tilde Z)} \in [0, 1].
\]

The \(\beta\) PDF with this mean and variance is

\[
\beta(Z;\, \tilde Z, S_Z) = \frac{Z^{a - 1} (1 - Z)^{b - 1}}{B(a, b)}, \qquad
a = \tilde Z \left(\frac{1}{S_Z} - 1\right), \qquad b = (1 - \tilde Z)\left(\frac{1}{S_Z} - 1\right),
\]

since \(a + b = 1/S_Z - 1\) and the \(\beta\) variance \(\tilde Z (1 - \tilde Z) / (a + b + 1)\) is
then \(S_Z \tilde Z (1 - \tilde Z)\). Where \(a < 1\) or \(b < 1\), at small or large \(\tilde Z\)
or large \(S_Z\), the density diverges at \(Z = 0\) or 1, integrably.

**The limits** (`chemtab.pdf.beta_matrix`):

- \(S_Z = 0\): \(\delta(Z - \tilde Z)\), the laminar flamelet. The weights interpolate the flamelet
  linearly between the two source nodes around \(\tilde Z\).
- \(S_Z = 1\), or \(\tilde Z\) at 0 or 1: two deltas at the streams,
  \((1 - \tilde Z)\, \delta(Z) + \tilde Z\, \delta(1 - Z)\), unmixed fluid. Every flamelet holds the
  streams there, so every field is on the mixing line and the source is 0
  ([The table across S_Z](#the-table-across-s_z)).

**The integral.** The states are known at the source's nodes \(z_i\) (201 for the presets) and the
table treats them as linear between them, so the mean is exact for that profile, with no quadrature:

\[
\int_0^1 \phi(Z)\, \beta(Z)\, \mathrm{d}Z = \sum_i \frac{z_{i+1} \Delta F_i - \Delta G_i}{h_i} \phi_i
+ \frac{\Delta G_i - z_i \Delta F_i}{h_i} \phi_{i+1},
\]

with \(F(z) = I_z(a, b)\), the regularized incomplete beta function (the \(\beta\) CDF), and
\(G(z) = \int_0^z Z \beta\, \mathrm{d}Z = \tilde Z\, I_z(a + 1, b)\) its partial first moment,
\(h_i = z_{i+1} - z_i\) and \(\Delta\) the change over \([z_i, z_{i+1}]\). On each interval the
linear \(\phi\) needs only \(\int \beta\) and \(\int Z \beta\), which \(F\) and \(G\) give in closed
form (`scipy.special.betainc`). The singular endpoints need no special treatment: \(F\) and \(G\)
are finite there, and the first and last intervals carry the exact weight of the singularity, however
coarse they are. Each pair of interval weights is nonnegative and is clipped at 0 against round-off
when \(\Delta F\) and \(\Delta G\) nearly cancel. The weights depend only on the source's nodes and
\((\tilde Z, S_Z)\), so one set of weights serves every field and every flamelet: the convolution is
a matrix product (`chemtab.fpv.Manifold.evaluate`). The error of the mean is thus that of the
flamelet's own resolution in \(Z\), not of the integration.

![The beta PDF at two means and several S_Z](../images/beta-pdf-light.svg#gh-light-mode-only)
![The beta PDF at two means and several S_Z](../images/beta-pdf-dark.svg#gh-dark-mode-only)

The beta PDF (analytic) at \(\tilde Z = 0.3\) and 0.06 for several \(S_Z\). As \(S_Z\) grows, the
peak at the mean spreads and the weight moves to the singularities at 0 and 1.

## Remap to Λ

At each \((\tilde Z, S_Z)\) the mean progress variable \(\tilde C\) of each flamelet, in the order
of the S-curve, becomes the coordinate. For that, \(\tilde C\) must rise along the S-curve in every
column. Where it does not, chemtab replaces the column's \(\tilde C\) by the nearest sequence that
does, and keeps every flamelet.

**The adjustment.** Let \(c_1, \dots, c_n\) be the column's \(\tilde C\) in S-curve order. A
flamelet's \(c_k\) is *shared* when another flamelet of the column has it too: when some flamelet
before it has a larger \(c\), or some flamelet after it a smaller one. Only shared values change. The
upper envelope \(U_k = \max_{j \le k} c_j\) and the lower envelope \(L_k = \min_{j \ge k} c_j\) are
both nondecreasing, \(L_k \le c_k \le U_k\), and both equal \(c_k\) exactly where it is not shared.
The adjusted value is

\[
\hat c_k = (1 - \varepsilon)\, \frac{U_k + L_k}{2} + \varepsilon\, \ell_k,
\]

where \(\ell_k\) rises linearly, in proportion to \(|c_{k+1} - c_k|\), between the unshared
neighbors of the run of shared flamelets \(k\) belongs to, and \(\varepsilon\) = 0.1. Its
properties are the ones a table needs:

- a flamelet whose \(C\) no other flamelet shares keeps it exactly; the adjustment changes only the
  folded states and the partners they share \(C\) with, each by at most the depth of its fold;
- every step of \(\hat c\) rises where \(c\) changes, so the table passes through every flamelet;
- maxima and minima are continuous, so \(\hat c\) changes continuously from column to column: no
  flamelet is kept in one column and dropped in the next;
- \(\hat c\) stays within \(C\)'s own bounds, so \(C_{\min} \ge 0\).

**At the ends of a column.** A run of shared flamelets that starts the column, or ends it, sets
\(C_{\min}\) or \(C_{\max}\), and averaged, it moves that bound inside the S-curve's own range:
a state of the S-curve beyond the bound is then looked up at the bound, at another flamelet's
temperature. Where the run's sides agree in temperature, within 0.5% at every \(c\) they share
(with the run's unshared neighbor), \(C\) labels the temperature there despite the fold, and
chemtab orders the run by its true \(c\) instead of adjusting it: no \(C\) moves, and the
column keeps the S-curve's least and largest \(C\). Inside a column, and where the sides differ in
temperature, the adjustment stays: the bounds do not move, and the other fields, which need not
agree where the temperature does, are not interleaved. The interpolation error is measured only
between flamelets neither adjusted nor reordered.

\(\varepsilon\) sets how steeply the table crosses a fold. Only \(C\) changes;
every other field of every flamelet is the flamelet's. The column's least and largest \(\hat c\)
are \(C_{\min}\) and \(C_{\max}\), and

\[
\Lambda = \frac{\hat c - C_{\min}}{C_{\max} - C_{\min}}.
\]

Every field is interpolated linearly in \(\hat c\) to the \(\Lambda\) nodes, so that
\(\sum_k w_k \tilde Y_k = C_{\min} + \Lambda (C_{\max} - C_{\min})\) at every node where no
adjustment was needed, to rounding, and elsewhere to within the adjustment, which the table records.
\(\Lambda = 0\) is the extinguished state, frozen mixing for the validation cases; \(\Lambda = 1\)
the most burning flamelet.

![C and the adjusted C along the S-curve in the most folded column of the ch4-air table](../images/fold-column-light.svg#gh-light-mode-only)
![C and the adjusted C along the S-curve in the most folded column of the ch4-air table](../images/fold-column-dark.svg#gh-dark-mode-only)

Example, the `ch4-air` preset at \(Z = 0.718\), \(S_Z = 0\), the column where \(C\) folds back
most. Left: \(C\) of every flamelet against its position along the S-curve (the arc length of its
temperature profile, normalized), and the adjusted \(C\). Along the unstable branch from its
low-\(\chi_{st}\) end \(C\) falls before it rises; only the flamelets whose \(C\) another shares
change, and \(C\) is unchanged elsewhere.
Right: the temperature there against \(C\). The S-curve doubles back; the table, single-valued in
\(C\), crosses the fold steeply.

![Slices of T0 through the h2-air table](../images/fpv-slices-light.svg#gh-light-mode-only)
![Slices of T0 through the h2-air table](../images/fpv-slices-dark.svg#gh-dark-mode-only)

\(T_0\) of the `h2-air` table against \(\tilde Z\): at \(S_Z = 0\) for several \(\Lambda\) (left), and at \(\Lambda = 1\) for several \(S_Z\) (right). At \(S_Z = 1\) the PDF is two deltas at the streams, and the mean is the mixing line.

![The source of C and T0 against LAMBDA at Z_st](../images/fpv-source-light.svg#gh-light-mode-only)
![The source of C and T0 against LAMBDA at Z_st](../images/fpv-source-dark.svg#gh-dark-mode-only)

The source of \(C\) and \(T_0\) against \(\Lambda\) at the \(\tilde Z\) node nearest \(Z_{st}\), for several \(S_Z\). The source vanishes at both ends: at \(\Lambda = 0\) the frozen mixture, at \(\Lambda = 1\) the slowest-strained burning flamelet, near equilibrium.

## The table across S_Z

The presumed PDF acts on \(Z\) alone. Each flamelet, and so each row of the table at a fixed label,
is averaged over \(Z\) with the beta PDF of mean \(\tilde Z\) and variance
\(S_Z \tilde Z (1 - \tilde Z)\), and only then is each \((\tilde Z, S_Z)\) column remapped to
\(\Lambda\); nothing is averaged across flamelets. As \(S_Z\) grows the PDF widens, so a peak near
\(Z_{st}\), of \(T_0\), \(\dot\omega_C\) or \(\tilde C\), drops and widens: at a \(\tilde Z\) far from
\(Z_{st}\) the PDF still reaches the flame, and at \(Z_{st}\) it also weighs the cold mixture on both
sides. At \(S_Z = 1\) the PDF is two deltas at the streams, with weights \(1 - \tilde Z\) and
\(\tilde Z\). Every flamelet holds the streams' state there, so every row collapses to the mixing
line: each field is linear in \(\tilde Z\) between its values in the streams, the same at every
\(\Lambda\), and \(\dot\omega_C = 0\). \(C_{\max} - C_{\min}\) at a \(\tilde Z\) node therefore shrinks
to 0 as \(S_Z \to 1\), and \(\Lambda\) spans an ever narrower range of \(\tilde C\) (above, the remap
figure's columns at \(S_Z\) = 0.05 and 0.3).

For example, in the `ch4-air` preset's table (below), \(T_0\) at \(\Lambda = 1\) peaks at 2201 K at
\(\tilde Z = 0.057\) for \(S_Z = 0\), 1491 K at 0.138 for \(S_Z = 0.103\), 1199 K at 0.222 for
0.283 and 831 K at 0.361 for 0.601, and is 300 K everywhere at \(S_Z = 1\), the temperature of both
streams. The largest \(\dot\omega_C\) falls from 505 to 70.7, 41.1, 21.8 and 0 kg/(m³ s), and
\(C_{\max}\) at the \(\tilde Z\) node at \(Z_{st}\) from 0.264 to 0.144, 0.0815, 0.0326 and 0.

![T0, the source of C and the mean C of the ch4-air table over Z and LAMBDA at five S_Z](../images/table-sz-maps-light.svg#gh-light-mode-only)
![T0, the source of C and the mean C of the ch4-air table over Z and LAMBDA at five S_Z](../images/table-sz-maps-dark.svg#gh-dark-mode-only)

\(T_0\) (top), \(\dot\omega_C\) (middle) and \(\tilde C = C_{\min} + \Lambda (C_{\max} - C_{\min})\)
(bottom) of the `ch4-air` preset's table (methane in air, FFCM-2) over \((\tilde Z, \Lambda)\), as
stored at the five \(S_Z\) nodes nearest 0, 0.1, 0.3, 0.6 and 1, on one color scale per row; each
panel gives its largest value. **\(\tilde Z\) spans [0, 1] on a square-root scale**, dotted at
\(Z_{st}\) = 0.0552. The table is built on fixed grids (`table.grids`) of 129, 33 and 101 nodes in
\(\tilde Z\), \(S_Z\) and \(\Lambda\). The step across \(\Lambda \approx\) 0.5 to 0.6, at every \(S_Z < 1\), is in the
flamelets themselves, not in the interpolation: it is where the label \(C_{st}\) folds on the unstable
branch ([above](#the-flamelets-and-their-label)). From \(C_{st}\) = 0.134 to 0.146 the flamelets near
\(\chi_{st}\) = 0.07 to 0.15 1/s, 0.17 to 0.5 1/s and 0.6 to 1.6 1/s interleave in its order, so that
neighboring rows hold flamelets from different parts of the S-curve, at different temperatures.

![T0 and the source of C of the ch4-air table on slices through its volume](../images/table-volume-light.svg#gh-light-mode-only)
![T0 and the source of C of the ch4-air table on slices through its volume](../images/table-volume-dark.svg#gh-dark-mode-only)

The same table's \(T_0\) (left) and \(\dot\omega_C\) (right) in its volume
\((\tilde Z, S_Z, \Lambda)\), at its nodes. Top: on the planes \(\tilde Z = Z_{st}\), \(S_Z = 0\) and
\(\Lambda = 0.84\), where \(\dot\omega_C\) peaks at \(S_Z = 0\). Bottom: on the five \(S_Z\) planes of
the figure above, **drawn evenly spaced, not to scale in \(S_Z\)**, so that none hides another.
The outlines mark the three planes. **\(\tilde Z\) spans [0, 1] on a square-root scale.**

## The single-valuedness limit

A column holds one state per \(\tilde C\). Where \(C\) folds back along the S-curve, two
flamelets with different temperatures and compositions share \((Z, C)\), and a table on
\((Z, C)\) can hold only one of them. This is a limit of FPV itself: the progress variable must
label every flamelet at every \(Z\), not only at \(Z_{st}\)
([Ihme and Pitsch, 2008](../references.md#ihme2008)). Whether and where it folds back depends on
the mixture, the mechanism and the progress variable.

The limit has a size, independent of how the table is built. At a node \(Z\), let the S-curve be
piecewise linear between its states. For a state at \((Z, C)\), its **ambiguity** is the largest
difference in temperature from another point of the S-curve with the same \((Z, C)\). Any
single-valued table returns one temperature there, so it misses one of the two by at least half the
ambiguity. Half the largest ambiguity over the S-curve is a lower bound on the worst error of every
\((Z, C)\) table, whatever its grid and however it chooses.

The off-table check measures the table against every state of the source at its true \(C\):
every flamelet, whose \(C\) the adjustment may have moved, and the flamelets solved between every
two neighbors. It reports the worst error, and, at that state, its ambiguity and the adjustment of
\(C\).

A table resolves \(C\) only to its grid. Across the cell of the grid that holds a state, the
lookup is linear in \(Z\) between two columns and in \(\Lambda\) between two nodes, so in neither
column can it follow two passes of the S-curve through the cell. A state is a **near-tie** when, in
a column of its cell, the S-curve passes through the cell's \(\Lambda\) interval again, apart from
the pass through the state itself, at another temperature. Its **tie** is the largest difference in
temperature from those other passes, the same measure as the ambiguity with a window one cell wide;
the ambiguity is its limit as the cell shrinks to the state's own \((Z, C)\). A pass is a stretch of
the S-curve inside the interval; the S-curve leaves the interval between two passes. In a column
between the source's nodes the S-curve is the flamelets' profiles, linear in \(Z\), as the table
holds them. Where \(C\) rises through a cell once, however steeply, nothing ties, so a coarse grid
on a monotone stretch is held to every state's own temperature.

The check passes when every state is within 0.5% of its peak temperature, or when:

- wherever \(C\) labels the states (ambiguity and tie at most 0.5%, \(C\) not adjusted), they are
  within 0.5%;
- at a near-tie (tie over 0.5%), the table is within 0.5% of the temperatures between the state's
  and those of the passes it ties with: it holds one of the states its grid cannot tell apart, or a
  temperature between them;
- where \(C\) folds back (ambiguity over 0.5% or \(C\) adjusted), the states are within 0.5% of twice
  the lower bound: within a factor of two of the best any \((Z, C)\) table can do.

The last case is the single-valuedness limit (`FPV_FOLD`): `run` says so, with the sizes, and that
no grid fixes it.

![A near-tie of C in the ch4-air table](../images/fold-near-tie-light.svg#gh-light-mode-only)
![A near-tie of C in the ch4-air table](../images/fold-near-tie-dark.svg#gh-dark-mode-only)

Example, the `ch4-air` preset: temperature against \(C\) along the S-curve at the \(Z\) node of
the near-tie the table misses most at its own temperature, with the \(\Lambda\) nodes (thin lines),
the state's cell (shaded) and the table. The unstable branch rises through the cell, leaves it, and
folds back into it about 120 K hotter, stopping just short of the state's \(C\): no state of the
S-curve shares the state's \(C\), but the table, linear across the cell, lies between the two passes.

![The off-table check's error over Z and chi_st for the ch4-air preset](../images/fold-error-light.svg#gh-light-mode-only)
![The off-table check's error over Z and chi_st for the ch4-air preset](../images/fold-error-dark.svg#gh-dark-mode-only)

Example, the `ch4-air` preset: the temperature error of every state of the check at its true
\(C\), \(S_Z = 0\), over \(Z\) and \(\chi_{st}\), for the burning branch (left, the flamelets
and the states between them) and the unstable branch (right); the line is 0.5%.

**Example: the `ch4-air` preset** (FFCM-2, 201 nodes, every one of its 142 flamelets kept).
**Its unstable branch below about 4 1/s carries an irreducible error of about 6% of the peak
temperature for any \((Z, C)\) table with this progress variable**: its largest ambiguity is 12.4%,
so no single-valued table can miss it by less than 6.2% somewhere, whatever its grid or adjustment.
The check measures 260 states. Every unstable state misses by more than 0.5%, up to 10.8% (at
\(\chi_{st}\) = 0.029 1/s, \(Z = 0.099\)), median 2.3% over all states; the misses span \(Z\) from
0.02 to 0.95, not only the rich side. 14 burning states near extinction miss by up to 0.6%, where
\(C\) folds back by 0.9%. The adjustment moves \(C\) by up to 8% of its range. Every state where
\(C\) folds back is within twice the lower bound. Where \(C\) labels the states uniquely, every one
is within 0.23%. 53 states are near-ties; the worst misses its own temperature by 0.60% (at
\(Z = 0.058\), \(\chi_{st}\) = 0.053 1/s, the figure above), at the edge of the fold, where the
returning pass stops within one cell of its \(C\), and every near-tie is within 0.10% of the
temperatures between it and those it ties with. The check passes (`FPV_FOLD`). Near the fold's
edge, \(C\) barely changes from one flamelet to the next while \(T\) and \(Y_{CO}\) do, so
\(Y_{CO}\) drops steeply in \(\Lambda\), at a \(\Lambda\) that moves from column to column and
a drop that steepens without bound toward the fold. Measured at a fixed \(\Lambda\) between
columns, the interpolation error stalled at 0.025 in intervals 0.001 wide in \(\Lambda\) and
0.0002 in \(Z\), with the grid at the memory limit (297 × 170 × 543 nodes). Measured there as a
shift in \(\Lambda\) ([the table's grid](../guide/fpv-tables.md#the-tables-grid)), it meets the
tolerance at 115 × 51 × 675 nodes, with the same off-table check. These numbers are this mixture's, mechanism's and progress variable's; another progress variable
may fold less.

At 0.5 atm the same preset's unstable branch also folds back in \(\chi_{st}\), near 0.134 1/s, as its
reaction zone moves from \(Z = 0.044\) to 0.032. \(C\) does not rise through that stretch at 187
of the 199 interior \(Z\) nodes. The check passes the same way: 288 of 347 states over 0.5%, up to
11%, a lower bound of 6.3% for any \((Z, C)\) table, every folded state within twice it, every state
\(C\) labels uniquely within 0.24%, and 82 near-ties, the worst 0.95% from its own temperature and
every one within 0.09% of the temperatures between it and those it ties with.

The `h2-air` preset (201 nodes) barely folds: its largest ambiguity is 0.1%, the adjustment moves
\(C\) by at most 0.18% of its range, and every one of its 279 states is within 0.33%.
