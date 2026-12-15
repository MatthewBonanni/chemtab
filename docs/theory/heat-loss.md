# Heat loss

Heat loss adds the enthalpy to an `fpv` table (`source.heat_loss`), for flames that lose heat to
cold walls or by radiation. It tabulates flamelets at several prescribed levels of heat loss, each an S-curve of its
own, and adds an axis that locates a state between the levels from its enthalpy
([user guide](../guide/fpv-tables.md#heat-loss)). Each level goes through every step of
[the build](models.md#how-a-table-is-assembled) on its own, on nodes it shares with the others. The flamelet figures on this page are of the `ch4-air`
preset, methane in air with FFCM-2, at the levels 0 to 0.4 on 101 nodes in \(Z\); the first table figure
is of the `h2-air` preset's heat-loss table, the slices through the table's volume of the `ch4-air`
preset's.

## The enthalpy defect

At unity Lewis number the adiabatic flamelet's enthalpy is linear between the streams,
\(h_\mathrm{ad}(Z) = (1 - Z) h_O + Z h_F\). A level \(f\) lowers it by a fraction of the local
sensible enthalpy of the adiabatic equilibrium:

\[
h(Z) = h_\mathrm{ad}(Z) - f\, h_s(Z), \qquad
h_s(Z) = h_\mathrm{ad}(Z) - h\big(T_\mathrm{mix}(Z), Y_\mathrm{eq}(Z)\big),
\]

where \(Y_\mathrm{eq}(Z)\) is the composition of the adiabatic equilibrium at \(Z\) and
\(T_\mathrm{mix}(Z)\) the temperature of the unburnt mixture there. \(h_s\) is the heat the burnt gas
could give up before it is as cold as the unburnt gas. It is 0 at the streams, so the streams keep
their enthalpy and the boundary conditions are unchanged, and it is largest near \(Z_{st}\), where the
flame is hottest and loses the most heat. The same \(f\) then takes the same fraction of the burnt
gas's sensible enthalpy at every \(Z\), and \(f = 1\) would cool the equilibrium to the unburnt
temperature everywhere. A defect uniform in \(Z\) instead would ask the mixture next to the streams,
which hardly burns, to lose more heat than it holds.

![The enthalpy of each heat-loss level and the temperature of the equilibrium that holds it](../images/heat-loss-enthalpy-light.svg#gh-light-mode-only)
![The enthalpy of each heat-loss level and the temperature of the equilibrium that holds it](../images/heat-loss-enthalpy-dark.svg#gh-dark-mode-only)

The `ch4-air` preset's levels, \(f\) = 0 to 0.4, over all of \(Z\). Left: the defect
\(h - h_\mathrm{ad}\), deepest at \(Z_{st}\) (1055 kJ/kg at \(f = 0.4\)) and 0 at the streams. Right: the
temperature of the equilibrium at each level's enthalpy, from 2235 K to 1611 K at its peak; on the
rich side, where the burnt gas is cool, the levels nearly meet.

On the rich side \(h_s\) does not fall with the equilibrium temperature. For this example it stays
near 1000 kJ/kg from \(Z = 0.15\) to 0.5 (1147 kJ/kg at 0.15, 996 kJ/kg at 0.5), the plateau of the
defect on the left (near 410 kJ/kg at \(f = 0.4\)), and is still 780 kJ/kg at 0.7 and 290 kJ/kg at
0.9: from 0.15 to 0.5, \(T_\mathrm{eq} - T_\mathrm{mix}\) falls
from 723 K to 468 K, but the rich equilibrium keeps more and more CH₄ unburnt (\(Y_{CH_4}\) from 0.002
to 0.43), whose heat capacity raises the mixture's mean \(c_p\) between the two temperatures from
1590 to 2130 J/(kg K). \(h_s\) reaches 0 only near the fuel stream, where \(T_\mathrm{eq}\) meets
\(T_\mathrm{mix}\).

## The levels and the lowest temperature

Each level is a separate steady flamelet problem with the enthalpy \(h(Z)\) in place of
\(h_\mathrm{ad}(Z)\); the Z-space equations, the continuation and the grid are those of the adiabatic
flamelets ([Theory](flamelets.md)). A level starts from the equilibrium at its enthalpy at the
smallest \(\chi_{st}\) and follows its S-curve through extinction.

A level only holds the states that exist at its enthalpy. Unburnt gas at \(h < h_\mathrm{ad}\) would
be colder than the streams, so a defect level has no mixing state and no extinguished branch. Low on
the unstable branch the flamelets cool toward that unburnt limit, and the S-curve stops where any
node would fall below the lowest temperature of the mechanism's thermodynamic data
(`gas.min_temp`, 300 K for FFCM-2), at the unstable branch's lower turning point, or at
`chi_start`. Every state keeps the labels of the S-curve it was solved on (\(\chi_{st}\), branch and
level); none is extrapolated or filled in.

![The S-curves of the ch4-air preset at every heat-loss level](../images/heat-loss-s-curves-light.svg#gh-light-mode-only)
![The S-curves of the ch4-air preset at every heat-loss level](../images/heat-loss-s-curves-dark.svg#gh-dark-mode-only)

Every state the counterflow zspace source returns at each level: peak temperature (left) and
\(C\) at \(Z_{st}\) (right) against \(\chi_{st}\). The table keeps every one. Only the adiabatic level has the extinguished branch and the
mixing state. Extinction falls from 29.4 1/s and 1790 K at \(f = 0\) to 0.125 1/s and 1468 K at
\(f = 0.4\). The unstable branch of level 0.1 stops at 0.034 1/s, the others near
0.01 1/s.

Like any FPV manifold, a level keeps every one of its states, its \(C\) adjusted where it folds back
along the S-curve ([Remap to Λ](tables.md#remap-to)); where it does, the table is subject to
[the single-valuedness limit](tables.md#the-single-valuedness-limit). With no extinguished branch,
the S-curve of a defect level starts at the lowest flamelet of its unstable branch, not at \(C = 0\).
Where \(C\) first falls along that branch before it rises, that first flamelet is not the column's
least \(C\). Averaging the run would raise \(C_\mathrm{MIN}\) above the S-curve's least \(C\),
and the states below it would be looked up at the first flamelet's temperature. Where the two sides
of the fold agree in temperature, the run is ordered by its true \(C\) instead
([at the ends of a column](tables.md#remap-to)), and the column keeps its true least \(C\).
Example: the `h2-air` preset on 31 nodes at levels 0, 0.2 and 0.4. At \(f = 0.4\) and
\(Z = 0.53\), \(C\) falls from 0.1167 to 0.1143 along the unstable branch up to
\(\chi_{st}\) = 0.078 1/s, then rises, and the two sides differ by under 0.2% of the temperature at
one \(C\). Averaged, the least \(C\) moved by 14% of the column's range, and the state at
0.078 1/s, 886 K, was looked up at 906 K, 2.0% of its peak; ordered, the off-table check passes,
its worst state 1.6%, within twice the 0.73% that bounds any \((Z, C)\) table on this S-curve.

![Temperature and progress variable of the burning flamelets at one strain rate across the levels](../images/heat-loss-profiles-light.svg#gh-light-mode-only)
![Temperature and progress variable of the burning flamelets at one strain rate across the levels](../images/heat-loss-profiles-dark.svg#gh-dark-mode-only)

The burning flamelet at \(\chi_{st} = 0.05\) 1/s, below the deepest level's extinction, at
every level, over all of \(Z\): temperature (left) and \(C\) (right). The heat loss lowers the peak
temperature by about 600 K but \(C\) by less than 10%: at one \((Z, C)\) the levels differ in
temperature, which is why the table needs the enthalpy as an axis.

## The enthalpy axis

At each level the model builds the fpv manifold, integrates it over the presumed PDF and remaps it to
\(\Lambda\) ([From flamelets to a table](tables.md)). The levels then become the axis `H_NORM`. At
each \((\tilde Z, S_Z)\) the mean enthalpy of the adiabatic level is `H_MAX` and that of the deepest
level `H_MIN`, and

\[
H_\mathrm{norm} = \frac{H - H_\mathrm{MIN}}{H_\mathrm{MAX} - H_\mathrm{MIN}}.
\]

Every level's enthalpy is \(h_\mathrm{ad} - f h_s\), and the mean over the PDF is linear in it, so
each level sits at \(H_\mathrm{norm} = 1 - f / f_\mathrm{max}\) at every \((\tilde Z, S_Z)\): the
nodes of `H_NORM` are the levels themselves, deepest first. `C_MIN` and `C_MAX` are on
\((\tilde Z, S_Z, H_\mathrm{norm})\), since each level's flamelets reach their own least and largest
\(C\). A lookup goes in that order: \(H_\mathrm{norm}\) from \(H\) with `H_MIN` and `H_MAX`, then
\(\Lambda\) from \(\tilde C\) with `C_MIN` and `C_MAX` at that \(H_\mathrm{norm}\), then the fields.

`H_MAX` is the \(\beta\)-PDF mean of \(h_\mathrm{ad}\), and `H_MIN` is `H_MAX` less the mean of the
deepest level's defect \(h_\mathrm{ad} - h\), a mean of nonnegative values, so that
`H_MIN` \(\le\) `H_MAX` at every node however the sums round, also where the levels coincide, at
\(Z\) = 0 and 1 and at \(S_Z = 1\) (`chemtab.fpv.enthalpy_bounds`). The PDF in \(H_\mathrm{norm}\),
as in \(\Lambda\), is a \(\delta\): the enthalpy does not fluctuate within the cell, and every field
is interpolated linearly in it, at a fixed \(\Lambda\), between two levels. An enthalpy outside \([H_\mathrm{MIN}, H_\mathrm{MAX}]\) is
clipped to the nearest level. That linear blend is not a state any level holds; the off-table check
measures it on an S-curve it solves halfway across the widest interval between levels, and when it
fails there, `run` says the levels are too far apart.

![Slices of the h2-air heat-loss table across H_NORM](../images/heat-loss-table-light.svg#gh-light-mode-only)
![Slices of the h2-air heat-loss table across H_NORM](../images/heat-loss-table-dark.svg#gh-dark-mode-only)

The `h2-air` preset's heat-loss table at \(S_Z = 0\), on its five `H_NORM` nodes, one per
level: \(T_0\) at \(\Lambda = 1\) against \(\tilde Z\) (left), and \(T_0\) (middle) and the source of
\(C\) (right) against \(\Lambda\) at the \(\tilde Z\) node nearest \(Z_{st}\). On a defect level
\(\Lambda = 0\) is the level's own least \(C\), on the lowest flamelet of its unstable branch, not
frozen mixing, so \(T_0\) there is above the adiabatic level's 300 K.

![T0 and the source of C of the ch4-air heat-loss table at every heat-loss level on slices through its volume](../images/table-volume-heat-loss-light.svg#gh-light-mode-only)
![T0 and the source of C of the ch4-air heat-loss table at every heat-loss level on slices through its volume](../images/table-volume-heat-loss-dark.svg#gh-dark-mode-only)

The `ch4-air` preset's heat-loss table at the levels 0 to 0.4, on fixed grids of 129, 33 and 101 nodes in
\(\tilde Z\), \(S_Z\) and \(\Lambda\): \(T_0\) (top) and \(\dot\omega_C\) (bottom) on the planes
\(\tilde Z = Z_{st}\), \(S_Z = 0\) and \(\Lambda = 0.84\), where \(\dot\omega_C\) peaks at the adiabatic
level, one view per `H_NORM` node, deepest first, on one color scale per field (that of
\(\dot\omega_C\) linear below 1 kg/(m³ s) and logarithmic above). The largest \(\dot\omega_C\) falls from
505 kg/(m³ s) at the adiabatic level to 283, 132, 47.1 and 11.2 kg/(m³ s) at heat loss 0.1 to 0.4.
Each level's \(\Lambda\) spans its own \([C_{\min}, C_{\max}]\), so \(\Lambda = 0.84\) is a
different flamelet at each level. **\(\tilde Z\) spans [0, 1] on a square-root scale.**
