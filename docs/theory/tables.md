# From flamelets to a table

An FPV table ([Pierce and Moin, 2004](../references.md#pierce2004);
[Ihme and Pitsch, 2008](../references.md#ihme2008)) stores the flamelets' state as a function of the
mean mixture fraction \(\tilde Z\), its normalized variance \(S_Z\) and the normalized progress
variable \(\Lambda\). chemtab builds it in four steps: the flamelets of the whole S-curve, their fields,
their means over a presumed PDF, and the remap from the flamelets' label to \(\Lambda\).

## The flamelets and their label

The flamelets are the S-curve's, all three branches ([Theory](flamelets.md)), and the mixing
solution, which closes the table at \(C = 0\). The progress variable is a weighted sum of mass
fractions, \(C = \sum_k w_k Y_k\), by default \(Y_{H_2O}\) without carbon and
\(Y_{CO_2} + Y_{CO} + Y_{H_2O} + Y_{H_2}\) with it. Each flamelet is labeled by \(C_{st}\), its \(C\) at
\(Z_{st}\), and chemtab orders the flamelets by it. The label works only where it is monotone along
the S-curve, falling from the burning branch through the unstable branch to the extinguished branch,
so that its order is the S-curve's; \(\chi_{st}\), which turns back at extinction and at the
unstable branch's lower turning point, cannot do this. \(C_{st}\) does in the `h2-air` preset,
but not for every flame: on the unstable branch of the `ch4-air` preset (FFCM-2, 201 nodes),
\(C_{st}\) falls to 0.134 at \(\chi_{st}\) = 0.48 1/s, rises to 0.146 at 0.16 1/s and then falls
again, so that three unstable flamelets, near 1.0, 0.3 and 0.09 1/s, at 1372, 1295 and 1256 K,
share \(C_{st}\) = 0.140. Where the label folds back like this, flamelets from different
parts of the S-curve interleave in its order.

The usual methane progress variables do no better. For the `ch4-air` preset on 201 nodes, along
the S-curve and in the remap's columns at \(S_Z = 0\) (of 120 burning and unstable flamelets;
the frozen flamelets of the extinguished branch and the mixing solution, which share \(C = 0\), are
not counted):

| \(C\) | \(C_{st}\) along the S-curve | flamelets dropped per column, largest | median |
|---|---|---|---|
| \(Y_{CO_2} + Y_{CO}\) | rises 13 times, first at 0.40 1/s | 63 | 48 |
| \(Y_{CO_2} + Y_{CO} + Y_{H_2O} + Y_{H_2}\) (the preset's) | rises 15 times, first at 0.46 1/s | 73 | 51 |
| \(Y_{CO_2} + Y_{H_2O}\) | monotone | 51 | 46 |

\(Y_{CO_2} + Y_{H_2O}\) orders the S-curve but not the columns: on the rich side the slowest
burning flamelets, nearest equilibrium, hold less \(CO_2\) and \(H_2O\) than faster ones, and the
remap drops flamelets from 0.01 to 2 1/s there, burning ones among them.

![The flamelets of the h2-air preset's table](../images/fpv-s-curve-light.svg#gh-light-mode-only)
![The flamelets of the h2-air preset's table](../images/fpv-s-curve-dark.svg#gh-dark-mode-only)

Peak temperature and \(C_{st}\) of the flamelets of the `h2-air` preset's table against
\(\chi_{st}\). Each marker is one solved flamelet: burning (circles, solid), unstable (squares,
dashed) and extinguished (triangles, dotted) branches. \(C_{st}\) orders them where \(\chi_{st}\)
cannot.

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

Turbulent mixing is represented by a beta PDF of \(Z\) with mean \(\tilde Z\) and variance
\(\widetilde{Z''^2} = S_Z \tilde Z (1 - \tilde Z)\), and a delta in the label. For fields stored at
the nodes and linear between them, the mean is exact:

\[
\int_0^1 \phi(Z) P(Z)\, \mathrm{d}Z = \sum_i \frac{z_{i+1} \Delta F_i - \Delta G_i}{h_i} \phi_i
+ \frac{\Delta G_i - z_i \Delta F_i}{h_i} \phi_{i+1},
\]

with \(F(z) = I_z(a, b)\) the regularized incomplete beta function, \(G(z) = \tilde Z I_z(a + 1, b)\)
its partial first moment, \(a = \tilde Z (1/S_Z - 1)\), \(b = (1 - \tilde Z)(1/S_Z - 1)\),
\(h_i = z_{i+1} - z_i\) and \(\Delta\) the change over \([z_i, z_{i+1}]\). The integrable
singularities of the PDF at 0 and 1 need no quadrature. \(S_Z = 0\) is the laminar flamelet, and
\(S_Z = 1\) the two unmixed streams in proportion \(1 - \tilde Z\) and \(\tilde Z\).

![The beta PDF at two means and several S_Z](../images/beta-pdf-light.svg#gh-light-mode-only)
![The beta PDF at two means and several S_Z](../images/beta-pdf-dark.svg#gh-dark-mode-only)

The beta PDF (analytic) at \(\tilde Z = 0.3\) and 0.06 for several \(S_Z\). As \(S_Z\) grows, the
peak at the mean spreads and the weight moves to the singularities at 0 and 1.

## Remap to Λ

At each \((\tilde Z, S_Z)\) the mean progress variable \(\tilde C\) of each flamelet, ordered by
\(C_{st}\), becomes the coordinate. Flamelets whose \(\tilde C\) does not exceed every one before them
are dropped from that column (the integration can fold the order slightly, and frozen flamelets of
the extinguished branch all share one \(\tilde C\)). The column's least and largest \(\tilde C\) are
\(C_{\min}\) and \(C_{\max}\), and

\[
\Lambda = \frac{\tilde C - C_{\min}}{C_{\max} - C_{\min}}.
\]

Every field is interpolated linearly in \(\tilde C\) to the \(\Lambda\) nodes, so that the mass
fractions satisfy \(\sum_k w_k \tilde Y_k = C_{\min} + \Lambda (C_{\max} - C_{\min})\) at every node, to
rounding, which Mallard checks. \(\Lambda = 0\) is the extinguished state, frozen mixing for the
validation cases; \(\Lambda = 1\) the most burning flamelet.

![The mean progress variable of each flamelet and the remapped column](../images/remap-light.svg#gh-light-mode-only)
![The mean progress variable of each flamelet and the remapped column](../images/remap-dark.svg#gh-dark-mode-only)

The `h2-air` flamelets at the \(\tilde Z\) node nearest \(Z_{st}\), for three \(S_Z\): \(\tilde C\) of
each flamelet in \(C_{st}\) order, with the flamelets the remap drops marked (left), and \(T_0\) of
the remapped column on 41 \(\Lambda\) nodes, with the kept flamelets at their \(\Lambda\) (right). The
frozen flamelets of the extinguished branch share \(\tilde C = C_{\min}\), so all but the first are
dropped.

![Slices of T0 through the h2-air table](../images/fpv-slices-light.svg#gh-light-mode-only)
![Slices of T0 through the h2-air table](../images/fpv-slices-dark.svg#gh-dark-mode-only)

\(T_0\) of the `h2-air` table against \(\tilde Z\): at \(S_Z = 0\) for several \(\Lambda\) (left), and at \(\Lambda = 1\) for several \(S_Z\) (right). At \(S_Z = 1\) the PDF is two deltas at the streams, and the mean is the mixing line.

![The source of C and T0 against LAMBDA at Z_st](../images/fpv-source-light.svg#gh-light-mode-only)
![The source of C and T0 against LAMBDA at Z_st](../images/fpv-source-dark.svg#gh-dark-mode-only)

The source of \(C\) and \(T_0\) against \(\Lambda\) at the \(\tilde Z\) node nearest \(Z_{st}\), for several \(S_Z\). The source vanishes at both ends: at \(\Lambda = 0\) the frozen mixture, at \(\Lambda = 1\) the slowest-strained burning flamelet, near equilibrium.

## The single-valuedness limit

A column holds one state per \(\tilde C\). Where two flamelets share a \(\tilde C\) at some
\(\tilde Z\) but differ in temperature, the remap keeps the one first in \(C_{st}\) order and drops
the other, and the table cannot return the dropped state at that \(\tilde Z\), whatever its grid.
This is a limit of FPV itself: the progress variable must label every flamelet at every \(Z\), not
only at \(Z_{st}\) ([Ihme and Pitsch, 2008](../references.md#ihme2008)). The off-table check
measures each state's error both everywhere and only where \(C\) labels it, that is where no
flamelet before it in \(C_{st}\) has as large a \(C\). When the state misses only where it is not
labeled, the check fails and says that no grid fixes it; chemtab does not place the grid again.

Where flamelets share a \(\tilde C\) only in isolation, such as the frozen flamelets of the
extinguished branch, which share \(C_{\min}\), or a slight fold from the integration, dropping
them costs nothing. Where they share it over a run of flamelets, the composition
doubles back: along a branch, \(C\) at some node falls and then rises again, so that two steady
flamelets, with different temperatures and compositions, share \((Z, C)\) there. A table can hold
only one of them. Which one the remap keeps then changes from column to column, a jump in every
field that no grid resolves. Whether and where the composition doubles back depends on the mixture,
the mechanism, the progress variable and which states the manifold holds; it is a limit of the
\((Z, C)\) parametrization itself.

Every manifold, adiabatic or a [heat-loss level](heat-loss.md), therefore keeps its burning branch
and its unstable branch in order of \(C_{st}\) from extinction down to the last flamelet whose \(C\)
is nowhere above the one before it, so that every column keeps the same flamelets, and `chemtab
run` says how many it leaves out. The adiabatic manifold's extinguished branch and mixing solution
then close it at \(C = 0\). The `h2-air` preset leaves out 13 of its 75 unstable flamelets, below
\(\chi_{st}\) = 0.20 1/s; the `ch4-air` preset 59 of its 82, below 17.8 1/s, and about as many with
each progress variable below, so its fold of \(C_{st}\) lies in the part left out.

The labeled example is the diluted hydrogen flame with mixture-averaged transport and
\(C = Y_{H_2O}\). On the rich side, near \(Z = 0.5\), \(Y_{H_2O}\) of the burning branch stays
within 0.1348 to 0.1359 from \(\chi_{st}\) = 0.03 to 650 1/s and is not monotone in \(\chi_{st}\),
while \(T\) falls from 1388 to 1204 K toward extinction. \(\tilde C\) = 0.1352 belongs both to the
flame at 0.034 1/s, at 1384 K, and to one near 470 1/s, at 1228 K. The remap keeps the faster one,
so the table returns 1225 K for the slow flame there, 6.9% of its peak temperature. At unity Lewis
number the same flame's \(Y_{H_2O}\) labels every state the check solves.

![C at a rich-side node against the label for the h2-air preset at heat loss 0.4](../images/single-valued-light.svg#gh-light-mode-only)
![C at a rich-side node against the label for the h2-air preset at heat loss 0.4](../images/single-valued-dark.svg#gh-dark-mode-only)

A second example: the `h2-air` preset at heat loss 0.4, with \(C = Y_{H_2O}\), at the rich-side node
where the first flamelet left out raises \(C\) the most. Left: \(C\) there against the label
\(C_{st}\), for every flamelet of the level in the order of the label. Below the circled flamelet,
\(C\) at this node rises again while \(C_{st}\) keeps falling. Right: the temperature there against
\(C\) there. The flamelets left out (open squares) reach values of \(C\) that kept flamelets also
have, at other temperatures.

For this mixture, the other progress variables tried fare no better. For the `h2-air` preset at
201 nodes, the remap would drop at most these many flamelets per column (of 121 to 129 per level)
at each heat-loss level:

| \(C\) | 0.1 | 0.2 | 0.3 | 0.4 |
|---|---|---|---|---|
| \(Y_{H_2O}\) | 18 | 34 | 63 | 99 |
| \(Y_{H_2O} + Y_{OH} + Y_H\) | 39 | 54 | 79 | 113 |
| \(Y_{H_2O} - Y_{H_2}\) | 38 | 54 | 79 | 113 |
| \(Y_{H_2O} - Y_{O_2}\) | 18 | 34 | 63 | 99 |
| \(T\) | 20 | 47 | 103 | 101 |
| the best linear combination of the species, per level | 1 | 1 | 68 | 107 |

The best combination, found by linear programming, keeps levels 0.1 and 0.2 single-valued only with
weights dominated by \(Y_{H_2O_2}\) and \(Y_{HO_2}\) that differ between levels, which no single
progress variable can be. In this example, skipping each flamelet that breaks the rule, instead of
stopping at the first, reached lower \(C\) but left gaps that the grid could not meet the tolerance
across. These numbers are this mixture's and mechanism's; others can behave differently.
