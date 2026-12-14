# Steady flamelets in mixture-fraction space

## The flamelet equations

In a thin diffusion flame, the species and temperature vary mostly across the flame, along the
gradient of the mixture fraction \(Z\). Transforming the conservation equations to coordinates
attached to the \(Z\) iso-surfaces and keeping the leading-order terms gives the steady flamelet
equations ([Peters, 1984](../references.md#peters1984); [Pitsch and Peters, 1998](../references.md#pitsch1998)). With unity Lewis numbers for every species they are

\[
\rho \frac{\chi}{2} \frac{\partial^2 Y_k}{\partial Z^2} + \dot\omega_k = 0, \qquad k = 1, \dots, K,
\]

with the oxidizer composition at \(Z = 0\) and the fuel composition at \(Z = 1\). Here \(Y_k\) is the
mass fraction of species \(k\), \(\dot\omega_k\) its net production rate (kg m<sup>-3</sup>
s<sup>-1</sup>), \(\rho\) the density and \(\chi = 2 D |\nabla Z|^2\) the scalar dissipation rate,
which carries all the influence of the flow. With unity Lewis numbers the specific enthalpy obeys the
same equation without a source, so it is linear in \(Z\):

\[
h(Z) = (1 - Z)\, h_{ox} + Z\, h_{f}.
\]

The temperature at each \(Z\) then follows from \(h\), the \(Y_k\) and the pressure, and only the
mass fractions are unknown. \(Z\) is Bilger's mixture fraction ([Bilger et al., 1990](../references.md#bilger1990)); its stoichiometric
value \(Z_{st}\) is that of the stoichiometric mixture of the two streams.

## The scalar dissipation rate

\(\chi(Z)\) is an input to the flamelet equations. chemtab prescribes its shape and makes its value
at \(Z_{st}\) the parameter of the family:

\[
\chi(Z) = \chi_{st} \frac{f(Z)}{f(Z_{st})}.
\]

The default shape is that of a counterflow mixing layer with constant density ([Peters, 1984](../references.md#peters1984)),

\[
f(Z) = \exp\!\left(-2 \left[\operatorname{erfc}^{-1}(2Z)\right]^2\right),
\]

which is symmetric about \(Z = 1/2\) and vanishes at both streams. In a real counterflow flame the
density varies through the flame and \(\chi(Z)/\chi_{st}\) departs from this form, by more the
further \(Z_{st}\) lies in the tail of the profile; any other shape can be supplied
([user guide](../guide/flamelets.md#another-dissipation-rate-profile)). The
[validation](../validation.md) shows the size of the difference.

![The erfc dissipation-rate profile and the spacing of z_grid](../images/chi-shape-light.svg#gh-light-mode-only)
![The erfc dissipation-rate profile and the spacing of z_grid](../images/chi-shape-dark.svg#gh-dark-mode-only)

The erfc profile \(\chi(Z)/\chi_{st}\) at the \(Z_{st}\) of the two validation cases (left), and the
node spacing of `z_grid` with the default 101 nodes for each (right). The further \(Z_{st}\) lies in
the tail, the larger \(\chi\) is elsewhere relative to \(\chi_{st}\); `z_grid` packs the nodes
around \(Z_{st}\) and stretches them over the rich side.

## Discretization

The mass fractions are unknown at the \(n\) interior nodes of a fixed grid \(0 = Z_0 < Z_1 < \dots <
Z_{n+1} = 1\). Dividing by \(\rho\), the residual at node \(j\) is

\[
F_{j,k}(Y, \lambda) = e^{\lambda} \frac{f_j}{2 f_{st}} \left(a_j Y_{j-1,k} + b_j Y_{j,k} + c_j Y_{j+1,k}\right) + \frac{\dot\omega_k}{\rho}\bigg|_j,
\qquad \lambda = \ln \chi_{st},
\]

with the three-point second difference on the nonuniform grid, \(h^-_j = Z_j - Z_{j-1}\),
\(h^+_j = Z_{j+1} - Z_j\):

\[
a_j = \frac{2}{h^-_j (h^-_j + h^+_j)}, \qquad c_j = \frac{2}{h^+_j (h^-_j + h^+_j)}, \qquad b_j = -(a_j + c_j).
\]

Ordering the unknowns node by node makes the Jacobian \(\partial F / \partial Y\) block
tridiagonal: \(K \times K\) blocks of the source's derivative plus the diagonal of the diffusion
term on the diagonal, and diagonal blocks on either side.

## The source and its derivative

At each node the state is set by \(h_j\), \(p\) and \(Y_j\); Cantera solves for the temperature and
evaluates the rates. The derivative of the source is exact, by the chain rule through the
temperature and the concentrations \(C_k = \rho Y_k / W_k\). At fixed \(h\) and \(p\),

\[
\frac{\partial T}{\partial Y_m} = -\frac{h_m}{c_p}, \qquad
\frac{\partial \rho}{\partial Y_m} = -\rho \frac{\bar W}{W_m} - \frac{\rho}{T} \frac{\partial T}{\partial Y_m},
\]

with \(h_m\) the specific enthalpy of species \(m\), \(W_m\) its molar mass and \(\bar W\) the mean
molar mass. Then

\[
\frac{\partial \dot\omega_k}{\partial Y_m} =
\sum_i \frac{\partial \dot\omega_k}{\partial C_i}\bigg|_T \frac{\partial C_i}{\partial Y_m}
+ \frac{\partial \dot\omega_k}{\partial T}\bigg|_{C} \frac{\partial T}{\partial Y_m},
\]

where Cantera provides both partial derivatives of the rates, third-body and falloff terms
included.

## Arc-length continuation through the turning point

Along the S-curve the solutions \(Y(\lambda)\) fold back at extinction: there
\(\partial F / \partial Y\) is singular and no solution exists for slightly larger \(\chi_{st}\), so
stepping in \(\lambda\) cannot pass the turning point. Pseudo-arc-length continuation ([Keller, 1977](../references.md#keller1977))
parametrizes the curve by its arc length \(s\) instead, in the inner product

\[
\langle u, v \rangle = \frac{w^2}{n} \, u_Y \cdot v_Y + u_\lambda v_\lambda,
\]

which weighs the state by its RMS over the nodes against \(\lambda\) (\(w\) is `weight_Y`). From a
solution \((Y_0, \lambda_0)\) with unit tangent \(t = (t_Y, t_\lambda)\), the predictor is
\((Y_0, \lambda_0) + \Delta s\, t\), and Newton's method corrects it on the augmented system

\[
F(Y, \lambda) = 0, \qquad
\frac{w^2}{n} t_Y \cdot (Y - Y_0) + t_\lambda (\lambda - \lambda_0) - \Delta s = 0,
\]

whose matrix

\[
\begin{pmatrix} \partial F/\partial Y & \partial F/\partial \lambda \\ (w^2/n)\, t_Y^{\mathsf T} & t_\lambda \end{pmatrix}
\]

stays nonsingular at a simple turning point. It is factored by block elimination (block Thomas),
with LAPACK's LU on the \(K \times K\) blocks: the off-diagonal blocks are multiples of the
identity, and the border is eliminated with the blocks and factored with the last of them, where
the singularity of \(\partial F/\partial Y\) at the turning point appears. The new tangent solves
the same matrix at the converged point with right-hand side \((0, 1)\), normalized; a change of
sign of \(t_\lambda\) marks a turning point and increments the branch number.

The step halves on failure, when the temperature changes by more than a set amount at any node, or
when the unit tangent turns by more than a set angle \(\theta_{max}\) between the two ends of the step,
\(\arccos \langle t_0, t_1 \rangle > \theta_{max}\). It grows by 1.5 after a corrector that converges in a
few iterations, if the tangent turned by less than \(\theta_{max}/2\), and shrinks after a slow one.
The angle limit makes the steps follow the curve: they are short where it bends, as at the
extinction turning point, and long where it is straight. The extinction point lies between computed
points. chemtab fits parabolas in arc length through the three points around the largest
\(\lambda\) and takes the vertex. With the default \(\theta_{max}\), the closest computed flamelet
is already within 0.002% of it.

![The S-curve and the parabola fit at extinction](../images/fold-light.svg#gh-light-mode-only)
![The S-curve and the parabola fit at extinction](../images/fold-dark.svg#gh-dark-mode-only)

The H\(_2\)/N\(_2\) S-curve traced on 201 nodes at the default \(\theta_{max}\) (left), and the turning point
(right): the three computed flamelets around the largest \(\chi_{st}\), the parabolas in arc length
through them, and their vertex, the reported extinction point.

The curve starts at a small \(\chi_{st}\) from the equilibrium composition at each node, converged by
damped Newton iterations, with implicit Euler pseudo-time steps when Newton stalls.

## The extinguished branch

Below the unstable branch lies a third family of solutions, the extinguished branch, on which the
streams mix with little or no reaction. Followed to low \(\chi_{st}\), the unstable branch and the
extinguished branch meet at a second turning point, the ignition point: below its \(\chi_{st}\) the
residence time is long enough for the mixture to ignite, and only the burning solution remains.
Where the ignition point lies depends mostly on the stream temperatures, through the chemistry's
rate at the mixing temperature.

chemtab continues the burning branch through extinction and down the unstable branch, and what it
meets there decides how the extinguished branch is found:

- **The unstable branch reaches `chi_start`.** The ignition point lies below the range. The
  extinguished branch is the mixing solution, \(Y_k\) linear in \(Z\), converged at `chi_start`
  and continued up in \(\chi_{st}\).
- **The unstable branch turns at an ignition point above `chi_start`.** The extinguished branch is
  continued down from the frozen mixture at `past_extinction` times the extinction \(\chi_{st}\) to
  that ignition point, and on, as unstable, back to where the first continuation stopped. Near the
  cusp below, the ignition point lies so close to the frozen mixture that the curve hardly turns,
  and both continuations stall at it from either side; chemtab joins them there. Below the ignition
  point no extinguished flamelet exists, and `chemtab run` says so.

  Not every lower turning point of the unstable branch is the ignition point. The unstable branch
  can fold back on itself: it turns up, then down again a little higher. chemtab tells the two
  apart by the ignition point's definition. Just below a lower turning point it solves for an
  extinguished flamelet from the mixing solution. If one exists, cooler than the turning point,
  the turn is a fold of the unstable branch, and the continuation goes on through it and the next
  turn.
- **The burning branch cools to the frozen mixture without turning.** Extinction and ignition have
  merged in a cusp, and past it the S-curve is monotonic: the mixture autoignites at every
  \(\chi_{st}\), and every flamelet is burning.

Either way the extinguished branch reaches past extinction, and the table's \(\Lambda = 0\) is the
inert mixing solution. Below an ignition point that is not a steady flamelet but the unreacted
mixture before it ignites, the lower bound of \(C\) that every table needs.

Methane in air at 0.5 atm has such a fold, near 0.137 1/s, where the reaction zone of the unstable
flamelet moves from the lean side toward the rich. The fold converges with the grid. On
`z_grid`'s 201 nodes it spans 0.92% in \(\chi_{st}\), and 0.28% on 401 nodes. Splitting the
intervals over the reaction zone of the 201-node grid 4 and 8 times gives 0.18% and 0.16%, and
the fold moves from 0.1333 to 0.1373 1/s. At 1 atm the reaction zone moves smoothly, and the
unstable branch does not fold. Coarse grids add folds of their own: on 21 nodes the 0.5 atm
unstable branch has six turning points.

![The ch4-air S-curve at 0.5 atm, and its unstable branch around the fold on four grids](../images/unstable-fold-light.svg#gh-light-mode-only)
![The ch4-air S-curve at 0.5 atm, and its unstable branch around the fold on four grids](../images/unstable-fold-dark.svg#gh-dark-mode-only)

The `ch4-air` preset at 0.5 atm on 201 nodes (left), with the window of the right panel shaded.
On the right, the unstable branch through that window on four grids, continued from the same
flamelet. \(\Delta Z\) is the node spacing over the reaction zone.

For the [validation](../validation.md) cases, with streams at 300 K, the unstable branch reaches
0.01 1/s without an ignition point (its peak temperature there is still about 900 K for hydrogen
and 1150 K for methane). The extinguished branch is then frozen, not merely weakly reacting: the
chemistry of hydrogen and methane at 300 K is too slow to change any temperature by more than
10<sup>-6</sup> K over the residence times of 0.01 1/s and above.

### Preheated streams

Preheating the oxidizer speeds the chemistry at the mixing temperature, and the ignition point
moves up through the range, toward extinction, which moves up more slowly. The two meet in a cusp,
and past it the S-curve has no turning point.

For methane in air (the `ch4-air` preset, FFCM-2) on 101 nodes, with the fuel at 300 K:

| oxidizer \(T\) (K) | ignition \(\chi_{st}\) (1/s) | extinction \(\chi_{st}\) (1/s) |
|---|---|---|
| 300 | below 0.01 | 29.4 |
| 900 | 0.0105 | 150 |
| 1000 | 0.0448 | 191 |
| 1100 | 0.158 | 242 |
| 1200 | 0.576 | 301 |
| 1300 | 1.99 | 372 |
| 1400 | 6.08 | 453 |
| 1500 | 15.9 | 547 |
| 1700 | 70.1 | 773 |
| 2000 | 324 | 1223 |
| 2500 | 1682 | 2349 |
| 3000 | monotonic | monotonic |

The ignition point rises steadily, about four decades from 1000 to 2000 K, and approaches extinction, which
rises far more slowly; the cusp lies between 2500 and 3000 K. Each S-curve takes about 4 minutes
on one thread.

![The ch4-air S-curve at six oxidizer temperatures, from 300 K to past the cusp](../images/preheat-s-curves-light.svg#gh-light-mode-only)
![The ch4-air S-curve at six oxidizer temperatures, from 300 K to past the cusp](../images/preheat-s-curves-dark.svg#gh-dark-mode-only)

Six of these S-curves, every flamelet marked. At 300 K the unstable branch runs down to
`chi_start` and the extinguished branch is the mixing solution. From 1000 K up, the unstable branch
turns back at the ignition point and the extinguished branch starts there, its peak temperature
the oxidizer's. The two turning points close in on each other as the oxidizer heats, and at 3000 K
the curve falls from the burning flame to the hot mixture without turning.

![The ignition and extinction chi_st of the ch4-air preset against the oxidizer temperature](../images/preheat-regimes-light.svg#gh-light-mode-only)
![The ignition and extinction chi_st of the ch4-air preset against the oxidizer temperature](../images/preheat-regimes-dark.svg#gh-dark-mode-only)

The ignition and extinction points of the table above. Below the ignition point the mixture
autoignites, and only the burning branch exists; between the two, all three branches; above
extinction, only the extinguished branch. At 300 K the ignition point lies below `chi_start`
(arrow). The shaded band holds the cusp, where the two points merge.

![T against Z of the ch4-air flamelet below the ignition point at 1000 K, and the mixing solution](../images/preheat-profile-light.svg#gh-light-mode-only)
![T against Z of the ch4-air flamelet below the ignition point at 1000 K, and the mixing solution](../images/preheat-profile-dark.svg#gh-dark-mode-only)

Below the ignition point the table still needs its least \(C\). With the oxidizer at 1000 K, the
burning flamelet at `chi_start`, below the ignition point, next to the mixing solution that the
table takes as \(C_\mathrm{MIN}\): the streams mixed without reacting, which no steady flamelet
reaches there.

For the diluted hydrogen flame of the `h2-air` preset, on 101 nodes:

| oxidizer \(T\) (K) | ignition \(\chi_{st}\) (1/s) | extinction \(\chi_{st}\) (1/s) |
|---|---|---|
| 300 | below 0.01 | 2755 |
| 800 | below 0.01 (0.002) | 6498 |
| 900 | 0.157 | 7747 |
| 1000 | 251 | 9301 |
| 1100 | 3750 | 11290 |
| 1200 | 10770 | 14000 |
| 1300 | 20640 | 21190 |
| 1500 | 47640 | 47770 |
| 1550 and above | monotonic | monotonic |

The ignition point climbs nearly seven decades in \(\chi_{st}\) from 800 to 1200 K, a few hundred
kelvin of mixing temperature across the crossover of hydrogen's chain branching. Between 1100 and
1500 K it lies within a factor of 3 of extinction, and the unstable branch spans only that
interval; the cusp lies between 1500 and 1550 K.

A negative mass fraction would make these curves wrong. Newton iterates and converged solutions
carry radicals that are slightly negative, within the solver's tolerance, and a rate linear in a
negative \([H]\) consumes the radicals it should make, which stalls the chain branching. The
continuation then finds frozen steady states that do not exist, below the ignition point, where the
mixture autoignites. chemtab evaluates the source, the temperature and the Jacobian at
\(\max(Y, 0)\), and hands each flamelet on as \(\max(Y, 0)\), renormalized.

![The lower branch at 1000 K air from the frozen mixture down, with rates at Y and at max(Y, 0), for methane and hydrogen](../images/clipping-light.svg#gh-light-mode-only)
![The lower branch at 1000 K air from the frozen mixture down, with rates at Y and at max(Y, 0), for methane and hydrogen](../images/clipping-dark.svg#gh-dark-mode-only)

The S-curve continued down from the frozen mixture at \(\chi_{st} = 10^5\) 1/s, with air at
1000 K on 101 nodes, with the source evaluated at \(Y\), as chemtab did before, and at
\(\max(Y, 0)\). For methane (left) the two agree: both turn at the ignition point, 0.0448 1/s,
and at extinction, 191 1/s. For the `h2-air` preset's fuel (right), hydrogen's chain branching
runs through H, O and OH. Evaluated at \(Y\), the branch never turns: it slides on spurious frozen
states at 1000 K, with mass fractions down to \(-2.3 \times 10^{-5}\), until the continuation
stops at 0.058 1/s after 1990 steps. Evaluated at \(\max(Y, 0)\), it turns at the ignition
point, 251 1/s, and at extinction, 9301 1/s, and burns down to \(7 \times 10^{-4}\) 1/s. Data:
`tools/docs/clipping_data.py`; figure: `tools/docs/clipping_figures.py`.

## The S-curve and tabulated chemistry

The burning branch alone cannot represent a flame that is extinguishing or reigniting, because one
\(\chi_{st}\) has two or three solutions. The flamelet/progress-variable model ([Pierce and Moin, 2004](../references.md#pierce2004); [Ihme and Pitsch, 2008](../references.md#ihme2008)) labels the flamelets by a reactive scalar instead, and so uses the unstable and extinguished
branches as well. That is why chemtab traces the whole curve. The label must be single-valued along
the S-curve for this to hold, and where it folds back it is not
([the single-valuedness limit](tables.md#the-single-valuedness-limit)). [FPV and FPI](models.md)
describes how the flamelets become a table.
