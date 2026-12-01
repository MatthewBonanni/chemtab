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

stays nonsingular at a simple turning point. It is factored with SuperLU. The new tangent solves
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

chemtab continues the unstable branch to `chi_start`. If it reaches an ignition point on the way,
the continuation passes it and follows the extinguished branch to high \(\chi_{st}\). If it does not,
the ignition point lies below `chi_start`, and the extinguished branch is computed directly: the
mixing solution, \(Y_k\) linear in \(Z\), is converged at `chi_start` and continued in
\(\chi_{st}\). Either way the extinguished branch reaches past extinction, so all three branches
cover the same range of \(\chi_{st}\).

Which of the two it is depends on the case. For the [validation](../validation.md) cases, with
streams at 300 K, the unstable branch reaches 0.01 1/s without an ignition point (its peak
temperature there is still about 900 K for hydrogen and 1150 K for methane), so the ignition point
lies below 0.01 1/s. The extinguished branch is then frozen, not merely weakly reacting: the
chemistry of hydrogen and methane at 300 K is too slow to change any temperature by more than
10<sup>-6</sup> K over the residence times of 0.01 1/s and above. With preheated streams, an
ignition point can move into the range, and the extinguished branch becomes weakly reacting,
reached through that point.

## The S-curve and tabulated chemistry

The burning branch alone cannot represent a flame that is extinguishing or reigniting, because one
\(\chi_{st}\) has two or three solutions. The flamelet/progress-variable model ([Pierce and Moin, 2004](../references.md#pierce2004); [Ihme and Pitsch, 2008](../references.md#ihme2008)) labels the flamelets by a reactive scalar instead, which is single-valued along the whole
S-curve, and so uses the unstable and extinguished branches as well. That is why chemtab traces the
whole curve.
