# chemtab

chemtab computes the thermochemical states behind tabulated-chemistry combustion models. It
solves the steady flamelet equations directly in mixture-fraction space with any
[Cantera](https://cantera.org) mechanism, and traces the whole S-curve, from near-equilibrium
through the extinction turning point and down the unstable branch, in one pass of pseudo-arc-length
continuation with the same settings for every fuel.

![Peak temperature against the stoichiometric scalar dissipation rate for hydrogen and methane flames](images/s-curves-light.svg#gh-light-mode-only)
![Peak temperature against the stoichiometric scalar dissipation rate for hydrogen and methane flames](images/s-curves-dark.svg#gh-dark-mode-only)

The S-curves of a diluted hydrogen flame and a methane flame with FFCM-2: chemtab's flamelets
(lines; dashed on the unstable branch) against Cantera's counterflow flames (circles). See
[Validation](validation.md).

- [Getting started](getting-started.md): install chemtab and trace a first S-curve.
- [User guide](guide/mechanisms.md): mechanisms, streams, the flamelet solver and its options.
- [Theory](theory/flamelets.md): the flamelet equations, the scalar dissipation rate profile and
  the continuation.
- [Validation](validation.md): extinction and both branches against Cantera's counterflow flames,
  and grid convergence.
- [API reference](api.md): every public class and function.
