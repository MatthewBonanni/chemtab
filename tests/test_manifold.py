import cantera as ct
import numpy as np
import pytest

from chemtab.library import from_s_curve
from chemtab.manifold import state_fields
from chemtab.mechanism import Stream
from chemtab.sources.zspace import ZSpaceProblem, s_curve

P = 101325.0


def burnt_h2_air() -> tuple[ct.Solution, float, np.ndarray]:
    gas = ct.Solution("h2o2.yaml")
    gas.TPX = 300.0, P, "H2:2, O2:1, N2:3.76"
    gas.equilibrate("HP")
    return gas, float(gas.T), gas.Y.copy()


def test_a_gamma_closed_form_matches_finite_difference():
    """A_GAMMA from the NASA-7 derivative of cp equals d(cp/cv)/dT at fixed composition, on both sides of
    the polynomials' midpoint temperature (1000 K)."""
    gas, _, Y = burnt_h2_air()
    for T in (700.0, 2300.0):
        f = state_fields(gas, np.array([T]), Y[None], P, {"H2O": 1.0}, [])
        dT = 1e-3
        gammas = []
        for t in (T + dT, T - dT):
            gas.TPY = t, P, Y
            gammas.append(gas.cp_mass / gas.cv_mass)
        assert f["A_GAMMA"][0] == pytest.approx((gammas[0] - gammas[1]) / (2 * dT), rel=1e-6)


def test_saghafian_temperature_from_energy():
    """Mallard's closed form T(e) from T0, E0, R, GAMMA0, A_GAMMA recovers the temperature of the same
    composition 150 K away, to the linearized gamma's third-order error; it fails if E0 is not the internal
    energy on Cantera's reference or R is not cp - cv."""
    gas, T0, Y = burnt_h2_air()
    f = {k: v[0] for k, v in state_fields(gas, np.array([T0]), Y[None], P, {"H2O": 1.0}, []).items()}
    for dT in (-150.0, 150.0):
        gas.TDY = T0 + dT, f["RHO0"], Y
        e = gas.int_energy_mass
        a = f["A_GAMMA"]
        T = T0 + (f["GAMMA0"] - 1) / a * (np.exp(a * (e - f["E0"]) / f["R"]) - 1)
        assert T == pytest.approx(T0 + dT, abs=0.5)


def test_activation_temperature_of_one_arrhenius_step():
    """For C = Y_OH made by one irreversible step H2 + O2 => 2 OH with rate A exp(-Ea/(R T)), T_A = Ea/R."""
    gas = ct.Solution(
        yaml="""
phases:
- name: gas
  thermo: ideal-gas
  elements: [H, O, N]
  species: [{h2o2.yaml/species: [H2, O2, OH, N2]}]
  kinetics: gas
  transport: mixture-averaged
  reactions: all
reactions:
- equation: H2 + O2 => 2 OH
  rate-constant: {A: 1.0e+10, b: 0.0, Ea: 30000.0 cal/mol}
"""
    )
    gas.TPX = 1500.0, P, "H2:0.2, O2:0.2, OH:0.01, N2:0.59"
    f = state_fields(gas, np.array([1500.0]), gas.Y[None].copy(), P, {"OH": 1.0}, ["OH"])
    assert f["T_A"][0] == pytest.approx(30000.0 * 4184.0 / ct.gas_constant, rel=1e-6)
    assert f["OMEGA_C"][0] > 0


def test_library_mass_fractions_are_never_negative():
    fuel, air = Stream({"H2": 0.5, "N2": 0.5}, 300.0), Stream({"O2": 0.21, "N2": 0.79}, 300.0)
    problem = ZSpaceProblem(ct.Solution("h2o2.yaml"), fuel, air, P, 31)
    library = from_s_curve(s_curve(problem), "h2o2.yaml")
    assert min(float(f.Y.min()) for f in library.flamelets) >= 0.0
