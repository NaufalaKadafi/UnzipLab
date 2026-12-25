import numpy as np
import pytest
from scipy import constants

from core import units


def test_kbt_at_298_k():
    # Textbook value quoted in CLAUDE.md: about 4.11 pN nm.
    assert units.kbt(298.0) == pytest.approx(4.11, abs=0.01)


def test_kcal_per_mol_in_pn_nm():
    # Textbook value quoted in CLAUDE.md: about 6.95 pN nm.
    assert units.kcal_mol_to_pn_nm(1.0) == pytest.approx(6.95, abs=0.01)


def test_constants_match_scipy():
    assert units.BOLTZMANN_J_PER_K == pytest.approx(constants.k, rel=1e-12)
    assert units.AVOGADRO_PER_MOL == pytest.approx(constants.N_A, rel=1e-12)
    assert units.JOULE_PER_CAL == pytest.approx(constants.calorie, rel=1e-12)
    assert units.ZERO_CELSIUS_K == constants.zero_Celsius


def test_gas_constant_recovered():
    # kB per molecule must equal R = 1.987 cal/mol/K per mole.
    # This ties the thermal and the molar conversion together.
    assert units.KB_PN_NM_PER_K == pytest.approx(
        units.cal_mol_k_to_pn_nm_k(constants.R / constants.calorie), rel=1e-9
    )


def test_enthalpy_and_entropy_units_are_consistent():
    # dG = dH - T dS, worked by hand for -8.0 kcal/mol, -20.0 cal/mol/K, 300 K:
    # -8.0 + 300 * 0.020 = -2.0 kcal/mol
    dg = units.kcal_mol_to_pn_nm(-8.0) - 300.0 * units.cal_mol_k_to_pn_nm_k(-20.0)
    assert units.pn_nm_to_kcal_mol(dg) == pytest.approx(-2.0, rel=1e-12)


def test_temperature():
    assert units.celsius_to_kelvin(25.0) == pytest.approx(298.15)
    assert units.kelvin_to_celsius(units.celsius_to_kelvin(7.0)) == pytest.approx(7.0)


def test_energy_round_trip_on_arrays():
    e = np.array([-2.5, 0.0, 1.3])
    np.testing.assert_allclose(units.pn_nm_to_kcal_mol(units.kcal_mol_to_pn_nm(e)), e)


def test_trap_stiffness():
    assert units.pn_per_um_to_pn_per_nm(60.0) == pytest.approx(0.060)
