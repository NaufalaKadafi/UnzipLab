import numpy as np
import pytest
from scipy.integrate import quad

from core import wlc
from core.units import kbt

T = 298.15
LP = 0.77
DB = 0.65


def test_worked_by_hand_at_half_extension():
    # z = 0.5: 1/(4*0.25) - 0.25 + 0.5 = 1.25, so f = 1.25 kBT / lp.
    f = 1.25 * kbt(T) / LP
    assert wlc.wlc_force(0.5, LP, T) == pytest.approx(f, rel=1e-12)
    assert wlc.wlc_relative_extension(f, LP, T) == pytest.approx(0.5, rel=1e-12)


def test_small_force_is_linear():
    # Entropic spring limit: z = (2/3) f lp / kBT.
    f = np.array([1e-4, 2e-4, 4e-4])
    z = wlc.wlc_relative_extension(f, LP, T)
    np.testing.assert_allclose(z, 2 / 3 * f * LP / kbt(T), rtol=1e-3)


def test_large_force_approaches_contour_length():
    # Inextensible limit: 1 - z = 1/2 sqrt(kBT / (f lp)), always below the contour length.
    f = np.array([1e4, 1e5, 1e6, 1e7])
    x = wlc.ssdna_extension(f, 100, LP, DB, T)
    contour = 100 * DB
    assert np.all(x < contour)
    assert x[-1] == pytest.approx(contour, rel=1e-3)
    np.testing.assert_allclose(1 - x / contour, 0.5 * np.sqrt(kbt(T) / (f * LP)), rtol=1e-3)


@pytest.mark.parametrize("t_kelvin, lp", [(280.15, 0.69), (298.15, 0.77), (315.15, 0.88)])
def test_inversion_round_trip(t_kelvin, lp):
    f = np.concatenate([[0.0], np.logspace(-3, 3, 200)])
    z = wlc.wlc_relative_extension(f, lp, t_kelvin)
    np.testing.assert_allclose(wlc.wlc_force(z, lp, t_kelvin), f, rtol=1e-9, atol=1e-12)
    assert z[0] == 0
    assert np.all(np.diff(z) > 0)


def test_extension_is_proportional_to_number_of_nucleotides():
    one = wlc.ssdna_extension(15.0, 1, LP, DB, T)
    n = np.array([0, 1, 2, 5000])
    np.testing.assert_allclose(wlc.ssdna_extension(15.0, n, LP, DB, T), n * one)


@pytest.mark.parametrize("force", [0.5, 5.0, 17.0, 30.0])
def test_energies_match_numerical_integration(force):
    args = (10, LP, DB, T)
    x_df, _ = quad(lambda f: float(wlc.ssdna_extension(f, *args)), 0, force, epsabs=1e-10)
    assert wlc.ssdna_x_df(force, *args) == pytest.approx(x_df, rel=1e-8)

    x_max = float(wlc.ssdna_extension(force, *args))
    contour = 10 * DB
    f_dx, _ = quad(lambda x: float(wlc.wlc_force(x / contour, LP, T)), 0, x_max, epsabs=1e-10)
    assert wlc.ssdna_stretching_energy(force, *args) == pytest.approx(f_dx, rel=1e-8)


def test_invalid_input_is_rejected():
    with pytest.raises(ValueError):
        wlc.wlc_force(1.0, LP, T)
    with pytest.raises(ValueError):
        wlc.wlc_relative_extension(-1.0, LP, T)


def test_fitted_parameters_stay_within_paper_uncertainty():
    # Rissone et al. 2025: 0.74(7) nm at 280 K, 0.88(4) nm at 315 K, slope 6(1)e-3 nm/K.
    cold, _ = wlc.ssdna_parameters(280.15)
    warm, _ = wlc.ssdna_parameters(315.15)
    assert cold == pytest.approx(0.74, abs=0.07)
    assert warm == pytest.approx(0.88, abs=0.04)
    assert (warm - cold) / 35 == pytest.approx(6e-3, abs=1e-3)
