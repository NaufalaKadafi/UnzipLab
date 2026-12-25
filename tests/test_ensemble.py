import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from core import ensemble, wlc
from core.nn_energy import opening_free_energy, stack_free_energies
from core.units import kbt

T = 298.15
SHORT = "GATTACAGGCTTCGAACCATGCGCGTATATTTGCAGGCCAT"


@pytest.fixture(scope="module")
def short_model():
    return ensemble.UnzippingModel(SHORT, T)


@pytest.fixture(scope="module")
def lambda_curve():
    model = ensemble.UnzippingModel(ensemble.load_lambda_hairpin(), T)
    return model.curve(model.full_range())


def test_helix_extension_has_the_langevin_limits():
    # Freely rotating dipole of length d, y = f d / kBT: x = d y / 3 for weak force and
    # x = d (1 - 1 / y) for strong force (corrections are of order y^3 and exp(-2y)).
    d = 2.0
    weak, strong = 0.01 * kbt(T) / d, 20 * kbt(T) / d
    assert ensemble.helix_extension(weak, d, T) == pytest.approx(d * 0.01 / 3, rel=0.01**2)
    assert ensemble.helix_extension(strong, d, T) == pytest.approx(d * (1 - 1 / 20), rel=1e-12)


def test_helix_energy_matches_numerical_integration():
    d = 2.0
    for f in (1e-4, 0.5, 15.0, 40.0):
        x_df, _ = quad(lambda g: float(ensemble.helix_extension(g, d, T)), 0, f)
        expected = f * float(ensemble.helix_extension(f, d, T)) - x_df
        assert ensemble.helix_orientation_energy(f, d, T) == pytest.approx(expected, rel=1e-6)


@pytest.mark.parametrize("lam", [150.0, 230.0, 260.0])
def test_states_match_an_independent_solver(short_model, lam):
    m = short_model
    f, energy = m.states(lam)
    g0 = opening_free_energy(SHORT, T)
    for n in range(len(SHORT) + 1):
        nt = 2 * n + (4 if n == len(SHORT) else 0)
        helix = n < len(SHORT)

        def position(g, nt=nt, helix=helix):
            x = g / m.k_eff + float(wlc.ssdna_extension(g, nt, m.lp, m.db, T))
            return x + helix * float(ensemble.helix_extension(g, 2.0, T))

        ref = brentq(lambda g: position(g) - lam, 1e-9, 100.0, xtol=1e-13)
        total = g0[n] + ref**2 / (2 * m.k_eff)
        total += float(wlc.ssdna_stretching_energy(ref, nt, m.lp, m.db, T))
        total += helix * float(ensemble.helix_orientation_energy(ref, 2.0, T))
        assert f[n] == pytest.approx(ref, abs=1e-6)
        assert energy[n] == pytest.approx(total, abs=1e-5)


@pytest.mark.parametrize("lam", [200.0, 245.0, 270.0, 290.0])
def test_force_is_the_derivative_of_the_free_energy(short_model, lam):
    h = 1e-3
    slope = (short_model.average(lam + h)[2] - short_model.average(lam - h)[2]) / (2 * h)
    assert short_model.average(lam)[0] == pytest.approx(slope, rel=1e-6)


def test_uniform_sequence_converges_to_the_analytic_force():
    # For identical base pairs the two phases coexist when stretching the two released
    # nucleotides pays for the stack: 2 * integral of x df = -dG(stack).
    # That holds for a long molecule. With n open pairs the elastic response is a sum
    # over n units, so the relative correction must be below 1/n and shrink with length.
    dg = stack_free_energies("AA", T)[0]
    deviation = []
    for size in (500, 4000):
        model = ensemble.UnzippingModel("A" * size, T)
        elastic = (1, model.lp, model.db, T)
        analytic = brentq(lambda f, e=elastic: 2 * float(wlc.ssdna_x_df(f, *e)) + dg, 1, 40)
        period = 2 * float(wlc.ssdna_extension(analytic, *elastic))  # nm per base pair
        middle = analytic / model.k_eff + period * size / 2
        curve = model.curve(middle + np.arange(40) / 40 * period)  # one full period
        deviation.append(abs(curve.force.mean() / analytic - 1))
        assert deviation[-1] < 1 / curve.open_bp.mean()
    assert deviation[1] < deviation[0]


def brute_force_average(model, sequence, lam):
    """Mean force and open base pairs, computed without using core.ensemble's solver.

    Forces come from bracketing root finding. Elastic energies come from the Legendre
    identity  integral of f dlam = f lam - integral of lam df, integrated numerically.
    """
    g0 = opening_free_energy(sequence, model.t_kelvin)
    energy, force = [], []
    for n in range(len(sequence) + 1):
        closed = n < len(sequence)
        nt = 2 * n + (0 if closed else 4)

        def position(f, nt=nt, closed=closed):
            x = f / model.k_eff
            x += float(wlc.ssdna_extension(f, nt, model.lp, model.db, model.t_kelvin))
            return x + closed * float(ensemble.helix_extension(f, 2.0, model.t_kelvin))

        f = brentq(lambda f: position(f) - lam, 0.0, 100.0, xtol=1e-13)
        energy.append(g0[n] + f * lam - quad(position, 0.0, f, epsabs=1e-9)[0])
        force.append(f)
    weight = np.exp(-(np.array(energy) - min(energy)) / kbt(model.t_kelvin))
    weight /= weight.sum()
    return weight @ np.array(force), weight @ np.arange(len(weight))


# Closed (with thermal fraying of the end), half open, and fully open hairpin.
@pytest.mark.parametrize("lam", [20.0, 100.0, 245.0, 480.0])
def test_averages_match_brute_force_partition_sum(short_model, lam):
    force, open_bp, _ = short_model.average(lam)
    ref_force, ref_open = brute_force_average(short_model, SHORT, lam)
    # 1e-6 is far above the error of either calculation and far below any physical effect.
    assert force == pytest.approx(ref_force, rel=1e-6)
    assert open_bp == pytest.approx(ref_open, rel=1e-6)


def test_lambda_hairpin_sequence():
    seq = ensemble.load_lambda_hairpin()
    assert len(seq) == 6770
    assert seq.endswith("GATC")  # BamHI sticky end, ligated to the loop


def test_rips_follow_the_fixed_position_fluctuation_identity(lambda_curve):
    # Differentiating F = <f> at fixed trap position gives
    #     dF/dlam = <df/dlam at fixed n> - Var(f) / kBT.
    # The minus sign is specific to this ensemble: at fixed force the response is
    # +Var(x) / kBT, always positive, so no sawtooth. A rip is where fluctuations between
    # n states outweigh the elastic stiffness, which makes dF/dlam negative.
    model = ensemble.UnzippingModel(ensemble.load_lambda_hairpin(), T)
    steepest = int(np.argmin(np.diff(lambda_curve.force)))
    rising = int(np.argmax(np.diff(lambda_curve.force)[500:1500])) + 500
    h = 1e-3
    slopes = []
    for lam in lambda_curve.trap_position[[steepest, rising]] + 1.5:
        numeric = (model.average(lam + h)[0] - model.average(lam - h)[0]) / (2 * h)
        f, energy = model.states(lam)
        used = np.isfinite(energy)
        w = np.exp(-(energy[used] - energy.min()) / kbt(T))
        w /= w.sum()
        local = (model.states(lam + h)[0][used] - model.states(lam - h)[0][used]) / (2 * h)
        variance = w @ f[used] ** 2 - (w @ f[used]) ** 2
        assert numeric == pytest.approx(w @ local - variance / kbt(T), rel=1e-4)
        slopes.append(numeric)
    assert slopes[0] < 0 < slopes[1]


def test_mean_force_at_1_molar_salt(lambda_curve):
    # Milestone M3 criterion: 15 to 20 pN.
    assert 15.0 < lambda_curve.mean_unzipping_force() < 20.0


def test_too_large_trap_position_is_rejected(short_model):
    with pytest.raises(ValueError):
        short_model.average(5000.0)
