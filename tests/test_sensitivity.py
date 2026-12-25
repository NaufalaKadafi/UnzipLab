import json

import numpy as np
import pytest

from core import sensitivity, wlc
from core.ensemble import UnzippingModel, load_lambda_hairpin
from core.nn_energy import DATA_DIR
from core.units import celsius_to_kelvin, kbt, kcal_mol_to_pn_nm

T = celsius_to_kelvin(sensitivity.T_CELSIUS)


@pytest.fixture(scope="module")
def saved():
    return json.loads((DATA_DIR / "extensions.json").read_text(encoding="utf-8"))


def test_motif_fractions_counted_by_hand():
    # GATC has the steps GA, AT, TC, and TC is the same stack as GA.
    fractions = sensitivity.motif_fractions("GATC")
    assert fractions["GA/CT"] == pytest.approx(2 / 3)
    assert fractions["AT/TA"] == pytest.approx(1 / 3)
    assert sum(fractions.values()) == pytest.approx(1)


def test_shift_changes_only_one_motif():
    base = sensitivity.shifted_table("GA/CT", 0.0)
    moved = sensitivity.shifted_table("GA/CT", 0.1)
    assert moved["GA/CT"]["dH"] - base["GA/CT"]["dH"] == pytest.approx(0.1)
    assert {m: e for m, e in moved.items() if m != "GA/CT"} == {
        m: e for m, e in base.items() if m != "GA/CT"
    }


def test_tornado_agrees_with_linear_response_theory(saved):
    # Differentiating the coexistence condition 2 * integral of x df = -<dG> gives
    #     dF = -fraction * d(dG) / (2 x),   x = ssDNA extension per nucleotide at F.
    # It holds for the mean energy, so it ignores where in the sequence a motif sits.
    # The sum over motifs is a uniform shift, for which that neglect plays no role.
    lp, db = wlc.ssdna_parameters(T)
    x = float(wlc.ssdna_extension(saved["base_mean_force"], 1, lp, db, T))
    uniform = kcal_mol_to_pn_nm(saved["shift_kcal_mol"]) / (2 * x)
    total = sum(row["more_stable"] - row["less_stable"] for row in saved["tornado"]) / 2
    # Allowed error: ten rows stored to 4 decimals (10 * 5e-5 pN), plus the finite-length
    # correction, which is below 1/n of the shift for n open pairs (half the hairpin here).
    allowed = 10 * 5e-5 + uniform / (len(load_lambda_hairpin()) / 2)
    assert total == pytest.approx(uniform, abs=allowed)
    for row in saved["tornado"]:
        assert row["less_stable"] < 0 < row["more_stable"]


def test_saved_landscape_matches_the_model(saved):
    grid = saved["landscape"]
    model = UnzippingModel(load_lambda_hairpin(), T)
    middle = len(grid["trap_position"]) // 2
    energy = model.states(grid["trap_position"][middle])[1]
    expected = (energy - energy.min()) / kbt(T)
    window = expected[grid["open_bp"][0] : grid["open_bp"][-1] + 1]
    column = np.array(grid["energy_kbt"])[:, middle]
    np.testing.assert_allclose(column, np.minimum(window, grid["max_kbt"]), atol=0.0501)
