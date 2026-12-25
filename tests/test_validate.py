import json

import numpy as np
import pytest

from core import validate
from core.nn_energy import DATA_DIR, load_parameters, stack_free_energies
from core.units import pn_nm_to_kcal_mol


@pytest.fixture(scope="module")
def grid():
    return json.loads((DATA_DIR / "grid.json").read_text(encoding="utf-8"))


def test_slope_fit_recovers_the_papers_slope_from_its_own_table():
    # Mean forces printed in Extended Data Table 1; the paper quotes -0.165(3) pN/K.
    table = load_parameters()["ssdna_vs_temperature"]["value"]
    slope, error = validate.fit_slope(table["T_celsius"], table["mean_force"])
    assert slope == pytest.approx(-0.165, abs=0.003)
    assert error == pytest.approx(0.003, abs=0.0005)


def test_measured_energies_are_used_as_printed():
    # Preprint, Extended Data Table 3, 298 K: AC/TG -1.43 and TA/AT -1.00 kcal/mol.
    dg = stack_free_energies("ACTA", 298.15, validate.measured_table(25))
    np.testing.assert_allclose(pn_nm_to_kcal_mol(dg), [-1.43, -1.41, -1.00])


def test_coexistence_force_agrees_with_the_full_model(grid):
    # The diagnosis replaces the sequence by its mean energy. It must give the same
    # slope as the full ensemble, otherwise its conclusions would not apply to it.
    full = next(b for b in grid["benchmarks"] if b["key"] == "mean_force_slope")["model"]
    short_cut = validate.slope_diagnosis()["slope_fitted_elasticity"]
    assert short_cut == pytest.approx(full, abs=0.003)  # the paper's own error bar


@pytest.mark.parametrize("t_celsius", [7, 25, 42])
def test_grid_is_up_to_date_with_the_code(grid, t_celsius):
    fresh = validate.run((t_celsius, "santalucia"))
    saved = next(c for c in grid["curves"] if c["t_celsius"] == t_celsius)
    bench = next(b for b in grid["benchmarks"] if b["key"] == f"mean_force_{t_celsius}C")
    assert saved["mean_force"] == pytest.approx(fresh.mean_unzipping_force(), abs=0.0000501)
    assert bench["model"] == pytest.approx(fresh.mean_unzipping_force(), rel=1e-9)
    # The file stores three decimals for force and one for open base pairs.
    np.testing.assert_allclose(saved["force"], fresh.force, atol=0.0005001)
    np.testing.assert_allclose(saved["open_bp"], fresh.open_bp, atol=0.05001)


def test_grid_covers_7_to_42_celsius(grid):
    assert [c["t_celsius"] for c in grid["curves"]] == list(range(7, 43))


def test_benchmarks_are_within_the_project_limit(grid):
    # 15% is the stop-and-report rule in CLAUDE.md.
    for row in grid["benchmarks"]:
        assert row["difference_percent"] == pytest.approx(
            100 * (row["model"] / row["paper"] - 1)
        )
        assert abs(row["difference_percent"]) < 15.0, row["label"]
