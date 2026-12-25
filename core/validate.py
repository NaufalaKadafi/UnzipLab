"""Build data/grid.json, docs/VALIDASI.md and the benchmark table in README.md.

Run from the repository root:  python -m core.validate
Exits with an error if any benchmark differs from the paper by more than 15%.
"""

import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from scipy.optimize import brentq

from core.ensemble import FORCE_CAP, UnzippingModel, load_lambda_hairpin
from core.nn_energy import DATA_DIR, load_parameters, stack_free_energies
from core.units import CAL_PER_KCAL, celsius_to_kelvin, pn_nm_to_kcal_mol
from core.wlc import ssdna_parameters, ssdna_x_df

ROOT = Path(__file__).resolve().parent.parent
TEMPERATURES_C = range(7, 43)
TRAP_STEP_NM = 3.0  # same step as Rissone et al. 2025
LIMIT_PERCENT = 15.0  # stop-and-report rule of this project
MARK_START, MARK_END = "<!-- benchmark:start -->", "<!-- benchmark:end -->"


def measured_table(t_celsius):
    """Energies measured in 2025 at one tabulated temperature, as a dH/dS table."""
    data = load_parameters()["nn_measured2025"]["value"]
    i = data["T_celsius"].index(t_celsius)
    return {motif: {"dH": dg[i], "dS": 0.0} for motif, dg in data["dG"].items()}


def run(job):
    t_celsius, energies = job
    table = measured_table(t_celsius) if energies == "measured" else None
    model = UnzippingModel(load_lambda_hairpin(), celsius_to_kelvin(t_celsius), nn_table=table)
    return model.curve(model.full_range(TRAP_STEP_NM))


def fit_slope(temperatures, forces):
    """Straight-line slope and its standard error (pN/K)."""
    coef, cov = np.polyfit(temperatures, forces, 1, cov=True)
    return float(coef[0]), float(np.sqrt(cov[0, 0]))


def coexistence_energy(force, elasticity, t_kelvin):
    """Mean stack energy (kcal/mol, positive) that makes a long hairpin unzip at `force`.

    Closed and open phases balance when 2 * integral of x df equals the stack energy.
    """
    return pn_nm_to_kcal_mol(2 * float(ssdna_x_df(force, 1, *elasticity, t_kelvin)))


def coexistence_force(energy, elasticity, t_kelvin):
    """Inverse of coexistence_energy (pN)."""
    return brentq(lambda f: coexistence_energy(f, elasticity, t_kelvin) - energy, 0.1, FORCE_CAP)


def slope_diagnosis():
    """Which ingredient sets the temperature slope, from the coexistence condition."""
    params = load_parameters()
    ss = params["ssdna_vs_temperature"]["value"]
    t_c = ss["T_celsius"]
    t_k = [celsius_to_kelvin(t) for t in t_c]
    fitted = [ssdna_parameters(t) for t in t_k]
    raw = list(zip(ss["persistence_length"], ss["interphosphate_distance"]))
    sequence = load_lambda_hairpin()

    def mean_energy(t_kelvin, table=None):
        return -pn_nm_to_kcal_mol(stack_free_energies(sequence, t_kelvin, table).mean())

    santalucia = [mean_energy(t) for t in t_k]
    measured = [mean_energy(t, measured_table(c)) for t, c in zip(t_k, t_c)]
    needed = [coexistence_energy(f, e, t) for f, e, t in zip(ss["mean_force"], fitted, t_k)]
    entropy_table = params["nn_measured2025"]["value"]["dS"]
    tabulated_entropy = [
        mean_energy(1.0, {m: {"dH": v[i], "dS": 0.0} for m, v in entropy_table.items()})
        for i in range(len(t_c))
    ]

    def force_slope(elasticity):
        forces = [coexistence_force(*args) for args in zip(santalucia, elasticity, t_k)]
        return fit_slope(t_k, forces)[0]

    return {
        "slope_fitted_elasticity": force_slope(fitted),
        "slope_raw_elasticity": force_slope(raw),
        # Entropy per base pair in cal/mol/K, from S = -dG/dT.
        "entropy_santalucia": -CAL_PER_KCAL * fit_slope(t_k, santalucia)[0],
        "entropy_measured_dg": -CAL_PER_KCAL * fit_slope(t_k, measured)[0],
        "entropy_needed": -CAL_PER_KCAL * fit_slope(t_k, needed)[0],
        "entropy_measured_ds": float(np.mean(tabulated_entropy)),
    }


def benchmark_rows(mean_force):
    """Rows (key, label, kind, paper, model, difference in percent)."""
    bench = json.loads((DATA_DIR / "params.json").read_text(encoding="utf-8"))["benchmarks"]
    slope, _ = fit_slope(list(mean_force), list(mean_force.values()))
    entries = [
        ("mean_force_7C", "Mean unzipping force, 7 °C (pN)", "prediction", mean_force[7]),
        ("mean_force_25C", "Mean unzipping force, 25 °C (pN)", "prediction", mean_force[25]),
        ("mean_force_42C", "Mean unzipping force, 42 °C (pN)", "prediction", mean_force[42]),
        ("mean_force_slope", "Slope with temperature (pN/K)", "prediction", slope),
        ("persistence_length_280K", "ssDNA persistence length, 280 K (nm)", "input",
         ssdna_parameters(celsius_to_kelvin(7))[0]),
        ("persistence_length_315K", "ssDNA persistence length, 315 K (nm)", "input",
         ssdna_parameters(celsius_to_kelvin(42))[0]),
    ]  # fmt: skip
    rows = []
    for key, label, kind, ours in entries:
        paper = bench[key]["value"]
        rows.append((key, label, kind, paper, float(ours), 100 * (ours / paper - 1)))
    return rows


def markdown_table(rows):
    lines = ["| Quantity | Kind | Paper | Our model | Difference |", "|---|---|---|---|---|"]
    for key, label, kind, paper, ours, diff in rows:
        digits = 3 if "slope" in key else 2
        lines.append(f"| {label} | {kind} | {paper:.{digits}f} | {ours:.{digits}f} | {diff:+.1f}% |")
    return "\n".join(lines)


def main():
    tabulated = load_parameters()["ssdna_vs_temperature"]["value"]["T_celsius"]
    jobs = [(t, "santalucia") for t in TEMPERATURES_C] + [(t, "measured") for t in tabulated]
    with ProcessPoolExecutor(max(1, (os.cpu_count() or 2) - 2)) as pool:
        curves = dict(zip(jobs, pool.map(run, jobs)))
    mean = {t: curves[t, "santalucia"].mean_unzipping_force() for t in TEMPERATURES_C}
    mean_measured = {t: curves[t, "measured"].mean_unzipping_force() for t in tabulated}

    rows = benchmark_rows(mean)
    table = markdown_table(rows)
    slope, _ = fit_slope(list(mean), list(mean.values()))
    why = slope_diagnosis()
    slope_m, error_m = fit_slope(tabulated, list(mean_measured.values()))

    grid = {
        "trap_step_nm": TRAP_STEP_NM,
        "n_bp": len(load_lambda_hairpin()),
        "benchmarks": [
            dict(zip(("key", "label", "kind", "paper", "model", "difference_percent"), row))
            for row in rows
        ],
        "curves": [
            {
                "t_celsius": t,
                "mean_force": round(mean[t], 4),
                "force": np.round(curves[t, "santalucia"].force, 3).tolist(),
                "open_bp": np.round(curves[t, "santalucia"].open_bp, 1).tolist(),
            }
            for t in TEMPERATURES_C
        ],
    }
    (DATA_DIR / "grid.json").write_text(
        json.dumps(grid, separators=(",", ":")), encoding="utf-8", newline="\n"
    )

    report = f"""# Validation

Generated by `python -m core.validate`. Do not edit by hand.

{table}

Rows marked *input* use the paper's own ssDNA measurements, so their agreement is not a
prediction. Rows marked *prediction* use melting-experiment energies (SantaLucia 2004) that
were never fitted to unzipping data. No parameter was tuned to match.

Our slope is a straight-line fit to 36 temperatures. The paper reports -0.165(3) pN/K.

The hairpin differs from the paper's: we use the 6770 bp lambda DNA construct of Huguet et al.
(2010), because we could not find the 3593 bp sequence in print. The comparison therefore covers the
force level and its temperature trend, not individual rips.

## Why is our slope steeper?

A long hairpin unzips at the force where stretching the released ssDNA pays for the broken
stack: 2 ∫ x df = -ΔG. This condition separates the possible causes.

**Not the ssDNA elasticity.** Using the paper's elasticity table point by point instead of our
smooth fit changes the slope only from {why["slope_fitted_elasticity"]:.3f} to {why["slope_raw_elasticity"]:.3f} pN/K.

**The base-pair entropy.** Because ΔS = d(-ΔG)/dT, the entropy sets how fast the force falls.
Mean loss of entropy per base pair (table values are averaged over our sequence):

| Source | cal/mol/K |
|---|---|
| SantaLucia 2004, used in our model | {why["entropy_santalucia"]:.1f} |
| Needed to reproduce the paper's measured forces | {why["entropy_needed"]:.1f} |
| Paper's entropy table (mean over temperatures) | {why["entropy_measured_ds"]:.1f} |
| Implied by the temperature trend of the paper's ΔG table | {why["entropy_measured_dg"]:.1f} |

SantaLucia 2004 assumes ΔH and ΔS that do not change with temperature and were obtained from
melting, at higher temperatures than these experiments. The paper finds a nonzero heat capacity
change, which makes the entropy loss smaller at low temperature. That is in the direction of
the difference we see. We did not include it, so this explanation is not proven here.

## Consistency check with the paper's own energies

Same model and hairpin, with the base-pair energies the authors extracted from their
unzipping curves (preprint v1, Extended Data Table 3):

| Energies | 7 °C (pN) | 25 °C (pN) | 42 °C (pN) | Slope (pN/K) |
|---|---|---|---|---|
| Paper, measured force | 19.72 | 16.75 | 14.06 | -0.165 |
| Our model, SantaLucia 2004 | {mean[7]:.2f} | {mean[25]:.2f} | {mean[42]:.2f} | {slope:.3f} |
| Our model, energies measured in 2025 | {mean_measured[7]:.2f} | {mean_measured[25]:.2f} | {mean_measured[42]:.2f} | {slope_m:.3f} ± {error_m:.3f} |

The force at 25 °C agrees closely, but the slope does not. The cause is visible in the entropy table
above: the preprint's ΔG values fall with temperature more slowly than its own ΔS values
imply. We report this as an open discrepancy. We read these tables in the preprint and could not
compare them with the published supplement.
"""
    (ROOT / "docs" / "VALIDASI.md").write_text(report, encoding="utf-8", newline="\n")

    readme_path = ROOT / "README.md"
    readme = readme_path.read_text(encoding="utf-8")
    head, rest = readme.split(MARK_START)
    tail = rest.split(MARK_END)[1]
    readme_path.write_text(
        f"{head}{MARK_START}\n{table}\n{MARK_END}{tail}", encoding="utf-8", newline="\n"
    )

    sys.stdout.reconfigure(encoding="utf-8")  # Windows consoles default to cp1252
    print(report)
    failed = [row[1] for row in rows if abs(row[5]) > LIMIT_PERCENT]
    if failed:
        sys.exit(f"More than {LIMIT_PERCENT}% from the paper: {failed}")


if __name__ == "__main__":
    main()
