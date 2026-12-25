"""Extensions beyond the reproduced model, written to data/extensions.json.

1. Sensitivity: shift each nearest-neighbor energy by 0.1 kcal/mol, one at a time.
2. Energy landscape G(n, lam) around the largest rip, to show where rips come from.
3. Same hairpin with two published sets of base-pair energies.

Run from the repository root:  python -m core.sensitivity
"""

import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from core.ensemble import UnzippingModel, load_lambda_hairpin
from core.nn_energy import DATA_DIR, load_parameters, motif_key
from core.units import celsius_to_kelvin, kbt, pn_per_um_to_pn_per_nm
from core.validate import TRAP_STEP_NM, measured_table

T_CELSIUS = 25
SHIFT_KCAL_MOL = 0.1
LANDSCAPE_HALF_WIDTH_NM = 60
LANDSCAPE_MAX_KBT = 15.0  # states above this have weight below exp(-15), about 3e-7


def shifted_table(motif, shift, base=None):
    """Copy of the energy table with one motif made less stable by `shift` kcal/mol."""
    base = base or load_parameters()["nn_santalucia2004"]["value"]
    table = {key: dict(entry) for key, entry in base.items()}
    table[motif]["dH"] += shift  # dG = dH - T dS, so dG moves by the same amount
    return table


def motif_fractions(sequence):
    """Share of the stacks in the sequence that belong to each motif."""
    table = load_parameters()["nn_santalucia2004"]["value"]
    keys = [motif_key(sequence[i : i + 2], table) for i in range(len(sequence) - 1)]
    return {motif: keys.count(motif) / len(keys) for motif in table}


def run(job):
    """Unzipping curve at T_CELSIUS for one variation of the inputs."""
    kind, value = job
    options = {}
    if kind == "shift":
        options["nn_table"] = shifted_table(*value)
    elif kind == "measured":
        options["nn_table"] = measured_table(T_CELSIUS)
    elif kind == "stiffness":
        options["k_eff"] = pn_per_um_to_pn_per_nm(value)
    model = UnzippingModel(load_lambda_hairpin(), celsius_to_kelvin(T_CELSIUS), **options)
    return model.curve(model.full_range(TRAP_STEP_NM))


def landscape(model, centre):
    """Free energy above the ground state (kBT) on a grid of n and trap position."""
    positions = np.arange(centre - LANDSCAPE_HALF_WIDTH_NM, centre + LANDSCAPE_HALF_WIDTH_NM + 1)
    energy = np.array([model.states(lam)[1] for lam in positions])
    energy = (energy - energy.min(axis=1, keepdims=True)) / kbt(model.t_kelvin)
    reachable = np.flatnonzero((energy < LANDSCAPE_MAX_KBT).any(axis=0))
    low, high = reachable[0], reachable[-1]
    window = np.minimum(energy[:, low : high + 1], LANDSCAPE_MAX_KBT)
    return positions, np.arange(low, high + 1), window


def main():
    params = load_parameters()
    motifs = list(params["nn_santalucia2004"]["value"])
    k, dk = (params["effective_stiffness"][name] for name in ("value", "uncertainty"))
    jobs = [("base", None), ("measured", None), ("stiffness", k - dk), ("stiffness", k + dk)]
    jobs += [("shift", (m, s)) for m in motifs for s in (-SHIFT_KCAL_MOL, SHIFT_KCAL_MOL)]
    with ProcessPoolExecutor(max(1, (os.cpu_count() or 2) - 2)) as pool:
        curves = dict(zip(jobs, pool.map(run, jobs)))
    base = curves["base", None]
    mean = {job: curve.mean_unzipping_force() for job, curve in curves.items()}

    sequence = load_lambda_hairpin()
    fractions = motif_fractions(sequence)
    tornado = [
        {
            "motif": m,
            "fraction": round(fractions[m], 4),
            "more_stable": round(mean["shift", (m, -SHIFT_KCAL_MOL)] - mean["base", None], 4),
            "less_stable": round(mean["shift", (m, SHIFT_KCAL_MOL)] - mean["base", None], 4),
        }
        for m in motifs
    ]
    tornado.sort(key=lambda row: row["more_stable"] - row["less_stable"], reverse=True)

    steepest = int(np.argmin(np.diff(base.force)))
    centre = float(np.round(base.trap_position[steepest] + TRAP_STEP_NM / 2))
    model = UnzippingModel(sequence, celsius_to_kelvin(T_CELSIUS))
    positions, open_bp, energy = landscape(model, centre)

    out = {
        "t_celsius": T_CELSIUS,
        "trap_step_nm": TRAP_STEP_NM,
        "shift_kcal_mol": SHIFT_KCAL_MOL,
        "base_mean_force": round(mean["base", None], 4),
        "tornado": tornado,
        "stiffness": [
            {"k_eff_pn_per_um": value, "mean_force": round(mean["stiffness", value], 4)}
            for value in (k - dk, k + dk)
        ],
        "measured": {
            "mean_force": round(mean["measured", None], 4),
            "force": np.round(curves["measured", None].force, 3).tolist(),
        },
        "landscape": {
            "trap_position": positions.tolist(),
            "open_bp": open_bp.tolist(),
            "max_kbt": LANDSCAPE_MAX_KBT,
            "energy_kbt": np.round(energy.T, 1).tolist(),  # rows: open_bp
            "force": [round(model.average(lam)[0], 3) for lam in positions],
        },
    }
    (DATA_DIR / "extensions.json").write_text(
        json.dumps(out, separators=(",", ":")), encoding="utf-8", newline="\n"
    )
    for row in tornado:
        print(row)
    print("stiffness", out["stiffness"], "base", out["base_mean_force"])
    print("measured energies", out["measured"]["mean_force"])
    print("landscape", centre, energy.T.shape, open_bp[0], open_bp[-1])


if __name__ == "__main__":
    main()
