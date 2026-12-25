"""Elasticity of single-stranded DNA: inextensible worm-like chain (WLC).

Force-extension relation (Marko-Siggia interpolation, Eq. 6 of Rissone et al. 2025),
with z = x / (n * d_b) the relative extension of n nucleotides:

    f = kBT / l_p * [ 1 / (4 (1 - z)^2) - 1/4 + z ]

Lengths in nm, forces in pN, energies in pN nm, temperatures in K.
"""

import json
from functools import lru_cache
from pathlib import Path

import numpy as np

from core.units import celsius_to_kelvin, kbt

PARAMS_PATH = Path(__file__).resolve().parent.parent / "data" / "params.json"


def wlc_force(z, persistence_length, t_kelvin):
    """Force at relative extension z, for 0 <= z < 1."""
    z = np.asarray(z, dtype=float)
    if np.any((z < 0) | (z >= 1)):
        raise ValueError("relative extension must satisfy 0 <= z < 1")
    return kbt(t_kelvin) / persistence_length * (0.25 / (1 - z) ** 2 - 0.25 + z)


def wlc_relative_extension(force, persistence_length, t_kelvin):
    """Relative extension z at a given force >= 0 (inverse of wlc_force).

    With u = 1 - z and F = f l_p / kBT the relation becomes the cubic
    4 u^3 + (4F - 3) u^2 - 1 = 0, which has exactly one positive root.
    Newton's method started above that root decreases monotonically to it.
    """
    force = np.asarray(force, dtype=float)
    if np.any(force < 0):
        raise ValueError("force must be non-negative")
    a = 4 * force * persistence_length / kbt(t_kelvin) - 3
    u = 1 / np.sqrt(np.maximum(a, 1.0))
    for _ in range(50):
        step = (4 * u**3 + a * u**2 - 1) / (12 * u**2 + 2 * a * u)
        u = u - step
        if np.all(np.abs(step) <= 1e-14 * u):
            break
    else:
        raise RuntimeError("WLC inversion did not converge")
    return 1 - u


def ssdna_extension(force, n_nt, persistence_length, interphosphate, t_kelvin):
    """Extension (nm) of n_nt nucleotides at a given force."""
    z = wlc_relative_extension(force, persistence_length, t_kelvin)
    return n_nt * interphosphate * z


def ssdna_stretching_energy(force, n_nt, persistence_length, interphosphate, t_kelvin):
    """Work to stretch the chain from zero to `force`: integral of f dx (pN nm)."""
    z = wlc_relative_extension(force, persistence_length, t_kelvin)
    per_contour = (
        kbt(t_kelvin) / persistence_length * (0.25 / (1 - z) - 0.25 - 0.25 * z + 0.5 * z**2)
    )
    return n_nt * interphosphate * per_contour


def ssdna_x_df(force, n_nt, persistence_length, interphosphate, t_kelvin):
    """Integral of x df from zero to `force` (pN nm), equal to f x minus the work."""
    args = (n_nt, persistence_length, interphosphate, t_kelvin)
    return force * ssdna_extension(force, *args) - ssdna_stretching_energy(force, *args)


@lru_cache(maxsize=1)
def _fitted_ssdna_table():
    with open(PARAMS_PATH, encoding="utf-8") as fh:
        table = json.load(fh)["parameters"]["ssdna_vs_temperature"]["value"]
    t = celsius_to_kelvin(np.array(table["T_celsius"], dtype=float))
    slope, intercept = np.polyfit(t, table["persistence_length"], 1)
    return slope, intercept, float(np.mean(table["interphosphate_distance"]))


def ssdna_parameters(t_kelvin):
    """Persistence length and interphosphate distance (nm) at a temperature.

    Persistence length: unweighted straight-line fit to the measured table.
    Interphosphate distance: constant mean, because the fitted slope of the
    table is zero within its uncertainty (see the note in params.json).
    """
    slope, intercept, interphosphate = _fitted_ssdna_table()
    return slope * t_kelvin + intercept, interphosphate
