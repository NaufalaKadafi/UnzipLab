"""Equilibrium unzipping at a fixed trap position (not at a fixed force).

At trap-pipette distance lam and n open base pairs the force f solves

    lam = f / k_eff + x_ss(f, n) + x_d(f)

(trap and handles as one spring, released ssDNA as a WLC, helix diameter as a freely
oriented dipole). The energy of that state is

    G(n, lam) = G0(n) + f^2 / (2 k_eff) + W_ss + W_d,    W = integral of f dx,

and the measured force is the Boltzmann average of f over n, which equals dG/dlam.
Units: nm, pN, pN nm, K.
"""

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline

from core import wlc
from core.nn_energy import (
    DATA_DIR,
    load_parameters,
    opening_free_energy,
    reverse_complement,
)
from core.units import kbt, pn_per_um_to_pn_per_nm

FORCE_CAP = 60.0  # pN; states needing more force are far above equilibrium
FORCE_STEP = 0.02  # pN; spacing of the interpolation tables


def helix_extension(force, diameter, t_kelvin):
    """Mean projection of the helix diameter on the pulling axis (Langevin function)."""
    y = np.asarray(force, dtype=float) * diameter / kbt(t_kelvin)
    small = y < 1e-3
    safe = np.where(small, 1.0, y)
    return diameter * np.where(small, y / 3, 1 / np.tanh(safe) - 1 / safe)


def helix_orientation_energy(force, diameter, t_kelvin):
    """Integral of f dx for the helix diameter: f x - kBT ln(sinh y / y)."""
    y = np.asarray(force, dtype=float) * diameter / kbt(t_kelvin)
    small = y < 1e-3
    safe = np.where(small, 1.0, y)
    log_sinhc = np.where(small, y**2 / 6, safe + np.log(-np.expm1(-2 * safe) / (2 * safe)))
    return force * helix_extension(force, diameter, t_kelvin) - kbt(t_kelvin) * log_sinhc


def load_genome():
    """Complete lambda DNA sequence, GenBank J02459.1."""
    lines = (DATA_DIR / "lambda_J02459.fasta").read_text().splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def load_lambda_hairpin():
    """Stem of the 6.8 kb hairpin, read from the open end (cosR) toward the loop."""
    spec = load_parameters()["hairpin_sequence"]["value"]
    return reverse_complement(load_genome()[spec["start_1based"] - 1 : spec["end_1based"]])


@dataclass
class UnzippingCurve:
    trap_position: np.ndarray  # nm
    force: np.ndarray  # equilibrium force, pN
    open_bp: np.ndarray  # mean number of open base pairs
    n_bp: int

    def mean_unzipping_force(self, edge=0.01):
        """Force averaged over trap positions where unzipping is under way.

        The plateau is where the mean open fraction is between `edge` and 1 - `edge`.
        """
        fraction = self.open_bp / self.n_bp
        return float(self.force[(fraction > edge) & (fraction < 1 - edge)].mean())


class UnzippingModel:
    """Hairpin of given sequence and temperature, pulled by a stiff-position trap."""

    def __init__(self, sequence, t_kelvin, *, k_eff=None, nn_table=None):
        params = load_parameters()
        if k_eff is None:
            k_eff = pn_per_um_to_pn_per_nm(params["effective_stiffness"]["value"])
        self.t_kelvin = t_kelvin
        self.k_eff = k_eff
        self.n_bp = len(sequence)
        self.g0 = opening_free_energy(sequence, t_kelvin, nn_table)
        self.lp, self.db = wlc.ssdna_parameters(t_kelvin)
        self.diameter = params["helix_diameter"]["value"]

        # Two strands are released per base pair; the loop joins when all are open.
        self.nucleotides = 2.0 * np.arange(self.n_bp + 1)
        self.nucleotides[-1] += len(params["hairpin_sequence"]["value"]["loop"])

        f = np.arange(0.0, FORCE_CAP + FORCE_STEP / 2, FORCE_STEP)
        elastic = (1, self.lp, self.db, t_kelvin)
        self._f = f
        self._x_nt = CubicSpline(f, wlc.ssdna_extension(f, *elastic))
        self._w_nt = CubicSpline(f, wlc.ssdna_stretching_energy(f, *elastic))
        self._x_d = CubicSpline(f, helix_extension(f, self.diameter, t_kelvin))
        self._w_d = CubicSpline(f, helix_orientation_energy(f, self.diameter, t_kelvin))
        self._dx_nt = self._x_nt.derivative()
        self._dx_d = self._x_d.derivative()

    def _solve(self, lam, nt, helix):
        """Force and elastic energy of states with nt nucleotides; inf where f > cap.

        `helix` is 1 while a duplex remains and 0 once the hairpin is fully open.
        """
        f_grid = self._f[1:]
        # At fixed lam, the nucleotide count compatible with a force falls with force.
        nt_grid = (
            lam - f_grid / self.k_eff - helix * self._x_d(f_grid)
        ) / self._x_nt(f_grid)
        f = np.interp(nt, nt_grid[::-1], f_grid[::-1])
        capped = nt < nt_grid[-1]

        def excess(force):
            return force / self.k_eff + nt * self._x_nt(force) + helix * self._x_d(force) - lam

        for _ in range(2):
            slope = 1 / self.k_eff + nt * self._dx_nt(f) + helix * self._dx_d(f)
            f = np.clip(f - excess(f) / slope, 0.0, FORCE_CAP)
        energy = (
            f**2 / (2 * self.k_eff) + nt * self._w_nt(f) + helix * self._w_d(f)
            - f * excess(f)  # first-order correction for the remaining position error
        )  # fmt: skip
        return np.where(capped, np.inf, f), np.where(capped, np.inf, energy)

    def states(self, lam):
        """Force f(n) and total energy G(n, lam) for n = 0 ... N open base pairs."""
        f, energy = self._solve(lam, self.nucleotides[:-1], 1.0)
        f_open, e_open = self._solve(lam, self.nucleotides[-1:], 0.0)
        f = np.concatenate([f, f_open])
        energy = np.concatenate([energy, e_open]) + self.g0
        if not np.isfinite(energy).any():
            raise ValueError(f"trap position {lam} nm needs more than {FORCE_CAP} pN")
        return f, energy

    def average(self, lam):
        """Boltzmann averages at fixed trap position: (force, open bp, free energy)."""
        f, energy = self.states(lam)
        ground = energy.min()
        weight = np.exp(-(energy - ground) / kbt(self.t_kelvin))
        z = weight.sum()
        used = weight > 0
        force = (weight[used] * f[used]).sum() / z
        open_bp = (weight * np.arange(self.n_bp + 1)).sum() / z
        return force, open_bp, ground - kbt(self.t_kelvin) * np.log(z)

    def curve(self, trap_positions):
        trap_positions = np.asarray(trap_positions, dtype=float)
        out = np.array([self.average(lam)[:2] for lam in trap_positions])
        return UnzippingCurve(trap_positions, out[:, 0], out[:, 1], self.n_bp)

    def full_range(self, step=3.0, final_force=25.0):
        """Trap positions from zero until the open hairpin is held at `final_force`."""
        last = final_force / self.k_eff + self.nucleotides[-1] * float(self._x_nt(final_force))
        return np.arange(step, last, step)
