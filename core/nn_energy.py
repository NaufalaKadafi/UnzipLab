"""Nearest-neighbor energy of a DNA hairpin: free energy needed to open n base pairs.

The stem is given as the 5'->3' sequence of one strand, starting at the open end
(where the handles are attached) and finishing next to the loop. Opening proceeds
from the open end.

Temperature enters through dG = dH - T dS for each motif (no heat capacity change).
Energies are returned in pN nm and temperatures are in K.
"""

import json
from functools import lru_cache
from pathlib import Path

import numpy as np

from core.units import cal_mol_k_to_pn_nm_k, kcal_mol_to_pn_nm

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}


@lru_cache(maxsize=1)
def load_parameters():
    with open(DATA_DIR / "params.json", encoding="utf-8") as fh:
        return json.load(fh)["parameters"]


def reverse_complement(sequence):
    return "".join(COMPLEMENT[base] for base in reversed(sequence))


def motif_key(dinucleotide, table):
    """Table key of a 5'->3' step. 'TG' and 'CA' are the same stack, key 'CA/GT'."""
    first, second = dinucleotide
    key = f"{first}{second}/{COMPLEMENT[first]}{COMPLEMENT[second]}"
    # Reading the key backwards describes the same stack seen from the other strand.
    return key if key in table else key[::-1]


def stack_free_energies(sequence, t_kelvin, table=None):
    """Formation free energy of each of the N - 1 stacks (negative when stable)."""
    if table is None:
        table = load_parameters()["nn_santalucia2004"]["value"]
    sequence = sequence.upper()
    if len(sequence) < 2 or set(sequence) - set(COMPLEMENT):
        raise ValueError("sequence must have at least two bases, only A, C, G, T")
    dg = {}
    for a in COMPLEMENT:
        for b in COMPLEMENT:
            entry = table[motif_key(a + b, table)]
            dg[a + b] = kcal_mol_to_pn_nm(entry["dH"]) - t_kelvin * cal_mol_k_to_pn_nm_k(
                entry["dS"]
            )
    return np.array([dg[sequence[i : i + 2]] for i in range(len(sequence) - 1)])


def opening_free_energy(sequence, t_kelvin, table=None, loop_kcal_mol=None):
    """G0(n) for n = 0 ... N open base pairs, relative to the closed hairpin.

    Opening base pair i breaks the stack between i and i + 1. The last base pair has
    no stack left to break. Opening it releases the loop, whose formation costs
    `loop_kcal_mol` > 0, so that energy is given back.
    """
    if loop_kcal_mol is None:
        loop_kcal_mol = load_parameters()["loop_free_energy"]["value"]
    cost = -stack_free_energies(sequence, t_kelvin, table)
    steps = np.concatenate([[0.0], cost, [-kcal_mol_to_pn_nm(loop_kcal_mol)]])
    return np.cumsum(steps)
