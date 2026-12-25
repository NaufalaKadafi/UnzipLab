import numpy as np
import pytest
from Bio.Seq import Seq
from Bio.SeqUtils.MeltingTemp import DNA_NN4

from core import nn_energy as nn
from core.units import pn_nm_to_kcal_mol

T37 = 310.15


def test_short_hairpin_worked_by_hand():
    # Stem 5'-GATC-3' at 300 K, SantaLucia 2004, dG = dH - T dS in kcal/mol:
    #   GA (GA/CT): -8.2 + 300 * 0.0222 = -1.54
    #   AT (AT/TA): -7.2 + 300 * 0.0204 = -1.08
    #   TC = GA seen from the other strand     = -1.54
    # Loop formation costs 2.0, recovered when the last base pair opens.
    g0 = pn_nm_to_kcal_mol(nn.opening_free_energy("GATC", 300.0, loop_kcal_mol=2.0))
    np.testing.assert_allclose(g0, [0.0, 1.54, 2.62, 4.16, 2.16], atol=1e-12)


def test_all_sixteen_steps_worked_by_hand_at_37c():
    # dH - 310.15 * dS / 1000 for the ten motifs, rounded to 0.01 kcal/mol.
    expected = {
        "AA": -0.99, "AT": -0.87, "TA": -0.59, "CA": -1.46, "GT": -1.45,
        "CT": -1.29, "GA": -1.31, "CG": -2.16, "GC": -2.23, "GG": -1.83,
    }  # fmt: skip
    for step, value in expected.items():
        for seq in (step, str(Seq(step).reverse_complement())):
            dg = pn_nm_to_kcal_mol(nn.stack_free_energies(seq, T37))
            assert dg[0] == pytest.approx(value, abs=0.006), seq


def test_table_matches_biopython():
    table = nn.load_parameters()["nn_santalucia2004"]["value"]
    assert len(table) == 10
    for key, entry in table.items():
        assert (entry["dH"], entry["dS"]) == DNA_NN4[key]


def test_total_energy_does_not_depend_on_the_strand_read():
    seq = "GATTACAGGCTTCGAACC"
    a = nn.stack_free_energies(seq, 298.15)
    b = nn.stack_free_energies(nn.reverse_complement(seq), 298.15)
    np.testing.assert_allclose(a, b[::-1])


def test_shape_and_temperature_trend():
    seq = "GATTACAGGC"
    cold = nn.opening_free_energy(seq, 280.15)
    warm = nn.opening_free_energy(seq, 315.15)
    assert len(cold) == len(seq) + 1
    assert cold[0] == warm[0] == 0
    # DNA is less stable when warm, so opening costs less.
    assert np.all(warm[1:] < cold[1:])


def test_invalid_sequence_is_rejected():
    for bad in ("A", "GANTC", ""):
        with pytest.raises(ValueError):
            nn.stack_free_energies(bad, 298.15)
