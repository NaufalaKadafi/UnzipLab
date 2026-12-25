# UnzipLab: Unzipping DNA in a Virtual Optical Tweezer

Computational Science Challenge 2026, track: Computational Physics.

A from-scratch reproduction of the equilibrium DNA unzipping model used in Rissone et al.,
Nature Communications 16:2688 (2025), to be followed by original extensions.

**Status:** milestone M0 (units, parameters, sources). No model results yet.

## Run the tests

```
python -m venv .venv
.venv/Scripts/python -m pip install -r requirements.txt     # Linux/macOS: .venv/bin/python
.venv/Scripts/python -m pytest
```

## Sources and credits

All parameters, units and sources are in [data/params.json](data/params.json).
Entries marked `DERIVED` were measured by us from open data. Anything marked `ASUMSI` is an assumption.

- Model, ssDNA elasticity and benchmarks: Rissone, Rico-Pasto, Smith, Ritort,
  [Nat. Commun. 16:2688 (2025)](https://doi.org/10.1038/s41467-025-57340-5) and its
  [preprint](https://arxiv.org/abs/2404.18785v1).
- Nearest-neighbor energies: SantaLucia and Hicks (2004), via
  [Biopython](https://github.com/biopython/biopython) (BSD-3-Clause option of its dual license).
- Hairpin construct and loop energy: Huguet et al., [PNAS 107:15431 (2010)](https://arxiv.org/abs/1010.1188).
- Trap stiffness: measured by us from the authors' open raw data,
  [figshare 28211567](https://doi.org/10.6084/m9.figshare.28211567) (CC BY 4.0), and checked against
  Huguet, Forns, Ritort, [Phys. Rev. Lett. (2009)](https://arxiv.org/abs/1010.1169).
- DNA sequence: phage lambda, [GenBank J02459.1](https://www.ncbi.nlm.nih.gov/nuccore/J02459.1).
- Libraries: NumPy, SciPy, Biopython, pytest.

No code or figures from the papers are used. Claude Code was used as a coding assistant.
