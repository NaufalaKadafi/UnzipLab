# UnzipLab: Unzipping DNA in a Virtual Optical Tweezer

Computational Science Challenge 2026, track: Computational Physics.

A from-scratch reproduction of the equilibrium DNA unzipping model used in Rissone et al.,
Nature Communications 16:2688 (2025), to be followed by original extensions.

**Status:** milestone M5 (model, validation and web demo).

## Validation

<!-- benchmark:start -->
| Quantity | Kind | Paper | Our model | Difference |
|---|---|---|---|---|
| Mean unzipping force, 7 °C (pN) | prediction | 19.72 | 20.76 | +5.2% |
| Mean unzipping force, 25 °C (pN) | prediction | 16.75 | 17.44 | +4.1% |
| Mean unzipping force, 42 °C (pN) | prediction | 14.06 | 14.31 | +1.8% |
| Slope with temperature (pN/K) | prediction | -0.165 | -0.184 | +11.4% |
| ssDNA persistence length, 280 K (nm) | input | 0.74 | 0.69 | -6.8% |
| ssDNA persistence length, 315 K (nm) | input | 0.88 | 0.87 | -0.9% |
<!-- benchmark:end -->

*Input* rows use the paper's own measurements, so they are not predictions. The energies come from
melting experiments and nothing was tuned. Details: [docs/VALIDASI.md](docs/VALIDASI.md).

## Run the demo

```
python -m http.server
```

Then open <http://localhost:8000/web/>. The page is static and reads the files in `data/`.
Its trap and temperature sliders show results computed beforehand by the Python model.

## Run the tests and the validation

```
python -m venv .venv
.venv/Scripts/python -m pip install -r requirements.txt     # Linux/macOS: .venv/bin/python
.venv/Scripts/python -m pytest
.venv/Scripts/python -m core.validate     # rebuilds data/grid.json and the tables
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
- Libraries: NumPy, SciPy, Biopython, pytest. Charts: [Plotly.js](https://plotly.com/javascript/) 4.4.0 (MIT).

No code or figures from the papers are used. Claude Code was used as a coding assistant.
