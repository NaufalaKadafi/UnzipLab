# UnzipLab: Unzipping DNA in a Virtual Optical Tweezer

Pull a DNA hairpin apart in your browser and watch the force jump as base pairs open.

**[Open the demo](https://naufalakadafi.github.io/UnzipLab/web/)** ·
[Methods](docs/METHODS.md) · [Validation](docs/VALIDASI.md) · [References](REFERENCES.md)

*Computational Science Challenge 2026, track: Computational Physics.*

This project is a from-scratch reproduction of the equilibrium unzipping model used in Rissone et al.,
Nature Communications 16:2688 (2025), plus extensions: an interactive demo, a sensitivity analysis, an
energy-landscape view of a single rip, and a comparison of two energy sets. All code was written during the
hackathon. Parameters come from the sources listed in [REFERENCES.md](REFERENCES.md). All figures are
regenerated from our own computations. Where our results differ from the paper, we report the discrepancy and
its likely cause.

## The problem

Cells must open the DNA double helix to copy or read it. Optical tweezers measure the force this takes, one
molecule at a time, but the instruments are expensive and the curves they produce are hard to interpret
without a model. UnzipLab lets anyone run that experiment and see where each feature of the curve comes from.

## The science

The hairpin is held at a fixed trap position. For every possible number of open base pairs, we add up the cost
of breaking the base-pair stacks, stretching the released strands and displacing the trapped bead. Boltzmann
weights then give the average force. Because the position is fixed, the force drops whenever a group of base
pairs opens, and that produces the sawtooth. Equations are in [METHODS.md](docs/METHODS.md).

## What is reproduced and what is new

| Reproduced from the literature | Added in this project |
|---|---|
| Fixed-position ensemble with nearest-neighbor energies | Interactive demo with temperature and trap position |
| Worm-like chain elasticity of ssDNA | Sensitivity of the force to each of the ten base-pair energies |
| Sawtooth force curve | Energy landscape G(n, λ) at a single rip |
| Force falling with temperature | Two published energy sets compared on the same DNA |
| | Diagnosis of why our temperature slope differs from the paper |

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

How to read this:

- **Force level.** Our hairpin differs from the paper's, and composition alone matters: 13 pieces of
  lambda DNA of the paper's length would unzip between 16.7 and 18.5 pN at 25 °C. The
  measured 16.75 pN lies at the low end of that range. The agreement is therefore consistent with experiment,
  but it does not prove an accuracy of a few percent.
- **Temperature slope.** This is the stronger test, because composition barely changes it (-0.183 to
  -0.184 pN/K). Our slope is 11% too steep, which is outside the paper's error bar of 0.003 pN/K.

<!-- benchmark:end -->

*Input* rows use the paper's own measurements, so they are not predictions. The predicted forces combine
base-pair energies from melting experiments with the ssDNA elasticity measured in the paper. Nothing was tuned.
The likely cause of the slope difference is the base-pair entropy, but the result also depends on the assumed ssDNA
temperature trend. The full analysis is in [VALIDASI.md](docs/VALIDASI.md).

## Why it matters

- **Teaching:** statistical mechanics and biophysics with a single molecule, without a laboratory.
- **Planning experiments:** the sensitivity chart shows which base-pair energies a given DNA construct can
  constrain.
- **Reliable parameters:** the same base-pair energies are used to design PCR primers and DNA probes. Comparing
  two sets shows how much their differences matter.

## How it maps to the judging criteria

| Criterion | Where to look |
|---|---|
| Innovation and creativity | Interactive experiment, energy landscape and sensitivity chart in the [demo](https://naufalakadafi.github.io/UnzipLab/web/) |
| Technical implementation | `core/`: vectorized solver over 6,771 states per trap position. `tests/`: checks against theory and independent calculations |
| Scientific and mathematical accuracy | [VALIDASI.md](docs/VALIDASI.md) and [METHODS.md](docs/METHODS.md) |
| Real-world impact | "Why it matters" above |
| Presentation and documentation | This README, [REFERENCES.md](REFERENCES.md) and the source shown for every parameter |

## Run it yourself

```
python -m venv .venv
.venv/Scripts/python -m pip install -r requirements.txt     # Linux/macOS: .venv/bin/python
.venv/Scripts/python -m pytest
.venv/Scripts/python -m core.validate        # rebuilds data/grid.json and the validation tables
.venv/Scripts/python -m core.sensitivity     # rebuilds data/extensions.json
python -m http.server                        # then open http://localhost:8000/web/
```

**Technology:** Python 3 with NumPy, SciPy and Biopython for the calculations, and a static page with plain
JavaScript and Plotly.js for the demo. There is no server and no login.

## Challenges and what we achieved

- **The paper's 3,593 bp sequence was not in the sources we could open.** We used a published 6,770 bp hairpin made
  from lambda DNA, whose fragment length we confirmed in GenBank.
- **The trap stiffness was not printed.** We measured it from the authors' open raw data.
- **Our temperature slope is too steep.** We tested both possible causes. The base-pair entropy is the most likely
  one, but the assumed ssDNA temperature trend also matters.
- **The result:** with no tuning, the mean force is within 6% of experiment at all ten measured
  temperatures, on a hairpin of different composition.

## Limitations

- Equilibrium only: no kinetics, pulling speed or hysteresis.
- The hairpin differs from the paper's, so we compare force level and temperature trend, not individual rips.
- Enthalpy and entropy are held constant with temperature, and only 1 M NaCl is modelled.
- The loop energy was measured at 25 °C and is assumed constant (`ASUMSI` in the data files means "assumption").

## Credits

Full references and licenses are in [REFERENCES.md](REFERENCES.md). No code or figures from the papers are used.
Claude Code was used as a coding assistant.
