# Methods

UnzipLab computes the equilibrium force needed to unzip a DNA hairpin held in an optical trap. This is a
from-scratch reproduction of the model used in Rissone et al. (2025), plus extensions. Numbers in brackets
refer to [REFERENCES.md](../REFERENCES.md).

## 1. What is held fixed

The trap **position** λ is fixed, as in the experiment. The force is an outcome. For each number n of open
base pairs, the force f solves the distance balance

    λ = f / k_eff + x_ss(f, n) + x_d(f)

| Term | Meaning | Model |
|---|---|---|
| f / k_eff | bead displacement and handles | one spring, 65 ± 5 pN/µm |
| x_ss | released ssDNA, 2n nucleotides | worm-like chain |
| x_d | helix diameter, 2 nm, turning into the pulling direction | freely rotating dipole |

Once the hairpin is fully open, the four loop nucleotides are added and x_d is dropped.

## 2. Energies

**Base pairs** (`core/nn_energy.py`). G0(n) is the sum of the free energies of the first n stacks, with
ΔG = ΔH − TΔS for each of the ten nearest-neighbor motifs [4]. When the last pair opens, the loop formation
energy of 2.37 ± 0.10 kcal/mol [5] is returned.

**ssDNA** (`core/wlc.py`). With z = x / (n d_b):

    f = kBT / l_p · [ 1 / (4(1 − z)²) − 1/4 + z ]

Inverting this gives a cubic with exactly one positive root, solved by Newton's method. The persistence length l_p is a
straight-line fit to the ten measured temperatures [2]. The interphosphate distance d_b is their mean,
0.652 nm, because its fitted slope is zero within error.

**Total energy** at fixed λ:

    G(n, λ) = G0(n) + f² / (2 k_eff) + ∫ f dx_ss + ∫ f dx_d

## 3. Statistical mechanics

    Z(λ) = Σ_n exp(−G(n, λ) / kBT),    F(λ) = Σ_n f(n, λ) exp(−G(n, λ) / kBT) / Z = −kBT ∂ln Z / ∂λ

All 6,771 states are summed at every λ. States that would need more than 60 pN are left out. They lie
far above equilibrium, because this hairpin opens near 17 pN.

**Why there is a sawtooth.** Differentiating F at fixed trap position gives

    ∂F/∂λ = ⟨∂f/∂λ⟩ − Var(f) / kBT

The force drops wherever fluctuations between states outweigh the elastic stiffness. At fixed force, the
corresponding response is +Var(x) / kBT, which is never negative, so no sawtooth can appear.

**Mean unzipping force.** F averaged over trap positions where the mean open fraction is between 1% and 99%.
Changing the 1% edge to between 0.5% and 10% moves the result by at most 0.02 pN.

## 4. Trap stiffness from raw data

The 2025 paper fits an effective stiffness, but we found no printed value. We measured it from the authors' open
raw data [7]: straight-line fits to the part of the pull before the first rip, in a sample of 15 molecule files.
Fits with residual scatter below 0.27 pN were kept, which left 23 pulls from 9 molecules and gave
65 ± 5 pN/µm (standard deviation between molecules). We chose this cutoff after seeing the data. Cutoffs from
0.20 to 0.40 pN give means between 68.6 and 60.5 pN/µm. The fitting script is not in this
repository. The result does not affect our benchmarks: 60 and
70 pN/µm both give a mean force of 17.44 pN.

## 5. Extensions

Computed by `core/sensitivity.py` at 25 °C.

- **Sensitivity.** Each motif energy is shifted by ±0.1 kcal/mol and the full curve recomputed. The effects range
  from 0.04 to 0.13 pN and follow how often each motif occurs.
- **Energy landscape.** G(n, λ) around the largest rip shows two valleys that exchange stability, moving the most
  probable state from 1,556 to 1,672 open base pairs.
- **Two energy sets.** Melting energies [4] give 17.44 pN and energies extracted from unzipping [2] give
  16.94 pN. The measured value is 16.75 pN, on a different hairpin.

## 6. How the code is checked

| Check | Compared with |
|---|---|
| Unit conversions | SciPy constants and textbook values |
| WLC, low and high force | analytic limits |
| WLC energies | numerical integration |
| Helix diameter term | analytic limits and numerical integration |
| G0(n) for short sequences | hand calculation |
| Forces, energies and averages | separately written solver and partition sum |
| Mean force | numerical derivative of the free energy |
| Slope at a rip | the fluctuation identity above |
| Uniform sequence | analytic coexistence force, 2 ∫ x df = −ΔG |
| Sensitivity, summed over motifs | linear-response theory |

Benchmarks against the paper are in [VALIDASI.md](VALIDASI.md).

## 7. Limitations

- Equilibrium only: no kinetics, pulling speed or hysteresis.
- A different hairpin from the paper's, so individual rips are not compared.
- ΔH and ΔS do not change with temperature (no ΔCp). Our temperature slope is 11% steeper than measured, and
  19% steeper if we use the ssDNA trends quoted in the paper's text.
- The loop energy is known at 25 °C only and is held constant (labelled ASUMSI, "assumption").
- Conditions are 1 M NaCl. Other salt concentrations are not modelled.
