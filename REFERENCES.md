# References

Everything UnzipLab builds on, and what each source was used for. Bibliographic data were checked
against Crossref and DataCite. Individual parameter values are listed with their source in
[data/params.json](data/params.json).

## Physics and model

1. P. Rissone, M. Rico-Pasto, S. B. Smith, F. Ritort. **DNA calorimetric force spectroscopy at single
   base pair resolution.** *Nature Communications* 16, 2688 (2025).
   [doi:10.1038/s41467-025-57340-5](https://doi.org/10.1038/s41467-025-57340-5)
   - Used for: the model we reproduce, the helix diameter, and the benchmark slope and persistence lengths.
2. The same authors, preprint v1 with Extended Data tables (2024).
   [arXiv:2404.18785v1](https://arxiv.org/abs/2404.18785v1)
   - Used for: ssDNA elasticity and mean force at ten temperatures, and the 2025 base-pair energies.
3. J. F. Marko, E. D. Siggia. **Stretching DNA.** *Macromolecules* 28 (26), 8759–8770 (1995).
   [doi:10.1021/ma00130a008](https://doi.org/10.1021/ma00130a008)
   - Used for: the worm-like chain formula, in the form printed in reference 1.
4. J. SantaLucia Jr., D. Hicks. **The thermodynamics of DNA structural motifs.** *Annual Review of
   Biophysics and Biomolecular Structure* 33, 415–440 (2004).
   [doi:10.1146/annurev.biophys.32.110601.141800](https://doi.org/10.1146/annurev.biophys.32.110601.141800)
   - Used for: nearest-neighbor enthalpies and entropies, read from Biopython's table.
5. J. M. Huguet, C. V. Bizarro, N. Forns, S. B. Smith, C. Bustamante, F. Ritort. **Single-molecule
   derivation of salt dependent base-pair free energies in DNA.** *PNAS* 107 (35), 15431–15436 (2010).
   [doi:10.1073/pnas.1001454107](https://doi.org/10.1073/pnas.1001454107), read as
   [arXiv:1010.1188](https://arxiv.org/abs/1010.1188)
   - Used for: the 6,770 bp hairpin construct and the loop energy.
6. J. M. Huguet, N. Forns, F. Ritort. **Statistical properties of metastable intermediates in DNA
   unzipping.** *Physical Review Letters* 103, 248106 (2009).
   [doi:10.1103/PhysRevLett.103.248106](https://doi.org/10.1103/PhysRevLett.103.248106), read as
   [arXiv:1010.1169](https://arxiv.org/abs/1010.1169)
   - Used for: an independent check of the trap stiffness.

## Data

7. P. Rissone, M. Rico-Pasto, S. B. Smith, F. Ritort. **DNA Calorimetric Force Spectroscopy at Single
   Base Pair Resolution** (raw data). figshare (2025), CC BY 4.0.
   [doi:10.6084/m9.figshare.28211567](https://doi.org/10.6084/m9.figshare.28211567)
   - Used for: our own measurement of the trap and handle stiffness. The raw data are not redistributed here.
8. **Escherichia phage Lambda, complete genome.** GenBank
   [J02459.1](https://www.ncbi.nlm.nih.gov/nuccore/J02459.1). Original publication: F. Sanger,
   A. R. Coulson, G. F. Hong, D. F. Hill, G. B. Petersen, *Journal of Molecular Biology* 162 (4), 729–773
   (1982). [doi:10.1016/0022-2836(82)90546-0](https://doi.org/10.1016/0022-2836(82)90546-0)
   - Used for: the DNA sequence, stored in `data/lambda_J02459.fasta`.

## Software

9. P. J. A. Cock et al. **Biopython.** *Bioinformatics* 25 (11), 1422–1423 (2009).
   [doi:10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163).
   Used under the BSD-3-Clause option of its dual license.
10. C. R. Harris et al. **Array programming with NumPy.** *Nature* 585, 357–362 (2020).
    [doi:10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2)
11. P. Virtanen et al. **SciPy 1.0.** *Nature Methods* 17, 261–272 (2020).
    [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2)
12. [Plotly.js](https://plotly.com/javascript/) 4.4.0, MIT license (charts).
13. [pytest](https://pytest.org/) 9.2.0, MIT license (tests).

## Further reading, not used in the code

14. R. Everaers, N. B. Becker, A. Rosa. *The Journal of Chemical Physics* 154, 024903 (2021), on stretching
    wormlike chains in different ensembles.
    [doi:10.1063/5.0028777](https://doi.org/10.1063/5.0028777)
