# Weak radiation effects on gamma-ray spectra from dark matter annihilation

Research data and analysis scripts for the 1 TeV benchmark by Orlando Fabian Meza Chigne and Guillermo Gerardo Rivera Gambini, Universidad Nacional de Ingeniería, Lima, Peru.

## Scope
Five final states (u, d, s, tau and W pairs), conventional weak shower ON/OFF and one tau photon-splitting control: 11 samples, 1,750,000 events. The hard process is an electron–positron kinematic proxy, not a dark matter interaction model. The uncertainties are Monte Carlo statistical errors. The mass-reference plot uses published PPPC tables, not new simulations. The archive preserves the four plots in the December 10 draft; retain only the plots relevant to the final manuscript.

## Reproduce
Python 3.9 or newer. From this directory:

```sh
python -m pip install -r requirements.txt
python audit.py
```

For the reference comparisons and all four original manuscript plots, obtain these external files from their original providers and place them in `data/` with the exact names below:

- `AtProduction_gammas.dat` and `AtProductionNoEW_gammas.dat`: PPPC4DMID, https://www.marcocirelli.net/PPPC4DMID.html (arXiv:1012.4515).
- `AtProduction-Gamma.dat`: CosmiXs, https://github.com/ajueid/CosmiXs (arXiv:2312.01153).

These third-party tables are deliberately not redistributed here. `reference_sha256.txt` records the hashes of the original input versions. Verify with `shasum -a 256 -c ../reference_sha256.txt` from `data/`. Then run `python analysis.py` from the repository root. Outputs are written to `figuras/` and the root CSV files. Plot rendering can vary with library versions and fonts.

## Contents
- `data/`: 77 original processed sample files (spectra, cumulative yields, observables, thresholds, hardness, covariance and diagnostics). Personal absolute paths in diagnostics were replaced with relative paths.
- `analysis.py`: reference integration, comparisons, RMS metrics and all four draft plots.
- `audit.py`: consistency checks on the processed data.
- `reprocesar_hepmc.py`: original event analysis, with explicit `--root` required for portability. Raw event records are not included. Given the original MadGraph directory structure, run `python reprocesar_hepmc.py --root /path/to/MG5 --out Resultados_estadisticos`. Banner snapshots are in `simulation_cards/` (local paths redacted); these are records, not executable standalone cards.
- `figuras/`: original vector PDFs and PNG previews.
- Root CSV files: derived comparison and audit results.

Raw HepMC events are retained by the authors; access arrangements should be confirmed with the corresponding author. This package reproduces the figure-level analysis from processed data, not the entire event generation without the external generators and inputs.

## Publication and licensing
Before making public, both authors should approve the release, the reuse terms for original code/data and any redistribution of derived reference values. No license is assigned by this preparation step. Do not add third-party files without checking their terms. During anonymous review, consult the editor before exposing author-identifying links.
