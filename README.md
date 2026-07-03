# Anabolic selectivity in KRAS G13D mCRC cachexia — mechanistic model

Code and data for the preprint *"Anabolic selectivity in the cachexia of KRAS G13D
metastatic colorectal cancer: a multimodal mechanistic model identifies
β-hydroxy-β-methylbutyrate as a candidate signal-without-substrate agent."*

This is a **hypothesis-generating** model with largely uncalibrated parameters.
Predictions are relative and falsifiable, not quantitative. It is not clinical
guidance. See the preprint's Limitations section.

[![DOI](https://zenodo.org/badge/1288320806.svg)](https://doi.org/10.5281/zenodo.21167568)

## What this is

A two-compartment (muscle vs KRAS-G13D tumor) model of mTORC1-driven anabolic
selectivity in cancer cachexia, explored through five independent formalizations:

1. **ODE system** (`src/mtorc1_model.py`) — 11-state two-compartment dynamics; the
   Anabolic Selectivity Index ASI = ∫S dt / ∫(T·G) dt.
2. **Optimization** (`src/mtorc1_optimize.py`) — differential-evolution search over
   protocol timing/placement under a fixed leucine budget.
3. **Global Sobol sensitivity** — Saltelli sampling (via SALib), 4608 evaluations.
4. **Boolean logical network** (`src/mtorc1_boolean.py`) — 9-node disaggregation of
   the mTORC1 gate; synchronous and asynchronous robustness tests.
5. **HMB reformulation** (`src/mtorc1_reform.py`) — 12-state extension adding a
   leucine-avidity axis and an HMB "signal-without-substrate" channel, calibrated
   to available evidence.

## Repository layout

```
src/                 model modules (see below)
data/                precomputed results (Sobol samples/indices, optimization,
                     protocols, calibration, Boolean robustness) as JSON/NPY
figures/             the six figures cited in the preprint (300 dpi PNG)
preprint_en.md       manuscript source (Markdown) — NOT the canonical version
```

> **Canonical version.** The citable, timestamped version of record is the
> **bioRxiv preprint (DOI: _to be added on posting_)**. The `preprint_en.md`
> here is the reproducible *source*; if it ever diverges from bioRxiv, the
> bioRxiv version is authoritative. Please cite the bioRxiv DOI, not this file.

### Modules (`src/`)
| file | contents |
|---|---|
| `mtorc1_model.py`    | core ODE model: `Params`, `Protocol`, `simulate`, `selectivity_index`, `auc` |
| `mtorc1_optimize.py` | `build_protocol`, differential-evolution objective and driver |
| `mtorc1_boolean.py`  | 9-node Boolean network, synchronous/asynchronous update, robustness/KO tests |
| `mtorc1_reform.py`   | 12-state HMB/avidity extension: `Params2`, `Protocol2`, `simulate2`, `selectivity_index2` |

### Data (`data/`)
- `sobol_results.json`, `sobol_problem.json`, `sobol_X.npy`, `sobol_Y.npy` — Phase-3 Sobol (leucine model).
- `sobol2_results.json`, `sobol2_problem.json`, `sobol2_X.npy`, `sobol2_Y.npy` — Sobol over the reformulated HMB branch.
- `opt_base.json`, `opt_scenarios.json` — optimization optima (base G13D and genotype scenarios).
- `protocol_defs.json` — the four protocol definitions (P0–P3).
- `hmb_calibration.json` — calibrated HMB-channel parameters (w_H, anti_cat, hmb_tumor_vis).
- `reform_avidity_sweep.json`, `reform_avidity_calibrated.json` — HMB-vs-leucine advantage vs tumor avidity.
- `boolean_robustness.json`, `boolean_async.json` — Boolean perturbation and 200-seed async results.
- `h1_timing.json` — pulse-vs-exercise timing sweep.
- `f9_grid.npy` — ASI(F_G13D, d) surface grid for Figure 9.
- `preprint_references.json` — the 13 literature references cited in the preprint (bibliographic metadata retrieved from Europe PMC; readers should consult each source directly).

## Requirements

```
python >= 3.10
numpy, scipy, matplotlib, SALib
```

Install: `pip install -r requirements.txt`

## Reproducing

The `data/` files are precomputed (the Sobol runs take ~15 min each). To
regenerate from scratch, import the modules and re-run; e.g. the ODE protocols:

```python
from src.mtorc1_model import Params, Protocol, simulate, selectivity_index
p = Params()
sim = simulate(p, Protocol("P2", meal_times=[8+24*d for d in range(7)]+[13+24*d for d in range(7)],
                           exercise_times=[7.5+24*d for d in range(7)], horizon=168))
print(selectivity_index(sim))
```

Figures were generated at 300 dpi; the exact plotting code is available on request
or in the analysis history.

## Citation

If you use this model, please cite the preprint (bioRxiv DOI: _to be added on posting_).

## License

- **Code** (`src/`): MIT License (see `LICENSE`).
- **Data, figures, and manuscript text**: CC-BY 4.0 (see `LICENSE-data`).
