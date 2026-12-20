# Aβ42–Binder AlphaFold3 Analysis Code

Python scripts for reproducing the downstream analysis of five AlphaFold3 models of an Aβ42–artificial binder complex.

**This repository contains analysis code only.** It does not include AlphaFold3 prediction files, protein structures, FASTA sequences, generated figures, result tables, or the course report. The input data must be downloaded from the researcher's own AlphaFold Server job and stored locally.

## Analysis overview

The script processes five AlphaFold3 prediction models and produces:

- A model-level table containing ipTM, pTM, ranking score, chain-average pLDDT, disorder fraction, clash flag, and chain-pair confidence fields.
- Model 0 per-residue pLDDT values.
- Inter-chain residue pairs with predicted contact probability greater than 0.5.
- Mean and median cross-chain PAE and the maximum inter-chain contact probability.
- Four figures: model confidence, chain-average pLDDT, inter-chain contact probability, and PAE.

The analysis follows the chain assignment used in the AlphaFold3 job:

- **Chain A:** Aβ42 (42 amino acids)
- **Chain B:** initial artificial binder candidate (100 amino acids)

## Input files expected locally

Create a folder named `data/` in the repository root and place the following files from the AlphaFold3 Server output in it:

```text
data/
├── fold_binder9_job_request.json
├── fold_binder9_summary_confidences_0.json
├── fold_binder9_summary_confidences_1.json
├── fold_binder9_summary_confidences_2.json
├── fold_binder9_summary_confidences_3.json
├── fold_binder9_summary_confidences_4.json
├── fold_binder9_full_data_0.json
├── fold_binder9_full_data_1.json
├── fold_binder9_full_data_2.json
├── fold_binder9_full_data_3.json
├── fold_binder9_full_data_4.json
└── fold_binder9_model_0.cif
```

These data files are not committed to this repository. The script checks that required inputs are present before starting.

## Requirements

- Python 3.10 or later
- NumPy
- pandas
- Matplotlib
- Biopython

## Run the analysis

From the repository root:

### Windows PowerShell

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python src/analyze_af3.py --data-dir data --output-dir results --figure-dir figures
```

### macOS / Linux

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python src/analyze_af3.py --data-dir data --output-dir results --figure-dir figures
```

## Output files

The script creates the following local output folders and files:

```text
results/
├── analysis_metrics.txt
├── model_summary.csv
├── model0_interface_pairs_p_gt_0_5.csv
└── model0_residue_plddt.csv

figures/
├── fig1_model_confidence.png
├── fig2_chain_plddt.png
├── fig3_interface_contact_heatmap.png
└── fig4_pae_heatmap.png
```

The output folders are listed in `.gitignore` so generated results and input data are not accidentally added to this code-only repository.

## Interpretation notes

The figures and metrics describe the AlphaFold3 predictions for the supplied complex. Predicted confidence and contact probabilities do not establish experimentally measured binding, inhibition of Aβ42 aggregation, blood–brain barrier penetration, safety, or therapeutic efficacy. In particular, pLDDT describes local structural confidence and should not be interpreted as binding affinity. Experimental studies would be required to evaluate binding and aggregation effects.

## Data handling

Before sharing AlphaFold3 output files publicly, check the current AlphaFold Server terms and any applicable course or institutional requirements. This repository avoids redistributing those output files by including code and setup instructions only.
