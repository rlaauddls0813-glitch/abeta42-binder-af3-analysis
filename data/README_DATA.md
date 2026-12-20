# Initial Aβ42–binder AlphaFold3 data

This folder contains the input sequences and AlphaFold3 outputs for the **initial 100-amino-acid binder candidate** analyzed in this project.

## Chain assignment

- Chain A: Aβ42 target (42 aa)
- Chain B: initial artificial binder candidate (100 aa)

The FASTA file is included for convenient inspection. `fold_binder9_job_request.json` preserves the AlphaFold Server job input.

## Contents

- `fold_binder9_model_0.cif` through `fold_binder9_model_4.cif`: five predicted complex structures.
- `fold_binder9_summary_confidences_0.json` through `_4.json`: per-model summary confidence metrics.
- `fold_binder9_full_data_0.json` through `_4.json`: per-model detailed confidence and residue-pair data used for downstream analysis.
- `target_and_initial_binder.fasta`: Aβ42 and initial binder sequences.
- `fold_binder9_job_request.json`: original job request.
- `terms_of_use.md` and `ALPHAFOLD_SERVER_OUTPUT_NOTICE.txt`: terms and required notice for redistributed AlphaFold Server output.

## Reproduce the analysis

Place this folder at the repository root as `data/`. From the repository root, run:

```bash
python src/analyze_af3.py --data-dir data --output-dir results --figure-dir figures
```

Install dependencies first using `pip install -r requirements.txt`.

## Interpretation

All structures and confidence values are computational predictions. They do not establish experimentally measured binding, inhibition of Aβ42 aggregation, neuroprotection, or therapeutic efficacy.
