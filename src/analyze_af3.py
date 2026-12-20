#!/usr/bin/env python3
"""Reproduce the downstream AlphaFold3 analysis for an Aβ42–binder complex.

This repository contains analysis code only. AlphaFold3 output files are not
included and must be obtained from the user's own AlphaFold Server job.

Expected input files in --data-dir:
  fold_binder9_job_request.json
  fold_binder9_summary_confidences_0.json ... _4.json
  fold_binder9_full_data_0.json ... _4.json
  fold_binder9_model_0.cif

Run from the repository root:
  python src/analyze_af3.py --data-dir data --output-dir results --figure-dir figures
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser

MODEL_COUNT = 5
EXPECTED_FILES = [
    "fold_binder9_job_request.json",
    "fold_binder9_model_0.cif",
    *[f"fold_binder9_summary_confidences_{i}.json" for i in range(MODEL_COUNT)],
    *[f"fold_binder9_full_data_{i}.json" for i in range(MODEL_COUNT)],
]


def load_json(path: Path) -> dict[str, Any]:
    try:
        with path.open("r", encoding="utf-8") as handle:
            return json.load(handle)
    except json.JSONDecodeError as exc:
        raise ValueError(f"Invalid JSON in {path}: {exc}") from exc


def check_inputs(data_dir: Path) -> None:
    missing = [name for name in EXPECTED_FILES if not (data_dir / name).is_file()]
    if missing:
        listing = "\n  - ".join(missing)
        raise FileNotFoundError(
            f"Required AlphaFold3 files are missing from '{data_dir}'.\n  - {listing}\n"
            "Download the corresponding files from your AlphaFold Server job and "
            "place them in the data directory."
        )


def get_sequences(job: list[dict[str, Any]]) -> tuple[str, str]:
    try:
        seq_a = job[0]["sequences"][0]["proteinChain"]["sequence"]
        seq_b = job[0]["sequences"][1]["proteinChain"]["sequence"]
    except (IndexError, KeyError, TypeError) as exc:
        raise ValueError(
            "Could not read the two protein sequences from fold_binder9_job_request.json."
        ) from exc
    if len(seq_a) != 42 or len(seq_b) != 100:
        print(
            "Warning: expected Chain A (Aβ42) to contain 42 residues and "
            f"Chain B (binder) to contain 100 residues; observed {len(seq_a)} and {len(seq_b)}.",
            file=sys.stderr,
        )
    return seq_a, seq_b


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Analyze five AlphaFold3 models of an Aβ42–binder complex."
    )
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--figure-dir", type=Path, default=Path("figures"))
    args = parser.parse_args()

    data_dir = args.data_dir
    output_dir = args.output_dir
    figure_dir = args.figure_dir
    check_inputs(data_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    figure_dir.mkdir(parents=True, exist_ok=True)

    job = load_json(data_dir / "fold_binder9_job_request.json")
    seq_a, seq_b = get_sequences(job)

    model_rows: list[dict[str, Any]] = []
    for model_index in range(MODEL_COUNT):
        summary_data = load_json(
            data_dir / f"fold_binder9_summary_confidences_{model_index}.json"
        )
        full_data = load_json(
            data_dir / f"fold_binder9_full_data_{model_index}.json"
        )
        atom_chains = np.asarray(full_data["atom_chain_ids"])
        atom_plddt = np.asarray(full_data["atom_plddts"], dtype=float)
        model_rows.append(
            {
                "model": model_index,
                "iptm": summary_data["iptm"],
                "ptm": summary_data["ptm"],
                "ranking_score": summary_data["ranking_score"],
                "chain_A_mean_pLDDT": float(atom_plddt[atom_chains == "A"].mean()),
                "chain_B_mean_pLDDT": float(atom_plddt[atom_chains == "B"].mean()),
                "fraction_disordered": summary_data["fraction_disordered"],
                "has_clash": summary_data["has_clash"],
                "chain_pair_iptm_AB": summary_data["chain_pair_iptm"][0][1],
                "chain_pair_pae_min_AB": summary_data["chain_pair_pae_min"][0][1],
            }
        )

    model_summary = pd.DataFrame(model_rows)
    model_summary.to_csv(output_dir / "model_summary.csv", index=False)

    # Interface contacts and cross-chain PAE for the top-ranked Model 0.
    model0_data = load_json(data_dir / "fold_binder9_full_data_0.json")
    token_chains = np.asarray(model0_data["token_chain_ids"])
    chain_a_indices = np.where(token_chains == "A")[0]
    chain_b_indices = np.where(token_chains == "B")[0]
    contacts = np.asarray(model0_data["contact_probs"], dtype=float)[
        np.ix_(chain_a_indices, chain_b_indices)
    ]
    pae = np.asarray(model0_data["pae"], dtype=float)
    cross_chain_pae = pae[np.ix_(chain_a_indices, chain_b_indices)]

    contact_pairs: list[dict[str, Any]] = []
    for residue_a_index, residue_b_index in np.argwhere(contacts > 0.5):
        contact_pairs.append(
            {
                "Aβ42_residue": int(residue_a_index + 1),
                "Aβ42_AA": seq_a[residue_a_index],
                "binder_residue": int(residue_b_index + 1),
                "binder_AA": seq_b[residue_b_index],
                "predicted_contact_probability": float(
                    contacts[residue_a_index, residue_b_index]
                ),
            }
        )
    pd.DataFrame(contact_pairs).to_csv(
        output_dir / "model0_interface_pairs_p_gt_0_5.csv", index=False
    )

    # Per-residue pLDDT is stored in the mmCIF B-factor field by AlphaFold3.
    structure = MMCIFParser(QUIET=True).get_structure(
        "model0", str(data_dir / "fold_binder9_model_0.cif")
    )
    residue_rows: list[dict[str, Any]] = []
    for chain in structure[0]:
        for residue in chain:
            b_factors = [atom.get_bfactor() for atom in residue.get_atoms()]
            if b_factors:
                residue_rows.append(
                    {
                        "chain": chain.id,
                        "residue_number": residue.id[1],
                        "residue_name": residue.resname,
                        "pLDDT": float(np.mean(b_factors)),
                    }
                )
    pd.DataFrame(residue_rows).to_csv(
        output_dir / "model0_residue_plddt.csv", index=False
    )

    with (output_dir / "analysis_metrics.txt").open("w", encoding="utf-8") as handle:
        handle.write(f"Chain A (Aβ42): {seq_a}\nChain B (binder): {seq_b}\n")
        handle.write(
            f"Model 0 mean cross-chain PAE: {cross_chain_pae.mean():.3f} Å\n"
        )
        handle.write(
            f"Model 0 median cross-chain PAE: {np.median(cross_chain_pae):.3f} Å\n"
        )
        handle.write(
            f"Maximum cross-chain contact probability: {contacts.max():.3f}\n"
        )
        handle.write(
            f"Residue pairs with contact probability >0.5: {len(contact_pairs)}\n"
        )

    model_indices = np.arange(MODEL_COUNT)

    # Figure 1: model-level confidence values (no course-specific threshold line).
    figure, axis = plt.subplots(figsize=(8, 4.8))
    axis.plot(model_indices, model_summary.iptm, marker="o", label="ipTM")
    axis.plot(
        model_indices,
        model_summary.ranking_score,
        marker="s",
        label="Ranking score",
    )
    axis.set(
        xticks=model_indices,
        xlabel="AlphaFold3 model",
        ylabel="Score (0–1)",
        ylim=(0, 1),
        title="AlphaFold3 complex confidence across five models",
    )
    axis.grid(alpha=0.25)
    axis.legend()
    figure.tight_layout()
    figure.savefig(figure_dir / "fig1_model_confidence.png", dpi=220)
    plt.close(figure)

    # Figure 2: chain-averaged pLDDT, shown without an arbitrary cutoff line.
    figure, axis = plt.subplots(figsize=(8, 4.8))
    width = 0.34
    axis.bar(
        model_indices - width / 2,
        model_summary.chain_A_mean_pLDDT,
        width=width,
        label="Chain A: Aβ42",
    )
    axis.bar(
        model_indices + width / 2,
        model_summary.chain_B_mean_pLDDT,
        width=width,
        label="Chain B: binder",
    )
    axis.set(
        xticks=model_indices,
        xlabel="AlphaFold3 model",
        ylabel="Mean pLDDT",
        ylim=(0, 100),
        title="Mean local confidence by chain",
    )
    axis.grid(axis="y", alpha=0.25)
    axis.legend()
    figure.tight_layout()
    figure.savefig(figure_dir / "fig2_chain_plddt.png", dpi=220)
    plt.close(figure)

    # Figure 3: predicted inter-chain contact probability for Model 0.
    figure, axis = plt.subplots(figsize=(9, 5))
    image = axis.imshow(
        contacts,
        aspect="auto",
        origin="lower",
        cmap="viridis",
        vmin=0,
        vmax=max(0.75, float(contacts.max())),
    )
    axis.set(
        xlabel="Binder residue (Chain B)",
        ylabel="Aβ42 residue (Chain A)",
        title="Predicted inter-chain contact probability (Model 0)",
    )
    figure.colorbar(image, ax=axis, label="Contact probability")
    figure.tight_layout()
    figure.savefig(figure_dir / "fig3_interface_contact_heatmap.png", dpi=220)
    plt.close(figure)

    # Figure 4: predicted aligned error for Model 0.
    figure, axis = plt.subplots(figsize=(9, 5))
    image = axis.imshow(
        pae, aspect="auto", origin="lower", cmap="magma", vmin=0, vmax=30
    )
    axis.axvline(len(chain_a_indices) - 0.5, color="cyan", linewidth=1)
    axis.axhline(len(chain_a_indices) - 0.5, color="cyan", linewidth=1)
    axis.set(
        xlabel="Residue token index",
        ylabel="Residue token index",
        title="Predicted Aligned Error (PAE), Model 0",
    )
    figure.colorbar(image, ax=axis, label="PAE (Å)")
    figure.tight_layout()
    figure.savefig(figure_dir / "fig4_pae_heatmap.png", dpi=220)
    plt.close(figure)

    print(f"Analysis complete. Tables: {output_dir.resolve()}")
    print(f"Figures: {figure_dir.resolve()}")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, KeyError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)
