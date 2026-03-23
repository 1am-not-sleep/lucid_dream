# nls_pipeline

A local, explainable scoring pipeline for **nuclear import suitability** of **disulfide-linked two-chain peptide designs**.

## What it does

For each design, the pipeline:

1. Validates chain sequences and disulfide cysteine positions.
2. Builds four scoring views:
   - `A`
   - `B`
   - `AB_proxy` (`chainA + linker_proxy + chainB`)
   - `BA_proxy` (`chainB + linker_proxy + chainA`)
3. Scans each view for:
   - Monopartite classical NLS
   - Bipartite classical NLS
   - PY-NLS-like motifs
   - Basic patch fallback motifs
4. Computes per-hit features and local score:
   - motif strength
   - terminal distance
   - distance to disulfide cysteine (real chains only)
   - disorder support (heuristic)
   - composition support and hydrophobic penalty
5. Aggregates top hits into a design-level score:
   - **NISS** (Nuclear Import Suitability Score)
6. Assigns decision:
   - `keep`
   - `redesign`
   - `reject`
7. Writes explainable CSV outputs.

---


## Quick Start for Collaborators

### Clone
```bash
git clone https://github.com/1am-not-sleep/lucid_dream.git
cd lucid_dream
```
## Install

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e .[dev]
```

---

## Input format

Required columns:

```csv
id,chainA,chainB,cysA,cysB
```

Optional columns supported:

```csv
optional_linker,optional_notes
```

> Positions are 1-based.

## Run

```bash
python -m nls_pipeline.cli \
  --input examples/demo_input.csv \
  --output-dir results/ \
  --config configs/default.yaml
```

## Outputs

- `results/design_level_scores.csv`
- `results/motif_level_hits.csv`

## Caveat

This is a **sequence-level pre-screening** tool. It is not final proof of nuclear import function.
