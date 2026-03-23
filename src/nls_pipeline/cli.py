from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

from .aggregation import aggregate_design_score, select_top_hits_per_source
from .io_utils import load_config, read_designs
from .motif_scan import scan_all_motifs
from .proxy_builder import build_views
from .reporting import write_design_scores, write_motif_hits
from .scoring import score_hit
from .validators import validate_designs


def run_pipeline(input_csv: str, output_dir: str, config_path: str) -> tuple[Path, Path]:
    config = load_config(config_path)
    designs = validate_designs(read_designs(input_csv))

    all_hits = []
    scored_by_design = defaultdict(list)

    for design in designs:
        views = build_views(design, config.get("proxy_linker", "GGGGS"))
        for view in views:
            hits = scan_all_motifs(view, config["motif_scan"])
            for hit in hits:
                scored = score_hit(hit, view, config)
                all_hits.append(scored)
                scored_by_design[design.id].append(scored)

    design_scores = []
    for design in designs:
        top_hits = select_top_hits_per_source(scored_by_design[design.id])
        design_scores.append(aggregate_design_score(design.id, top_hits, config))

    out_hits = write_motif_hits(output_dir, all_hits)
    out_scores = write_design_scores(output_dir, design_scores)
    return out_scores, out_hits


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="NLS suitability scoring pipeline")
    parser.add_argument("--input", required=True, help="Input design CSV")
    parser.add_argument("--output-dir", required=True, help="Output directory")
    parser.add_argument("--config", default="configs/default.yaml", help="YAML config path")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    score_csv, hit_csv = run_pipeline(args.input, args.output_dir, args.config)
    print(f"Wrote design-level scores to: {score_csv}")
    print(f"Wrote motif-level hits to: {hit_csv}")


if __name__ == "__main__":
    main()
