from __future__ import annotations

from pathlib import Path

from .io_utils import write_csv
from .models import DesignScore, MotifHit


def write_design_scores(output_dir: str | Path, scores: list[DesignScore]) -> Path:
    out = Path(output_dir) / "design_level_scores.csv"
    fields = [
        "id",
        "best_source",
        "best_nls_type",
        "best_motif",
        "start",
        "end",
        "best_chain",
        "core_score",
        "disorder_mean",
        "dist_to_cys",
        "terminal_distance",
        "proxy_support",
        "consistency_score",
        "engineering_score",
        "final_score",
        "decision",
        "reason",
    ]
    rows = [score.__dict__ | {"extra": None} for score in scores]
    cleaned = [{k: row.get(k, "") for k in fields} for row in rows]
    write_csv(out, fields, cleaned)
    return out


def write_motif_hits(output_dir: str | Path, hits: list[MotifHit]) -> Path:
    out = Path(output_dir) / "motif_level_hits.csv"
    fields = [
        "id",
        "source",
        "nls_type",
        "start",
        "end",
        "motif",
        "raw_motif_score",
        "terminal_distance",
        "dist_to_cys",
        "disorder_mean",
        "local_score",
        "notes",
    ]
    rows = []
    for h in hits:
        rows.append(
            {
                "id": h.id,
                "source": h.source,
                "nls_type": h.nls_type,
                "start": h.start,
                "end": h.end,
                "motif": h.motif,
                "raw_motif_score": h.raw_motif_score,
                "terminal_distance": h.terminal_distance,
                "dist_to_cys": "NA" if h.dist_to_cys is None else h.dist_to_cys,
                "disorder_mean": h.disorder_mean,
                "local_score": h.local_score,
                "notes": h.notes,
            }
        )
    write_csv(out, fields, rows)
    return out
