from __future__ import annotations

from .models import MotifHit, SequenceView

BASIC = set("KR")
HYDROPHOBIC = set("AILMFWVY")


def _count_basic(seq: str) -> int:
    return sum(1 for aa in seq if aa in BASIC)


def _hydrophobic_fraction(seq: str) -> float:
    return sum(1 for aa in seq if aa in HYDROPHOBIC) / max(1, len(seq))


def _max_basic_run(seq: str) -> int:
    run = best = 0
    for aa in seq:
        if aa in BASIC:
            run += 1
            best = max(best, run)
        else:
            run = 0
    return best


def scan_monopartite(view: SequenceView, cfg: dict) -> list[MotifHit]:
    seq = view.sequence
    hits: list[MotifHit] = []
    min_len = cfg["mono_min_len"]
    max_len = cfg["mono_max_len"]
    min_basic = cfg["mono_min_basic"]

    for win_len in range(min_len, max_len + 1):
        for i in range(0, len(seq) - win_len + 1):
            motif = seq[i : i + win_len]
            basic_count = _count_basic(motif)
            if basic_count < min_basic:
                continue
            core = 1.0 if any(
                motif[j] == "K"
                and motif[j + 1] in BASIC
                and motif[j + 3] in BASIC
                for j in range(0, len(motif) - 3)
            ) else 0.0
            run_bonus = 1.0 if _max_basic_run(motif) >= 3 else 0.0
            hydro_pen = _hydrophobic_fraction(motif)
            raw = min(1.0, 0.5 * (basic_count / win_len) + 0.3 * core + 0.2 * run_bonus - 0.2 * hydro_pen)
            hits.append(
                MotifHit(
                    id=view.design_id,
                    source=view.source,
                    chain=view.chain,
                    nls_type="mono",
                    start=i + 1,
                    end=i + win_len,
                    motif=motif,
                    raw_motif_score=max(raw, 0.0),
                )
            )
    return hits


def scan_bipartite(view: SequenceView, cfg: dict) -> list[MotifHit]:
    seq = view.sequence
    hits: list[MotifHit] = []
    c1_min = cfg["bipartite_cluster1_min_basic"]
    c2_min = cfg["bipartite_cluster2_min_basic"]

    for c1_len in (2, 3):
        for c2_len in (3, 4, 5):
            for linker_len in range(cfg["bipartite_linker_min"], cfg["bipartite_linker_max"] + 1):
                total = c1_len + linker_len + c2_len
                for i in range(0, len(seq) - total + 1):
                    c1 = seq[i : i + c1_len]
                    linker = seq[i + c1_len : i + c1_len + linker_len]
                    c2 = seq[i + c1_len + linker_len : i + total]
                    b1 = _count_basic(c1)
                    b2 = _count_basic(c2)
                    if b1 < c1_min or b2 < c2_min:
                        continue
                    linker_h = _hydrophobic_fraction(linker)
                    strength = min(1.0, 0.35 * (b1 / c1_len) + 0.45 * (b2 / c2_len) + 0.20 * (1 - linker_h))
                    hits.append(
                        MotifHit(
                            id=view.design_id,
                            source=view.source,
                            chain=view.chain,
                            nls_type="bipartite",
                            start=i + 1,
                            end=i + total,
                            motif=seq[i : i + total],
                            raw_motif_score=max(0.0, strength),
                            linker_length=linker_len,
                        )
                    )
    return hits


def scan_py_like(view: SequenceView, cfg: dict) -> list[MotifHit]:
    seq = view.sequence
    hits: list[MotifHit] = []
    start_scan = max(0, len(seq) - 20)
    for i in range(start_scan, len(seq) - 1):
        if seq[i : i + 2] != "PY":
            continue
        for gap in range(cfg["py_upstream_min"], cfg["py_upstream_max"] + 1):
            pos = i - gap - 1
            if pos < 0:
                continue
            if seq[pos] in "RHK":
                motif = seq[pos : i + 2]
                hydro_pen = _hydrophobic_fraction(motif)
                raw = max(0.0, min(0.7, 0.5 + 0.2 * (1 - hydro_pen)))
                hits.append(
                    MotifHit(
                        id=view.design_id,
                        source=view.source,
                        chain=view.chain,
                        nls_type="py",
                        start=pos + 1,
                        end=i + 2,
                        motif=motif,
                        raw_motif_score=raw,
                    )
                )
    return hits


def scan_basic_patch(view: SequenceView, cfg: dict) -> list[MotifHit]:
    seq = view.sequence
    hits: list[MotifHit] = []
    for win_len in range(cfg["patch_min_len"], cfg["patch_max_len"] + 1):
        for i in range(0, len(seq) - win_len + 1):
            motif = seq[i : i + win_len]
            basic = _count_basic(motif)
            if basic < cfg["patch_min_basic"]:
                continue
            disorder_friendly = sum(1 for aa in motif if aa in "GSPQEKR") / win_len
            raw = min(0.6, 0.3 + 0.5 * (basic / win_len) + 0.2 * disorder_friendly)
            hits.append(
                MotifHit(
                    id=view.design_id,
                    source=view.source,
                    chain=view.chain,
                    nls_type="patch",
                    start=i + 1,
                    end=i + win_len,
                    motif=motif,
                    raw_motif_score=raw,
                )
            )
    return hits


def scan_all_motifs(view: SequenceView, cfg: dict) -> list[MotifHit]:
    hits = []
    hits.extend(scan_monopartite(view, cfg))
    hits.extend(scan_bipartite(view, cfg))
    hits.extend(scan_py_like(view, cfg))
    hits.extend(scan_basic_patch(view, cfg))
    return hits
