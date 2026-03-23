from __future__ import annotations

from .models import MotifHit, SequenceView

HYDROPHOBIC = set("AILMFWVY")


def terminal_distance(seq_len: int, start: int, end: int) -> int:
    return min(start - 1, seq_len - end)


def terminal_bonus(distance: int, rules: dict) -> float:
    if distance <= rules["terminal_good"]:
        return 1.0
    if distance <= rules["terminal_ok"]:
        return 0.5
    return 0.0


def distance_to_cys(start: int, end: int, cys_pos: int | None) -> int | None:
    if cys_pos is None:
        return None
    if start <= cys_pos <= end:
        return 0
    return min(abs(cys_pos - start), abs(cys_pos - end))


def disulfide_penalty(dist_to_cys: int | None, rules: dict) -> float:
    if dist_to_cys is None:
        return 0.0
    if dist_to_cys == rules["disulfide_overlap"]:
        return 1.0
    if dist_to_cys <= rules["disulfide_near_high"]:
        return 0.8
    if dist_to_cys <= rules["disulfide_near_mid"]:
        return 0.3
    return 0.0


def hydrophobic_penalty(motif: str) -> float:
    return sum(1 for aa in motif if aa in HYDROPHOBIC) / max(1, len(motif))


def composition_support(motif: str) -> float:
    fav = sum(1 for aa in motif if aa in "GSPQEKR")
    disfav = sum(1 for aa in motif if aa in "ILVFWYC")
    score = 0.5 + (fav - disfav) / (2 * max(1, len(motif)))
    return max(0.0, min(1.0, score))


def compute_exposure_proxy(hit: MotifHit) -> float:
    terminal = 1.0 if (hit.terminal_distance is not None and hit.terminal_distance <= 5) else 0.5 if hit.terminal_distance is not None and hit.terminal_distance <= 10 else 0.0
    disorder = hit.disorder_support or 0.0
    disulfide_safe = 1.0 if (hit.dist_to_cys is None or hit.dist_to_cys > 8) else 0.0
    hydro = 1.0 - (hit.hydrophobic_penalty or 0.0)
    return max(0.0, min(1.0, 0.35 * terminal + 0.25 * disorder + 0.25 * disulfide_safe + 0.15 * hydro))


def compute_engineering_score(hit: MotifHit) -> float:
    length = hit.end - hit.start + 1
    length_bonus = 1.0 if length <= 10 else 0.6 if length <= 15 else 0.3
    type_bonus = 1.0 if hit.nls_type in {"mono", "bipartite"} else 0.6 if hit.nls_type == "py" else 0.4
    return max(0.0, min(1.0, 0.6 * length_bonus + 0.4 * type_bonus))


def compute_sticker_overlap(_hit: MotifHit) -> float:
    return 0.0


def annotate_hit_basic_features(hit: MotifHit, view: SequenceView, distance_rules: dict) -> MotifHit:
    hit.terminal_distance = terminal_distance(len(view.sequence), hit.start, hit.end)
    hit.dist_to_cys = distance_to_cys(hit.start, hit.end, view.cys_pos)
    return hit
