from __future__ import annotations

from .disorder_features import disorder_support_from_mean, motif_mean_disorder
from .models import MotifHit, SequenceView
from .project_features import (
    annotate_hit_basic_features,
    composition_support,
    compute_exposure_proxy,
    compute_sticker_overlap,
    disulfide_penalty,
    hydrophobic_penalty,
    terminal_bonus,
)


def normalize_motif_strength(hit: MotifHit) -> float:
    cap = {"mono": 1.0, "bipartite": 1.0, "py": 0.7, "patch": 0.6}.get(hit.nls_type, 1.0)
    if cap <= 0:
        return 0.0
    return max(0.0, min(1.0, hit.raw_motif_score / cap))


def score_hit(hit: MotifHit, view: SequenceView, config: dict) -> MotifHit:
    local_w = config["weights"]["local"]
    distance_rules = config["distance_rules"]

    annotate_hit_basic_features(hit, view, distance_rules)
    hit.disorder_mean = motif_mean_disorder(view.sequence, hit.start, hit.end)
    hit.disorder_support = disorder_support_from_mean(hit.disorder_mean)
    hit.composition_support = composition_support(hit.motif)
    hit.hydrophobic_penalty = hydrophobic_penalty(hit.motif)
    hit.sticker_overlap_penalty = compute_sticker_overlap(hit)

    motif_strength = normalize_motif_strength(hit)
    terminal = terminal_bonus(hit.terminal_distance or 999, distance_rules)
    disulf = disulfide_penalty(hit.dist_to_cys, distance_rules)

    local = (
        local_w["motif_strength"] * motif_strength
        + local_w["terminal_bonus"] * terminal
        + local_w["disorder_support"] * (hit.disorder_support or 0.0)
        + local_w["composition_support"] * (hit.composition_support or 0.0)
        - local_w["disulfide_penalty"] * disulf
        - local_w["hydrophobic_penalty"] * (hit.hydrophobic_penalty or 0.0)
        - local_w["sticker_overlap_penalty"] * (hit.sticker_overlap_penalty or 0.0)
    )
    hit.local_score = max(0.0, min(1.0, local))
    hit.exposure_proxy_score = compute_exposure_proxy(hit)
    return hit
