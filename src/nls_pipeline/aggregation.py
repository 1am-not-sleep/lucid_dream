from __future__ import annotations

from collections import defaultdict

from .models import DesignScore, MotifHit
from .project_features import compute_engineering_score

SOURCES = ["A", "B", "AB_proxy", "BA_proxy"]


def select_top_hits_per_source(hits: list[MotifHit]) -> dict[str, MotifHit | None]:
    grouped: dict[str, list[MotifHit]] = defaultdict(list)
    for hit in hits:
        grouped[hit.source].append(hit)

    top: dict[str, MotifHit | None] = {}
    for source in SOURCES:
        source_hits = grouped.get(source, [])
        top[source] = max(source_hits, key=lambda h: h.local_score or 0.0) if source_hits else None
    return top


def _safe_score(hit: MotifHit | None) -> float:
    return hit.local_score if hit and hit.local_score is not None else 0.0


def _consistency_score(top: dict[str, MotifHit | None]) -> float:
    real_supported = (_safe_score(top["A"]) >= 0.35) or (_safe_score(top["B"]) >= 0.35)
    proxy_supported = (_safe_score(top["AB_proxy"]) >= 0.35) or (_safe_score(top["BA_proxy"]) >= 0.35)
    if real_supported and proxy_supported:
        return 1.0
    if real_supported:
        return 0.6
    if proxy_supported:
        return 0.3
    return 0.0


def _decision(final_score: float, best_hit: MotifHit | None, top: dict[str, MotifHit | None], thresholds: dict) -> tuple[str, str]:
    if best_hit is None:
        return "reject", "no convincing classical or non-classical NLS candidate detected"

    real_best = max(_safe_score(top["A"]), _safe_score(top["B"]))
    proxy_best = max(_safe_score(top["AB_proxy"]), _safe_score(top["BA_proxy"]))

    if best_hit.dist_to_cys == 0:
        return "reject", "best candidate overlaps disulfide cysteine and lacks exposure support"
    if real_best < 0.2 and proxy_best > 0:
        return "reject", "proxy-supported motif lacks support on individual chains"

    if final_score >= thresholds["keep"]:
        return "keep", f"strong {best_hit.nls_type} NLS on chain {best_hit.chain}, terminally accessible and disulfide-compatible"
    if final_score >= thresholds["redesign"]:
        return "redesign", "candidate NLS present but requires optimization for exposure/disulfide distance"
    return "reject", "insufficient sequence-level support for robust nuclear import"


def aggregate_design_score(design_id: str, top_hits: dict[str, MotifHit | None], config: dict) -> DesignScore:
    agg_w = config["weights"]["aggregate"]

    best_a = _safe_score(top_hits["A"])
    best_b = _safe_score(top_hits["B"])
    best_ab = _safe_score(top_hits["AB_proxy"])
    best_ba = _safe_score(top_hits["BA_proxy"])

    best_real = max(best_a, best_b)
    second_real = min(best_a, best_b)
    proxy_raw = max(best_ab, best_ba)
    proxy_support = min(proxy_raw, best_real + 0.1)

    consistency = _consistency_score(top_hits)

    all_hits = [h for h in top_hits.values() if h is not None]
    best_hit = max(all_hits, key=lambda h: h.local_score or 0.0) if all_hits else None
    exposure = best_hit.exposure_proxy_score if best_hit and best_hit.exposure_proxy_score is not None else 0.0
    engineering = compute_engineering_score(best_hit) if best_hit else 0.0

    final_score = (
        agg_w["best_real_chain"] * best_real
        + agg_w["second_real_chain"] * second_real
        + agg_w["proxy_support"] * proxy_support
        + agg_w["consistency"] * consistency
        + agg_w["exposure_global"] * exposure
        + agg_w["engineering"] * engineering
    )
    final_score = max(0.0, min(1.0, final_score))

    decision, reason = _decision(final_score, best_hit, top_hits, config["thresholds"])

    if best_hit is None:
        return DesignScore(
            id=design_id,
            best_source="none",
            best_nls_type="none",
            best_motif="",
            start=0,
            end=0,
            best_chain="none",
            core_score=0.0,
            disorder_mean=0.0,
            dist_to_cys="NA",
            terminal_distance=0,
            proxy_support=proxy_support,
            consistency_score=consistency,
            engineering_score=engineering,
            final_score=final_score,
            decision=decision,
            reason=reason,
        )

    dist_to_cys = "NA" if best_hit.dist_to_cys is None else str(best_hit.dist_to_cys)
    return DesignScore(
        id=design_id,
        best_source=best_hit.source,
        best_nls_type=best_hit.nls_type,
        best_motif=best_hit.motif,
        start=best_hit.start,
        end=best_hit.end,
        best_chain=best_hit.chain,
        core_score=best_hit.local_score or 0.0,
        disorder_mean=best_hit.disorder_mean or 0.0,
        dist_to_cys=dist_to_cys,
        terminal_distance=best_hit.terminal_distance or 0,
        proxy_support=proxy_support,
        consistency_score=consistency,
        engineering_score=engineering,
        final_score=final_score,
        decision=decision,
        reason=reason,
    )


def assign_decision(score: float, config: dict) -> str:
    if score >= config["thresholds"]["keep"]:
        return "keep"
    if score >= config["thresholds"]["redesign"]:
        return "redesign"
    return "reject"
