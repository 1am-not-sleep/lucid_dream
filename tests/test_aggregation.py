from nls_pipeline.aggregation import aggregate_design_score
from nls_pipeline.models import MotifHit


def _hit(source: str, chain: str, score: float):
    h = MotifHit(
        id="d1",
        source=source,
        chain=chain,
        nls_type="mono",
        start=1,
        end=5,
        motif="KKRKR",
        raw_motif_score=1.0,
    )
    h.local_score = score
    h.disorder_mean = 0.7
    h.terminal_distance = 1
    h.dist_to_cys = 10 if source in {"A", "B"} else None
    h.exposure_proxy_score = 0.8
    return h


def test_aggregate_design_score_returns_decision():
    config = {
        "weights": {
            "aggregate": {
                "best_real_chain": 0.35,
                "second_real_chain": 0.15,
                "proxy_support": 0.10,
                "consistency": 0.15,
                "exposure_global": 0.15,
                "engineering": 0.10,
            }
        },
        "thresholds": {"keep": 0.75, "redesign": 0.45},
    }
    top = {
        "A": _hit("A", "A", 0.9),
        "B": _hit("B", "B", 0.6),
        "AB_proxy": _hit("AB_proxy", "AB", 0.7),
        "BA_proxy": _hit("BA_proxy", "BA", 0.5),
    }
    score = aggregate_design_score("d1", top, config)
    assert score.decision in {"keep", "redesign", "reject"}
    assert 0.0 <= score.final_score <= 1.0
