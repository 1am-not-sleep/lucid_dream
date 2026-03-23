from nls_pipeline.models import MotifHit, SequenceView
from nls_pipeline.scoring import score_hit


def test_score_hit_populates_fields():
    config = {
        "weights": {
            "local": {
                "motif_strength": 0.45,
                "terminal_bonus": 0.15,
                "disorder_support": 0.15,
                "composition_support": 0.05,
                "disulfide_penalty": 0.15,
                "hydrophobic_penalty": 0.03,
                "sticker_overlap_penalty": 0.02,
            }
        },
        "distance_rules": {
            "disulfide_overlap": 0,
            "disulfide_near_high": 3,
            "disulfide_near_mid": 8,
            "terminal_good": 5,
            "terminal_ok": 10,
        },
    }
    view = SequenceView("d", "A", "MKKRKAAACGG", "A", 9)
    hit = MotifHit(id="d", source="A", chain="A", nls_type="mono", start=2, end=6, motif="KKRKA", raw_motif_score=0.9)
    out = score_hit(hit, view, config)
    assert out.local_score is not None
    assert 0.0 <= out.local_score <= 1.0
    assert out.disorder_mean is not None
