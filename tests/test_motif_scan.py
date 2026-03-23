from nls_pipeline.models import SequenceView
from nls_pipeline.motif_scan import scan_bipartite, scan_monopartite


def test_scan_monopartite_finds_basic_cluster():
    view = SequenceView("d", "A", "AAAKKRKRAAA", "A", 2)
    cfg = {"mono_min_len": 4, "mono_max_len": 8, "mono_min_basic": 4}
    hits = scan_monopartite(view, cfg)
    assert any(h.nls_type == "mono" for h in hits)


def test_scan_bipartite_finds_pattern():
    view = SequenceView("d", "A", "KKAAAAAAAARRR", "A", 1)
    cfg = {
        "bipartite_cluster1_min_basic": 2,
        "bipartite_cluster2_min_basic": 3,
        "bipartite_linker_min": 8,
        "bipartite_linker_max": 12,
    }
    hits = scan_bipartite(view, cfg)
    assert len(hits) > 0
