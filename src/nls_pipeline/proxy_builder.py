from __future__ import annotations

from .models import DesignRecord, SequenceView


def build_views(design: DesignRecord, linker_proxy: str = "GGGGS") -> list[SequenceView]:
    linker = design.optional_linker or linker_proxy
    return [
        SequenceView(design.id, "A", design.chainA, "A", design.cysA),
        SequenceView(design.id, "B", design.chainB, "B", design.cysB),
        SequenceView(design.id, "AB_proxy", f"{design.chainA}{linker}{design.chainB}", "AB", None),
        SequenceView(design.id, "BA_proxy", f"{design.chainB}{linker}{design.chainA}", "BA", None),
    ]
