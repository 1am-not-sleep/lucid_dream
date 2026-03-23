from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional


@dataclass
class DesignRecord:
    id: str
    chainA: str
    chainB: str
    cysA: int
    cysB: int
    optional_linker: str = ""
    optional_notes: str = ""


@dataclass
class SequenceView:
    design_id: str
    source: str
    sequence: str
    chain: str
    cys_pos: Optional[int]


@dataclass
class MotifHit:
    id: str
    source: str
    chain: str
    nls_type: str
    start: int
    end: int
    motif: str
    raw_motif_score: float
    linker_length: Optional[int] = None
    notes: str = ""
    terminal_distance: Optional[int] = None
    dist_to_cys: Optional[int] = None
    disorder_mean: Optional[float] = None
    disorder_support: Optional[float] = None
    composition_support: Optional[float] = None
    hydrophobic_penalty: Optional[float] = None
    sticker_overlap_penalty: float = 0.0
    exposure_proxy_score: Optional[float] = None
    local_score: Optional[float] = None


@dataclass
class DesignScore:
    id: str
    best_source: str
    best_nls_type: str
    best_motif: str
    start: int
    end: int
    best_chain: str
    core_score: float
    disorder_mean: float
    dist_to_cys: str
    terminal_distance: int
    proxy_support: float
    consistency_score: float
    engineering_score: float
    final_score: float
    decision: str
    reason: str
    extra: dict = field(default_factory=dict)
