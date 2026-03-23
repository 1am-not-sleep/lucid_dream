from __future__ import annotations


DISORDER_FAVOR = set("GSPQEKR")
ORDER_FAVOR = set("ILVFWYC")


def heuristic_residue_disorder(aa: str) -> float:
    if aa in DISORDER_FAVOR:
        return 0.8
    if aa in ORDER_FAVOR:
        return 0.2
    return 0.5


def heuristic_disorder_profile(seq: str) -> list[float]:
    return [heuristic_residue_disorder(aa) for aa in seq]


def motif_mean_disorder(seq: str, start: int, end: int) -> float:
    profile = heuristic_disorder_profile(seq)
    segment = profile[start - 1 : end]
    return sum(segment) / len(segment)


def disorder_support_from_mean(mean_disorder: float) -> float:
    if mean_disorder >= 0.6:
        return 1.0
    if mean_disorder >= 0.4:
        return 0.5
    return 0.0
