from __future__ import annotations

from .models import DesignRecord

AA20 = set("ACDEFGHIKLMNPQRSTVWY")


def _normalize_sequence(seq: str) -> str:
    return "".join(seq.split()).upper()


def validate_and_normalize_design(design: DesignRecord) -> DesignRecord:
    chain_a = _normalize_sequence(design.chainA)
    chain_b = _normalize_sequence(design.chainB)

    if not chain_a or not chain_b:
        raise ValueError(f"{design.id}: chain sequences cannot be empty")

    illegal_a = sorted(set(chain_a) - AA20)
    illegal_b = sorted(set(chain_b) - AA20)
    if illegal_a:
        raise ValueError(f"{design.id}: chainA has invalid residues: {illegal_a}")
    if illegal_b:
        raise ValueError(f"{design.id}: chainB has invalid residues: {illegal_b}")

    if not (1 <= design.cysA <= len(chain_a)):
        raise ValueError(f"{design.id}: cysA out of range")
    if not (1 <= design.cysB <= len(chain_b)):
        raise ValueError(f"{design.id}: cysB out of range")
    if chain_a[design.cysA - 1] != "C":
        raise ValueError(f"{design.id}: residue at cysA is not C")
    if chain_b[design.cysB - 1] != "C":
        raise ValueError(f"{design.id}: residue at cysB is not C")

    return DesignRecord(
        id=design.id,
        chainA=chain_a,
        chainB=chain_b,
        cysA=design.cysA,
        cysB=design.cysB,
        optional_linker=(design.optional_linker or "").strip(),
        optional_notes=(design.optional_notes or "").strip(),
    )


def validate_designs(designs: list[DesignRecord]) -> list[DesignRecord]:
    return [validate_and_normalize_design(d) for d in designs]
