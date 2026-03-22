import pytest

from nls_pipeline.models import DesignRecord
from nls_pipeline.validators import validate_and_normalize_design


def test_validate_and_normalize_design_success():
    rec = DesignRecord(id="x", chainA=" aaCk ", chainB="GGC", cysA=3, cysB=3)
    out = validate_and_normalize_design(rec)
    assert out.chainA == "AACK"
    assert out.chainB == "GGC"


def test_validate_and_normalize_design_bad_cys():
    rec = DesignRecord(id="x", chainA="AAAA", chainB="GGC", cysA=2, cysB=3)
    with pytest.raises(ValueError):
        validate_and_normalize_design(rec)
