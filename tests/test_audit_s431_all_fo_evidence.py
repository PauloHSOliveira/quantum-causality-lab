"""Tests of the exact archive auditor; no interval replay."""
import importlib.util
import copy
import json
from fractions import Fraction
from pathlib import Path
import pytest

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location("audit_s431",ROOT/"scripts/audit_s431_all_fo_evidence.py")
audit=importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def test_archived_all_fo_evidence():
    result=audit.audit(ROOT)
    assert result["status"]=="ALL_FO_ARCHIVE_AUDIT_PASS"
    assert result["certificate_count"]==6
    assert result["positive_sector_endpoint_checks"]==36
    assert result["interval_reconstruction_replayed"] is False
    assert result["mix_feasibility"]==result["qc_cc_feasibility"]==result["qcs01_status"]=="UNKNOWN"


@pytest.fixture
def certificate():
    return json.loads((ROOT/"evidence/s430-abba-certificate-96bit-replay.json").read_text())


@pytest.mark.parametrize("field",["margin_lower_endpoint","congruence_row_margin_endpoint","rhs_upper_endpoint","trace"])
def test_endpoint_tamper_rejected(certificate,field):
    c=copy.deepcopy(certificate)
    if field=="congruence_row_margin_endpoint":
        c["sector_checks"][0][field]["mantissa"]="0"
    elif field=="trace":
        c["trace"]=63
    else:
        c[field]={"mantissa":"0","exponent2":0}
    with pytest.raises(ValueError):
        audit.endpoints(c,Fraction(7,500))
