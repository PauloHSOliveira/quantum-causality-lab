"""S5.6 archive regression and rejection of inconsistent evidence."""
from copy import deepcopy
import importlib
import json
from pathlib import Path
import sys
from fractions import Fraction
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
audit=importlib.import_module("audit_s506_mix_evidence")


@pytest.fixture
def cert():
    return json.loads((ROOT/"evidence"/audit.CERTIFICATES[160]).read_text())


def test_published_archive():
    r=audit.audit(ROOT)
    assert r["status"]=="MIX_ARCHIVE_AUDIT_PASS"
    assert r["positive_sector_endpoint_checks"]==72
    assert r["consolidated_tests"]["passed"]==736
    assert all(Fraction(v["exact_conservative_lower"])>audit.THRESHOLD for v in r["certificates"])
    assert all(v["computed_equals_recorded"] for v in r["certificates"])
    assert r["interval_reconstruction_replayed"] is False
    assert r["independent_reduction_audit_completed"] is False
    assert r["qc_cc_feasibility"]==r["qcs01_status"]=="UNKNOWN"


@pytest.mark.parametrize("change",["missing_sector","duplicate_sector","wrong_dimension","nonpositive_sector","wrong_trace","nonpositive_margin","bad_rhs"])
def test_endpoint_corruption(cert,change):
    if change=="missing_sector":cert["sector_checks"].pop()
    elif change=="duplicate_sector":cert["sector_checks"][-1]=deepcopy(cert["sector_checks"][0])
    elif change=="wrong_dimension":cert["sector_checks"][0]["dimension"]+=1
    elif change=="nonpositive_sector":cert["sector_checks"][0]["congruence_row_margin_endpoint"]["mantissa"]="0"
    elif change=="wrong_trace":cert["trace"]=63
    elif change=="nonpositive_margin":cert["margin_lower_endpoint"]["mantissa"]="0"
    elif change=="bad_rhs":cert["rhs_upper_endpoint"]={"mantissa":"0","exponent2":0}
    with pytest.raises(ValueError):audit.endpoints(cert)


@pytest.mark.parametrize("change",["qc_cc_feasibility","input_report_sha256","precision_bits"])
def test_scope_and_provenance_corruption(cert,change):
    h=cert["input_report_sha256"];w=cert["input_witness_sha256"]
    cert[change]={"qc_cc_feasibility":"EXCLUDED","input_report_sha256":"0"*64,"precision_bits":96}[change]
    with pytest.raises(ValueError):audit.check_certificate(cert,160,h,w)
