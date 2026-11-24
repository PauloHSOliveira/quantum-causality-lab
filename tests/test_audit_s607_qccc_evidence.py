"""Synthetic regressions for the archive audit; not interval proofs."""
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s607_qccc_evidence import (
    SHIFT,MARGINS,CERT_SOURCE,REPORT_HASH,WITNESS_HASH,TEST_COUNTS,
    check_certificate,check_full_tests,
)
from audit_s506_mix_evidence import ORDERS,DIMS,PAIRS


def endpoint(q):
    return {"mantissa":str(q.numerator),"exponent2":-(q.denominator.bit_length()-1)}


def certificate(bits):
    return dict(eta=.5,**{"lambda":.5},pairs=PAIRS,order_types=list(ORDERS),
        schema_version="QCL-S6-06-QCCC-BALL-CERTIFICATE-1",precision_bits=bits,
        proof_scope="QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION",
        status="QCCC_EXCLUSION_CERTIFIED",rigorous_certificate=True,margin_strictly_positive=True,
        qc_cc_feasibility="EXCLUDED",qcs01_status="EXCLUDED",optimizer_calls=0,
        worker_spawned=True,monitor=dict(worker_exit_code=0,termination_reason=None),
        worker_checkpoint=dict(stage="CERTIFICATE_CHECK_COMPLETED",status="QCCC_EXCLUSION_CERTIFIED"),
        input_report_sha256=REPORT_HASH,input_witness_sha256=WITNESS_HASH,
        certificate_source_sha256=CERT_SOURCE.copy(),trace=64,
        shift_exact_dyadic=endpoint(SHIFT),margin_lower_endpoint=endpoint(MARGINS[bits]),
        rhs_upper_endpoint=endpoint(64*SHIFT-MARGINS[bits]),
        sector_checks=[dict(order=o,spin=j,dimension=d,positive_congruence_verified=True,
            congruence_row_margin_endpoint=dict(mantissa="1",exponent2=-20))
            for o in ORDERS for j,d in enumerate(DIMS)])


@pytest.mark.parametrize("bits",[96,160])
def test_exact_margin(bits):
    r=check_certificate(certificate(bits),bits)
    assert r["computed_equals_recorded"] and r["positive_sector_checks"]==36


@pytest.mark.parametrize("field",["margin","rhs","sector","dimension","scope","witness","worker"])
def test_reject_corruption(field):
    c=certificate(96)
    if field=="margin":c["margin_lower_endpoint"]["mantissa"]="1"
    if field=="rhs":c["rhs_upper_endpoint"]["mantissa"]="0"
    if field=="sector":c["sector_checks"][0]["congruence_row_margin_endpoint"]["mantissa"]="0"
    if field=="dimension":c["sector_checks"][0]["dimension"]=1
    if field=="scope":c["qcs01_status"]="UNKNOWN"
    if field=="witness":c["input_witness_sha256"]="0"*64
    if field=="worker":c["monitor"]["worker_exit_code"]=1
    with pytest.raises(ValueError):check_certificate(c,96)


def suite():
    s=ET.Element("testsuite",tests="855",failures="0",errors="0",skipped="0")
    for module,n in TEST_COUNTS.items():
        for i in range(n):ET.SubElement(s,"testcase",classname="tests.test_qcs01_qccc_"+module,name=str(i))
    for i in range(855-sum(TEST_COUNTS.values())):ET.SubElement(s,"testcase",classname="tests.other",name=str(i))
    return s


def test_full_suite_inventory():
    s=suite()
    assert check_full_tests(ET.tostring(s))["qc_cc_tests_passed"]==105


def test_reject_skipped_certificate():
    s=suite()
    c=next(c for c in s if c.attrib["classname"].endswith("ball_certificate"))
    ET.SubElement(c,"skipped");s.set("skipped","1")
    with pytest.raises(ValueError):check_full_tests(ET.tostring(s))
