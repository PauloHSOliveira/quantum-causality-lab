"""Exact arithmetic and scope regression tests for S7.4."""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s704_qccc_error_bound import (
    sqrt_upper,hermitian_frobenius_squared,bound_from_multipliers,
    dyadic,check_certificate,SHIFT,MARGIN_FLOOR,NOISE_RADIUS,ORDERS,PAIRS,DIMS,
    REPORT_HASH,WITNESS_HASH,SCOPE,
)


@pytest.mark.parametrize("q",[F(0),F(2),F(1,9),F(1),F(1234,5678)])
def test_rational_root_upper(q):
    u=sqrt_upper(q)
    assert u*u>q
    assert u-F(1,10**6)>=0
    assert (u-F(1,10**6))**2<=q


def test_exact_hermitian_projection():
    a=np.zeros((16,16),dtype=np.complex128)
    a[0,0]=.5+1j
    a[0,1]=.25+.5j
    a[1,0]=.75-.25j
    # diagonal .5; off-diagonal .5 +/- .375i.
    assert hermitian_frobenius_squared(a)==F(1,4)+2*(F(1,4)+F(9,64))


def test_operational_and_local_bounds():
    y=np.zeros((8,16,16),dtype=np.complex128)
    y[:,0,0]=.125
    out=bound_from_multipliers(y,F(1,1000))
    assert F(out["sum_frobenius_upper"])>1
    assert F(out["half_diamond_worst_case_lower"])>MARGIN_FLOOR/24
    assert F(out["strict_local_half_diamond_lower"])==MARGIN_FLOOR/24-6*NOISE_RADIUS
    assert F(out["strict_local_half_diamond_lower"])>F(1,100000)


def test_large_norm_rejected():
    y=np.ones((8,16,16),dtype=np.complex128)
    with pytest.raises(ValueError,match="norm bound"):
        bound_from_multipliers(y,F(1,1000))


def test_nonfinite_rejected():
    y=np.zeros((8,16,16),dtype=np.complex128)
    y[0,0,0]=np.nan
    with pytest.raises(ValueError,match="multiplier"):
        bound_from_multipliers(y,F(1,1000))


def endpoint(q):
    return {"mantissa":str(q.numerator),"exponent2":-(q.denominator.bit_length()-1)}


def certificate():
    margin=F(1,1024)+F(1,32768)
    return {"status":"QCCC_REFERENCE_EXCLUSION_CERTIFIED","rigorous_certificate":True,
            "margin_strictly_positive":True,"qc_cc_feasibility":"EXCLUDED","qcs01_status":"EXCLUDED",
            "optimizer_calls":0,"precision_bits":96,"proof_scope":SCOPE,"trace":64,"eta":.5,"lambda":.5,
            "order_types":list(ORDERS),"pairs":[list(p) for p in PAIRS],
            "input_report_sha256":REPORT_HASH,"input_witness_sha256":WITNESS_HASH,
            "worker_spawned":True,"monitor":{"worker_exit_code":0,"termination_reason":None},
            "shift_exact_dyadic":endpoint(SHIFT),"margin_lower_endpoint":endpoint(margin),
            "rhs_upper_endpoint":endpoint(64*SHIFT-margin),
            "sector_checks":[{"order":o,"twice_spin":2*j,"dimension":d,
                              "positive_verified":True,"frobenius_squared_upper":endpoint(F(1,4)),
                              "positivity_gap_lower":endpoint(F(3,4))}
                             for o in ORDERS for j,d in enumerate(DIMS)]}


def test_exact_certificate_gate():
    c=certificate()
    assert check_certificate(c,c["status"])==dyadic(c["margin_lower_endpoint"])


@pytest.mark.parametrize("failure",["scope","norm","margin","sector","provenance"])
def test_certificate_corruption_rejected(failure):
    c=certificate()
    if failure=="scope":c["eta"]=.4
    if failure=="norm":c["sector_checks"][0]["frobenius_squared_upper"]=endpoint(F(1))
    if failure=="margin":c["margin_lower_endpoint"]=endpoint(F(1,512))
    if failure=="sector":c["sector_checks"].pop()
    if failure=="provenance":c["input_witness_sha256"]="0"*64
    with pytest.raises(ValueError):check_certificate(c,c["status"])
