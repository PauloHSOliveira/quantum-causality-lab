#!/usr/bin/env python3
"""Exact rational operational error corollary of the archived QCS-01 witness.

This audit consumes the already verified certificates; it does not
reconstruct interval matrices or claim external validation or novelty.
"""
from fractions import Fraction
from hashlib import sha1,sha256
from math import isqrt
from pathlib import Path
import argparse
import json
import zipfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
REPORT_HASH="4caaec3175fc70206899827710bfef72d3e1a4c9cc2b7dba606fabfb1a9a5c03"
WITNESS_HASH="058d654f89d17edd34024451ef1094ce8b919f505eab759204d0d0a3ead1026f"
CERTIFICATES={
    "s606-qccc-certificate-96bit.json":("39a0dd97dd8e5805b497ff2abe5f2d37a71d84ce","QCCC_EXCLUSION_CERTIFIED"),
    "s703-qccc-reference-certificate-96bit.json":("81bcf9e83da849ccd6dcb3093c75757a3f7f85e2","QCCC_REFERENCE_EXCLUSION_CERTIFIED"),
}
ORDERS=("AABB","ABAB","ABBA","BAAB","BABA","BBAA")
PAIRS=((0,0),(0,34),(3,3),(3,21),(11,5),(11,24),(19,14),(59,59))
DIMS=(168,360,300,140,36,4)
SHIFT=Fraction(-294628837633219,2**55)
MARGIN_FLOOR=Fraction(999,1000000)
NOISE_RADIUS=Fraction(1,200000)
SCOPE="QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION"


def require(condition,message):
    if not condition:raise ValueError(message)


def dyadic(x):
    require(type(x["exponent2"]) is int and isinstance(x["mantissa"],str),"Invalid endpoint")
    return Fraction(int(x["mantissa"]))*Fraction(2)**x["exponent2"]


def git_blob(raw):
    return sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()


def digest(raw):
    return sha256(raw).hexdigest()


def check_certificate(c,status):
    require(c["status"]==status and c["rigorous_certificate"] is True
            and c["margin_strictly_positive"] is True
            and c["qc_cc_feasibility"]==c["qcs01_status"]=="EXCLUDED"
            and c["optimizer_calls"]==0 and c["precision_bits"]==96
            and c["proof_scope"]==SCOPE and c["trace"]==64
            and c["eta"]==c["lambda"]==.5
            and c["order_types"]==list(ORDERS)
            and c["pairs"]==[list(p) for p in PAIRS]
            and c["input_report_sha256"]==REPORT_HASH
            and c["input_witness_sha256"]==WITNESS_HASH
            and c["worker_spawned"] is True
            and c["monitor"]["worker_exit_code"]==0
            and c["monitor"]["termination_reason"] is None,
            "Certificate scope or provenance mismatch")
    t=dyadic(c["shift_exact_dyadic"])
    margin=dyadic(c["margin_lower_endpoint"])
    require(t==SHIFT and MARGIN_FLOOR<margin<=64*t-dyadic(c["rhs_upper_endpoint"]),
            "Invalid certified lower margin")
    rows=c["sector_checks"]
    reference=status=="QCCC_REFERENCE_EXCLUSION_CERTIFIED"
    spin_key="twice_spin" if reference else "spin"
    require([(x["order"],x[spin_key],x["dimension"]) for x in rows]==
            [(o,2*j if reference else j,d) for o in ORDERS for j,d in enumerate(DIMS)],
            "Invalid sector inventory")
    for row in rows:
        if reference:
            u=dyadic(row["frobenius_squared_upper"])
            g=dyadic(row["positivity_gap_lower"])
            require(row["positive_verified"] is True and 0<=u<1 and 0<g<=1-u,
                    "Invalid reference positivity endpoint")
        else:
            require(row["positive_congruence_verified"] is True
                    and dyadic(row["congruence_row_margin_endpoint"])>0,
                    "Invalid original positivity endpoint")
    return margin


def sqrt_upper(q,denominator=10**6):
    """Strict rational upper bound on sqrt(q), with integer arithmetic."""
    require(q>=0 and type(denominator) is int and denominator>0,"Invalid root bound")
    k=isqrt((q.numerator*denominator**2)//q.denominator)
    return Fraction(k+1,denominator)


def hermitian_frobenius_squared(a):
    """Exact norm of the Hermitian part of binary64 complex data."""
    require(a.dtype==np.complex128 and a.shape==(16,16) and np.isfinite(a).all(),
            "Invalid switch multiplier")
    total=Fraction(0)
    for i in range(16):
        for j in range(16):
            x,y=a[i,j],a[j,i]
            re=(Fraction(float(x.real))+Fraction(float(y.real)))/2
            im=(Fraction(float(x.imag))-Fraction(float(y.imag)))/2
            total+=re*re+im*im
    return total


def bound_from_multipliers(y,margin):
    require(y.shape==(8,16,16),"Invalid pair inventory")
    require(margin>MARGIN_FLOOR,"Insufficient margin")
    squared=[hermitian_frobenius_squared(a) for a in y]
    upper=[sqrt_upper(q) for q in squared]
    total=sum(upper)
    require(total<3,"Coarse norm bound of 3 not established")
    # Unnormalized Choi on input dimension 4:
    # ||J(C-S)||_1 <= 4||C-S||_diamond = 8 epsilon.
    precise=margin/(8*total)
    coarse=MARGIN_FLOOR/24
    local=coarse-6*NOISE_RADIUS
    require(precise>coarse>Fraction(1,25000) and local>Fraction(1,100000),
            "Operational bound gate failed")
    return {"per_pair_frobenius_squared":[str(q) for q in squared],
            "per_pair_frobenius_upper":[str(q) for q in upper],
            "sum_frobenius_upper":str(total),
            "half_diamond_worst_case_lower":str(precise),
            "half_diamond_worst_case_lower_display":float(precise),
            "strict_coarse_half_diamond_lower":str(coarse),
            "noise_max_radius":str(NOISE_RADIUS),
            "strict_local_half_diamond_lower":str(local)}


def audit(root=ROOT):
    root=Path(root);e=root/"evidence"
    report=e/"s653-qccc-dual-polish.json";witness=e/"s653-qccc-dual-polish.dual.npz"
    raw=report.read_bytes()
    require(digest(raw)==REPORT_HASH,"Wrong report")
    r=json.loads(raw)
    require(r["witness_file"]==witness.name and r["witness_sha256"]==WITNESS_HASH
            and r["pairs"]==[list(p) for p in PAIRS],"Report/witness mismatch")
    require(witness.stat().st_size<=64*1024**2 and digest(witness.read_bytes())==WITNESS_HASH,
            "Wrong witness")
    hashes={};margins=[]
    for name,(blob,status) in CERTIFICATES.items():
        raw=(e/name).read_bytes()
        require(git_blob(raw)==blob,"Certificate blob changed")
        c=json.loads(raw)
        margins.append(check_certificate(c,status))
        hashes[name]=digest(raw)
    with zipfile.ZipFile(witness) as z:
        require(sum(i.file_size for i in z.infolist())<=128*1024**2,"Expanded witness too large")
    with np.load(witness,allow_pickle=False) as z:
        require(z.files.count("dual_switch")==1,"Missing or duplicate switch multipliers")
        y=z["dual_switch"]
    require(digest(witness.read_bytes())==WITNESS_HASH,"Witness changed")
    margin=min(margins)
    bounds=bound_from_multipliers(y,margin)
    return {"schema_version":"QCL-S7-04-OPERATIONAL-BOUND-1",
            "status":"QCCC_OPERATIONAL_BOUND_AUDIT_PASS",
            "input_report_sha256":REPORT_HASH,"input_witness_sha256":WITNESS_HASH,
            "certificate_sha256":hashes,
            "certified_margin_lower":str(margin),
            "pairs":[list(p) for p in PAIRS],**bounds,
            "error_convention":"WORST_CASE_HALF_DIAMOND_OVER_ALL_PROMISED_CHANNELS",
            "noise_neighborhood_center":["1/2","1/2"],
            "proof_scope":SCOPE,"optimizer_calls":0,
            "interval_reconstruction_replayed":False,
            "conditional_on_archived_certificates_and_analytic_corollary":True,
            "independent_external_review":False,"novelty_established":False}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    require(a.output.suffix==".json" and not a.output.exists(),"Use a new JSON output")
    result=audit()
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2,allow_nan=False))
