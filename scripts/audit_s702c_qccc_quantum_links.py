#!/usr/bin/env python3
"""Alternative interval reconstruction of the actual archived switch links."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from flint import arb,acb_mat,ctx
from qclab.qcs01_reference_spin_ladder import path_inventory,ladder_columns
from qclab.qcs01_reference_quantum_links import (
    dagger,kraus_half_noise,choi_from_kraus,switch_kraus,switch_choi,
    slot_tensor,packed_columns,link_adjoint,
)
from qclab.qcs01_fo4_ball_certificate import (
    EXPECTED_PAIRS,exact_quaternion_lifts,choi,switch_target,
    herm,matrix,sector_matrices,gram_adjoint,contract_external,pair_hs,
)
from qclab.qcs01_fo4_order_ball_certificate import ordered_slot_product
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from audit_s702b_qccc_causal_coefficients import compare_family,compare_scalar,require
from audit_s607_qccc_evidence import REPORT_HASH,WITNESS_HASH,CERT_SOURCE
from audit_s506_mix_evidence import check_sources
from run_qcs01_qccc_dual_polish import read_dual,hashes as prior_hashes

SCHEMA="QCL-S7-02C-QUANTUM-LINK-AUDIT-1"
REFERENCE_SOURCES={
    "src/qclab/qcs01_reference_spin_ladder.py":"5e8b64fc16423d274f2db35e8a96c948f9831e73a485da1af9190c994677ba7d",
    "scripts/audit_s702a_qccc_schur_basis.py":"7f7157a544cf5500b7cad966361c6311cae869f8e2c6acdcc3c3026f4223e269",
    "src/qclab/qcs01_reference_causal_coefficients.py":"8d6216ab451c60fb5522e7ecc6f4ad90922ab793b1ee1ac05f93a9f45a9a9da1",
    "scripts/audit_s702b_qccc_causal_coefficients.py":"fca94417432fa936a90a04ca286d41b1c8601593bd92e849f5ab0d7448655f9d",
}


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def check_tp(ks,d):
    total=acb_mat(d,d)
    for k in ks:total=total+dagger(k)*k
    return compare_family({0:total},{0:acb_mat([[int(i==j) for j in range(d)] for i in range(d)])})


def reference_pairing(a,b):
    return (dagger(a)*b).trace().real


def compare_channels(lifts,pairs,external):
    ids=sorted({i for pair in pairs for i in pair})
    ks={i:kraus_half_noise(lifts[i]) for i in ids}
    ref={i:choi_from_kraus(ks[i]) for i in ids}
    old={i:choi(lifts[i]) for i in ids}
    channel_entries=tp_entries=target_entries=0
    for i in ids:
        channel_entries+=compare_family({0:ref[i]},{0:old[i]})
        tp_entries+=check_tp(ks[i],2)
    beta=arb(0);old_beta=arb(0)
    for (i,j),y in zip(pairs,external):
        a=switch_choi(ks[i],ks[j])
        b=switch_target(old[i],old[j])
        target_entries+=compare_family({0:a},{0:b})
        tp_entries+=check_tp(tuple(switch_kraus(ks[i],ks[j])),4)
        v=reference_pairing(y,a)
        w=pair_hs(y,b)
        compare_scalar(v,w)
        beta+=v;old_beta+=w
    compare_scalar(beta,old_beta)
    return ref,old,beta,{"channel_count":len(ids),"channel_entries_checked":channel_entries,
                         "switch_target_entries_checked":target_entries,
                         "trace_preservation_entries_checked":tp_entries,
                         "rhs_pairings_checked":len(pairs)}


def audit_links(ref,old,external,pairs,orders,*,on_progress=None):
    columns=ladder_columns(10)
    inventory=path_inventory(10)
    rows=[]
    for order in orders:
        ref_slots=[slot_tensor(order,ref[i],ref[j]) for i,j in pairs]
        old_slots=[ordered_slot_product(order,old[i],old[j]).conjugate() for i,j in pairs]
        for j,pp in inventory.items():
            m=len(pp)
            fs=packed_columns(10,j,columns)
            original=sector_matrices(10,j)
            # Compare each pair individually, rather than relying on
            # possible cancellations in the sum of link adjoints.
            count=0
            for k,(a,b,y) in enumerate(zip(ref_slots,old_slots,external)):
                p=link_adjoint(fs,a,y,m)
                q=contract_external(gram_adjoint(original,b),y,m)
                try:
                    count+=compare_family({j:p},{j:q})
                except ValueError as e:
                    raise ValueError(f"Order {order}, twice_spin {j}, pair {pairs[k]}: {e}") from e
            rows.append({"order":order,"twice_spin":j,"pairs_checked":len(pairs),
                         "complex_entries_checked":count})
            if on_progress:on_progress(rows[-1])
    return rows


def audit(root=ROOT,*,precision_bits=96,orders=ORDER_TYPES,on_progress=None):
    require(type(precision_bits) is int and 80<=precision_bits<=256,"Invalid precision")
    orders=tuple(orders)
    require(bool(orders) and len(set(orders))==len(orders) and set(orders)<=set(ORDER_TYPES),"Invalid order list")
    root=Path(root)
    report=root/"evidence/s653-qccc-dual-polish.json"
    witness=root/"evidence/s653-qccc-dual-polish.dual.npz"
    require(digest(report)==REPORT_HASH and digest(witness)==WITNESS_HASH,"Wrong certified input")
    r=json.loads(report.read_text())
    require(r["source_sha256"]==prior_hashes(),"Source inventory mismatch")
    check_sources(root,r["source_sha256"])
    check_sources(root,CERT_SOURCE)
    check_sources(root,REFERENCE_SOURCES)
    require(r["pairs"]==[list(p) for p in EXPECTED_PAIRS],"Pair inventory mismatch")
    _,y=read_dual(witness,(8,16,16),exact=True)
    old_precision=ctx.prec
    try:
        ctx.prec=precision_bits
        external=tuple(herm(matrix(v)) for v in y)
        ref,old,beta,counts=compare_channels(exact_quaternion_lifts(),EXPECTED_PAIRS,external)
        rows=audit_links(ref,old,external,EXPECTED_PAIRS,orders,on_progress=on_progress)
        switch_beta=str(beta)
    finally:
        ctx.prec=old_precision
    require(digest(report)==REPORT_HASH and digest(witness)==WITNESS_HASH,"Inputs changed")
    full=set(orders)==set(ORDER_TYPES)
    entries=sum(v["complex_entries_checked"] for v in rows)
    require(entries==len(orders)*8*268736 and len(rows)==6*len(orders),"Incomplete comparison")
    source_paths=(*REFERENCE_SOURCES,"src/qclab/qcs01_reference_quantum_links.py",
                  "scripts/audit_s702c_qccc_quantum_links.py")
    return {"schema_version":SCHEMA,"status":"QCCC_QUANTUM_LINK_AUDIT_PASS" if full else "PARTIAL_QUANTUM_LINK_AUDIT_PASS",
            "precision_bits":precision_bits,"orders":list(orders),"pairs":[list(p) for p in EXPECTED_PAIRS],
            "input_report_sha256":REPORT_HASH,"input_witness_sha256":WITNESS_HASH,
            "audit_source_sha256":{p:digest(root/p) for p in source_paths},
            **counts,"reference_switch_rhs_enclosure":switch_beta,
            "order_sector_count":len(rows),"pair_sector_count":len(rows)*8,
            "complex_link_entries_checked":entries,"sector_checks":rows,
            "absolute_component_difference_enclosure_cap":"1/35184372088832",
            "shared_exact_rotation_inventory":True,"shared_flint_arithmetic":True,
            "actual_switch_multipliers_used":True,"full_certificate_reconstructed":False,
            "new_exclusion_certificate":False,"independent_reduction_audit_completed":False,
            "novelty_established":False,"optimizer_calls":0}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--precision-bits",type=int,default=96)
    p.add_argument("--order",choices=ORDER_TYPES,action="append")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    require(a.output.suffix==".json" and not a.output.exists(),"Use a new JSON output")
    result=audit(precision_bits=a.precision_bits,orders=a.order or ORDER_TYPES,
                 on_progress=lambda r:print(json.dumps(r),file=sys.stderr,flush=True))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2,allow_nan=False))
