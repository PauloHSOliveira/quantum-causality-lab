#!/usr/bin/env python3
"""Interval audit of causal primitive coefficients, not a new proof."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from flint import arb,acb,acb_mat,ctx
from qclab.qcs01_reference_spin_ladder import path_inventory,ladder_columns
from qclab.qcs01_reference_causal_coefficients import overlap,transition_table,reference_adjoints
from qclab.qcs01_fo4_ball_certificate import trace_adjoint,identity_adjoint
from audit_s702a_qccc_schur_basis import compare_scalar,require
from audit_s607_qccc_evidence import REPORT_HASH,CERT_SOURCE
from audit_s506_mix_evidence import check_sources

SCHEMA="QCL-S7-02B-CAUSAL-COEFFICIENTS-AUDIT-1"
LADDER_HASH="5e8b64fc16423d274f2db35e8a96c948f9831e73a485da1af9190c994677ba7d"
BASIS_AUDIT_HASH="7f7157a544cf5500b7cad966361c6311cae869f8e2c6acdcc3c3026f4223e269"


def fixture(inventory,c,salt):
    """Dense exact dyadic Hermitian blocks, including off-diagonal terms."""
    result={}
    for j,pp in inventory.items():
        d=(2**c)*len(pp)
        v=acb_mat(d,d)
        for i in range(d):
            for k in range(i,d):
                re=arb(1+(17*i+31*k+salt+3*j)%127)/128
                im=arb(0) if i==k else arb(1+(13*i+7*k+salt)%63)/128
                v[i,k]=acb(re,im)
                if i!=k:v[k,i]=acb(re,-im)
        result[j]=v
    return result


def compare_family(a,b):
    require(set(a)==set(b),"Sector inventory mismatch")
    count=0
    for j,v in a.items():
        w=b[j]
        require((v.nrows(),v.ncols())==(w.nrows(),w.ncols()),"Shape mismatch")
        for i in range(v.nrows()):
            for k in range(v.ncols()):
                try:
                    compare_scalar(v[i,k].real,w[i,k].real)
                    compare_scalar(v[i,k].imag,w[i,k].imag)
                except ValueError as e:
                    raise ValueError(f"Sector {j}, entry ({i},{k}): {e}") from e
        count+=v.nrows()*v.ncols()
    return count


def audit_overlaps(n):
    parents,children,table=transition_table(n)
    # Test each cross-multiplicity transfer coefficient, not merely
    # a summed matrix image that could hide cancellations.
    trace_count=identity_count=0
    for j,pp in children.items():
        for path in pp:
            p=path[-2]
            for other in pp:
                if other[-2]!=p:continue
                t=sum((table.get((path,p+1-2*b,b),arb(0))*
                       table.get((other,p+1-2*b,b),arb(0)) for b in (0,1)),arb(0))
                w=sum((table.get((path,j,b),arb(0))*
                       table.get((other,j,b),arb(0)) for b in (0,1)),arb(0))
                compare_scalar(t,arb(j+1)/(p+1))
                compare_scalar(w,arb(1))
                trace_count+=1;identity_count+=1
    # Sample the first wrong same-spin parent and a wrong-spin parent
    # at each allowed magnetic weight; exact zeros also follow by
    # orthogonality of the inductively constructed parent basis.
    old=ladder_columns(n-1);new=ladder_columns(n)
    off=0
    for (path,m,bit) in table:
        p=path[-2];u=m-(1-2*bit)
        same=next((q for q in parents[p] if q!=path[:-1]),None)
        different=next((pp[0] for s,pp in parents.items() if s!=p and abs(u)<=s),None)
        for q in (same,different):
            if q is not None:
                compare_scalar(overlap(new[path,m],old[q,u],bit),arb(0))
                off+=1
    return {"allowed_magnetic_overlaps":len(table),"trace_coefficients_checked":trace_count,
            "identity_coefficients_checked":identity_count,"sampled_wrong_parent_overlaps":off}


def audit_size(n):
    row=audit_overlaps(n)
    parents,children=path_inventory(n-1),path_inventory(n)
    controls=2 if n==10 else 1
    trace_control=n==10
    y=fixture(parents,1,n)
    z=fixture(children,1,n+101)
    t,w=reference_adjoints(n,y,z,controls=controls,trace_control=trace_control)
    tc=compare_family(t,trace_adjoint(y,n,controls,trace_control))
    ic=compare_family(w,identity_adjoint(z,n-1))
    return {"spins":n,"trace_controls":controls,"trace_final_control":trace_control,
            **row,"trace_matrix_entries_checked":tc,"identity_matrix_entries_checked":ic}


def audit(root=ROOT,*,precision_bits=96,max_spins=10,on_progress=None):
    require(type(precision_bits) is int and 80<=precision_bits<=256,"Invalid precision")
    require(type(max_spins) is int and 2<=max_spins<=10,"Invalid spin count")
    root=Path(root)
    report=root/"evidence/s653-qccc-dual-polish.json"
    require(sha256(report.read_bytes()).hexdigest()==REPORT_HASH,"Wrong certified report")
    check_sources(root,json.loads(report.read_text())["source_sha256"])
    check_sources(root,CERT_SOURCE)
    check_sources(root,{"src/qclab/qcs01_reference_spin_ladder.py":LADDER_HASH,
                        "scripts/audit_s702a_qccc_schur_basis.py":BASIS_AUDIT_HASH})
    old=ctx.prec
    try:
        ctx.prec=precision_bits
        rows=[]
        for n in range(2,max_spins+1):
            row=audit_size(n);rows.append(row)
            if on_progress:on_progress(row)
    finally:
        ctx.prec=old
    names=("src/qclab/qcs01_reference_causal_coefficients.py",
           "src/qclab/qcs01_reference_spin_ladder.py",
           "scripts/audit_s702a_qccc_schur_basis.py",
           "scripts/audit_s702b_qccc_causal_coefficients.py")
    keys=("allowed_magnetic_overlaps","trace_coefficients_checked","identity_coefficients_checked",
          "sampled_wrong_parent_overlaps","trace_matrix_entries_checked","identity_matrix_entries_checked")
    return {"schema_version":SCHEMA,
            "status":"QCCC_CAUSAL_COEFFICIENT_AUDIT_PASS" if max_spins==10 else "PARTIAL_CAUSAL_AUDIT_PASS",
            "precision_bits":precision_bits,"max_spins":max_spins,
            "input_report_sha256":REPORT_HASH,
            "audit_source_sha256":{p:sha256((root/p).read_bytes()).hexdigest() for p in names},
            **{k:sum(r[k] for r in rows) for k in keys},"sizes":rows,
            "absolute_difference_enclosure_cap":"1/35184372088832",
            "off_path_zeros_exhaustively_enumerated":False,
            "actual_witness_causal_adjoint_reconstructed":False,
            "link_reconstruction_replayed":False,"new_exclusion_certificate":False,
            "independent_reduction_audit_completed":False,"novelty_established":False,"optimizer_calls":0}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--precision-bits",type=int,default=96)
    p.add_argument("--max-spins",type=int,default=10)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    require(a.output.suffix==".json" and not a.output.exists(),"Use a new JSON output")
    result=audit(precision_bits=a.precision_bits,max_spins=a.max_spins,
                 on_progress=lambda r:print(json.dumps(r),file=sys.stderr,flush=True))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2,allow_nan=False))
