#!/usr/bin/env python3
"""Compare alternate ladder-generated Schur columns to the proof basis.

This checks basis construction and physical phase conventions, not
the complete trace/link implementation or a new exclusion certificate.
"""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from flint import arb,ctx
from qclab.qcs01_reference_spin_ladder import (
    path_inventory,ladder_columns,physical_column_reference,
)
from qclab.qcs01_fo4_ball_certificate import _cg_path_column,physical_column
from qclab.qcs01_su2_fo4_causal import paths
from audit_s607_qccc_evidence import REPORT_HASH,CERT_SOURCE
from audit_s506_mix_evidence import check_sources

SCHEMA="QCL-S7-02A-SCHUR-BASIS-AUDIT-1"
CAP_EXPONENT=-45


def require(ok,message):
    if not ok:raise ValueError(message)


def compare_scalar(x,y):
    delta=x-y
    require(delta.lower()<=0<=delta.upper(),"Disjoint coefficient enclosures")
    require(delta.abs_upper()<arb(1)/(2**(-CAP_EXPONENT)),"Coefficient enclosure too wide")


def compare_column(a,b,dimension):
    require(all(type(i) is int and 0<=i<dimension for i in set(a)|set(b)),
            "Invalid row index")
    for i in set(a)|set(b):
        x,y=a.get(i,arb(0)),b.get(i,arb(0))
        try:compare_scalar(x,y)
        except ValueError as e:
            raise ValueError(f"{e}; row={i}; reference={x}; archived={y}") from e
    return len(set(a)|set(b))


def audit_size(n):
    inventory=path_inventory(n)
    require(inventory==paths(n),"Path inventory mismatch")
    cols=ladder_columns(n)
    expected={(p,m) for j,pp in inventory.items() for p in pp for m in range(-j,j+1,2)}
    require(set(cols)==expected and len(cols)==2**n,"Incomplete basis")
    supported=0;physical_supported=0
    for (p,m),col in cols.items():
        try:
            supported+=compare_column(col,_cg_path_column(p,m),2**n)
        except ValueError as e:
            raise ValueError(f"Standard basis n={n}, path={p}, twice_m={m}: {e}") from e
        try:
            physical_supported+=compare_column(physical_column_reference(col,n),
                                               physical_column(p,m),2**n)
        except ValueError as e:
            raise ValueError(f"Physical basis n={n}, path={p}, twice_m={m}: {e}") from e
        compare_scalar(sum((v*v for v in col.values()),arb(0)),arb(1))
    return {"spins":n,"columns":len(cols),"coupling_paths":sum(map(len,inventory.values())),
            "standard_coordinates_checked":4**n,"physical_coordinates_checked":4**n,
            "standard_explicit_union_entries":supported,
            "physical_explicit_union_entries":physical_supported,
            "column_norms_checked":len(cols)}


def audit(root=ROOT,*,precision_bits=96,max_spins=10,on_progress=None):
    require(type(precision_bits) is int and 80<=precision_bits<=256,"Invalid precision")
    require(type(max_spins) is int and 1<=max_spins<=10,"Invalid spin count")
    root=Path(root)
    report=root/"evidence/s653-qccc-dual-polish.json"
    require(sha256(report.read_bytes()).hexdigest()==REPORT_HASH,"Wrong certified report")
    r=json.loads(report.read_text())
    check_sources(root,r["source_sha256"])
    check_sources(root,CERT_SOURCE)
    old=ctx.prec
    try:
        ctx.prec=precision_bits
        rows=[]
        for n in range(1,max_spins+1):
            row=audit_size(n);rows.append(row)
            if on_progress:on_progress(row)
    finally:
        ctx.prec=old
    sources={p:sha256((root/p).read_bytes()).hexdigest() for p in (
        "src/qclab/qcs01_reference_spin_ladder.py","scripts/audit_s702a_qccc_schur_basis.py")}
    return {"schema_version":SCHEMA,
            "status":"QCCC_SCHUR_BASIS_AUDIT_PASS" if max_spins==10 else "PARTIAL_BASIS_AUDIT_PASS",
            "precision_bits":precision_bits,"max_spins":max_spins,
            "input_report_sha256":REPORT_HASH,"audit_source_sha256":sources,
            "standard_coordinates_checked":sum(r["standard_coordinates_checked"] for r in rows),
            "physical_coordinates_checked":sum(r["physical_coordinates_checked"] for r in rows),
            "column_norms_checked":sum(r["column_norms_checked"] for r in rows),
            "absolute_difference_enclosure_cap":"1/35184372088832",
            "sizes":rows,"implicit_zero_coordinates_included":True,
            "full_gram_orthogonality_computed":False,
            "causal_coefficients_reconstructed":False,"link_reconstruction_replayed":False,
            "new_exclusion_certificate":False,"independent_reduction_audit_completed":False,
            "novelty_established":False,"optimizer_calls":0}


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
