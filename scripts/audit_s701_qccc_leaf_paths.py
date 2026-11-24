#!/usr/bin/env python3
"""S7.1: alternative path-wise interval check of the adaptive causal adjoint.

This is a cross-check of the assembly of the adjoint, not a new
independent certificate of the links, Schur basis or theorem.
"""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))

from flint import arb,ctx
from qclab.qcs01_qccc_tree import histories
from qclab.qcs01_qccc_ball_certificate import convert_tree,adaptive_adjoint_ball
from qclab.qcs01_fo4_ball_certificate import causal_adjoint_ball
from audit_s607_qccc_evidence import REPORT_HASH,WITNESS_HASH,CERT_SOURCE
from audit_s506_mix_evidence import check_sources
from run_qcs01_qccc_dual_polish import read_dual,hashes as prior_hashes

SCHEMA="QCL-S7-01-QCCC-LEAF-PATH-AUDIT-1"


def require(ok,message):
    if not ok:raise ValueError(message)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def path_adjoint(z,a=2,b=2):
    """Use the fixed-order chain adjoint on ancestor multipliers only."""
    levels=histories(a,b)
    n=a+b
    require(n in (1,2,4),"Path reference supports one, two or four slots")
    require(set(z)=={h for level in levels for h in level},"History mismatch")
    return {h:causal_adjoint_ball(tuple(z[h[:k]] for k in range(n+1)),n_slots=n)
            for h in levels[-1]}


def compare_sector(a,b):
    require((a.nrows(),a.ncols())==(b.nrows(),b.ncols()),"Sector shape mismatch")
    delta=a-b
    cap=arb(1)/(2**50)
    for i in range(delta.nrows()):
        for j in range(delta.ncols()):
            v=delta[i,j]
            require(v.real.lower()<=0<=v.real.upper()
                    and v.imag.lower()<=0<=v.imag.upper(),
                    "Path and tree enclosures do not overlap")
            require(v.abs_upper()<cap,"Difference enclosure too wide")
    return delta.nrows()*delta.ncols()


def compare_adjoint(z,a=2,b=2,*,precision_bits=96):
    require(type(precision_bits) is int and 80<=precision_bits<=256,"Invalid precision")
    old=ctx.prec
    try:
        ctx.prec=precision_bits
        tree=convert_tree(z,a,b)
        shared=adaptive_adjoint_ball(tree,a,b)
        separate=path_adjoint(tree,a,b)
        require(set(shared)==set(separate),"Leaf inventory mismatch")
        rows=[]
        for h in sorted(shared):
            require(set(shared[h])==set(separate[h]),"Spin inventory mismatch")
            for j in sorted(shared[h]):
                n=compare_sector(shared[h][j],separate[h][j])
                rows.append({"history":h,"twice_spin":j,"matrix_entries":n})
        return {"precision_bits":precision_bits,"sector_count":len(rows),
                "complex_entries_checked":sum(v["matrix_entries"] for v in rows),
                "absolute_difference_enclosure_cap":"1/1125899906842624",
                "sector_checks":rows}
    finally:
        ctx.prec=old


def audit(root=ROOT,*,precision_bits=96):
    root=Path(root)
    report=root/"evidence/s653-qccc-dual-polish.json"
    witness=root/"evidence/s653-qccc-dual-polish.dual.npz"
    require(digest(report)==REPORT_HASH and digest(witness)==WITNESS_HASH,
            "Expected certified report and witness")
    r=json.loads(report.read_text())
    require(r["source_sha256"]==prior_hashes(),"Numeric source inventory mismatch")
    check_sources(root,r["source_sha256"])
    check_sources(root,CERT_SOURCE)
    z,_=read_dual(witness,(8,16,16),exact=True)
    require(digest(witness)==WITNESS_HASH,"Witness changed during loading")
    result=compare_adjoint(z,precision_bits=precision_bits)
    require(result["sector_count"]==36 and result["complex_entries_checked"]==1612416,
            "Incomplete full-layout comparison")
    require(digest(report)==REPORT_HASH and digest(witness)==WITNESS_HASH,
            "Inputs changed during audit")
    return {"schema_version":SCHEMA,"status":"QCCC_LEAF_PATH_AUDIT_PASS",
            "input_report_sha256":REPORT_HASH,"input_witness_sha256":WITNESS_HASH,
            "audit_source_sha256":digest(Path(__file__)),**result,
            "optimizer_calls":0,"new_exclusion_certificate":False,
            "link_reconstruction_replayed":False,"independent_reduction_audit_completed":False,
            "novelty_established":False}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--precision-bits",type=int,default=96)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    require(a.output.suffix==".json" and not a.output.exists(),"Use a new JSON output")
    result=audit(precision_bits=a.precision_bits)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2,allow_nan=False))
