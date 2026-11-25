#!/usr/bin/env python3
"""Standalone conditional PSD verifier: Python + NumPy only.

The exported enclosures are trusted premises of this verifier.
Their mathematical reconstruction is still FLINT-dependent.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import zipfile

import numpy as np
from s804_integer_psd import A_BITS,certify,require

ORDERS=("AABB","ABAB","ABBA","BAAB","BABA","BBAA")
DIMS=(168,360,300,140,36,4)
PAIRS=[[0,0],[0,34],[3,3],[3,21],[11,5],[11,24],[19,14],[59,59]]
SHIFT=Fraction(-294628837633219,2**55)
SCOPE="QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION"
REPORT_HASH="4caaec3175fc70206899827710bfef72d3e1a4c9cc2b7dba606fabfb1a9a5c03"
WITNESS_HASH="058d654f89d17edd34024451ef1094ce8b919f505eab759204d0d0a3ead1026f"
SCHEMA="QCL-S804-INTEGER-PSD-1"


def digest(p):
    h=sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()


def dyadic(x):
    require(type(x["exponent2"]) is int and -1024<=x["exponent2"]<=1024
            and isinstance(x["mantissa"],str) and len(x["mantissa"])<=512,
            "Invalid endpoint")
    return Fraction(int(x["mantissa"]))*Fraction(2)**x["exponent2"]


def check_manifest(m):
    require(m["schema_version"]=="QCL-S804-PSD-ENCLOSURE-1" and
            m["status"]=="ENCLOSURES_EXPORTED" and m["proof_scope"]==SCOPE and
            m["input_report_sha256"]==REPORT_HASH and m["input_witness_sha256"]==WITNESS_HASH and
            m["pairs"]==PAIRS and m["trace"]==64 and m["eta"]==m["lambda"]==.5 and
            m["a_grid_bits"]==A_BITS and m["coefficient_enclosures_use_flint"] is True and
            m["optimizer_calls"]==0 and 80<=m["precision_bits"]<=256,
            "Enclosure scope or provenance mismatch")
    orders=m["order_types"]
    require(orders and len(set(orders))==len(orders) and set(orders)<=set(ORDERS),
            "Invalid orders")
    expected=[(o,2*j,d,f"sector-{o}-{2*j}.npz") for o in orders for j,d in enumerate(DIMS)]
    require([(r["order"],r["twice_spin"],r["dimension"],r["file"]) for r in m["sectors"]]==expected,
            "Incomplete or inconsistent sector inventory")
    t,b,d=map(dyadic,(m["shift_exact_dyadic"],m["rhs_upper_endpoint"],m["margin_lower_endpoint"]))
    require(t==SHIFT and Fraction(999,10**6)<d<=64*t-b,"Invalid separation margin")
    return d


def read_sector(path,row):
    require(not path.is_symlink() and path.is_file() and path.stat().st_size==row["bytes"]
            and row["bytes"]<=16*1024**2 and digest(path)==row["sha256"],"Sector hash/size mismatch")
    with zipfile.ZipFile(path) as z:
        require(sorted(z.namelist())==["imag.npy","radius.npy","real.npy"] and
                sum(i.file_size for i in z.infolist())<=4*1024**2,"Invalid NPZ inventory")
    with np.load(path,allow_pickle=False) as z:
        result=tuple(z[k] for k in ("real","imag","radius"))
    require(all(a.shape==(row["dimension"],)*2 and a.dtype==np.int64 for a in result),
            "Unexpected array shape or type")
    return result


def verify(folder,progress=lambda x:None):
    manifest=folder/"manifest.json"
    require(manifest.is_file() and not manifest.is_symlink(),"Missing export manifest")
    initial=digest(manifest)
    m=json.loads(manifest.read_text())
    margin=check_manifest(m)
    expected={r["file"] for r in m["sectors"]}
    require({p.name for p in folder.glob("*.npz")}==expected,"Unexpected sector files")
    rows=[]
    for r in m["sectors"]:
        result=certify(*read_sector(folder/r["file"],r))
        row={**r,**result}
        rows.append(row);progress(row)
    require(digest(manifest)==initial and all(digest(folder/r["file"])==r["sha256"] for r in rows),
            "Enclosures changed during verification")
    positive=sum(r["positive_verified"] is True for r in rows)
    full=set(m["order_types"])==set(ORDERS)
    passed=positive==len(rows)
    status=("S804_CONDITIONAL_INTEGER_PSD_PASS" if full and passed else
            "S804_PARTIAL_INTEGER_PSD_PASS" if passed else "S804_INTEGER_PSD_INCONCLUSIVE")
    return {"schema_version":SCHEMA,"status":status,"manifest_sha256":initial,
            "verifier_sha256":digest(Path(__file__).resolve()),
            "integer_core_sha256":digest(Path(__file__).resolve().with_name("s804_integer_psd.py")),
            "proof_scope":SCOPE,"order_types":m["order_types"],"margin_lower":str(margin),
            "sectors_checked":len(rows),"positive_sectors":positive,"sector_checks":rows,
            "full_conditional_psd_pass":full and passed,
            "coefficient_enclosures_independently_reconstructed":False,
            "coefficient_enclosures_use_flint":True,
            "psd_gate_uses_flint":False,"floating_acceptance_gate":False,
            "optimizer_calls":0,"independent_external_review":False,"novelty_established":False}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("enclosures",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    require(a.output.suffix==".json" and not a.output.exists(),"Use fresh JSON output")
    result=verify(a.enclosures.resolve(),progress=lambda x:print(json.dumps(x),flush=True))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps({k:v for k,v in result.items() if k!="sector_checks"},indent=2))


if __name__=="__main__":main()
