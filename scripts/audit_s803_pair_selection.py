#!/usr/bin/env python3
"""Exact pair selection audit, without optimization or PSD reconstruction."""
import argparse
from collections import Counter
from pathlib import Path
from types import SimpleNamespace
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from qclab.exact import rotations_icosahedron,matmul3,transpose3,identity3
from qclab.qcs01_fo4_orbit_system import orbit_partition
from qclab.qcs01_fo4_fw import pair_selection
from audit_s704_qccc_error_bound import PAIRS,REPORT_HASH,WITNESS_HASH,digest,require


def indices(count,n=77):
    require(type(count) is int and 1<=count<=n,"Invalid pair count")
    return (0,) if count==1 else tuple(i*(n-1)//(count-1) for i in range(count))


def order(a):
    ident=identity3()
    p=ident
    for k in range(1,6):
        p=matmul3(p,a)
        if p==ident:return k
    raise ValueError("Unexpected rotation order")


def trace(a):
    return str(sum(a[i][i] for i in range(3)).a),str(sum(a[i][i] for i in range(3)).b)


def characterize(rotations,pair,sizes):
    i,j=pair
    a,b=rotations[i],rotations[j]
    ab=matmul3(a,b);ba=matmul3(b,a)
    return {"pair":list(pair),"orbit_size":sizes[pair],
            "rotation_orders":[order(a),order(b)],
            "same_channel":i==j,"contains_identity":identity3() in (a,b),
            "channels_commute":ab==ba,
            "relative_rotation_order":order(matmul3(transpose3(a),b)),
            "product_rotation_order":order(ab),
            "rotation_trace_qsqrt5":[list(trace(a)),list(trace(b))]}


def audit(root=ROOT):
    root=Path(root);e=root/"evidence"
    raw=(e/"s653-qccc-dual-polish.json").read_bytes()
    require(digest(raw)==REPORT_HASH,"Unexpected report")
    report=json.loads(raw)
    require(report["pairs"]==[list(p) for p in PAIRS] and
            report["witness_sha256"]==WITNESS_HASH,"Wrong frozen inventory")
    rotations=rotations_icosahedron()
    reps,owner,conjugator=orbit_partition()
    require(len(rotations)==60 and len(reps)==77,"Unexpected exact inventory")
    sizes=Counter(p for row in owner for p in row)
    require(sum(sizes.values())==3600 and set(sizes)==set(reps),"Incomplete orbit coverage")
    system=SimpleNamespace(representatives=reps)
    samples={}
    for n in (4,6,8,10):
        ix=indices(n,len(reps))
        pairs=tuple(reps[k] for k in ix)
        require(pairs==pair_selection(system,n),"Selection mismatch")
        samples[str(n)]={"indices":list(ix),"pairs":[list(p) for p in pairs]}
    require(tuple(map(tuple,samples["8"]["pairs"]))==PAIRS,"Archived pairs not reproduced")
    return {"schema_version":"QCL-S8-03-PAIR-SELECTION-1",
            "status":"S803_PAIR_SELECTION_AUDIT_PASS",
            "input_report_sha256":REPORT_HASH,"input_witness_sha256":WITNESS_HASH,
            "rotation_count":60,"ordered_pair_count":3600,"orbit_count":77,
            "orbit_size_histogram":{str(k):v for k,v in sorted(Counter(sizes.values()).items())},
            "selection_rule":"floor(k*(77-1)/(n-1)), k=0..n-1, n>=2",
            "selection_depends_on_optimizer":False,"samples":samples,
            "certified_pairs":[characterize(rotations,p,sizes) for p in PAIRS],
            "minimum_pair_count_established":False,"optimizer_calls":0,
            "new_exclusion_certificate":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    require(a.output.suffix==".json" and not a.output.exists(),"Use new JSON output")
    result=audit()
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2,allow_nan=False))
