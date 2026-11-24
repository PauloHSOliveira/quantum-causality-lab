#!/usr/bin/env python3
"""S6.5.2: verified QC-CC warm start and optimizer-free numerical replay."""
from __future__ import annotations
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
import numpy as np
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_fo4_augmented import _limits
from qclab.qcs01_su2_fo4_causal import zero
from qclab.qcs01_qccc_causal import rhs as causal_rhs
from qclab.qcs01_mix_cone import mix_trace_audit
from qclab.qcs01_qccc_operator import build_qccc_operator, cache_capacity
from qclab.qcs01_qccc_augmented import residual_metrics, dual_metrics
from qclab.qcs01_qccc_continuation import SCHEMA, run
import run_qcs01_qccc_augmented as original


SOURCES=("src/qclab/qcs01_qccc_continuation.py","scripts/run_qcs01_qccc_continuation.py")
SEARCH_KEYS=("outer","inner","rho","rho_max","growth","progress_ratio","max_seconds")


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def hashes():
    return {**original.hashes(),**{p:digest(ROOT/p) for p in SOURCES}}


def write_report(path,report):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")


def require(condition,message):
    if not condition:raise ValueError(message)


def guarded_operator(config):
    import psutil
    cap=cache_capacity(config["pair_count"],config["cache_limit_mib"])
    require(cap["within_budget"],"Kernel payload exceeds cache budget")
    require(psutil.virtual_memory().available >= (config["cache_limit_mib"]+1024)*1024**2,
            "Insufficient memory headroom")
    return build_qccc_operator(ROOT,pair_count=config["pair_count"],cache_limit_mib=config["cache_limit_mib"])


def load_origin(path):
    path=Path(path)
    report_hash=digest(path)
    checked=original.replay(path)
    require(checked["valid_provenance"] and checked["numerical_witness_verified"],"Origin replay failed")
    require(digest(path)==report_hash,"Origin report changed during replay")
    r=json.loads(path.read_text())
    witness=path.parent/r["witness_file"]
    require(digest(witness)==r["witness_sha256"],"Origin witness changed after replay")
    with np.load(witness,allow_pickle=False) as a:
        x={o:{j:a[f"primal_{o}_{j}"] for j in zero(10,2)} for o in ORDER_TYPES}
        z={h:{j:a[f"dual_history_{h}_{j}"] for j in s} for h,s in causal_rhs().items()}
        y=a["dual_switch"]
    require(digest(witness)==r["witness_sha256"],"Origin witness changed during loading")
    metadata={"report_file":path.name,"report_sha256":report_hash,
              "witness_file":witness.name,"witness_sha256":r["witness_sha256"],
              "seed_rule":"VERIFIED_FINAL_PRIMAL_AND_BEST_ARCHIVED_CAUSAL_DUAL",
              "exact_checkpoint_restart":False}
    return r,x,(z,y),metadata


def save_result(path,op,result,config):
    witness=path.with_suffix(".qccc.npz")
    require(not path.exists() and not witness.exists(),"Use new artifact paths")
    arrays={f"primal_{o}_{j}":v for o,b in result["primal"].items() for j,v in b.items()}
    z,y=result["dual_direction"]
    arrays["dual_switch"]=y
    arrays.update({f"dual_history_{h}_{j}":v for h,s in z.items() for j,v in s.items()})
    path.parent.mkdir(parents=True,exist_ok=True)
    with witness.open("xb") as f:
        np.savez_compressed(f,**arrays)
    report={k:v for k,v in result.items() if k not in ("primal","dual_direction")}
    report.update(schema_version=SCHEMA,order_types=list(ORDER_TYPES),eta=.5,**{"lambda":.5},
                  pairs=[list(p) for p in op.pairs],config=config,source_sha256=hashes(),
                  kernel_cache_bytes=op.kernel_bytes,witness_file=witness.name,witness_sha256=digest(witness),
                  status="NUMERIC_SEPARATION_CANDIDATE" if result["best_dual"]["numeric_separation_candidate"] else "NO_POSITIVE_MARGIN_FOUND",
                  rigorous_certificate=False,qc_cc_feasibility="UNKNOWN",qcs01_status="UNKNOWN",
                  pairing_convention="UNSCALED_REAL_FROBENIUS_TWICE_SPIN_KEYS_ADAPTIVE_ROOT_RHS")
    write_report(path,report)
    return report


def replay(path):
    r=json.loads(path.read_text())
    require(r["schema_version"]==SCHEMA and r["source_sha256"]==hashes(),"Source provenance mismatch")
    require(r["order_types"]==list(ORDER_TYPES) and r["eta"]==r["lambda"]==.5
            and r["pairing_convention"]=="UNSCALED_REAL_FROBENIUS_TWICE_SPIN_KEYS_ADAPTIVE_ROOT_RHS"
            and r["rigorous_certificate"] is False and r["qc_cc_feasibility"]==r["qcs01_status"]=="UNKNOWN",
            "Scope mismatch")
    cfg=r["config"]
    _limits(**{k:cfg[k] for k in SEARCH_KEYS})
    name=r["witness_file"]
    require(Path(name).name==name and name.endswith(".qccc.npz"),"Invalid witness name")
    witness=path.parent/name
    require(witness.stat().st_size<=64*1024**2 and digest(witness)==r["witness_sha256"],"Witness hash/size mismatch")
    with zipfile.ZipFile(witness) as archive:
        require(sum(i.file_size for i in archive.infolist())<=128*1024**2,"Expanded witness too large")
    op=guarded_operator(cfg)
    require(r["pairs"]==[list(p) for p in op.pairs] and r["kernel_cache_bytes"]==op.kernel_bytes,"Pair/cache mismatch")
    primal_template=zero(10,2)
    causal_template=causal_rhs()
    with np.load(witness,allow_pickle=False) as a:
        expected={f"primal_{o}_{j}" for o in ORDER_TYPES for j in primal_template}
        expected|={f"dual_history_{h}_{j}" for h,s in causal_template.items() for j in s}
        expected.add("dual_switch")
        require(set(a.files)==expected and len(a.files)==len(expected),"Unexpected witness arrays")
        def get(key,shape):
            v=a[key]
            require(v.dtype==np.complex128 and v.shape==shape and np.isfinite(v).all(),"Invalid witness array: "+key)
            require(np.linalg.norm(v-v.swapaxes(-1,-2).conj())<=1e-9,"Non-Hermitian array: "+key)
            return v
        x={o:{j:get(f"primal_{o}_{j}",v.shape) for j,v in primal_template.items()} for o in ORDER_TYPES}
        z={h:{j:get(f"dual_history_{h}_{j}",v.shape) for j,v in s.items()} for h,s in causal_template.items()}
        y=get("dual_switch",op.target.shape)
    # Recompute the cold witness independently; a valid warm report must
    # also retain its actual seed and source artifacts in the same directory.
    meta=r["origin"]
    origin_name=meta["report_file"]
    require(Path(origin_name).name==origin_name and origin_name.endswith(".json"),"Invalid origin name")
    cold,_,seed,expected_meta=load_origin(path.parent/origin_name)
    require(meta==expected_meta and cold["pairs"]==r["pairs"],"Origin provenance mismatch")
    seed_metrics=dual_metrics(op,seed)
    for k in ("direction_norm","raw_dual_margin","signed_numeric_lower_bound","weighted_spectral_floor","rhs_pairing","causal_rhs_pairing","switch_rhs_pairing"):
        require(np.isclose(seed_metrics[k],r["seed_dual"][k],rtol=1e-7,atol=1e-9),"Seed metric mismatch: "+k)
    trace=mix_trace_audit(x)
    require(trace["valid_numeric"],"Invalid final numerical trace slice")
    d=dual_metrics(op,(z,y))
    require(d["signed_numeric_lower_bound"]>=seed_metrics["signed_numeric_lower_bound"]-1e-9,"Best direction regressed below seed")
    final=residual_metrics(op.residual(x))
    for key in ("direction_norm","raw_dual_margin","signed_numeric_lower_bound","weighted_spectral_floor","rhs_pairing","causal_rhs_pairing","switch_rhs_pairing"):
        require(np.isclose(d[key],r["best_dual"][key],rtol=1e-7,atol=1e-9),"Dual metric mismatch: "+key)
    for key in ("residual_norm","causal_norm","switch_norm","max_causal_residual","max_switch_frobenius_residual"):
        require(np.isclose(final[key],r["final"][key],rtol=1e-7,atol=1e-9),"Final residual mismatch: "+key)
    for order in ORDER_TYPES:
        require(np.isclose(trace["branch_weights"][order],r["primal_trace_audit"]["branch_weights"][order],atol=1e-9,rtol=1e-7),"Branch weight mismatch")
    status="NUMERIC_SEPARATION_CANDIDATE" if d["numeric_separation_candidate"] else "NO_POSITIVE_MARGIN_FOUND"
    require(r["status"]==status,"Status mismatch")
    return {"valid_provenance":True,"numerical_witness_verified":True,"status":status,
            "best_dual":d,"final":final,"primal_trace_audit":trace,"verifier_search_calls":0,
            "optimization_history_verified":False,"origin_independently_replayed":True,"rigorous_certificate":False,
            "qc_cc_feasibility":"UNKNOWN","qcs01_status":"UNKNOWN"}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--pairs",type=int,default=8)
    p.add_argument("--cache-limit-mib",type=int,default=384)
    p.add_argument("--outer",type=int,default=5)
    p.add_argument("--inner",type=int,default=30)
    p.add_argument("--rho",type=float,default=1.)
    p.add_argument("--rho-max",type=float,default=100.)
    p.add_argument("--growth",type=float,default=2.)
    p.add_argument("--progress-ratio",type=float,default=.75)
    p.add_argument("--max-seconds",type=float,default=180.)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--resume",type=Path)
    mode.add_argument("--verify",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.output.suffix!=".json" or a.output.exists():p.error("Use a new JSON output")
    if a.verify:
        report=replay(a.verify)
        write_report(a.output,report)
    else:
        cfg={"pair_count":a.pairs,"cache_limit_mib":a.cache_limit_mib,**{k:getattr(a,k) for k in SEARCH_KEYS}}
        _limits(**{k:cfg[k] for k in SEARCH_KEYS})
        cap=cache_capacity(a.pairs,a.cache_limit_mib)
        if a.resume:
            require(not a.output.with_suffix(".qccc.npz").exists(),"Witness path exists")
            require(a.resume.resolve().parent==a.output.resolve().parent,"Keep origin and continuation in the same directory")
            origin,x,seed,meta=load_origin(a.resume)
            require(origin["config"]["pair_count"]==cfg["pair_count"],"Origin pair count mismatch")
            op=guarded_operator(cfg)
            require(origin["pairs"]==[list(p) for p in op.pairs],"Origin pair inventory mismatch")
            result=run(op,initial_primal=x,seed_direction=seed,**{k:cfg[k] for k in SEARCH_KEYS},
                       on_progress=lambda row:print(json.dumps(row,allow_nan=False),file=sys.stderr,flush=True))
            result["origin"]=meta
            report=save_result(a.output,op,result,cfg)
        else:
            report={"schema_version":SCHEMA,"status":"PREFLIGHT_NO_SEARCH","config":cfg,"capacity":cap,
                    "optimizer_calls":0,"rigorous_certificate":False,"qc_cc_feasibility":"UNKNOWN","qcs01_status":"UNKNOWN"}
            write_report(a.output,report)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
