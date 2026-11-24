#!/usr/bin/env python3
"""S6.5.3: adaptive fixed-switch dual refinement and optimizer-free replay."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
import numpy as np
import run_qcs01_qccc_continuation as continuation
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_qccc_causal import rhs as causal_rhs
from qclab.qcs01_qccc_augmented import dual_metrics
from qclab.qcs01_qccc_dual_polish import SCHEMA, run, validate_settings

require=continuation.require
digest=continuation.digest
write_report=continuation.write_report
guarded_operator=continuation.guarded_operator


def hashes():
    return {**continuation.hashes(),**{p:digest(ROOT/p) for p in (
        "src/qclab/qcs01_mix_dual_polish.py",
        "src/qclab/qcs01_qccc_dual_polish.py","scripts/run_qcs01_qccc_dual_polish.py")}}


def read_dual(path, switch_shape, *, exact=False):
    require(path.stat().st_size<=64*1024**2,"Oversized dual archive")
    with zipfile.ZipFile(path) as archive:
        require(sum(i.file_size for i in archive.infolist())<=128*1024**2,"Oversized expanded archive")
    template=causal_rhs()
    keys={f"dual_history_{h}_{j}" for h,s in template.items() for j in s}
    keys.add("dual_switch")
    with np.load(path,allow_pickle=False) as a:
        require(keys.issubset(a.files) and len(set(a.files))==len(a.files),"Missing or duplicate dual arrays")
        require(not exact or set(a.files)==keys,"Unexpected polished dual arrays")
        def get(key,shape):
            v=a[key]
            require(v.dtype==np.complex128 and v.shape==shape and np.isfinite(v).all(),"Invalid dual: "+key)
            require(np.linalg.norm(v-v.swapaxes(-1,-2).conj())<=1e-9,"Non-Hermitian dual: "+key)
            return v
        return ({h:{j:get(f"dual_history_{h}_{j}",v.shape) for j,v in s.items()} for h,s in template.items()},
                get("dual_switch",switch_shape))


def load_seed(path):
    report_hash=digest(path)
    checked=continuation.replay(path)
    require(checked["valid_provenance"] and checked["numerical_witness_verified"] and checked["origin_independently_replayed"],"Origin replay failed")
    require(digest(path)==report_hash,"Origin report changed during replay")
    r=json.loads(path.read_text())
    witness=path.parent/r["witness_file"]
    require(digest(witness)==r["witness_sha256"],"Origin witness changed after replay")
    seed=read_dual(witness,(len(r["pairs"]),16,16))
    require(digest(witness)==r["witness_sha256"],"Origin witness changed during loading")
    meta={"report_file":path.name,"report_sha256":report_hash,
          "witness_file":witness.name,"witness_sha256":digest(witness)}
    return r,seed,meta


def save_result(path,op,result,cfg,meta):
    witness=path.with_suffix(".dual.npz")
    require(not path.exists() and not witness.exists(),"Use new artifact paths")
    z,y=result["dual_direction"]
    arrays={f"dual_history_{h}_{j}":v for h,s in z.items() for j,v in s.items()}
    arrays["dual_switch"]=y
    path.parent.mkdir(parents=True,exist_ok=True)
    with witness.open("xb") as f:
        np.savez_compressed(f,**arrays)
    report={k:v for k,v in result.items() if k!="dual_direction"}
    report.update(schema_version=SCHEMA,config=cfg,order_types=list(ORDER_TYPES),
                  eta=.5,**{"lambda":.5},pairs=[list(p) for p in op.pairs],
                  kernel_cache_bytes=op.kernel_bytes,source_sha256=hashes(),origin=meta,
                  witness_file=witness.name,witness_sha256=digest(witness),
                  pairing_convention="UNSCALED_REAL_FROBENIUS_TWICE_SPIN_KEYS_ADAPTIVE_ROOT_RHS",
                  fixed_switch_multiplier=True,
                  status="NUMERIC_SEPARATION_CANDIDATE" if result["best_dual"]["numeric_separation_candidate"] else "NO_POSITIVE_MARGIN_FOUND",
                  rigorous_certificate=False,qc_cc_feasibility="UNKNOWN",qcs01_status="UNKNOWN")
    write_report(path,report)
    return report


def replay(path):
    r=json.loads(path.read_text())
    require(r["schema_version"]==SCHEMA and r["source_sha256"]==hashes(),"Source provenance mismatch")
    require(r["eta"]==r["lambda"]==.5 and r["order_types"]==list(ORDER_TYPES)
            and r["pairing_convention"]=="UNSCALED_REAL_FROBENIUS_TWICE_SPIN_KEYS_ADAPTIVE_ROOT_RHS"
            and r["fixed_switch_multiplier"] is True and r["rigorous_certificate"] is False
            and r["qc_cc_feasibility"]==r["qcs01_status"]=="UNKNOWN","Scope mismatch")
    cfg=r["config"]
    validate_settings(**{k:cfg[k] for k in ("iterations","target","max_step","max_seconds")})
    name=r["origin"]["report_file"]
    require(Path(name).name==name,"Invalid origin name")
    origin_path=path.parent/name
    require(digest(origin_path)==r["origin"]["report_sha256"],"Origin report hash mismatch")
    origin,seed,meta=load_seed(origin_path)
    require(meta==r["origin"] and origin["pairs"]==r["pairs"],"Origin provenance mismatch")
    name=r["witness_file"]
    require(Path(name).name==name and name.endswith(".dual.npz"),"Invalid witness name")
    witness=path.parent/name
    require(witness.stat().st_size<=64*1024**2 and digest(witness)==r["witness_sha256"],"Witness hash/size mismatch")
    op=guarded_operator(cfg)
    require(r["pairs"]==[list(p) for p in op.pairs] and r["kernel_cache_bytes"]==op.kernel_bytes,"Pair/cache mismatch")
    z,y=read_dual(witness,op.target.shape,exact=True)
    require(digest(witness)==r["witness_sha256"],"Polished witness changed during loading")
    require(np.array_equal(y,seed[1]),"Shared switch multiplier changed")
    initial=dual_metrics(op,seed)
    final=dual_metrics(op,(z,y))
    for actual,reported in ((initial,r["seed_dual"]),(final,r["best_dual"])):
        for key in ("direction_norm","raw_dual_margin","signed_numeric_lower_bound","weighted_spectral_floor","rhs_pairing","causal_rhs_pairing","switch_rhs_pairing"):
            require(np.isclose(actual[key],reported[key],rtol=1e-7,atol=1e-9),"Dual metric mismatch: "+key)
    require(final["raw_dual_margin"]>=initial["raw_dual_margin"]-1e-9,"Raw margin decreased")
    status="NUMERIC_SEPARATION_CANDIDATE" if final["numeric_separation_candidate"] else "NO_POSITIVE_MARGIN_FOUND"
    require(status==r["status"],"Status mismatch")
    return {"valid_provenance":True,"numerical_witness_verified":True,"status":status,
            "seed_dual":initial,"best_dual":final,"fixed_switch_multiplier_verified":True,
            "origin_numerically_replayed":True,"verifier_search_calls":0,
            "optimization_history_verified":False,"rigorous_certificate":False,
            "qc_cc_feasibility":"UNKNOWN","qcs01_status":"UNKNOWN"}


def main():
    p=argparse.ArgumentParser()
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--polish",type=Path)
    mode.add_argument("--verify",type=Path)
    p.add_argument("--iterations",type=int,default=1000)
    p.add_argument("--target",type=float,default=.002)
    p.add_argument("--max-step",type=float,default=.1)
    p.add_argument("--max-seconds",type=float,default=600.)
    p.add_argument("--cache-limit-mib",type=int,default=384)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.output.suffix!=".json" or a.output.exists():p.error("Use a new JSON output")
    if a.verify:
        report=replay(a.verify)
        write_report(a.output,report)
    else:
        require(a.polish.resolve().parent==a.output.resolve().parent,"Keep source and result in the same evidence directory")
        require(not a.output.with_suffix(".dual.npz").exists(),"Witness path exists")
        cfg={k:getattr(a,k) for k in ("iterations","target","max_step","max_seconds","cache_limit_mib")}
        validate_settings(**{k:cfg[k] for k in ("iterations","target","max_step","max_seconds")})
        origin,seed,meta=load_seed(a.polish)
        cfg["pair_count"]=len(origin["pairs"])
        op=guarded_operator(cfg)
        require(origin["pairs"]==[list(p) for p in op.pairs],"Origin pair mismatch")
        result=run(op,**{"seed":seed,**{k:cfg[k] for k in ("iterations","target","max_step","max_seconds")}},
                   on_progress=lambda row:print(json.dumps(row,allow_nan=False),file=sys.stderr,flush=True))
        report=save_result(a.output,op,result,cfg,meta)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
