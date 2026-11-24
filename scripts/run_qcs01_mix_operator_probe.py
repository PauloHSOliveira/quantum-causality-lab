#!/usr/bin/env python3
"""S5.3: preflight and opt-in timing probe, no optimization."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from qclab.qcs01_mix_operator import SCHEMA, cache_capacity, build_mix_operator, pairing
from qclab.qcs01_mix_cone import uniform_bypass, mix_trace_audit


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--pairs",type=int,default=8)
    p.add_argument("--cache-limit-mib",type=int,default=384)
    p.add_argument("--run-probe",action="store_true")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.output.suffix!=".json" or a.output.exists():
        p.error("Use a new JSON output path")
    cap=cache_capacity(a.pairs,a.cache_limit_mib)
    report={"schema_version":SCHEMA,"status":"PREFLIGHT_NO_PROBE",
            "eta":.5,"lambda":.5,"capacity":cap,"optimizer_calls":0,
            "rigorous_certificate":False,"mix_feasibility":"UNKNOWN",
            "qcs01_status":"UNKNOWN"}
    if a.run_probe:
        import numpy as np
        import psutil
        from qclab.qcs01_su2_fo4_causal import hs
        if not cap["within_budget"]:
            p.error("Predicted kernel payload exceeds budget")
        if psutil.virtual_memory().available < (a.cache_limit_mib+1024)*1024**2:
            p.error("Insufficient available memory for configured cache and headroom")
        proc=psutil.Process()
        start=time.monotonic()
        op=build_mix_operator(ROOT,pair_count=a.pairs,cache_limit_mib=a.cache_limit_mib)
        build=time.monotonic()-start
        x=uniform_bypass()
        start=time.monotonic()
        f=op.forward(x)
        forward=time.monotonic()-start
        # Deterministic nonzero dual across all causal and switch spaces.
        rng=np.random.default_rng(503)
        def rand(v):
            z=rng.normal(size=v.shape)+1j*rng.normal(size=v.shape)
            return (z+z.conj().T)/2
        z={o:tuple({j:rand(v) for j,v in stage.items()} for stage in family)
           for o,family in f[0].items()}
        y=np.stack([rand(v) for v in f[1]])
        start=time.monotonic()
        h=op.adjoint((z,y))
        adjoint=time.monotonic()-start
        lhs=pairing(f,(z,y))
        rhs=sum(hs(x[o],h[o]).real for o in x)
        error=abs(lhs-rhs)
        causal=max(float(np.linalg.norm(v,"fro")) for family in f[0].values()
                   for stage in family for v in stage.values())
        trace=mix_trace_audit(x)
        residual=f[1]-op.target
        passed=bool(error<=1e-9*max(1.,abs(lhs),abs(rhs)) and causal<=1e-9 and trace["valid_numeric"])
        report.update(status="MIX_OPERATOR_PROBE_PASS" if passed else "MIX_OPERATOR_PROBE_FAIL",
                      pairs=[list(v) for v in op.pairs],measured_kernel_payload_bytes=op.kernel_bytes,
                      build_seconds=build,forward_seconds=forward,adjoint_seconds=adjoint,
                      rss_snapshot_mib=proc.memory_info().rss/1024**2,
                      rss_snapshot_not_peak=True,joint_adjoint_error=error,
                      max_causal_sector_residual=causal,trace_audit=trace,
                      max_switch_frobenius_residual=max(float(np.linalg.norm(v,"fro")) for v in residual))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
