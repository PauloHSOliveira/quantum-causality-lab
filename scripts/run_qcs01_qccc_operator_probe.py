#!/usr/bin/env python3
"""S6.4: bounded cache preflight and opt-in numerical probe. No optimization."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from qclab.qcs01_qccc_operator import SCHEMA,cache_capacity,build_qccc_operator,pairing
from qclab.qcs01_qccc_tree import inventory
from qclab.qcs01_qccc_causal import pairing as tree_pairing
from qclab.qcs01_mix_cone import uniform_bypass,mix_trace_audit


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
    paths=("src/qclab/qcs01_qccc_tree.py","src/qclab/qcs01_qccc_causal.py",
           "src/qclab/qcs01_qccc_operator.py","src/qclab/qcs01_mix_operator.py",
           "src/qclab/qcs01_mix_cone.py","src/qclab/qcs01_su2_fo4_causal.py",
           "src/qclab/qcs01_fo4_orbit_system.py","src/qclab/qcs01_fo4_pair_operator.py",
           "scripts/run_qcs01_qccc_operator_probe.py","evidence/basis-35-manifest.json")
    report={"schema_version":SCHEMA,"status":"PREFLIGHT_NO_PROBE",
            "eta":.5,"lambda":.5,"capacity":cap,"tree_inventory":inventory(),
            "source_sha256":{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in paths},
            "optimizer_calls":0,"rigorous_certificate":False,
            "qc_cc_feasibility":"UNKNOWN","qcs01_status":"UNKNOWN"}
    if a.run_probe:
        import numpy as np
        import psutil
        if not cap["within_budget"]:
            p.error("Predicted kernel payload exceeds budget")
        if psutil.virtual_memory().available<(a.cache_limit_mib+1024)*1024**2:
            p.error("Insufficient available memory for cache and headroom")
        proc=psutil.Process()
        start=time.monotonic()
        op=build_qccc_operator(ROOT,pair_count=a.pairs,cache_limit_mib=a.cache_limit_mib)
        build=time.monotonic()-start
        x=uniform_bypass()
        start=time.monotonic()
        f=op.forward(x)
        forward=time.monotonic()-start
        b,t=op.rhs()
        rng=np.random.default_rng(604)
        def rand(v):
            z=rng.normal(size=v.shape)+1j*rng.normal(size=v.shape)
            return (z+z.conj().T)/2
        z={h:{j:rand(v) for j,v in s.items()} for h,s in b.items()}
        y=np.stack([rand(v) for v in t])
        start=time.monotonic()
        h=op.adjoint((z,y))
        adjoint=time.monotonic()-start
        lhs=pairing(f,(z,y))
        rhs=tree_pairing(x,h)
        error=abs(lhs-rhs)
        # Arbitrary Hermitian inputs exercise all directions, including
        # noncausal ones. Reuse the adjoint, not just a feasible fixture.
        u={o:{j:rand(v)/100 for j,v in s.items()} for o,s in x.items()}
        lu=pairing(op.forward(u),(z,y))
        ru=tree_pairing(u,h)
        arbitrary_error=abs(lu-ru)
        causal=max(float(np.linalg.norm(v-b[k][j],"fro"))
                   for k,s in f[0].items() for j,v in s.items())
        trace=mix_trace_audit(x)
        passed=bool(error<=1e-9*max(1.,abs(lhs),abs(rhs)) and
                    arbitrary_error<=1e-9*max(1.,abs(lu),abs(ru)) and
                    causal<=1e-9 and trace["valid_numeric"])
        report.update(status="QCCC_OPERATOR_PROBE_PASS" if passed else "QCCC_OPERATOR_PROBE_FAIL",
                      pairs=[list(v) for v in op.pairs],
                      measured_kernel_payload_bytes=op.kernel_bytes,
                      build_seconds=build,forward_seconds=forward,adjoint_seconds=adjoint,
                      rss_snapshot_mib=proc.memory_info().rss/1024**2,
                      rss_snapshot_not_peak=True,joint_adjoint_error=error,
                      arbitrary_hermitian_adjoint_error=arbitrary_error,
                      max_causal_sector_residual=causal,trace_audit=trace,
                      root_rhs_pairing=tree_pairing(z,b),
                      full_rhs_pairing=pairing((z,y),(b,t)),
                      max_switch_frobenius_residual=max(float(np.linalg.norm(v,"fro")) for v in f[1]-t))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")
    print(json.dumps(report,indent=2,allow_nan=False))
    if report["status"]=="QCCC_OPERATOR_PROBE_FAIL":sys.exit(1)


if __name__=="__main__":
    main()
