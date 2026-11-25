#!/usr/bin/env python3
"""Reconstruct the archived certificate with integer intervals; no FLINT."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import importlib.abc
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

# Enforce the arithmetic dependency boundary, even on machines with FLINT.
class NoFlint(importlib.abc.MetaPathFinder):
    def find_spec(self,fullname,path=None,target=None):
        if fullname.split(".")[0]=="flint":
            raise ImportError("FLINT forbidden in S8.4b")

sys.meta_path.insert(0,NoFlint())
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
import numpy as np
from s804_integer_psd import certify,require
from s804b_dyadic import BITS,export_grid
from s804b_coefficients import ORDERS,PAIRS,SHIFT,paths,packed,channels,load_dual,rhs,chain,slot,sector

REPORT_HASH="4caaec3175fc70206899827710bfef72d3e1a4c9cc2b7dba606fabfb1a9a5c03"
WITNESS_HASH="058d654f89d17edd34024451ef1094ce8b919f505eab759204d0d0a3ead1026f"
EXACT_HASH="f413707a67edbfa299d7d78ccdd393432ab83e39d8b5e347be8cfb8639e67bdb"
SCOPE="QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION"


def digest(p):
    h=sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
    return h.hexdigest()


def provenance():
    e=ROOT/"evidence";report=e/"s653-qccc-dual-polish.json"
    witness=e/"s653-qccc-dual-polish.dual.npz"
    require(digest(report)==REPORT_HASH and digest(witness)==WITNESS_HASH,
            "Archived inputs changed")
    r=json.loads(report.read_text())
    require(r["pairs"]==[list(p) for p in PAIRS] and r["order_types"]==list(ORDERS)
            and r["eta"]==r["lambda"]==.5 and r["witness_sha256"]==WITNESS_HASH,
            "Archived report scope changed")
    sources={p:digest(ROOT/p) for p in (
        "src/qclab/exact.py","scripts/s804_integer_psd.py","scripts/s804b_dyadic.py",
        "scripts/s804b_coefficients.py","scripts/run_s804b_independent_certificate.py")}
    require(sources["src/qclab/exact.py"]==EXACT_HASH,"Rotation source changed")
    return witness,sources


def check_rows(rows,orders,spins,upper,margin):
    expected=[(o,j,4*len(paths(10)[j])) for o in orders for j in spins]
    require([(r["order"],r["twice_spin"],r["dimension"]) for r in rows]==expected,
            "Sector inventory mismatch")
    require(margin==64*SHIFT-upper,"Incorrect rational separation margin")
    for r in rows:
        if r["positive_verified"]:
            a,b,c,g=map(F,(r["residual_upper"],r["perturbation_upper"],
                           r["total_upper"],r["congruence_gap_lower"]))
            require(a>=0 and b>=0 and c==a+b<1 and g==1-c>0,
                    "Invalid exact positivity inequality")
    complete=set(orders)==set(ORDERS) and set(spins)==set(paths(10))
    passed=all(r["positive_verified"] is True for r in rows) and margin>0
    return ("S804B_INDEPENDENT_ARITHMETIC_CERTIFIED" if passed and complete else
            "S804B_PARTIAL_PASS" if passed else "S804B_INCONCLUSIVE"),passed and complete


def worker(out,orders,spins):
    require(os.environ.get("QCL_S804B_CHILD")=="1","Monitored worker required")
    witness,before=provenance()
    z,y=load_dual(witness);ch=channels()
    upper=rhs(z,y,ch);margin=64*SHIFT-upper
    print(json.dumps({"stage":"RHS","upper":str(upper),"margin":str(margin)}),flush=True)
    require(margin>F(999,10**6),"Separation margin not established")
    rows=[]
    for o in orders:
        h=chain(z,o)
        slots=[slot(o,ch[i],ch[j]) for i,j in PAIRS]
        for j in spins:
            print(json.dumps({"stage":"RECONSTRUCT","order":o,"twice_spin":j}),flush=True)
            a=sector(h[j],packed(j),slots,y,j)
            arrays=export_grid(a)
            name=f"sector-{o}-{j}.npz"
            with (out/name).open("xb") as f:
                np.savez_compressed(f,real=arrays[0],imag=arrays[1],radius=arrays[2])
            row={"order":o,"twice_spin":j,"dimension":a.shape[0],
                 "enclosure_error_grid80":str(a.err),
                 "export_radius_max":int(arrays[2].max()),
                 "file":name,"sha256":digest(out/name),"bytes":(out/name).stat().st_size,
                 **certify(*arrays)}
            rows.append(row);print(json.dumps(row),flush=True)
    status,passed=check_rows(rows,orders,spins,upper,margin)
    _,after=provenance()
    require(before==after and not any(k=="flint" or k.startswith("flint.") for k in sys.modules),
            "Sources changed or forbidden arithmetic dependency loaded")
    result={"schema_version":"QCL-S804B-INTEGER-COEFFICIENTS-1","status":status,
            "proof_scope":SCOPE,"order_types":list(orders),"twice_spins":list(spins),
            "eta":.5,"lambda":.5,"pairs":[list(p) for p in PAIRS],"trace":64,
            "fixed_grid_bits":BITS,"shift":str(SHIFT),"rhs_upper":str(upper),
            "margin_lower":str(margin),"sectors_checked":len(rows),
            "positive_sectors":sum(r["positive_verified"] for r in rows),
            "sector_checks":rows,"rigorous_certificate":passed,
            "qc_cc_feasibility":"EXCLUDED" if passed else "UNKNOWN",
            "qcs01_status":"EXCLUDED" if passed else "UNKNOWN",
            "source_sha256":before,"input_report_sha256":REPORT_HASH,
            "input_witness_sha256":WITNESS_HASH,
            "coefficient_reconstruction_uses_flint":False,"psd_gate_uses_flint":False,
            "shared_exact_rotation_inventory":True,"shared_analytic_reduction":True,
            "floating_acceptance_gate":False,"optimizer_calls":0,
            "independent_external_review":False,"novelty_established":False}
    with (out/"result.json").open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")


def monitored(child,rss,wall):
    import psutil
    start=time.monotonic();peak=0.;samples=0;reason=None
    try:
        while child.poll() is None:
            try:
                p=psutil.Process(child.pid)
                peak=max(peak,sum(q.memory_info().rss for q in [p,*p.children(recursive=True)])/2**20)
                samples+=1
            except (psutil.NoSuchProcess,psutil.AccessDenied):pass
            if peak>rss:reason="RSS_WATCHDOG_TERMINATED";break
            if time.monotonic()-start>wall:reason="WALL_WATCHDOG_TERMINATED";break
            time.sleep(.1)
    finally:
        if child.poll() is None:
            try:os.killpg(child.pid,signal.SIGKILL)
            except ProcessLookupError:pass
        child.wait()
    return {"peak_sampled_worker_rss_mib":peak,"samples":samples,
            "wall_seconds_total":time.monotonic()-start,"worker_exit_code":child.returncode,
            "termination_reason":reason,"rss_watchdog_not_hard_limit":True}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--order",action="append",choices=ORDERS)
    p.add_argument("--twice-spin",action="append",type=int,choices=range(0,11,2))
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--rss-limit-mib",type=int,default=4096)
    p.add_argument("--wall-limit-seconds",type=int,default=1800)
    p.add_argument("--acknowledge-high-memory-risk",action="store_true")
    p.add_argument("--_worker",action="store_true",help=argparse.SUPPRESS)
    a=p.parse_args()
    orders=tuple(a.order or ORDERS);spins=tuple(a.twice_spin or paths(10))
    require(len(set(orders))==len(orders) and len(set(spins))==len(spins),"Duplicate scope")
    out=a.output.resolve()
    if a._worker:worker(out,orders,spins);return
    require(a.acknowledge_high_memory_risk and 512<=a.rss_limit_mib<=8192
            and 60<=a.wall_limit_seconds<=14400,"Explicit acknowledgement and valid caps required")
    import psutil,fcntl
    require(psutil.virtual_memory().available>=(a.rss_limit_mib+1024)*2**20,
            "Insufficient available RAM")
    _,before=provenance()
    with open("/tmp/qcl_s425_ball_verifier.lock","w") as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        out.mkdir(parents=True,exist_ok=False)
        cmd=[sys.executable,"-u",str(Path(__file__).resolve()),"--_worker","--output",str(out)]
        for o in orders:cmd.extend(["--order",o])
        for j in spins:cmd.extend(["--twice-spin",str(j)])
        env=os.environ.copy();env.update(QCL_S804B_CHILD="1",OPENBLAS_NUM_THREADS="1",
                 OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
        with (out/"worker.log").open("xb") as log:
            child=subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,
                                   stdin=subprocess.DEVNULL,start_new_session=True)
            monitor=monitored(child,a.rss_limit_mib,a.wall_limit_seconds)
        with (out/"monitor.json").open("x") as f:
            json.dump(monitor,f,indent=2);f.write("\n")
        require(monitor["worker_exit_code"]==0 and monitor["termination_reason"] is None
                and (out/"result.json").is_file(),"Worker inconclusive; inspect log")
        r=json.loads((out/"result.json").read_text())
        status,passed=check_rows(r["sector_checks"],orders,spins,F(r["rhs_upper"]),F(r["margin_lower"]))
        require(r["status"]==status and r["rigorous_certificate"] is passed
                and r["source_sha256"]==before and provenance()[1]==before
                and all(digest(out/x["file"])==x["sha256"] for x in r["sector_checks"]),
                "Result provenance or acceptance mismatch")
        print(json.dumps({k:v for k,v in r.items() if k!="sector_checks"},indent=2))
        print(json.dumps(monitor,indent=2))


if __name__=="__main__":main()
