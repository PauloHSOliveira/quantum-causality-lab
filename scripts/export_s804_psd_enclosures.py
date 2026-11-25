#!/usr/bin/env python3
"""FLINT-dependent coefficient bridge, not the independent integer gate."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import subprocess
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from s804_integer_psd import A_BITS,require
from audit_s704_qccc_error_bound import PAIRS,ORDERS,SHIFT,SCOPE,REPORT_HASH,WITNESS_HASH
from verify_qcs01_qccc_reference_certificate import provenance
from run_qcs01_qccc_dual_polish import read_dual,digest
from run_qcs01_fo4_guarded_scs import _watch,_check_limits

REPORT=ROOT/"evidence/s653-qccc-dual-polish.json"
SCHEMA="QCL-S804-PSD-ENCLOSURE-1"


def grid_endpoint(x,upper):
    n,e=x.man_exp()
    n,e=int(n),int(e)+A_BITS
    if e>=0:return n<<e
    d=1<<(-e)
    return -((-n)//d) if upper else n//d


def component(x):
    lo=grid_endpoint(x.lower(),False)
    hi=grid_endpoint(x.upper(),True)
    require(lo<=hi,"Invalid outward endpoint")
    mid=(lo+hi)//2
    return mid,max(mid-lo,hi-mid)


def export_matrix(a):
    n=a.nrows()
    require(n==a.ncols() and 0<n<=360,"Unexpected sector")
    re=np.zeros((n,n),np.int64);im=re.copy();rad=re.copy()
    for i in range(n):
        for j in range(i,n):
            x=a[i,j]
            v,rv=component(x.real)
            w,rw=component(x.imag)
            if i==j:
                require(x.imag.contains(0),"Diagonal does not enclose zero")
                w=0;rw=0  # exact Hermitian diagonal is real
            require(max(abs(v),abs(w),rv+rw)<2**62,"Enclosure grid overflow")
            re[i,j]=re[j,i]=v
            im[i,j]=w;im[j,i]=-w
            rad[i,j]=rad[j,i]=rv+rw
    return re,im,rad


def sources():
    witness,pinned=provenance(REPORT)
    return witness,{**pinned,**{p:digest(ROOT/p) for p in (
        "scripts/export_s804_psd_enclosures.py","scripts/s804_integer_psd.py")}}


def worker(out,orders,bits):
    require(os.environ.get("QCL_S804_CHILD")=="1","Monitored worker required")
    from flint import arb,ctx
    from qclab.qcs01_fo4_ball_certificate import exact_quaternion_lifts
    from qclab.qcs01_reference_certificate import exact_matrix,hermitian,chain_adjoint,endpoint
    from qclab.qcs01_reference_quantum_links import (
        dagger,kraus_half_noise,choi_from_kraus,switch_choi,slot_tensor,packed_columns,link_adjoint)
    from qclab.qcs01_reference_spin_ladder import ladder_columns,path_inventory
    witness,before=sources()
    z,y=read_dual(witness,(8,16,16),exact=True)
    ctx.prec=bits
    z={h:{j:hermitian(exact_matrix(a)) for j,a in pp.items()} for h,pp in z.items()}
    y=tuple(hermitian(exact_matrix(a)) for a in y)
    lifts=exact_quaternion_lifts()
    ks={i:kraus_half_noise(lifts[i]) for i in sorted({i for p in PAIRS for i in p})}
    channels={i:choi_from_kraus(k) for i,k in ks.items()}
    beta=z[""][1].trace().real+sum(((dagger(v)*switch_choi(ks[i],ks[j])).trace().real
                                for (i,j),v in zip(PAIRS,y)),arb(0))
    t=arb(SHIFT.numerator)/SHIFT.denominator
    rhs=beta.upper();margin=(64*t-rhs).lower()
    require(margin>0,"Nonpositive separation margin")
    columns=ladder_columns(10)
    rows=[]
    for o in orders:
        h=chain_adjoint(z,o)
        slots=[slot_tensor(o,channels[i],channels[j]) for i,j in PAIRS]
        for j,pp in path_inventory(10).items():
            m=len(pp);fs=packed_columns(10,j,columns);a=h.pop(j)
            for slot,v in zip(slots,y):a=a+link_adjoint(fs,slot,v,m)
            a=hermitian(a)
            for i in range(a.nrows()):a[i,i]-=t*(j+1)
            real,imag,radius=export_matrix(a)
            filename=f"sector-{o}-{j}.npz"
            with (out/filename).open("xb") as f:
                np.savez_compressed(f,real=real,imag=imag,radius=radius)
            row={"order":o,"twice_spin":j,"dimension":4*m,"file":filename,
                 "sha256":digest(out/filename),"bytes":(out/filename).stat().st_size}
            rows.append(row)
            print(json.dumps(row),flush=True)
    _,after=sources()
    require(before==after,"Input or source changed")
    manifest={"schema_version":SCHEMA,"status":"ENCLOSURES_EXPORTED",
        "proof_scope":SCOPE,"eta":.5,"lambda":.5,"trace":64,
        "order_types":list(orders),"pairs":[list(p) for p in PAIRS],
        "precision_bits":bits,"a_grid_bits":A_BITS,
        "shift_exact_dyadic":endpoint(t),"rhs_upper_endpoint":endpoint(rhs),
        "margin_lower_endpoint":endpoint(margin),"sectors":rows,
        "source_sha256":before,"input_report_sha256":REPORT_HASH,
        "input_witness_sha256":WITNESS_HASH,"optimizer_calls":0,
        "coefficient_enclosures_use_flint":True}
    with (out/"manifest.json").open("x") as f:
        json.dump(manifest,f,indent=2);f.write("\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--order",choices=ORDERS,action="append")
    p.add_argument("--precision-bits",type=int,default=96)
    p.add_argument("--rss-limit-mib",type=int,default=4096)
    p.add_argument("--wall-limit-seconds",type=int,default=1800)
    p.add_argument("--acknowledge-high-memory-risk",action="store_true")
    p.add_argument("--_worker",action="store_true",help=argparse.SUPPRESS)
    a=p.parse_args()
    orders=tuple(a.order or ORDERS)
    require(len(set(orders))==len(orders) and 80<=a.precision_bits<=256,"Invalid scope")
    out=a.output.resolve()
    if a._worker:worker(out,orders,a.precision_bits);return
    require(a.acknowledge_high_memory_risk,"Explicit resource acknowledgement required")
    _check_limits(a.rss_limit_mib,a.wall_limit_seconds,.1)
    import psutil,fcntl
    require(psutil.virtual_memory().available>=(a.rss_limit_mib+1024)*1024**2,
            "Insufficient available RAM")
    with open("/tmp/qcl_s425_ball_verifier.lock","w") as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        out.mkdir(parents=True,exist_ok=False)
        env=os.environ.copy();env.update(QCL_S804_CHILD="1",OPENBLAS_NUM_THREADS="1",
                  OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
        cmd=[sys.executable,"-u",str(Path(__file__).resolve()),"--_worker",
             "--output",str(out),"--precision-bits",str(a.precision_bits)]
        for o in orders:cmd.extend(["--order",o])
        with (out/"export.worker.log").open("xb") as log:
            child=subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,
                                  stdin=subprocess.DEVNULL,start_new_session=True)
            try:
                monitor=_watch(child,rss_limit_mib=a.rss_limit_mib,
                    wall_limit_seconds=a.wall_limit_seconds,poll_interval=.1)
            except BaseException:
                try:os.killpg(child.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                child.wait();raise
        with (out/"export-monitor.json").open("x") as f:
            json.dump(monitor,f,indent=2);f.write("\n")
        require(child.returncode==0 and monitor["termination_reason"] is None and
                (out/"manifest.json").is_file(),"Export incomplete; inspect worker log")
        print(json.dumps(monitor,indent=2))


if __name__=="__main__":main()
