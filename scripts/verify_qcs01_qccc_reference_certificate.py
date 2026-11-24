#!/usr/bin/env python3
"""Guarded alternate QC-CC certification, without numerical search/replay."""
import argparse,json,os,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from audit_s607_qccc_evidence import REPORT_HASH,WITNESS_HASH,CERT_SOURCE
from audit_s506_mix_evidence import check_sources
from audit_s702c_qccc_quantum_links import REFERENCE_SOURCES
from run_qcs01_qccc_dual_polish import read_dual,hashes as prior_hashes,digest,require
from run_qcs01_fo4_guarded_scs import _watch,_check_limits
from run_qcs01_fo4_dual_search import write_json
from qclab.qcs01_reference_certificate import SCHEMA,ORDERS,PAIRS,certify
from qclab.qcs01_fo4_ball_certificate import exact_quaternion_lifts

PINNED={
    **REFERENCE_SOURCES,
    "src/qclab/qcs01_reference_quantum_links.py":"e5e8715c5557019ffea64d844467e625c310d9f1fbaae5e86406d271628b070e",
    "scripts/audit_s702c_qccc_quantum_links.py":"ea70af2c2904c49bfd50eec8d97e40f8c3a02fa745223791025aaffe11193797",
}


def provenance(report):
    report=Path(report).resolve()
    require(digest(report)==REPORT_HASH,"Unexpected certified report")
    r=json.loads(report.read_text())
    witness=report.parent/"s653-qccc-dual-polish.dual.npz"
    require(r["witness_file"]==witness.name and r["witness_sha256"]==WITNESS_HASH
            and witness.stat().st_size<=64*1024**2 and digest(witness)==WITNESS_HASH,
            "Unexpected certified witness")
    require(r["source_sha256"]==prior_hashes(),"Source inventory mismatch")
    require(r["pairs"]==[list(p) for p in PAIRS] and r["order_types"]==list(ORDERS)
            and r["eta"]==r["lambda"]==.5,"Scope mismatch")
    check_sources(ROOT,r["source_sha256"])
    check_sources(ROOT,CERT_SOURCE)
    check_sources(ROOT,PINNED)
    paths=(*PINNED,"src/qclab/qcs01_reference_certificate.py",
           "scripts/verify_qcs01_qccc_reference_certificate.py",
           "src/qclab/exact.py","scripts/run_qcs01_fo4_guarded_scs.py")
    # The exact package layout can differ; bind all existing exact
    # package modules if it is a package rather than one file.
    names=[p for p in paths if (ROOT/p).is_file()]
    names+=sorted(str(p.relative_to(ROOT)) for p in (ROOT/"src/qclab/exact").rglob("*.py"))
    return witness,{p:digest(ROOT/p) for p in names}


def worker(a):
    require(os.environ.get("QCL_S703_CHILD")=="1","Monitored worker required")
    import flint
    witness,sources=provenance(a.report)
    def progress(row):
        write_json(Path(a._worker_checkpoint),row)
        print(json.dumps(row),flush=True)
    progress({"stage":"REFERENCE_RECONSTRUCTION_STARTED"})
    z,y=read_dual(witness,(8,16,16),exact=True)
    result=certify(z,y,exact_quaternion_lifts(),precision_bits=a.precision_bits,
                   orders=tuple(a.order or ORDERS),on_progress=progress)
    _,after=provenance(a.report)
    require(sources==after,"Inputs or sources changed")
    result.update(input_report_sha256=REPORT_HASH,input_witness_sha256=WITNESS_HASH,
                  reference_source_sha256=sources,python_flint_version=flint.__version__,
                  production_numeric_replay_executed=False)
    write_json(Path(a._worker_result),result)
    progress({"stage":"REFERENCE_CERTIFICATE_COMPLETED","status":result["status"]})


def main():
    p=argparse.ArgumentParser()
    p.add_argument("report",type=Path)
    p.add_argument("--run-certification",action="store_true")
    p.add_argument("--acknowledge-high-memory-risk",action="store_true")
    p.add_argument("--precision-bits",type=int,default=96)
    p.add_argument("--order",action="append",choices=ORDERS)
    p.add_argument("--rss-limit-mib",type=int,default=4096)
    p.add_argument("--wall-limit-seconds",type=int,default=1800)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--_worker-checkpoint",help=argparse.SUPPRESS)
    p.add_argument("--_worker-result",help=argparse.SUPPRESS)
    a=p.parse_args()
    if a._worker_checkpoint:
        worker(a);return
    _check_limits(a.rss_limit_mib,a.wall_limit_seconds,.1)
    orders=list(a.order or ORDERS)
    require(len(set(orders))==len(orders),"Duplicate order")
    require(80<=a.precision_bits<=256,"Invalid precision")
    require(not a.run_certification or a.acknowledge_high_memory_risk,"Explicit risk acknowledgement required")
    witness,sources=provenance(a.report)
    output=a.output.resolve()
    require(output.suffix==".json" and not output.exists(),"Use a new JSON output")
    output.parent.mkdir(parents=True,exist_ok=True)
    base={"schema_version":SCHEMA,"order_types":orders,"precision_bits":a.precision_bits,
          "input_report_sha256":REPORT_HASH,"input_witness_sha256":WITNESS_HASH,
          "reference_source_sha256":sources,"rigorous_certificate":False,
          "qc_cc_feasibility":"UNKNOWN","qcs01_status":"UNKNOWN","optimizer_calls":0,
          "rss_limit_mib":a.rss_limit_mib,"wall_limit_seconds":a.wall_limit_seconds,
          "worker_spawned":False}
    result={**base,"status":"PREFLIGHT_NO_CERTIFICATION"}
    if a.run_certification:
        import psutil,fcntl
        if psutil.virtual_memory().available<(a.rss_limit_mib+1024)*1024**2:
            result={**base,"status":"INSUFFICIENT_AVAILABLE_RAM"}
        else:
            with open("/tmp/qcl_s425_ball_verifier.lock","w") as lock:
                try:fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
                except BlockingIOError:
                    result={**base,"status":"ANOTHER_CERTIFICATION_WORKER_RUNNING"}
                else:
                    with tempfile.TemporaryDirectory(prefix="qcl_s703_") as td:
                        checkpoint=Path(td)/"checkpoint.json"
                        worker_result=Path(td)/"result.json"
                        logfile=output.with_suffix(".worker.log")
                        env=os.environ.copy()
                        env.update(QCL_S703_CHILD="1",OPENBLAS_NUM_THREADS="1",
                                   OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
                        cmd=[sys.executable,"-u",str(Path(__file__).resolve()),str(a.report.resolve()),
                             "--precision-bits",str(a.precision_bits),"--output",str(worker_result),
                             "--_worker-checkpoint",str(checkpoint),"--_worker-result",str(worker_result)]
                        for order in orders:cmd.extend(("--order",order))
                        with logfile.open("xb") as log:
                            child=subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,
                                                   stdin=subprocess.DEVNULL,start_new_session=True)
                            monitor=_watch(child,rss_limit_mib=a.rss_limit_mib,
                                           wall_limit_seconds=a.wall_limit_seconds,poll_interval=.1)
                        progress=json.loads(checkpoint.read_text()) if checkpoint.exists() else {"stage":"NOT_STARTED"}
                        if (child.returncode==0 and not monitor["termination_reason"]
                            and worker_result.is_file() and progress.get("stage")=="REFERENCE_CERTIFICATE_COMPLETED"):
                            verified=json.loads(worker_result.read_text())
                            require(all(verified[k]==base[k] for k in (
                                "schema_version","order_types","precision_bits","input_report_sha256",
                                "input_witness_sha256","reference_source_sha256")),"Worker provenance mismatch")
                            require(verified["status"]==progress["status"],"Worker status mismatch")
                            result={**base,**verified}
                        else:
                            result={**base,"status":monitor["termination_reason"] or "REFERENCE_WORKER_FAILED"}
                        result.update(worker_spawned=True,monitor=monitor,worker_checkpoint=progress,worker_log=logfile.name)
    write_json(output,result)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":main()
