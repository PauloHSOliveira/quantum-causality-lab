#!/usr/bin/env python3
"""S8.3 fixed-witness subset sensitivity, not a new dual optimizer."""
import argparse
from fractions import Fraction
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from audit_s704_qccc_error_bound import (
    PAIRS, ORDERS, DIMS, REPORT_HASH, WITNESS_HASH, SCOPE, SHIFT,
    dyadic as rational_endpoint, hermitian_frobenius_squared, sqrt_upper, require,
)
from audit_s803_pair_selection import audit as selection_audit
from verify_qcs01_qccc_reference_certificate import provenance
from run_qcs01_qccc_dual_polish import read_dual,digest
from run_qcs01_fo4_guarded_scs import _watch,_check_limits
from qclab.qcs01_fo4_ball_certificate import exact_quaternion_lifts

SCHEMA="QCL-S8-03-FROZEN-DUAL-SUBSET-1"
REPORT=ROOT/"evidence/s653-qccc-dual-polish.json"
BASE="all-eight"


def cases():
    all_indices=tuple(range(8))
    return {BASE:all_indices,
            **{f"drop-{i}":tuple(j for j in all_indices if j!=i) for i in all_indices},
            "subset-four":(0,2,4,7),
            "subset-six":(0,1,2,4,5,7)}


def selected_cases(mode):
    require(mode in ("full","baseline"),"Invalid mode")
    return cases() if mode=="full" else {BASE:cases()[BASE]}


def source_hashes():
    witness,pinned=provenance(REPORT)
    extra=("scripts/run_s803_pair_sensitivity.py","scripts/audit_s803_pair_selection.py",
           "scripts/audit_s704_qccc_error_bound.py","src/qclab/qcs01_fo4_orbit_system.py",
           "src/qclab/qcs01_fo4_fw.py")
    return witness,{**pinned,**{p:digest(ROOT/p) for p in extra}}


def summarize_case(name,indices,rows,shift,rhs,margin,norm_sum):
    require(tuple(indices)==cases()[name],"Wrong subset")
    inventory=[(o,2*j,d) for o in ORDERS for j,d in enumerate(DIMS)]
    actual=[(x["order"],x["twice_spin"],x["dimension"]) for x in rows]
    require(actual==inventory[:len(actual)] and len(rows)<=36,"Wrong sector inventory")
    require(all(x["positive_verified"] is True for x in rows[:-1]),
            "Must stop checking after first failure")
    for row in rows:
        if row["positive_verified"] is True:
            u=rational_endpoint(row["frobenius_squared_upper"])
            g=rational_endpoint(row["positivity_gap_lower"])
            require(0<=u<1 and 0<g<=1-u,"Invalid positivity endpoint")
    t,b,m=map(rational_endpoint,(shift,rhs,margin))
    require(m<=64*t-b,"Invalid margin endpoint")
    n=Fraction(norm_sum)
    require(n>0,"Nonpositive multiplier norm upper")
    if name==BASE:
        require(t==SHIFT,"Baseline shift changed")
    passed=len(rows)==36 and all(x["positive_verified"] is True for x in rows) and m>0
    return {
        "pair_indices":list(indices),"pairs":[list(PAIRS[i]) for i in indices],
        "status":"SUBSET_EXCLUSION_CERTIFIED" if passed else "FIXED_WITNESS_INCONCLUSIVE",
        "rigorous_certificate":passed,"qc_cc_feasibility":"EXCLUDED" if passed else "UNKNOWN",
        "shift_exact_dyadic":shift,"rhs_upper_endpoint":rhs,"margin_lower_endpoint":margin,
        "sector_checks":rows,"sectors_checked":len(rows),
        "norm_sum_upper":str(n),"half_diamond_lower":str(m/(8*n)) if passed else None,
    }


def compute(z,switch,lifts,*,precision,mode,progress):
    from flint import arb,ctx
    from qclab.qcs01_reference_certificate import (
        exact_matrix,hermitian,chain_adjoint,endpoint,positivity,
    )
    from qclab.qcs01_reference_quantum_links import (
        dagger,kraus_half_noise,choi_from_kraus,switch_choi,
        slot_tensor,packed_columns,link_adjoint,
    )
    from qclab.qcs01_reference_spin_ladder import ladder_columns,path_inventory

    config=selected_cases(mode)
    old=ctx.prec
    try:
        ctx.prec=precision
        causal={h:{j:hermitian(exact_matrix(a)) for j,a in pp.items()}
                for h,pp in z.items()}
        y=tuple(hermitian(exact_matrix(a)) for a in switch)
        upper_norm=[sqrt_upper(hermitian_frobenius_squared(a)) for a in switch]
        ks={i:kraus_half_noise(lifts[i]) for i in sorted({i for p in PAIRS for i in p})}
        channels={i:choi_from_kraus(k) for i,k in ks.items()}
        root=causal[""][1].trace().real
        pair_rhs=[(dagger(v)*switch_choi(ks[i],ks[j])).trace().real
                  for (i,j),v in zip(PAIRS,y)]
        fixed={}
        for name,indices in config.items():
            rhs=(root+sum((pair_rhs[i] for i in indices),arb(0))).upper()
            if name==BASE:
                t=arb(SHIFT.numerator)/SHIFT.denominator
            else:
                # Choose a dyadic just above beta/64. The proposal is not
                # a proof; the exact margin and all PSD gates are required.
                proposal=float((rhs+arb(1)/10**6)/64)
                n,d=proposal.as_integer_ratio()
                t=arb(n)/d
            margin=(64*t-rhs).lower()
            fixed[name]=(t,rhs,margin,sum(upper_norm[i] for i in indices))
        columns=ladder_columns(10)
        inventory=path_inventory(10)
        rows={name:[] for name in config}
        active={name for name in config if fixed[name][2]>0}
        for o in ORDERS:
            progress({"stage":"CAUSAL","order":o,"active":sorted(active)})
            h=chain_adjoint(causal,o)
            slots=[slot_tensor(o,channels[i],channels[j]) for i,j in PAIRS]
            for j,pp in inventory.items():
                m=len(pp)
                fs=packed_columns(10,j,columns)
                contributions=[]
                for k,(slot,v) in enumerate(zip(slots,y)):
                    contributions.append(link_adjoint(fs,slot,v,m))
                    progress({"stage":"LINK","order":o,"twice_spin":j,"pair_index":k})
                g=h.pop(j)
                for name,indices in config.items():
                    if name not in active:continue
                    a=g
                    for i in indices:a=a+contributions[i]
                    row={"order":o,"twice_spin":j,"dimension":4*m,
                         **positivity(a,fixed[name][0]*(j+1))}
                    rows[name].append(row)
                    progress({"stage":"PSD","case":name,**row})
                    if not row["positive_verified"]:active.remove(name)
                del contributions,fs,g
        results={}
        for name,indices in config.items():
            t,rhs,margin,n=fixed[name]
            results[name]=summarize_case(name,indices,rows[name],endpoint(t),
                                         endpoint(rhs),endpoint(margin),n)
        passed=results[BASE]["rigorous_certificate"]
        subsets=[name for name,result in results.items()
                 if name!=BASE and result["rigorous_certificate"]]
        return {"schema_version":SCHEMA,"status":"S803_FROZEN_DUAL_SENSITIVITY_PASS"
                if passed else "S803_BASELINE_INCONCLUSIVE",
                "precision_bits":precision,"mode":mode,"proof_scope":SCOPE,
                "eta":.5,"lambda":.5,"trace":64,"order_types":list(ORDERS),
                "cases":results,"certified_proper_subsets":subsets if passed else [],
                "smallest_certified_pair_count_in_study":min(
                    len(results[k]["pair_indices"]) for k in [BASE,*subsets]) if passed else None,
                "minimum_pair_count_established":False,
                "fixed_causal_multipliers":True,"retained_switch_multipliers_unchanged":True,
                "subset_shift_rule":"dyadic proposal near (rhs_upper+1e-6)/64",
                "optimizer_calls":0,"independent_external_review":False,
                "novelty_established":False}
    finally:
        ctx.prec=old


def worker(args):
    require(os.environ.get("QCL_S803_CHILD")=="1","Monitored worker required")
    witness,before=source_hashes()
    z,y=read_dual(witness,(8,16,16),exact=True)
    result=compute(z,y,exact_quaternion_lifts(),precision=args.precision_bits,
                   mode=args.mode,progress=lambda x:print(json.dumps(x),flush=True))
    _,after=source_hashes()
    require(before==after,"Source or inputs changed")
    result.update(input_report_sha256=REPORT_HASH,input_witness_sha256=WITNESS_HASH,
                  source_sha256=before)
    with args.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")


def validate_result(result,mode,precision,sources):
    require(result["schema_version"]==SCHEMA and result["mode"]==mode
            and result["precision_bits"]==precision
            and result["proof_scope"]==SCOPE
            and result["eta"]==result["lambda"]==.5 and result["trace"]==64
            and result["order_types"]==list(ORDERS)
            and result["input_report_sha256"]==REPORT_HASH
            and result["input_witness_sha256"]==WITNESS_HASH
            and result["source_sha256"]==sources and result["optimizer_calls"]==0,
            "Result scope/provenance mismatch")
    config=selected_cases(mode)
    require(list(result["cases"])==list(config),"Wrong case inventory")
    witness,_=source_hashes()
    _,switch=read_dual(witness,(8,16,16),exact=True)
    norm_upper=[sqrt_upper(hermitian_frobenius_squared(a)) for a in switch]
    for name,ix in config.items():
        c=result["cases"][name]
        require(Fraction(c["norm_sum_upper"])==sum(norm_upper[i] for i in ix),
                "Incorrect subset multiplier norm upper")
        reconstructed=summarize_case(name,ix,c["sector_checks"],c["shift_exact_dyadic"],
                     c["rhs_upper_endpoint"],c["margin_lower_endpoint"],c["norm_sum_upper"])
        require(c==reconstructed,"Invalid case report")
    base=result["cases"][BASE]["rigorous_certificate"]
    expected=[name for name,c in result["cases"].items()
              if name!=BASE and c["rigorous_certificate"]] if base else []
    require(result["certified_proper_subsets"]==expected and
            result["status"]==("S803_FROZEN_DUAL_SENSITIVITY_PASS" if base else
                               "S803_BASELINE_INCONCLUSIVE") and
            result["minimum_pair_count_established"] is False and
            result["fixed_causal_multipliers"] is True and
            result["retained_switch_multipliers_unchanged"] is True and
            result["smallest_certified_pair_count_in_study"]==(
                min(len(config[k]) for k in [BASE,*expected]) if base else None),
            "Wrong aggregate classification")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode",choices=("baseline","full"),default="full")
    p.add_argument("--precision-bits",type=int,default=96)
    p.add_argument("--rss-limit-mib",type=int,default=4096)
    p.add_argument("--wall-limit-seconds",type=int,default=1800)
    p.add_argument("--acknowledge-high-memory-risk",action="store_true")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--_worker",action="store_true",help=argparse.SUPPRESS)
    args=p.parse_args()
    require(80<=args.precision_bits<=256,"Invalid precision")
    if args._worker:
        worker(args);return
    require(args.acknowledge_high_memory_risk,"Explicit resource acknowledgement required")
    _check_limits(args.rss_limit_mib,args.wall_limit_seconds,.1)
    import psutil,fcntl
    out=args.output.resolve()
    log=out.with_suffix(".worker.log")
    require(out.suffix==".json" and not out.exists() and not log.exists(),"Use fresh output")
    require(psutil.virtual_memory().available>=(args.rss_limit_mib+1024)*1024**2,
            "Insufficient available RAM")
    out.parent.mkdir(parents=True,exist_ok=True)
    _,sources=source_hashes()
    require(selection_audit()["status"]=="S803_PAIR_SELECTION_AUDIT_PASS","Selection failed")
    with open("/tmp/qcl_s425_ball_verifier.lock","w") as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        with tempfile.TemporaryDirectory(prefix="qcl_s803_") as td:
            result_path=Path(td)/"result.json"
            cmd=[sys.executable,"-u",str(Path(__file__).resolve()),"--_worker",
                 "--mode",args.mode,"--precision-bits",str(args.precision_bits),
                 "--output",str(result_path)]
            env=os.environ.copy()
            env.update(QCL_S803_CHILD="1",OPENBLAS_NUM_THREADS="1",
                       OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
            with log.open("xb") as stream:
                child=subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=stream,
                        stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
                try:
                    monitor=_watch(child,rss_limit_mib=args.rss_limit_mib,
                        wall_limit_seconds=args.wall_limit_seconds,poll_interval=.1)
                except BaseException:
                    try:os.killpg(child.pid,signal.SIGKILL)
                    except ProcessLookupError:pass
                    child.wait()
                    raise
            if child.returncode==0 and monitor["termination_reason"] is None and result_path.is_file():
                result=json.loads(result_path.read_text())
                validate_result(result,args.mode,args.precision_bits,sources)
                _,after=source_hashes()
                require(sources==after,"Parent source or input change")
            else:
                result={"schema_version":SCHEMA,"status":"S803_WORKER_INCONCLUSIVE",
                        "mode":args.mode,"precision_bits":args.precision_bits,
                        "cases":{},"certified_proper_subsets":[],"optimizer_calls":0}
            result.update(monitor=monitor,worker_log=log.name)
            with out.open("x") as f:
                json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":main()
