#!/usr/bin/env python3
"""S4.21: exact orbit preflight; optional streamed candidate audit/cut canonicalization.

The optional canonicalization is isolated under the existing sampled watchdog.
There is deliberately no solve command in this sprint.
"""
from __future__ import annotations
import argparse,json,os,subprocess,sys,tempfile,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_orbit_system import (
    make_system, report_preflight, make_cuts, build_cut_sdp, MAX_CUTS,
)
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks
from qclab.qcs01_fo4_preflight import ORDER_TYPES

def write(path,report):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    os.replace(tmp,path)

def worker(a):
    if os.environ.get('QCL_S421_CHILD')!='1':
        raise PermissionError('Worker requires monitored parent')
    checkpoint=Path(a._worker_checkpoint)
    write(checkpoint,{'stage':'WORKER_STARTED'})
    system=make_system(ROOT,order=a.order,eta=a.eta,lam=a.lam)
    write(checkpoint,{'stage':'ORBIT_PARTITION_VERIFIED'})
    cuts=make_cuts(system,a.canonicalize_cuts)
    model,variables=build_cut_sdp(system,cuts,allow=True)
    write(checkpoint,{'stage':'CUT_MODEL_ASSEMBLED','cut_count':len(cuts)})
    t=time.perf_counter()
    data=model.get_problem_data(a.solver)[0]
    write(checkpoint,{'stage':'CUT_MODEL_CANONICALIZED','cut_count':len(cuts),
                     'canonical_A_shape':list(data['A'].shape),'canonical_A_nonzeros':int(data['A'].nnz),
                     'canonicalization_seconds':time.perf_counter()-t,
                     'solver_backend':a.solver,'solver_executed':False})

def guarded(a,base):
    if not a.acknowledge_high_memory_risk:
        raise ValueError('Canonicalization requires --acknowledge-high-memory-risk')
    from run_qcs01_fo4_guarded_scs import _watch,_check_limits
    import psutil
    _check_limits(a.rss_limit_mib,a.wall_limit_seconds,.05)
    if psutil.virtual_memory().available/1024**2 < a.rss_limit_mib+1024:
        return {**base,'status':'INSUFFICIENT_AVAILABLE_RAM','worker_spawned':False}
    import fcntl
    output=Path(a.output).resolve()
    output.parent.mkdir(parents=True,exist_ok=True)
    logfile=output.with_suffix('.worker.log')
    with open('/tmp/qcl_s421_cut_canonicalization.lock','w') as lock:
        try:fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return {**base,'status':'ANOTHER_S421_WORKER_RUNNING','worker_spawned':False}
        with tempfile.TemporaryDirectory(prefix='qcl_s421_') as td:
            checkpoint=Path(td)/'checkpoint.json'
            env=os.environ.copy()
            env.update({'QCL_S421_CHILD':'1','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1',
                        'MKL_NUM_THREADS':'1','NUMEXPR_NUM_THREADS':'1'})
            command=[sys.executable,str(Path(__file__).resolve()),'--order',a.order,
                '--eta',str(a.eta),'--lam',str(a.lam),'--canonicalize-cuts',str(a.canonicalize_cuts),
                '--solver',a.solver,'--_worker-checkpoint',str(checkpoint)]
            with logfile.open('wb') as log:
                child=subprocess.Popen(command,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,
                    stdin=subprocess.DEVNULL,start_new_session=True)
                monitor=_watch(child,rss_limit_mib=a.rss_limit_mib,
                               wall_limit_seconds=a.wall_limit_seconds,poll_interval=.05)
            progress=json.loads(checkpoint.read_text()) if checkpoint.exists() else {'stage':'NOT_STARTED'}
            finished=child.returncode==0 and progress.get('stage')=='CUT_MODEL_CANONICALIZED' and not monitor['termination_reason']
            status='CUT_RELAXATION_CANONICALIZED_NO_SOLVE' if finished else (
                monitor['termination_reason'] or 'CUT_MODEL_WORKER_FAILED')
            return {**base,'status':status,'worker_spawned':True,'monitor':monitor,
                    'worker_checkpoint':progress,'worker_log':logfile.name,
                    'scalar_cuts_requested':a.canonicalize_cuts,
                    'cut_relaxation_canonicalized':finished,
                    'full_switch_sdp_canonicalized':False,'solver_executed':False}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--order',choices=ORDER_TYPES,default='ABAB')
    p.add_argument('--eta',type=float,default=.5)
    p.add_argument('--lam',type=float,default=.5)
    modes=p.add_mutually_exclusive_group()
    modes.add_argument('--probe-pairs',type=int,choices=range(1,78),help='Evaluate a known candidate, NOT solve')
    modes.add_argument('--canonicalize-cuts',type=int,choices=range(1,MAX_CUTS+1))
    p.add_argument('--acknowledge-high-memory-risk',action='store_true')
    p.add_argument('--rss-limit-mib',type=int,default=4096)
    p.add_argument('--wall-limit-seconds',type=int,default=300)
    p.add_argument('--solver',choices=('SCS','CLARABEL'),default='SCS')
    p.add_argument('--output',default='evidence/s421-abab-orbits.json')
    p.add_argument('--_worker-checkpoint',help=argparse.SUPPRESS)
    a=p.parse_args()
    if a._worker_checkpoint:
        worker(a);return
    if a.canonicalize_cuts and not a.acknowledge_high_memory_risk:
        p.error('Canonicalization requires explicit risk acknowledgement')
    system=make_system(ROOT,order=a.order,eta=a.eta,lam=a.lam)
    report=report_preflight(system)
    report['status']='EXACT_ORBIT_PREFLIGHT_NO_SOLVE'
    if a.probe_pairs:
        report['candidate_probe']=system.audit_candidate(coherent_control_bypass_blocks(4),
                         pairs=system.representatives[:a.probe_pairs])
        report['status']='CANDIDATE_AUDITED_NO_SOLVE'
    if a.canonicalize_cuts:
        report=guarded(a,report)
    write(a.output,report)
    print(json.dumps({k:v for k,v in report.items() if k not in ('representative_pairs',)},indent=2,allow_nan=False))

if __name__=='__main__':main()
