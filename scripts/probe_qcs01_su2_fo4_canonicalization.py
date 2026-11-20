#!/usr/bin/env python3
"""OPTIONAL guarded FOUR-slot CVXPY canonicalization in an isolated child.

Default: capacity-only, no CVXPY import or worker. To attempt the large
four-slot canonicalization, operator must explicitly pass
--allow-fo4-canonicalization --rss-limit-mib ... --wall-limit-seconds ... .
The separate child is monitored with psutil; overshoots between polls or
kernel OOM before watchdog observes it remain possible. NEVER solves FO4.
"""
from __future__ import annotations
import argparse,json,os,signal,subprocess,sys,tempfile,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_nontrivial_sdp import no_fo4_solver_capacity

SCHEMA='QCL-S4-14-FO4-GUARDED-CANONICALIZATION-1'
SCOPE='OPTIONAL_CVXPY_FO4_CANONICALIZATION_PROCESS_RSS_WATCHDOG; NO_SOLVER; NOT_QCS01'


def _base_report():
    return {'schema_version':SCHEMA,'scope':SCOPE,
            'fo4_psd_blocks':[168,360,300,140,36,4],
            'fo4_hermitian_real_parameters':268736,
            'objective':'SU2-invariant Z_control Choi overlap, known maximum=16',
            'four_slot_solver_executed':False,'qcs01_status':'UNKNOWN'}


def _worker(output,solver):
    if os.environ.get('QCL_S414_FO4_WORKER_OPT_IN')!='1':
        raise RuntimeError('Dangerous FO4 canonicalization worker requires guarded parent')
    # Imports CVXPY only after the parent has started monitoring the child.
    from qclab.qcs01_su2_fo4_nontrivial_sdp import make_model
    t=time.perf_counter()
    model,variables,_=make_model(4,solver=solver,allow_fo4_worker=True)
    data=model.get_problem_data(solver)[0]
    report={'canonicalization_executed':True,'status':'CANONICALIZED_FO4_NO_SOLVE',
            'solver_data_A_shape':list(data['A'].shape),
            'solver_data_A_nonzeros':int(data['A'].nnz),
            'time_seconds_in_worker':time.perf_counter()-t,
            'variable_block_dimensions':[x.shape[0] for x in variables.values()],
            'solver_executed':False,'qcs01_status':'UNKNOWN'}
    Path(output).write_text(json.dumps(report,sort_keys=True,allow_nan=False))


def guarded_probe(*,allow=False,rss_limit_mib=4096,wall_limit_seconds=180,solver='CLARABEL'):
    if type(rss_limit_mib) is not int or not 1024<=rss_limit_mib<=16384:
        raise ValueError('RSS limit must be 1024..16384 MiB')
    if type(wall_limit_seconds) is not int or not 10<=wall_limit_seconds<=1800:
        raise ValueError('Wall limit must be 10..1800 seconds')
    base={**_base_report(),'rss_limit_mib':rss_limit_mib,'wall_limit_seconds':wall_limit_seconds,
          'rss_monitor_interval_seconds':.05,
          'rss_watchdog_not_hard_cgroup_limit':True,
          'no_stability_guarantee_between_polls':True}
    if not allow:
        return {**base,'status':'FO4_SYMBOLIC_CAPACITY_ONLY_NO_CANONICALIZATION',
                'canonicalization_executed':False,'worker_spawned':False,
                'sparse_inventory':no_fo4_solver_capacity()['sparse_inventory']}
    try:
        import psutil
    except ImportError as e:
        raise RuntimeError('psutil required: watchdog must be available before FO4 worker starts') from e
    with tempfile.TemporaryDirectory(prefix='qcl_fo4_canonical_') as td:
        worker_output=Path(td)/'worker_result.json'
        stdout_file=Path(td)/'stdout.txt';stderr_file=Path(td)/'stderr.txt'
        env=os.environ.copy()
        env.update({'QCL_S414_FO4_WORKER_OPT_IN':'1','OPENBLAS_NUM_THREADS':'1',
                    'OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'})
        with stdout_file.open('wb') as out,stderr_file.open('wb') as err:
            child=subprocess.Popen([sys.executable,str(Path(__file__).resolve()),
                                    '--_worker-output',str(worker_output),'--solver',solver],
                                   cwd=str(ROOT),env=env,stdin=subprocess.DEVNULL,
                                   stdout=out,stderr=err,start_new_session=True)
            proc=psutil.Process(child.pid)
            begin=time.monotonic();peak_mib=0.;samples=0;reason=None
            while True:
                try:
                    members=[proc]+proc.children(recursive=True)
                    rss=sum(p.memory_info().rss for p in members if p.is_running())/(1024*1024)
                    peak_mib=max(peak_mib,rss);samples+=1
                except (psutil.NoSuchProcess,psutil.ZombieProcess,psutil.AccessDenied):
                    pass
                if peak_mib>rss_limit_mib:reason='MEMORY_WATCHDOG_TERMINATED';break
                exitcode=child.poll()
                if exitcode is not None:break
                if time.monotonic()-begin>wall_limit_seconds:reason='WALL_WATCHDOG_TERMINATED';break
                time.sleep(.05)
            if reason:
                try:os.killpg(child.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                child.wait(timeout=10)
            else:
                child.wait(timeout=10)
        elapsed=time.monotonic()-begin
        info={'peak_sampled_worker_rss_mib':peak_mib,'samples':samples,
              'wall_seconds_total':elapsed,'worker_exit_code':child.returncode,
              'worker_stderr_last_2000_chars':stderr_file.read_text(errors='replace')[-2000:]}
        if reason:
            return {**base,'status':reason,'worker_spawned':True,
                    'canonicalization_executed':False,'monitor':info}
        if child.returncode==0 and worker_output.exists():
            work=json.loads(worker_output.read_text())
            if work.get('status')!='CANONICALIZED_FO4_NO_SOLVE' or work.get('solver_executed') is not False:
                raise RuntimeError('Guarded worker made an unsupported claim')
            return {**base,'status':'CANONICALIZED_FO4_NO_SOLVE',
                    'canonicalization_executed':True,'worker_spawned':True,
                    'canonicalization':work,'monitor':info}
        return {**base,'status':'FO4_CANONICALIZATION_WORKER_FAILED',
                'canonicalization_executed':False,'worker_spawned':True,
                'monitor':info}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--allow-fo4-canonicalization',action='store_true')
    p.add_argument('--rss-limit-mib',type=int,default=4096)
    p.add_argument('--wall-limit-seconds',type=int,default=180)
    p.add_argument('--solver',default='CLARABEL')
    p.add_argument('--output',default='evidence/qcs01-su2-fo4-canonicalization-probe-local.json')
    p.add_argument('--_worker-output',help=argparse.SUPPRESS)
    a=p.parse_args()
    if a._worker_output:
        _worker(a._worker_output,a.solver)
        return
    report=guarded_probe(allow=a.allow_fo4_canonicalization,rss_limit_mib=a.rss_limit_mib,
                         wall_limit_seconds=a.wall_limit_seconds,solver=a.solver)
    path=Path(a.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(path),'status':report['status'],
                      'worker_spawned':report['worker_spawned'],
                      'canonicalization_executed':report['canonicalization_executed'],
                      'monitor':report.get('monitor'),
                      'four_slot_solver_executed':False,'qcs01_status':'UNKNOWN'},indent=2))

if __name__=='__main__':main()
