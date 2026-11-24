#!/usr/bin/env python3
"""S4.23 bounded numerical Frank–Wolfe search; preflight by default."""
import argparse,hashlib,json,os,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_orbit_system import make_system,capacity
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_fo4_fw import SCHEMA,build_cached,run,audit
from qclab.qcs01_universal_switch_basis import EXPECTED_SELECTION_SHA
from run_qcs01_fo4_dual_search import SOURCE_FILES,write_json

FILES=SOURCE_FILES+('src/qclab/qcs01_fo4_fw.py','scripts/run_qcs01_fo4_fw.py','scripts/verify_qcs01_fo4_fw.py')

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def hashes():
    return {p:digest(ROOT/p) for p in FILES}

def save_result(path,cached,result,config):
    path=Path(path).resolve()
    path.parent.mkdir(parents=True,exist_ok=True)
    witness=path.with_suffix('.fw.npz')
    data={f'{key}_{j}':v for key,blocks in [('primal',result['primal']),('dual_source',result['dual_source'])]
          for j,v in blocks.items()}
    tmp=witness.with_name(witness.name+'.tmp')
    with tmp.open('wb') as f:np.savez_compressed(f,**data)
    os.replace(tmp,witness)
    check=audit(cached,result['primal'])
    report={'schema_version':SCHEMA,'status':('NUMERIC_SEPARATION_CANDIDATE' if result['best_dual']['numeric_separation_candidate']
                                             else 'NO_POSITIVE_MARGIN_FOUND'),
            'order':cached.system.order,'eta':cached.system.eta,'lambda':cached.system.lam,
            'basis_selection_sha256':EXPECTED_SELECTION_SHA,'source_sha256':hashes(),
            'config':config,'pairs':[list(p) for p in cached.pairs],'kernel_cache_bytes':cached.kernel_bytes,
            'initial':result['initial'],'final':result['final'],'best_dual':result['best_dual'],
            'history':result['history'],'iterations_completed':result['iterations_completed'],
            'wall_seconds':result['wall_seconds'],'soft_deadline_reached':result['soft_deadline_reached'],
            'primal_audit':check,'witness_file':witness.name,'witness_sha256':digest(witness),
            'rigorous_certificate':False,'conic_solver_executed':False,'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}
    write_json(path,report)
    return report

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--order',choices=ORDER_TYPES,default='ABAB')
    p.add_argument('--eta',type=float,default=.5)
    p.add_argument('--lam',type=float,default=.5)
    p.add_argument('--run-search',action='store_true')
    p.add_argument('--pairs',type=int,choices=range(1,78),default=8)
    p.add_argument('--iterations',type=int,default=100)
    p.add_argument('--switch-weight',type=float,default=1.)
    p.add_argument('--causal-weight',type=float,default=1.)
    p.add_argument('--balance-stages',action='store_true')
    p.add_argument('--cache-limit-mib',type=int,default=384)
    p.add_argument('--max-seconds',type=float,default=180.)
    p.add_argument('--log-every',type=int,default=10)
    p.add_argument('--output',default='evidence/s423-abab-fw.json')
    a=p.parse_args()
    if Path(a.output).suffix!='.json':p.error('Output must be .json')
    system=make_system(ROOT,order=a.order,eta=a.eta,lam=a.lam)
    config={'pair_count':a.pairs,'switch_weight':a.switch_weight,'causal_weight':a.causal_weight,
            'balance_stages':a.balance_stages,'cache_limit_mib':a.cache_limit_mib,
            'iterations':a.iterations,'max_seconds':a.max_seconds,'log_every':a.log_every}
    if not a.run_search:
        report={'schema_version':SCHEMA,'status':'PREFLIGHT_NO_SEARCH','order':a.order,
                'eta':a.eta,'lambda':a.lam,'basis_selection_sha256':EXPECTED_SELECTION_SHA,
                'source_sha256':hashes(),'config':config,
                'estimated_kernel_cache_bytes':a.pairs*capacity()['shared_complex_kernel_bytes_per_pair'],
                'rigorous_certificate':False,'conic_solver_executed':False,'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}
        write_json(a.output,report)
    else:
        import psutil
        if psutil.virtual_memory().available< (a.cache_limit_mib+1024)*1024**2:
            p.error('Insufficient available RAM for configured cache and headroom')
        cached=build_cached(system,**{k:config[k] for k in ('pair_count','switch_weight','causal_weight','balance_stages','cache_limit_mib')})
        result=run(cached,iterations=a.iterations,max_seconds=a.max_seconds,log_every=a.log_every,
                   on_progress=lambda row:print(json.dumps(row),file=sys.stderr,flush=True))
        report=save_result(a.output,cached,result,config)
    print(json.dumps(report,indent=2,allow_nan=False))

if __name__=='__main__':main()
