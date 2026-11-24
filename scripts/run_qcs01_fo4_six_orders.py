#!/usr/bin/env python3
"""Sprint 4.20: six-order mathematical feasibility specs and optional ONE-pair probe."""
import argparse,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_six_orders import six_order_problem_specification,probe_single_pair_all_orders

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--eta',type=float)
    p.add_argument('--lam',type=float)
    p.add_argument('--probe-one-pair',action='store_true')
    p.add_argument('--output',default='evidence/s420-six-orders-preflight.json')
    a=p.parse_args()
    report=six_order_problem_specification(eta=a.eta,lam=a.lam)
    if a.probe_one_pair:
        if a.eta is None or a.lam is None:p.error('Probe requires --eta and --lam')
        from qclab.qcs01_su2_covariance import su2
        from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks
        blocks={2*j:x for j,x in coherent_control_bypass_blocks(4).items()}
        report['candidate_probe']=probe_single_pair_all_orders(blocks,
            su2([1,1,0,0]),su2([1,0,1,0]),a.eta,a.lam)
        report['probe_channel_noise_is_example_only']=True
    path=Path(a.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(path),'sdp_constructed':False,
                      'solver_executed':False,'n_orders':6,
                      'probe_ran':a.probe_one_pair,
                      'qcs01_status':'UNKNOWN'},indent=2))
