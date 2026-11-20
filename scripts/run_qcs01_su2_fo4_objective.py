#!/usr/bin/env python3
"""Solver-free nonconstant invariant objective reference, physical FO witnesses."""
import argparse,hashlib,json,sys,time,resource
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_objective import SCHEMA,SCOPE,check_calibration

SOURCES=('src/qclab/qcs01_su2_fo4_objective.py',
         'scripts/run_qcs01_su2_fo4_objective.py',
         'scripts/verify_qcs01_su2_fo4_objective.py',
         'tests/test_qcs01_su2_fo4_objective.py')


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',default='evidence/qcs01-su2-fo4-nontrivial-objective-local.json')
    args=p.parse_args();start=time.perf_counter()
    probes=[check_calibration(n) for n in (1,2,4)]
    report={'schema_version':SCHEMA,'scope':SCOPE,'status':'NONCONSTANT_SU2_FO_PHYSICAL_WITNESSES_CHECKED; NO_SDP',
            'cases':probes,'objective':'max <J_ZCONTROL, L_I(W)>',
            'six_orders_identical_on_identity_slot_chois':True,
            'all_four_slot_target_links_matrix_free':True,'analytical_upper_bound':16.0,
            'duration_seconds':time.perf_counter()-start,
            'solver_executed':False,'qcs01_status':'UNKNOWN'}
    report['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    out=Path(args.output);out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(report,sort_keys=True,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'report':str(out),'status':report['status'],
                      'slots':[x['n_slots'] for x in probes],
                      'phase_objectives':[x['phase_witness_objective'] for x in probes],
                      'identity_objectives':[x['identity_witness_objective'] for x in probes],
                      'worst_causal_residual':max(x['phase_witness_causal']['max_causal_block_frobenius_residual'] for x in probes),
                      'solver_executed':False,'qcs01_status':'UNKNOWN'},indent=2))
if __name__=='__main__':main()
