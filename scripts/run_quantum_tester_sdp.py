#!/usr/bin/env python3
"""Run/reconstruct the small coherent quantum-POVM SDP pilot.

By default runs eigenvector cutting planes with HiGHS, NOT CVXPY.
When CVXPY+Clarabel/SCS are installed, --backend cvxpy runs true conic SDPs.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.quantum_tester_sdp import (
 exact_one_slot_witness,run_quantum_tester,verify_exact_serialized,verify_numeric_serialized)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--backend',choices=('cutting_plane','cvxpy'),default='cutting_plane')
    parser.add_argument('--solver',choices=('CLARABEL','SCS'),default='CLARABEL')
    parser.add_argument('--output',default=str(ROOT/'evidence/fo-quantum-povm-pilot.json'))
    args=parser.parse_args()
    exact=exact_one_slot_witness()
    assert verify_exact_serialized(exact)['valid_exact']
    runs=[run_quantum_tester(n,backend=args.backend,solver=args.solver) for n in (1,2)]
    assert all(verify_numeric_serialized(r)['valid_numeric'] for r in runs)
    inputs=('src/qclab/quantum_cutting_plane.py','src/qclab/quantum_tester_sdp.py','src/qclab/certification.py',
            'scripts/run_quantum_tester_sdp.py','scripts/verify_quantum_tester_sdp.py',
            'tests/test_quantum_tester_sdp.py')
    result={
     'schema_version':'QCL-S4-QUANTUM-TESTER-REPORT-1',
     'version':'0.4.2a1',
     'scenario':'one/two uses of either of two noncommuting qubit replacement channels; final coherent two-outcome measurement',
     'scope':'RESTRICTED_FIXED_ORDER_TESTER; NOT_FULL_FO_4SLOTS; NOT_QCS01',
     'solver_executed':True,
     'conic_sdp_solver_executed':args.backend=='cvxpy',
     'cvxpy_conic_backend_attempted':args.backend=='cvxpy',
     'exact_one_slot':exact,
     'runs':runs,
     'source_sha256':{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in inputs},
     'limitations':['No full quantum comb causal variables optimized',
                    'The POVM optimization is a genuine PSD problem but only a restricted tester',
                    'HiGHS solves outer-approximation LPs, not native conic canonicalization',
                    'Numerical PSD residuals are not rigorous certificates',
                    'No solution or impossibility for QCS-01'],
    }
    path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(path),'backend':args.backend,
         'exact_one_slot':exact['primal_objective'],
         'summary':[{'slots':r['slots'],'success':r['verification']['primal_success'],
                    'dual_upper':r['verification']['dual_upper'],
                    'gap':r['verification']['duality_gap'],
                    'diagonal_only':r['reference']['computational_diagonal_povm_optimum'],
                    'lp_calls':r['solver'].get('lp_calls')} for r in runs]},indent=2))


if __name__=='__main__':main()
