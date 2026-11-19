#!/usr/bin/env python3
"""Run reduced diagonal FO pilot, reconstruct rational witnesses, save JSON."""
from pathlib import Path
import json,hashlib,platform,sys
import numpy,scipy
from qclab.fo_reduced_lp import (build_diagonal_comb_lp,solve_diagonal_comb_lp,
     verify_serialized_diagonal_comb_certificate,deterministic_policy_benchmark,primal_to_labeled_operators)
from qclab.fo_validation import validate_fo_primal_witness
ROOT=Path(__file__).resolve().parents[1]

def run():
    models=[]
    for n,expected in [(1,'3/4'),(2,'15/16')]:
        model=build_diagonal_comb_lp(n)
        solution=solve_diagonal_comb_lp(model)
        verified=verify_serialized_diagonal_comb_certificate(solution)
        benchmark=deterministic_policy_benchmark(n)
        if not (verified['exact_optimum']==benchmark['exact_optimum']==expected):
            raise AssertionError('Mismatch between LP, proof and independent enumeration')
        levels,terminal=primal_to_labeled_operators(model,solution['primal'])
        quantum_embedding=validate_fo_primal_witness(levels,terminal)
        if not quantum_embedding['valid_numeric']:raise AssertionError('Quantum comb embedding fails')
        solution['independent_policy_enumeration']=benchmark
        solution['quantum_diagonal_embedding_numeric_check']=quantum_embedding
        models.append(solution)
    fixed=deterministic_policy_benchmark(2,fixed_second_input=True)
    fixed_solutions=[]
    for i2 in (0,1):
        fixed_model=build_diagonal_comb_lp(2,fixed_second_input=i2)
        solution=solve_diagonal_comb_lp(fixed_model)
        if verify_serialized_diagonal_comb_certificate(solution)['exact_optimum']!='7/8':
            raise AssertionError('Fixed second input dual mismatch')
        fixed_solutions.append(solution)
    if fixed['exact_optimum']!='7/8':raise AssertionError('Fixed second input enumeration mismatch')
    report={'schema_version':'QCL-S4-FO-REDUCED-PILOT-1',
            'version':'0.4.1a1', 'source':'local SciPy HiGHS on this machine',
            'solver_environment':{'python':sys.version.split()[0],'numpy':numpy.__version__,
                 'scipy':scipy.__version__,'platform':platform.system()},
            'evidence':'SOLVER_EXECUTED_PLUS_EXACT_RATIONAL_WITNESSES',
            'scope':'DIAGONAL_PSD_CLASSICAL_FO; NOT_GENERAL_QUANTUM_SDP; NOT_QUANTUM_SWITCH; NOT_QCS01',
            'models':models,'fixed_second_input_benchmark':fixed,
            'fixed_second_input_solver_certificates':fixed_solutions,
            'full_fo_4slot_status':'BLOCKED_CAPACITY_GATE; no extrapolation from diagonal LP',
            'source_sha256':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in
             ['src/qclab/fo_reduced_lp.py','scripts/run_fo_reduced_lp.py']}}
    path=ROOT/'evidence/fo-reduced-lp-pilot.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'result':'PASS','model_1slot':models[0]['exact_check']['exact_optimum'],
                      'model_2slots':models[1]['exact_check']['exact_optimum'],
                      'fixed_input_2slots':fixed['exact_optimum'],
                      'variables_2slots':models[1]['n_variables'],
                      'equalities_2slots':models[1]['n_equalities'],
                      'file':str(path)},indent=2))
    return report

if __name__=='__main__':run()
