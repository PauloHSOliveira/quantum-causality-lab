#!/usr/bin/env python3
"""Reproducible S4 FO/ABAB pilot; no full SDP solver or MATLAB execution."""
from __future__ import annotations
import hashlib,json,platform,subprocess,sys
from pathlib import Path
import numpy,scipy
from qclab.baseline_compat import compare_baseline_math,UPSTREAM_COMMIT,UPSTREAM_BLOB
from qclab.channels import unitary,choi_from_kraus,I2,H
from qclab.fo_capacity import capacity_gate,fo_capacity_inventory
from qclab.fo_comb import fo_type_orders,slot_labels,verify_memoryless_causal_chain
from qclab.fo_problem import four_slot_switch_samples
from qclab.channels import X
from run_linkfast_octave import run as octave_run
ROOT=Path(__file__).resolve().parents[1]


def main():
    x=fo_capacity_inventory(4,n_test_pairs=4)
    full=fo_capacity_inventory(4,n_test_pairs=1225)
    gate=capacity_gate(x,ram_budget_bytes=8*1024**3)
    simple=fo_capacity_inventory(2,d_p=2,d_f=2,n_test_pairs=1)
    density=numpy.array([[.5,.2j],[-.2j,.5]])
    ref=compare_baseline_math(density,unitary(H))
    small=verify_memoryless_causal_chain(unitary(I2), (unitary(X),),unitary(H))
    pairs=four_slot_switch_samples([0,1],[1,2])
    baseline=octave_run('octave',None,None)
    master={
        'schema_version':'QCL-S4-PILOT-1',
        'version':'0.4.0a1',
        'scope':'FIXED_ORDER_ABAB_PILOT; NOT_SOLVED_SDP; NOT_QC_CC',
        'methodology':'FO process normalized via small explicit W witnesses; symbolic four-slot cone inventory; one feasible FO memoryless candidate compared to TRUE quantum switch Choi.',
        'solver':{'name':None,'status':'NOT_RUN','evidence':'UNKNOWN'},
        'qcs01_viability':'UNKNOWN',
        'baseline_source':{'repo':'mtcq/switch_simulation','commit':UPSTREAM_COMMIT,'blob':UPSTREAM_BLOB,
                           'license':'GPL-3.0; code NOT redistributed',
                           'formula_python_crosscheck':ref,
                           'original_matlab_execution':baseline},
        'fo_two_slot_fixture':small,
        'fo_four_slot_abab':{'physical_slot_order':['A1','B1','A2','B2'],
             'test_pairs':pairs,'capacity':x,'gate_8_gib':gate,
             'full_1225_pair_inventory':full,
             'exact_finite_basis_sha256':json.loads((ROOT/'evidence/basis-35-manifest.json').read_text())['selection_sha256']},
        'six_type_orders':[list(o) for o in fo_type_orders()],
        'evidence_levels':{'group_rank':'PROVEN_MATH_FROM_SPRINT2',
                           'linkfast_python_formula':'INDEPENDENT_NUMERIC_FORMULA_CHECK',
                           'linkfast_original_matlab':'NOT_RUN',
                           'fo_small_trace_normalization':'TESTED_NUMERIC',
                           'fo_four_slot_frobenius':'DIAGNOSTIC_ONLY',
                           'fo_sdp_infeasible':'UNKNOWN'},
        'software':{'python':platform.python_version(),'numpy':numpy.__version__,
                    'scipy':scipy.__version__},
        'source_sha256':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in
            ['src/qclab/fo_comb.py','src/qclab/fo_capacity.py','src/qclab/fo_problem.py',
             'src/qclab/baseline_compat.py','src/qclab/fo_validation.py',
             'scripts/verify_sprint4_audit.py','tests/test_sprint4_foundations.py']}
    }
    (ROOT/'evidence/sprint4-pilot-audit.json').write_text(json.dumps(master,indent=2,sort_keys=True)+'\n')
    (ROOT/'evidence/fo-abab-capacity.json').write_text(json.dumps(full,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'sprint':4,'status':'PILOT_PARTIAL','s4_01_matlab':baseline['status'],
                      's4_02_capacity':gate['decision'],
                      's4_03_fo_examples':len(pairs),'s4_04_certificate':'NOT_RUN',
                      'files':['evidence/sprint4-pilot-audit.json','evidence/fo-abab-capacity.json']},indent=2))

if __name__=='__main__': main()
