#!/usr/bin/env python3
"""No-solver source-checked re-verification of FO prefix elimination fixtures."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_terminal_elimination import SCHEMA,SCOPE,CONVENTIONS_ID,FOLayout,ORDER_TYPES
from run_qcs01_fo4_terminal_elimination import SOURCES,run


def verify(path):
    data=json.loads(Path(path).read_text())
    if data.get('schema_version')!=SCHEMA or data.get('scope')!=SCOPE or data.get('conventions_id')!=CONVENTIONS_ID:
        raise ValueError('Scientific schema, scope or conventions mismatch')
    if set(data.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Source SHA256 manifest malformed')
    for source in SOURCES:
        if hashlib.sha256((ROOT/source).read_bytes()).hexdigest()!=data['source_sha256'][source]:
            raise ValueError('SHA256 source mismatch: '+source)
    if data.get('solver_executed') is not False or data.get('canonicalization_executed') is not False:
        raise ValueError('Unsupported solver/canonicalization claim')
    if any(data.get(k)!='UNKNOWN' for k in ('fo_feasibility','mix_feasibility','qc_cc_feasibility','qcs01_status')):
        raise ValueError('Unsupported QCS-01 conclusion')
    if data.get('largest_ct_terminal_dense_allocated') is not False or data.get('basis_samples_evaluated')!=0:
        raise ValueError('Unsupported dense operator / basis-test provenance')
    if data.get('fixed_order_types')!=list(ORDER_TYPES):
        raise ValueError('Missing or altered fixed-order types')
    cap=FOLayout().symbolic_inventory()
    if data.get('terminal_only_capacity_per_order')!=cap:
        raise ValueError('Altered exact terminal cone inventory')
    if data.get('status')!='PROVEN_SYMBOLIC_EQUIVALENCE_NUMERIC_SMALL_FIXTURES; NO_SOLVER':
        raise ValueError('Unsupported result status')
    if data.get('preflight_gate',{}).get('decision')!='BLOCKED':
        raise ValueError('Full dense FO gate cannot be lifted by this study')
    budget=data['preflight_gate'].get('ram_budget_bytes')
    if type(budget) is not int or budget<=0 or budget%(1024**3):
        raise ValueError('Unexpected RAM budget')
    # Recompute every deterministic result, but exclude wall-time and cumulative
    # RSS from equality: these are runtime measurements, not scientific proof.
    expected=run(ram_budget_gib=budget//(1024**3))
    for key in expected:
        if key=='runtime':
            continue
        if data.get(key)!=expected[key]:
            if key=='numeric_probes':
                _check_close_probes(data.get(key),expected[key])
            else:
                raise ValueError('Report recomputation mismatch: '+key)
    runtime=data.get('runtime',{})
    required=('peak_process_rss_mib_before','peak_process_rss_mib_after',
              'python_tracemalloc_peak_bytes','wall_seconds_fixtures','rss_warning')
    if set(runtime)!=set(required) or any(type(runtime[k]) not in (int,float) or not np.isfinite(runtime[k]) or runtime[k]<0 for k in required[:4]):
        raise ValueError('Malformed performance provenance')
    return {'valid_symbolic_equivalence_audit':True,
            'all_small_fixtures':len(expected['numeric_probes']),
            'full_fo_terminal_psd_dim':4096,
            'eliminated_real_prefix_variables':279616,
            'largest_psd_dimension_reduced':False,
            'all_six_fixed_order_type_words':list(ORDER_TYPES),
            'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}


def _check_close_probes(actual,expected):
    if not isinstance(actual,list) or len(actual)!=len(expected):
        raise ValueError('Missing test probes')
    for a,b in zip(actual,expected):
        if set(a)!=set(b):raise ValueError('Test probe field mismatch')
        for key in ('n_slots','d_p','d_f','terminal_dim','small_fixture_only'):
            if a[key]!=b[key]:raise ValueError('Test fixture metadata altered')
        for key in ('physical_witness','complex_hs_adjoint'):
            av=a[key];bv=b[key]
            if set(av)!=set(bv):raise ValueError('Test verifier fields altered')
            for name in av:
                if isinstance(bv[name],list):
                    if not np.allclose(av[name],bv[name],atol=1e-9,rtol=0):
                        raise ValueError('Altered per-stage causal residual')
                elif isinstance(bv[name],bool) or bv[name] is None or isinstance(bv[name],str):
                    if av[name]!=bv[name]:raise ValueError('Altered probe status')
                elif not np.isfinite(av[name]) or abs(av[name]-bv[name])>1e-9:
                    raise ValueError('Altered numerical probe')
        if not np.isfinite(a['noncausal_positive_perturbation_max_causal_residual']) or abs(a['noncausal_positive_perturbation_max_causal_residual']-b['noncausal_positive_perturbation_max_causal_residual'])>1e-9:
            raise ValueError('Altered negative test result')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('report',nargs='?',default='evidence/qcs01-fo4-terminal-elimination-local.json')
    args=p.parse_args()
    print(json.dumps(verify(args.report),indent=2))
