#!/usr/bin/env python3
"""Reproducible solver-free FO terminal-only exact-equivalence small fixtures."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time
import tracemalloc
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_terminal_elimination import (
    SCHEMA,SCOPE,CONVENTIONS_ID,ORDER_TYPES,FOLayout,full_causal_linear_map,
    verify_adjoint,equality_residuals,explicit_memoryless_terminal,
)
from qclab.qcs01_fo4_preflight import strict_gate,validated_basis_manifest,symbolic_capacity

SOURCES=('src/qclab/qcs01_fo4_terminal_elimination.py',
         'scripts/run_qcs01_fo4_terminal_elimination.py',
         'scripts/verify_qcs01_fo4_terminal_elimination.py',
         'tests/test_qcs01_fo4_terminal_elimination.py')


def layouts():
    return (FOLayout(n_slots=1,d_p=2,d_f=2),
            FOLayout(n_slots=2,d_p=2,d_f=2),
            FOLayout(n_slots=2,d_p=4,d_f=4),
            FOLayout(n_slots=3,d_p=1,d_f=1),
            FOLayout(n_slots=4,d_p=1,d_f=1))


def rss_mib():
    val=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return val/(1024**2) if sys.platform=='darwin' else val/1024


def run(*,max_hilbert_dim=256,ram_budget_gib=8):
    if type(max_hilbert_dim) is not int or max_hilbert_dim<1 or max_hilbert_dim>256:
        raise ValueError('Only safe small dense fixtures (dimension <= 256) are permitted')
    if type(ram_budget_gib) is not int or ram_budget_gib<=0:
        raise ValueError('RAM budget must be a positive integer GiB')
    basis=validated_basis_manifest(ROOT/'evidence/basis-35-manifest.json')
    layout=FOLayout()
    inventory=layout.symbolic_inventory()
    prior=symbolic_capacity(n_test_pairs=1225)
    if (inventory['full_real_hermitian_variables']!=prior['n_real_scalar_variables'] or
        inventory['raw_equality_entries_unchanged']!=prior['n_causal_equalities_raw'] or
        inventory['full_psd_block_dims']!=[x[0] for x in prior['psd_block_shapes']]):
        raise AssertionError('Independent four-slot cone inventories disagree')
    gate=strict_gate(prior,ram_budget_bytes=ram_budget_gib*1024**3)
    if gate['allowed']:
        raise AssertionError('Unmeasured full four-slot solver memory must remain BLOCKED')
    before=rss_mib();tracemalloc.start();start=time.perf_counter()
    probes=[]
    for index,small in enumerate(layouts()):
        if small.terminal_dim>max_hilbert_dim:
            continue
        w=explicit_memoryless_terminal(small,max_hilbert_dim=max_hilbert_dim)
        primal=equality_residuals(w,small,max_hilbert_dim=max_hilbert_dim)
        rng=np.random.default_rng(44000+index)
        random_w=rng.normal(size=w.shape)+1j*rng.normal(size=w.shape)
        multipliers=tuple(rng.normal(size=small.shape_for(labels))+1j*rng.normal(size=small.shape_for(labels))
                          for labels in small.constraint_labels())
        dual=verify_adjoint(random_w,multipliers,small,max_hilbert_dim=max_hilbert_dim)
        perturbed=w.copy();perturbed[0,0]+=.15
        corrupted=equality_residuals(perturbed,small,max_hilbert_dim=max_hilbert_dim,psd_check=False)
        if not primal['valid_numeric'] or dual['absolute_error']>1e-9 or corrupted['valid_numeric']:
            raise AssertionError(f'Small full-FO terminal elimination diagnostic failed for {small}')
        probes.append({'n_slots':small.n_slots,'d_p':small.d_p,'d_f':small.d_f,
                       'terminal_dim':small.terminal_dim,
                       'physical_witness':primal,
                       'complex_hs_adjoint':dual,
                       'noncausal_positive_perturbation_max_causal_residual':corrupted['max_causal_frobenius_residual'],
                       'small_fixture_only':True})
    if len(probes)!=len(layouts()):
        raise RuntimeError('Need safe threshold >=256 to reproduce all five small fixtures')
    _,tracemalloc_peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    return {'schema_version':SCHEMA,'scope':SCOPE,'conventions_id':CONVENTIONS_ID,
            'status':'PROVEN_SYMBOLIC_EQUIVALENCE_NUMERIC_SMALL_FIXTURES; NO_SOLVER',
            'mathematical_equivalence_statement':'W>=0 and A(W)=b if and only if all Wk>=0 and full causal comb equalities hold; Wk uniquely reconstructed by normalized partial traces',
            'proof_status':'EXACT_ALGEBRAIC_DERIVATION_DOCUMENTED; NOT_FORMAL_PROOF_ASSISTANT',
            'terminal_only_capacity_per_order':inventory,
            'fixed_order_types':list(ORDER_TYPES),
            'six_orders_equivalent_structural_capacity_only':True,
            'basis_reference':basis,
            'basis_samples_evaluated':0,
            'preflight_gate':gate,
            'numeric_probes':probes,
            'runtime':{'peak_process_rss_mib_before':before,
                       'peak_process_rss_mib_after':rss_mib(),
                       'python_tracemalloc_peak_bytes':tracemalloc_peak,
                       'wall_seconds_fixtures':time.perf_counter()-start,
                       'rss_warning':'ru_maxrss is cumulative; tracemalloc excludes native allocations'},
            'largest_ct_terminal_dense_allocated':False,
            'canonicalization_executed':False,'solver_executed':False,
            'fo_feasibility':'UNKNOWN','mix_feasibility':'UNKNOWN',
            'qc_cc_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--max-hilbert-dim',type=int,default=256)
    p.add_argument('--ram-budget-gib',type=int,default=8)
    p.add_argument('--output',default='evidence/qcs01-fo4-terminal-elimination-local.json')
    args=p.parse_args()
    report=run(max_hilbert_dim=args.max_hilbert_dim,ram_budget_gib=args.ram_budget_gib)
    report['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    path=Path(args.output)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,sort_keys=True,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'report':str(path),'status':report['status'],
        'full_real_parameters':report['terminal_only_capacity_per_order']['full_real_hermitian_variables'],
        'terminal_only_real_parameters':report['terminal_only_capacity_per_order']['terminal_only_real_hermitian_variables'],
        'eliminated_variables':report['terminal_only_capacity_per_order']['exactly_eliminated_real_prefix_variables'],
        'largest_psd_dimension':report['terminal_only_capacity_per_order']['terminal_dim'],
        'small_fixtures_checked':len(report['numeric_probes']),
        'max_small_adjoint_error':max(v['complex_hs_adjoint']['absolute_error'] for v in report['numeric_probes']),
        'gate':report['preflight_gate']['decision'],
        'solver_executed':False,'qcs01_status':report['qcs01_status'],
        'runtime':report['runtime']},indent=2))

if __name__=='__main__':main()
