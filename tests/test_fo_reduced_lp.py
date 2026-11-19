"""Regression tests for HiGHS witness extraction and exact FO pilot validation."""
import copy
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
import pytest
from qclab.fo_reduced_lp import (
    build_diagonal_comb_lp,solve_diagonal_comb_lp,exact_verify_certificate,
    verify_serialized_diagonal_comb_certificate,deterministic_policy_benchmark,
    primal_to_labeled_operators,prob_A,prob_B)
from qclab.fo_validation import validate_fo_primal_witness


@pytest.mark.parametrize('n,nvars,neq,optimum',[(1,10,5,'3/4'),(2,42,21,'15/16')])
def test_exact_solver_and_independent_enumeration(n,nvars,neq,optimum):
    model=build_diagonal_comb_lp(n)
    assert (model.n_variables,model.n_equalities)==(nvars,neq)
    solution=solve_diagonal_comb_lp(model)
    assert solution['solver']['success']
    assert verify_serialized_diagonal_comb_certificate(solution)['exact_optimum']==optimum
    assert deterministic_policy_benchmark(n)['exact_optimum']==optimum


@pytest.mark.parametrize('i2',[0,1])
def test_fixed_second_input_exact_lp_certified(i2):
    model=build_diagonal_comb_lp(2,fixed_second_input=i2)
    sol=solve_diagonal_comb_lp(model)
    assert (model.n_variables,model.n_equalities)==(22,13)
    assert verify_serialized_diagonal_comb_certificate(sol)['exact_optimum']=='7/8'
    assert deterministic_policy_benchmark(2,fixed_second_input=True)['exact_optimum']=='7/8'


def test_adaptive_advantage_is_rational_and_nonzero():
    assert F(deterministic_policy_benchmark(2)['exact_optimum'])-F(deterministic_policy_benchmark(2,fixed_second_input=True)['exact_optimum'])==F(1,16)


@pytest.mark.parametrize('n',[1,2])
def test_psd_diagonal_comb_embeds_in_existing_quantum_causal_validator(n):
    model=build_diagonal_comb_lp(n)
    sol=solve_diagonal_comb_lp(model)
    prefixes,terminal=primal_to_labeled_operators(model,sol['primal'])
    result=validate_fo_primal_witness(prefixes,terminal)
    assert result['valid_numeric'] and result['max_causal_residual']<1e-12
    assert result['min_psd_eigenvalue']>=0


def test_certificate_rejects_corrupted_primal():
    sol=solve_diagonal_comb_lp(build_diagonal_comb_lp(2))
    changed=copy.deepcopy(sol);changed['primal'][0]='-1'
    with pytest.raises(ValueError,match='PSD'):verify_serialized_diagonal_comb_certificate(changed)


def test_certificate_rejects_corrupted_dual():
    sol=solve_diagonal_comb_lp(build_diagonal_comb_lp(2))
    changed=copy.deepcopy(sol);changed['dual']=['0']*len(sol['dual'])
    with pytest.raises(ValueError,match='Dual|gap'):verify_serialized_diagonal_comb_certificate(changed)


def test_certificate_rejects_corrupted_metadata():
    sol=solve_diagonal_comb_lp(build_diagonal_comb_lp(2))
    changed=copy.deepcopy(sol);changed['n_variables']=999
    with pytest.raises(ValueError,match='metadata'):verify_serialized_diagonal_comb_certificate(changed)


def test_certificate_rejects_corrupted_objective():
    sol=solve_diagonal_comb_lp(build_diagonal_comb_lp(1))
    changed=copy.deepcopy(sol);changed['exact_check']['exact_optimum']='1'
    with pytest.raises(ValueError,match='differs'):verify_serialized_diagonal_comb_certificate(changed)


def test_builder_does_not_accept_unmodeled_3slot_case():
    with pytest.raises(ValueError,match='one or two'):build_diagonal_comb_lp(3)
    with pytest.raises(ValueError,match='Second slot absent'):build_diagonal_comb_lp(1,fixed_second_input=1)


def test_transition_probabilities_sum_to_one_exactly():
    for h,i in [(h,i) for h in range(2) for i in range(2)]:
        assert sum((prob_A(h,i,o) for o in range(2)),F(0))==1
        assert sum((prob_B(h,i,o) for o in range(2)),F(0))==1


def test_offline_serialized_certificate_checks_without_solver_import():
    from importlib.util import spec_from_file_location,module_from_spec
    path=Path(__file__).resolve().parents[1]/'scripts/verify_fo_reduced_lp_pilot.py'
    spec=spec_from_file_location('qcl_fo_reduced_verifier',path)
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    report=mod.verify(Path(__file__).resolve().parents[1]/'evidence/fo-reduced-lp-pilot.json')
    assert report['valid_exact'] and report['solver_calls_by_verifier']==0
