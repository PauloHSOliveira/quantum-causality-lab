"""Nonconstant invariant linear objective and independent physical FO witnesses.

QCS-01 S4.14 CALIBRATION ONLY: all unknown slots set to identity, the target
Choi is Z_CONTROL tensor identity_TARGET (a control phase flip). Maximize
Tr(J_Z L(W)). For CPTP external maps L(W), Tr(J_Z L(W)) <= 16 and a
physical FO bypass control-phase witness attains 16. The distinct physical
control-identity witness attains 0. Both witnesses belong to every one of
the six fixed type orders when slot channels are identity; this does not
solve any arbitrary-channel quantum switch problem.
"""
from __future__ import annotations

import numpy as np
from .qcs01_su2_reduced import (
    coherent_control_bypass_blocks,independent_control_bypass_unitary_choi,
    link_kernel,link_forward,link_adjoint,reduced_pairing,inventory,
)
from .qcs01_su2_covariance import choi_of_kraus,su2,external_action
from .qcs01_su2_fo4_causal import causal_residuals

SCHEMA = 'QCL-S4-14-SU2-NONTRIVIAL-OBJECTIVE-1'
SCOPE = 'INVARIANT_CONTROL_PHASE_FO_OPTIMIZATION_CALIBRATION; NOT_QCS01'
QCS01_STATUS = 'UNKNOWN'
CONTROL_Z = np.diag([1., -1.]).astype(complex)
TARGET_ID = np.eye(2, dtype=complex)
EXTERNAL_PHASE = np.kron(CONTROL_Z, TARGET_ID)
ANALYTIC_OPTIMUM = 16.0


def phase_target_choi():
    """Unnormalized P=CT,F=CT Choi of unitary Z_C tensor I_T."""
    v=EXTERNAL_PHASE.T.reshape(-1)
    return np.outer(v,v.conj())


def control_phase_witness(n_slots=4):
    """A fixed-order causal comb: control Z gate and target through n slots.

    The singlet (j2=0) target block is unchanged relative to coherent
    control bypass; only the Pcontrol/Fcontrol maximally entangled vector
    changes from |00>+|11> to |00>-|11>.
    """
    blocks=coherent_control_bypass_blocks(n_slots)
    out={j:x.copy() for j,x in blocks.items()}
    assert set(out)==set(range(n_slots+2))  # spin j=0..n+1, not doubled
    m=out[0].shape[0]//4
    signs=np.repeat(np.array([1.,1.,1.,-1.]),m)
    out[0]=signs[:,None]*out[0]*signs[None,:]
    return out


def calibration_components(n_slots=4):
    if n_slots not in (1,2,4):
        raise ValueError('Supported fixed-order calibration slot counts: 1,2,4')
    slot=choi_of_kraus((np.eye(2,dtype=complex),))
    kernels=link_kernel((slot,)*n_slots,n_slots=n_slots)
    target=phase_target_choi()
    H=link_adjoint(target,kernels,n_slots=n_slots)
    return kernels,H,target


def check_calibration(n_slots=4,tol=5e-10):
    """Multiple independent numerical checks; no QCS01 SDP solves."""
    kernels,H,target=calibration_components(n_slots)
    good=control_phase_witness(n_slots)
    bad=coherent_control_bypass_blocks(n_slots)
    good_choi=link_forward(good,kernels,n_slots=n_slots)
    bad_choi=link_forward(bad,kernels,n_slots=n_slots)
    identity_choi=independent_control_bypass_unitary_choi([np.eye(2)]*n_slots)
    expected_good=float(np.vdot(target,good_choi).real)
    expected_bad=float(np.vdot(target,bad_choi).real)
    reduced_good=float(reduced_pairing(H,good).real)
    reduced_bad=float(reduced_pairing(H,bad).real)
    good_causal=causal_residuals({2*j:x for j,x in good.items()},n_slots=n_slots,tol=tol)
    bad_causal=causal_residuals({2*j:x for j,x in bad.items()},n_slots=n_slots,tol=tol)
    rng=np.random.default_rng(1414+n_slots)
    sample_rot=su2(rng.normal(size=4))
    transformed=external_action(sample_rot)@target@external_action(sample_rot).conj().T
    invariance_error=float(np.linalg.norm(transformed-target,'fro'))
    results={
        'n_slots':n_slots,'spin_psd_blocks':[s['psd_block_dim'] for s in inventory(n_slots)['sectors']],
        'phase_witness_objective':expected_good,
        'identity_witness_objective':expected_bad,
        'phase_witness_forward_frobenius_error':float(np.linalg.norm(good_choi-target,'fro')),
        'identity_witness_forward_frobenius_error':float(np.linalg.norm(bad_choi-identity_choi,'fro')),
        'phase_witness_hs_adjoint_error':abs(expected_good-reduced_good),
        'identity_witness_hs_adjoint_error':abs(expected_bad-reduced_bad),
        'su2_objective_invariance_frobenius_error':invariance_error,
        'phase_witness_causal':good_causal,
        'identity_witness_causal':bad_causal,
        'physical_CPTP_upper_bound':ANALYTIC_OPTIMUM,
        'upper_bound_argument':'J_Z is rank-one with operator norm 4; Tr(J_out)=4 for all physical CT CPTP outputs; hence Tr(J_Z J_out)<=16.',
        'attained_by_phase_witness':True,
        'not_constant_on_FO':True,
        'full_ct_4096_dense_allocated':False,
        'qcs01_status':QCS01_STATUS,
    }
    maxerr=max(results[k] for k in (
        'phase_witness_forward_frobenius_error','identity_witness_forward_frobenius_error',
        'phase_witness_hs_adjoint_error','identity_witness_hs_adjoint_error',
        'su2_objective_invariance_frobenius_error'))
    if (not good_causal['valid_numeric'] or not bad_causal['valid_numeric']
        or abs(expected_good-16)>tol or abs(expected_bad)>tol or maxerr>tol):
        raise AssertionError('Invariant nontrivial FO calibration witness failed')
    return results
