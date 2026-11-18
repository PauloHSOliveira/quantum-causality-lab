"""Independent implementation of the *documented* state-to-channel link formula.

Source reference (NOT copied into this package):
mtcq/switch_simulation, commit 35804bc5a3a7d522d4f02becd8a9cba081078261,
SDP/linkFAST.m, blob ed0887674f01882b6c83f8532e13b9f53ac50ddf.

Original MATLAB function delegates a subsystem permutation to PermuteSystems
(QETLAB). This Python code does NOT execute the original MATLAB function.
"""
from __future__ import annotations
import numpy as np
from .channels import Choi, apply_choi

UPSTREAM_COMMIT = '35804bc5a3a7d522d4f02becd8a9cba081078261'
UPSTREAM_BLOB = 'ed0887674f01882b6c83f8532e13b9f53ac50ddf'


def documented_matlab_link_formula(state: np.ndarray, channel: Choi) -> np.ndarray:
    """Compute Tr_in[(state.T ⊗ I_out) J] with explicit finite-dimensional matrices.

    This is the *mathematical formula* in the upstream linkFAST.m header,
    not a claim of having executed MATLAB's PermuteSystems implementation.
    """
    state = np.asarray(state, dtype=np.complex128)
    if state.shape != (channel.d_in, channel.d_in):
        raise ValueError('Input operator and channel input dimensions must match')
    if not np.all(np.isfinite(state)):
        raise ValueError('Nonfinite input')
    d_in, d_out = channel.d_in, channel.d_out
    total = (np.kron(state.T, np.eye(d_out)) @ channel.data)
    tensor = total.reshape(d_in, d_out, d_in, d_out)
    return np.einsum('xyxv->yv', tensor)


def source_line_vectorization(state: np.ndarray, channel: Choi) -> np.ndarray:
    """Independently re-express MATLAB's kron(conj(A(:)'),I) line.

    Reconstruct the needed permuted vector by its four physical indices;
    column-major A(:) and C(:) are retained. This avoids silently relying
    on NumPy's row-major flattening. A must be Hermitian as in original docs.
    """
    state = np.asarray(state, dtype=np.complex128)
    if state.shape != (channel.d_in, channel.d_in) or not np.allclose(state,state.conj().T):
        raise ValueError('A must be a Hermitian input state/operator')
    di,do=channel.d_in,channel.d_out
    J=channel.data.reshape(di,do,di,do)
    rearranged=np.empty(di*di*do*do,dtype=complex)
    for u in range(di):
        for x in range(di):
            for v in range(do):
                for y in range(do):
                    idx=do*do*(x+di*u)+(y+do*v)
                    rearranged[idx]=J[u,y,x,v]
    avec=state.reshape(-1,order='F')
    cvec=np.kron(avec.conj()[None,:],np.eye(do*do)) @ rearranged
    return cvec.reshape(do,do,order='F')


def compare_baseline_math(state: np.ndarray, channel: Choi) -> dict:
    direct=apply_choi(channel,state)
    formula=documented_matlab_link_formula(state,channel)
    vector=source_line_vectorization(state,channel)
    return {'formula_max_abs_error':float(np.max(np.abs(formula-direct))),
            'vectorization_max_abs_error':float(np.max(np.abs(vector-direct))),
            'upstream_commit':UPSTREAM_COMMIT,
            'upstream_blob':UPSTREAM_BLOB,
            'matlab_executed':False}
