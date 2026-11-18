"""Independent small-cone infeasibility check; not a QCS-01 dual solver."""
from __future__ import annotations
import numpy as np


def verify_psd_farkas_certificate(*, b:np.ndarray, y:np.ndarray,
                                   adjoint_blocks: list[np.ndarray], tol:float=1e-12):
    """Check A*(y) in product PSD cones, <b,y> < 0 for A(X)=b, X PSD.

    The caller supplies A*(y) explicitly as one Hermitian matrix per cone block.
    This validates the cone/margin rule but does not check the caller's A*.
    """
    b=np.asarray(b,dtype=float)
    y=np.asarray(y,dtype=float)
    if b.shape!=y.shape: raise ValueError('b and y must have same shape')
    margin=float(np.dot(b,y))
    min_eigs=[]
    for block in adjoint_blocks:
        block=np.asarray(block,dtype=complex)
        if block.ndim!=2 or block.shape[0]!=block.shape[1]: raise ValueError('PSD block must be square')
        if not np.allclose(block,block.conj().T,atol=tol,rtol=0): raise ValueError('PSD block not Hermitian')
        min_eigs.append(float(np.min(np.linalg.eigvalsh(block))))
    valid=bool(margin < -tol and all(v>=-tol for v in min_eigs))
    return {'valid':valid,'margin_b_dot_y':margin,'min_eigenvalues':min_eigs,
            'scope':'PSD Farkas toy only; QC-CC A* not yet implemented'}
