"""Independent NUMERICAL-only checker of fixed-order comb causal recurrences.

No eigenvalue test in float64 establishes exact PSD. This is a smoke test
for extracted numerical witnesses; rigorous cone certification remains P0.
"""
from __future__ import annotations
import numpy as np
from .tensors import LabeledOperator, partial_trace
from .fo_comb import causal_hilbert_factors,comb_prefix_dimensions


def validate_fo_primal_witness(levels:tuple[LabeledOperator,...],terminal:LabeledOperator,
                               *,tol=1e-9):
    n=len(levels)
    if not 1<=n<=4:raise ValueError('Expected one through four chronological slots')
    if not isinstance(terminal,LabeledOperator):raise TypeError('Terminal must be a labeled operator')
    dp,ds,df=terminal.dimensions[0],terminal.dimensions[1],terminal.dimensions[-1]
    expected=causal_hilbert_factors(n,d_p=dp,d_slot=ds,d_f=df)
    if terminal.labels!=tuple(x for x,_ in expected) or terminal.dimensions!=tuple(d for _,d in expected):
        raise ValueError('Terminal physical axes differ from FO convention')
    expected_dims=comb_prefix_dimensions(n,d_p=dp,d_slot=ds,d_f=df)
    recurrences=[]
    for k,w in enumerate(levels,start=1):
        intended=expected[:2*k]  # includes P,I1,O1,I2,...O(k-1),I_k
        # Full expected factors with outputs O1..On; select by label explicitly.
        names=['P']
        for j in range(1,k+1):
            if j>1:names.append(f'O{j-1}')
            names.append(f'I{j}')
        dimensions=(dp,)+(ds,)*(2*k-1)
        if not isinstance(w,LabeledOperator) or w.labels!=tuple(names) or w.dimensions!=dimensions:
            raise ValueError('Incorrect physical labels in FO prefix '+str(k))
        if w.data.shape[0]!=expected_dims[k-1]:
            raise ValueError('Incorrect prefix dimension')
    if terminal.data.shape[0]!=expected_dims[-1]:
        raise ValueError('Incorrect terminal dimension')
    first=partial_trace(levels[0],('I1',))
    recurrences.append(float(np.max(np.abs(first.data-np.eye(dp)))))
    for k in range(2,n+1):
        prior=partial_trace(levels[k-1],(f'I{k}',))
        reference=np.kron(levels[k-2].data,np.eye(ds))
        recurrences.append(float(np.max(np.abs(prior.data-reference))))
    trf=partial_trace(terminal,('F',))
    recurrences.append(float(np.max(np.abs(trf.data-np.kron(levels[-1].data,np.eye(ds))))))
    operators=(*levels,terminal)
    hermiticity=[float(np.max(np.abs(w.data-w.data.conj().T))) for w in operators]
    min_eig=[float(np.linalg.eigvalsh((w.data+w.data.conj().T)/2).min()) for w in operators]
    return {'valid_numeric':bool(max(recurrences)<=tol and max(hermiticity)<=tol and min(min_eig)>=-tol),
            'scope':'NUMERICAL_FO_COMB_CONSTRAINTS_ONLY',
            'certified_exact_psd':False,
            'max_causal_residual':max(recurrences),
            'min_psd_eigenvalue':min(min_eig),
            'max_hermiticity_residual':max(hermiticity),
            'causal_residuals':recurrences,
            'tolerance':tol,
            'psd_blocks':list(expected_dims)}
