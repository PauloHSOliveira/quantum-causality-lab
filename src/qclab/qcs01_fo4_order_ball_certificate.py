"""S4.29 order-parametric interval reconstruction, half-noise frozen eight pairs.

The S4.25 ABAB verifier and source hashes remain unchanged. This module
reuses the exact Arb primitives, not a numerical coefficient matrix.
"""
import numpy as np
from flint import arb, ctx
from .qcs01_fo4_preflight import ORDER_TYPES
from .qcs01_su2_fo4_causal import paths
from .qcs01_fo4_ball_certificate import (
    TRACE, EXPECTED_PAIRS, herm, matrix, exact_quaternion_lifts, choi,
    switch_target, pair_hs, kron, causal_adjoint_ball, sector_matrices,
    contract_external, gram_adjoint, _mid_numpy, dyadic, positive_congruence,
    endpoint,
)

SCHEMA = 'QCL-S4-29-FO-ORDER-BALL-CERTIFICATE-1'


def ordered_slot_product(order, a, b):
    """Build the untransposed slot Choi product in chronological order."""
    if order not in ORDER_TYPES:
        raise ValueError('Unsupported fixed order')
    slots = [a if label == 'A' else b for label in order]
    return kron(kron(slots[0], slots[1]), kron(slots[2], slots[3]))


def reconstruct(causal,switch,pairs=EXPECTED_PAIRS,*,order,on_progress=None):
    """Rebuild H and b from exact inputs using ball arithmetic.

    Only unbalanced weight=1, switch weight=1, the frozen 8-pair inventory is
    supported. Scaled switch equations carry exact factor 1/sqrt(8).
    The causal adjoint uses unweighted Frobenius coordinates.
    """
    if order not in ORDER_TYPES:raise ValueError('Unsupported fixed order')
    if tuple(pairs)!=EXPECTED_PAIRS:raise ValueError('Unexpected pair inventory')
    y=tuple({j:herm(matrix(v)) for j,v in stage.items()} for stage in causal)
    if len(y)!=5 or any(set(stage)!=set(paths(n)) for stage,n in zip(y,(1,3,5,7,9))):
        raise ValueError('Invalid causal dual inventory')
    for stage,n in zip(y,(1,3,5,7,9)):
        for j,v in stage.items():
            d=2*len(paths(n)[j])
            if (v.nrows(),v.ncols())!=(d,d):raise ValueError('Invalid causal dual shape')
    switch=np.asarray(switch)
    if switch.shape!=(8,16,16):raise ValueError('Invalid external dual shape')
    external=tuple(herm(matrix(v))/arb(8).sqrt() for v in switch)
    rhs=y[0][1].trace().real
    lifts=exact_quaternion_lifts()
    channels={i:choi(lifts[i]) for i in sorted({i for p in pairs for i in p})}
    slots=[]
    for (i,j),v in zip(pairs,external):
        a,b=channels[i],channels[j]
        rhs+=pair_hs(v,switch_target(a,b))
        # Chronological positions remain distinct; only their insertions repeat.
        slots.append(ordered_slot_product(order,a,b).conjugate())
    h=causal_adjoint_ball(y)
    for j in range(6):
        fs=sector_matrices(10,2*j)
        m=len(paths(10)[2*j])
        for k,(slot,v) in enumerate(zip(slots,external)):
            h[2*j]=h[2*j]+contract_external(gram_adjoint(fs,slot),v,m)
            if on_progress:on_progress({'stage':'LINK_ENCLOSED','spin':j,'pair_index':k+1,'pair_count':len(slots)})
        del fs
        h[2*j]=herm(h[2*j])
    return {j:h[2*j] for j in range(6)},rhs


def certify(causal,switch,*,order,precision_bits=96,on_progress=None):
    """Attempt rigorous fixed-order exclusion; inconclusive if any test fails."""
    if type(precision_bits) is not int or not 80<=precision_bits<=256:
        raise ValueError('Precision must be 80..256 bits')
    old_prec=ctx.prec
    try:
        ctx.prec=precision_bits
        h,rhs=reconstruct(causal,switch,order=order,on_progress=on_progress)
        # Propose a rational common shift halfway between rhs/64 and
        # the numerical minimum normalized eigenvalue. All acceptance
        # uses verified interval inequalities, not these proposals.
        minima=[]
        for j,v in h.items():
            mid=_mid_numpy(v)/(2*j+1)
            minima.append(float(np.linalg.eigvalsh((mid+mid.conj().T)/2).min()))
        numerical_floor=min(minima)
        guess=(float(rhs.mid())/TRACE+numerical_floor)/2
        t=dyadic(guess)
        lower_margin=(TRACE*t-rhs).lower()
        rows=[]
        for j,v in h.items():
            ok,low=positive_congruence(v,t*(2*j+1))
            row={'spin':j,'dimension':v.nrows(),'positive_congruence_verified':bool(ok),
                 'congruence_row_margin_endpoint':endpoint(low),'row_margin_display':str(low)}
            rows.append(row)
            if on_progress:on_progress({'stage':'PSD_CHECKED',**row})
        passed=bool(lower_margin>0 and all(r['positive_congruence_verified'] for r in rows))
        return {'schema_version':SCHEMA,'order':order,'eta':.5,'lambda':.5,
                'pairs':[list(p) for p in EXPECTED_PAIRS],
                'precision_bits':precision_bits,'trace':TRACE,
                'shift_exact_dyadic':endpoint(t),
                'rhs_enclosure':str(rhs),'rhs_upper_endpoint':endpoint(rhs.upper()),
                'margin_lower_endpoint':endpoint(lower_margin),'margin_lower_display':str(lower_margin),
                'margin_strictly_positive':bool(lower_margin>0),'sector_checks':rows,
                'rigorous_certificate':passed,
                'fo_order_status':'EXCLUDED' if passed else 'UNKNOWN',
                'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN',
                'status':f'{order}_EXCLUSION_CERTIFIED' if passed else 'CERTIFICATION_INCONCLUSIVE',
                'optimizer_calls':0,
                'proof_scope':f'FIXED_{order}_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_SU2_CAUSAL_REDUCTION'}
    finally:ctx.prec=old_prec
