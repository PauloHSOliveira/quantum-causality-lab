"""S5.5: interval certificate for a common MIX dual at half noise.

No numerical eigenvalue, optimizer convergence, or primal residual is
used to accept a proof. All input binary64 entries are exact dyadics,
Hermitianized algebraically. Twice-spin keys in the causal coordinates.
"""
import math
import numpy as np
from flint import arb, acb, ctx
from .qcs01_fo4_preflight import ORDER_TYPES
from .qcs01_su2_fo4_causal import paths
from .qcs01_fo4_order_ball_certificate import ordered_slot_product
from .qcs01_fo4_ball_certificate import (
    TRACE, EXPECTED_PAIRS, herm, matrix, exact_quaternion_lifts, choi,
    switch_target, pair_hs, causal_adjoint_ball, sector_matrices,
    contract_external, gram_adjoint, dyadic, positive_congruence, endpoint,
)

SCHEMA="QCL-S5-05-MIX-BALL-CERTIFICATE-1"


def homogeneous_adjoint_ball(z, n_slots=4):
    """D*=C* - <z,b_c>/T0 times the physical-trace operator."""
    h=causal_adjoint_ball(z,n_slots=n_slots)
    correction=z[0][1].trace().real/(4*2**n_slots)
    for j,v in h.items():
        shift=acb(correction*(j+1))
        for k in range(v.nrows()):
            v[k,k]-=shift
    return h


def convert_causal(z):
    if len(z)!=5:
        raise ValueError("Expected five causal stages")
    result=[]
    for stage,n in zip(z,(1,3,5,7,9)):
        pp=paths(n)
        if set(stage)!=set(pp):
            raise ValueError("Invalid causal sectors")
        converted={}
        for j,v in stage.items():
            d=2*len(pp[j])
            if np.asarray(v).shape!=(d,d):
                raise ValueError("Invalid causal shape")
            converted[j]=herm(matrix(v))
        result.append(converted)
    return tuple(result)


def common_inputs(switch,pairs):
    if np.asarray(switch).shape!=(len(pairs),16,16):
        raise ValueError("Invalid switch dual")
    # MIX archives unscaled Y. Do NOT apply the FO 1/sqrt(8) factor.
    external=tuple(herm(matrix(v)) for v in switch)
    lifts=exact_quaternion_lifts()
    channels={i:choi(lifts[i]) for i in sorted({i for p in pairs for i in p})}
    beta=sum((pair_hs(v,switch_target(channels[i],channels[j]))
              for (i,j),v in zip(pairs,external)),arb(0))
    return external,channels,beta


def reconstruct_order(order,causal,external,channels,pairs,*,on_progress=None):
    if order not in ORDER_TYPES:
        raise ValueError("Invalid chronological order")
    h=homogeneous_adjoint_ball(convert_causal(causal))
    slots=[ordered_slot_product(order,channels[i],channels[j]).conjugate()
           for i,j in pairs]
    for j in range(6):
        fs=sector_matrices(10,2*j)
        m=len(paths(10)[2*j])
        for k,(slot,v) in enumerate(zip(slots,external)):
            h[2*j]=h[2*j]+contract_external(gram_adjoint(fs,slot),v,m)
            if on_progress:
                on_progress({"stage":"LINK_ENCLOSED","order":order,"spin":j,
                             "pair_index":k+1,"pair_count":len(slots)})
        del fs
        h[2*j]=herm(h[2*j])
    return h


def certify(causal,switch,*,proposed_floor,precision_bits=96,
            pairs=EXPECTED_PAIRS,on_progress=None):
    if type(precision_bits) is not int or not 80<=precision_bits<=256:
        raise ValueError("Precision must be 80..256 bits")
    if set(causal)!=set(ORDER_TYPES) or tuple(pairs)!=EXPECTED_PAIRS:
        raise ValueError("Require all six orders and frozen eight pairs")
    if not math.isfinite(proposed_floor):
        raise ValueError("Finite shift proposal required")
    old=ctx.prec
    try:
        ctx.prec=precision_bits
        external,channels,beta=common_inputs(switch,pairs)
        # Numerical floor merely proposes ONE dyadic t for all 36 sectors.
        t=dyadic((float(beta.mid())/TRACE+proposed_floor)/2)
        upper=beta.upper()
        lower=(TRACE*t-upper).lower()
        rows=[]
        for order in ORDER_TYPES:
            h=reconstruct_order(order,causal[order],external,channels,pairs,
                                on_progress=on_progress)
            for j,v in sorted(h.items()):
                ok,lo=positive_congruence(v,t*(j+1))
                row={"order":order,"spin":j//2,"dimension":v.nrows(),
                     "positive_congruence_verified":bool(ok),
                     "congruence_row_margin_endpoint":endpoint(lo),
                     "row_margin_display":str(lo)}
                rows.append(row)
                if on_progress:on_progress({"stage":"PSD_CHECKED",**row})
            del h
        passed=bool(lower>0 and len(rows)==36 and all(r["positive_congruence_verified"] for r in rows))
        return {"schema_version":SCHEMA,"order_types":list(ORDER_TYPES),
                "eta":.5,"lambda":.5,"pairs":[list(p) for p in pairs],
                "precision_bits":precision_bits,"trace":TRACE,
                "shift_exact_dyadic":endpoint(t),"rhs_enclosure":str(beta),
                "rhs_upper_endpoint":endpoint(upper),
                "margin_lower_endpoint":endpoint(lower),"margin_lower_display":str(lower),
                "margin_strictly_positive":bool(lower>0),"sector_checks":rows,
                "rigorous_certificate":passed,"mix_feasibility":"EXCLUDED" if passed else "UNKNOWN",
                "qcs01_status":"UNKNOWN","qc_cc_feasibility":"UNKNOWN",
                "status":"MIX_EXCLUSION_CERTIFIED" if passed else "CERTIFICATION_INCONCLUSIVE",
                "optimizer_calls":0,
                "proof_scope":"MIX_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_SU2_CAUSAL_REDUCTION"}
    finally:
        ctx.prec=old
