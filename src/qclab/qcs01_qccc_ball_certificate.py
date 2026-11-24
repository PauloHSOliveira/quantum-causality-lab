"""S6.6: interval reconstruction of the adaptive QC-CC dual.

All stored binary64 entries interpreted as exact dyadics and
Hermitianized algebraically. The shared causal tree adjoint is
reconstructed using exact rational partial-trace coefficients.
Floating proposals do not enter the acceptance inequalities.
"""
import math
import numpy as np
from flint import arb,ctx
from .qcs01_qccc_tree import histories
from .qcs01_su2_fo4_causal import paths
from .qcs01_fo4_preflight import ORDER_TYPES
from .qcs01_fo4_order_ball_certificate import ordered_slot_product
from .qcs01_fo4_ball_certificate import (
    TRACE,EXPECTED_PAIRS,herm,matrix,trace_adjoint,identity_adjoint,
    _add,_half,sector_matrices,contract_external,gram_adjoint,dyadic,
    positive_congruence,endpoint,
)
from .qcs01_mix_ball_certificate import common_inputs

SCHEMA="QCL-S6-06-QCCC-BALL-CERTIFICATE-1"


def convert_tree(z,a=2,b=2):
    levels=histories(a,b)
    if set(z)!={h for level in levels for h in level}:
        raise ValueError("Invalid history inventory")
    result={}
    for k,level in enumerate(levels):
        pp=paths(2*k+1)
        for h in level:
            if set(z[h])!=set(pp):
                raise ValueError("Invalid causal sectors")
            result[h]={}
            for j,v in z[h].items():
                d=2*len(pp[j])
                if np.asarray(v).shape!=(d,d):
                    raise ValueError("Invalid causal shape")
                result[h][j]=herm(matrix(v))
    return result


def adaptive_adjoint_ball(z,a=2,b=2):
    """Reverse tree sweep in unweighted Frobenius coordinates."""
    levels=histories(a,b)
    if set(z)!={h for level in levels for h in level}:
        raise ValueError("Invalid history inventory")
    gs={"":z[""]}
    out={}
    n=a+b
    for k,level in enumerate(levels[1:],1):
        for h in level:
            gr=_add(trace_adjoint(gs[h[:-1]],2*k,1),
                    identity_adjoint(z[h],2*k),-1)
            gs[h]=_add(z[h],_half(trace_adjoint(gr,2*k+1,1)))
            if k==n:
                out[h]=trace_adjoint(gs[h],2*n+2,2,True)
    return out


def reconstruct_order(order,causal_slacks,external,channels,pairs,*,on_progress=None):
    if order not in ORDER_TYPES:
        raise ValueError("Invalid chronological order")
    h=dict(causal_slacks)
    slots=[ordered_slot_product(order,channels[i],channels[j]).conjugate() for i,j in pairs]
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
    if tuple(pairs)!=EXPECTED_PAIRS or not math.isfinite(proposed_floor):
        raise ValueError("Require frozen eight pairs and finite shift proposal")
    old=ctx.prec
    try:
        ctx.prec=precision_bits
        z=convert_tree(causal)
        h_causal=adaptive_adjoint_ball(z)
        external,channels,switch_beta=common_inputs(switch,pairs)
        root_beta=z[""][1].trace().real
        beta=root_beta+switch_beta
        # One exact dyadic shift for every leaf and sector.
        t=dyadic((float(beta.mid())/TRACE+proposed_floor)/2)
        upper=beta.upper()
        lower=(TRACE*t-upper).lower()
        rows=[]
        for order in ORDER_TYPES:
            h=reconstruct_order(order,h_causal.pop(order),external,channels,pairs,
                                on_progress=on_progress)
            if set(h)!=set(paths(10)):
                raise ValueError("Missing or unexpected terminal sectors")
            for j,v in sorted(h.items()):
                d=4*len(paths(10)[j])
                if (v.nrows(),v.ncols())!=(d,d):
                    raise ValueError("Wrong terminal sector dimensions")
                ok,lo=positive_congruence(v,t*(j+1))
                row={"order":order,"spin":j//2,"dimension":d,
                     "positive_congruence_verified":bool(ok and lo>0),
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
                "causal_rhs_enclosure":str(root_beta),"switch_rhs_enclosure":str(switch_beta),
                "rhs_upper_endpoint":endpoint(upper),
                "margin_lower_endpoint":endpoint(lower),"margin_lower_display":str(lower),
                "margin_strictly_positive":bool(lower>0),"sector_checks":rows,
                "rigorous_certificate":passed,
                "qc_cc_feasibility":"EXCLUDED" if passed else "UNKNOWN",
                "qcs01_status":"EXCLUDED" if passed else "UNKNOWN",
                "status":"QCCC_EXCLUSION_CERTIFIED" if passed else "CERTIFICATION_INCONCLUSIVE",
                "optimizer_calls":0,
                "proof_scope":"QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION"}
    finally:
        ctx.prec=old
