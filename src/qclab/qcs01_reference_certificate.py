"""S7.3 alternate interval proof from the archived QC-CC dual.

Uses spin-ladder overlap adjoints and Kraus links, with a Cholesky
proposal and a rigorous Frobenius-norm positivity gate. No production
causal/quantum adjoint or production PSD test is called.
"""
import numpy as np
from flint import arb,acb,acb_mat,ctx
from .qcs01_reference_spin_ladder import path_inventory,ladder_columns
from .qcs01_reference_causal_coefficients import reference_adjoints
from .qcs01_reference_quantum_links import (
    dagger,kraus_half_noise,choi_from_kraus,switch_choi,
    slot_tensor,packed_columns,link_adjoint,
)

SCHEMA="QCL-S7-03-QCCC-REFERENCE-CERTIFICATE-1"
ORDERS=("AABB","ABAB","ABBA","BAAB","BABA","BBAA")
PAIRS=((0,0),(0,34),(3,3),(3,21),(11,5),(11,24),(19,14),(59,59))
SHIFT_NUM=-294628837633219
SHIFT_DEN=2**55


def dyadic(x):
    n,d=float(x).as_integer_ratio()
    return arb(n)/d


def exact_matrix(x):
    a=np.asarray(x)
    if a.ndim!=2 or not np.isfinite(a).all():
        raise ValueError("Expected finite matrix")
    return acb_mat(a.shape[0],a.shape[1],
                   [acb(dyadic(v.real),dyadic(v.imag)) for v in a.flat])


def hermitian(a):
    return (a+dagger(a))/2


def zeros(n,c):
    return {j:acb_mat((2**c)*len(pp),(2**c)*len(pp))
            for j,pp in path_inventory(n).items()}


def add(a,b,scale=1):
    if set(a)!=set(b):raise ValueError("Sector inventory mismatch")
    return {j:a[j]+scale*b[j] for j in a}


def trace_ref(y,n,*,final=False):
    return reference_adjoints(n,y,zeros(n,1),controls=2 if final else 1,
                              trace_control=final)[0]


def identity_ref(y,n):
    return reference_adjoints(n,zeros(n-1,1),y)[1]


def chain_adjoint(z,order):
    """Assemble the original affine-flow linear map's adjoint per leaf.

    The root RHS is not part of the linear adjoint. It is paired once
    globally in beta. Each leaf sees only its ancestor multipliers.
    """
    prev=None
    for k in range(1,len(order)+1):
        current=z[order[:k]]
        g=add(trace_ref(z[order[:k-1]],2*k),identity_ref(current,2*k+1),-1)
        if prev is not None:
            g=add(g,trace_ref(trace_ref(prev,2*k-1),2*k),arb(1)/2)
        prev=g
    tail=add(z[order],trace_ref(prev,2*len(order)+1),arb(1)/2)
    return trace_ref(tail,2*len(order)+2,final=True)


def endpoint(x):
    n,e=x.man_exp()
    return {"mantissa":str(n),"exponent2":int(e)}


def positivity(h,shift):
    """Certify shifted H > 0 by an interval norm bound.

    Cholesky of the midpoint proposes U=(L^dagger)^-1. Interpret U
    as exact binary64 dyadics, form C=U^dagger H_shift U in Arb,
    and bound ||C-I||_F^2 < 1. This implies positive definiteness
    and also full rank of U; no floating estimate is an acceptance gate.
    """
    n=h.nrows()
    if n!=h.ncols():raise ValueError("Expected square matrix")
    a=hermitian(h)
    for i in range(n):a[i,i]-=acb(shift)
    mid=np.array([[complex(float(a[i,j].real.mid()),float(a[i,j].imag.mid()))
                   for j in range(n)] for i in range(n)])
    try:
        L=np.linalg.cholesky((mid+mid.conj().T)/2)
        proposal=np.linalg.solve(L.conj().T,np.eye(n,dtype=complex))
    except np.linalg.LinAlgError:
        return {"positive_verified":False,"frobenius_squared_upper":None,
                "positivity_gap_lower":None}
    if not np.isfinite(proposal).all():
        return {"positive_verified":False,"frobenius_squared_upper":None,
                "positivity_gap_lower":None}
    u=exact_matrix(proposal)
    c=dagger(u)*(a*u)
    for i in range(n):c[i,i]-=1
    total=sum((c[i,j].abs_upper()**2 for i in range(n) for j in range(n)),arb(0))
    upper=total.upper()
    gap=(1-upper).lower()
    return {"positive_verified":bool(gap>0),"frobenius_squared_upper":endpoint(upper),
            "positivity_gap_lower":endpoint(gap)}


def certificate_status(orders,rows,lower):
    expected=[(o,j,4*len(pp)) for o in orders
              for j,pp in path_inventory(10).items()]
    if [(r["order"],r["twice_spin"],r["dimension"]) for r in rows]!=expected:
        raise ValueError("Incomplete sector inventory")
    full=set(orders)==set(ORDERS)
    positive=bool(lower>0 and all(r["positive_verified"] is True for r in rows))
    passed=full and positive
    return ("QCCC_REFERENCE_EXCLUSION_CERTIFIED" if passed else
            "PARTIAL_REFERENCE_PSD_PASS" if positive else
            "REFERENCE_CERTIFICATION_INCONCLUSIVE"),passed


def certify(causal,switch,lifts,*,precision_bits=96,orders=ORDERS,on_progress=None):
    if type(precision_bits) is not int or not 80<=precision_bits<=256:
        raise ValueError("Invalid precision")
    orders=tuple(orders)
    if not orders or len(set(orders))!=len(orders) or not set(orders)<=set(ORDERS):
        raise ValueError("Invalid orders")
    expected={o[:k] for o in ORDERS for k in range(5)}
    if set(causal)!=expected or np.asarray(switch).shape!=(8,16,16):
        raise ValueError("Invalid dual inventory")
    old=ctx.prec
    try:
        ctx.prec=precision_bits
        z={}
        for h in expected:
            pp=path_inventory(2*len(h)+1)
            if set(causal[h])!=set(pp):raise ValueError("Invalid causal sectors")
            z[h]={}
            for j,ps in pp.items():
                a=causal[h][j]
                if np.asarray(a).shape!=(2*len(ps),)*2:raise ValueError("Invalid causal shape")
                z[h][j]=hermitian(exact_matrix(a))
        y=tuple(hermitian(exact_matrix(v)) for v in switch)
        ks={i:kraus_half_noise(lifts[i]) for i in sorted({i for p in PAIRS for i in p})}
        channels={i:choi_from_kraus(v) for i,v in ks.items()}
        root_beta=z[""][1].trace().real
        switch_beta=sum(((dagger(v)*switch_choi(ks[i],ks[j])).trace().real
                         for (i,j),v in zip(PAIRS,y)),arb(0))
        beta=root_beta+switch_beta
        t=arb(SHIFT_NUM)/SHIFT_DEN
        upper=beta.upper()
        lower=(64*t-upper).lower()
        columns=ladder_columns(10)
        inventory=path_inventory(10)
        rows=[]
        for o in orders:
            if on_progress:on_progress({"stage":"CAUSAL_RECONSTRUCTION","order":o})
            h=chain_adjoint(z,o)
            slots=[slot_tensor(o,channels[i],channels[j]) for i,j in PAIRS]
            if set(h)!=set(inventory):raise ValueError("Wrong leaf sector inventory")
            for j,pp in inventory.items():
                m=len(pp)
                fs=packed_columns(10,j,columns)
                a=h.pop(j)
                if (a.nrows(),a.ncols())!=(4*m,4*m):raise ValueError("Wrong sector shape")
                for k,(slot,v) in enumerate(zip(slots,y)):
                    a=a+link_adjoint(fs,slot,v,m)
                    if on_progress:on_progress({"stage":"REFERENCE_LINK","order":o,
                                                "twice_spin":j,"pair_index":k+1})
                row={"order":o,"twice_spin":j,"dimension":4*m,**positivity(a,t*(j+1))}
                rows.append(row)
                if on_progress:on_progress({"stage":"REFERENCE_PSD",**row})
        status,passed=certificate_status(orders,rows,lower)
        return {"schema_version":SCHEMA,"status":status,
                "precision_bits":precision_bits,"order_types":list(orders),"pairs":[list(p) for p in PAIRS],
                "eta":.5,"lambda":.5,"trace":64,"shift_exact_dyadic":endpoint(t),
                "rhs_upper_endpoint":endpoint(upper),"margin_lower_endpoint":endpoint(lower),
                "margin_lower_display":str(lower),"margin_strictly_positive":bool(lower>0),
                "root_rhs_enclosure":str(root_beta),"switch_rhs_enclosure":str(switch_beta),
                "sector_checks":rows,"sector_count":len(rows),"rigorous_certificate":passed,
                "qc_cc_feasibility":"EXCLUDED" if passed else "UNKNOWN",
                "qcs01_status":"EXCLUDED" if passed else "UNKNOWN",
                "optimizer_calls":0,"shared_exact_rotation_inventory":True,
                "shared_flint_arithmetic":True,"independent_external_review":False,
                "novelty_established":False,
                "proof_scope":"QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION"}
    finally:
        ctx.prec=old
