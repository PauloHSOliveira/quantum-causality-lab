"""Executable diagonal-PSD (classical) causal comb pilot, 1-2 slots.

This is a restriction to the diagonal commutative subalgebra of a fixed-order
quantum comb; it is an LP, NOT an SDP over arbitrary Hermitian matrices and
NOT a simulation of the quantum switch. SciPy HiGHS solves; a separate verifier
uses Fraction arithmetic and requires exact matching primal/dual objectives.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
import time
import resource
import sys

# H0 vs H1: two binary input/output classical channels, queried in A then B order.
# A's output provides a posterior; adaptive choice of B's input helps.
A_OUT = ((F(3,4), F(1,4)), (F(1,4), F(3,4)))  # A_h(o1), independent of i1
B_OUT1 = ((F(1), F(3,4)), (F(1,4), F(0)))      # B_h(o2=1 | i2)


def prob_A(h:int, i1:int, o1:int)->F:
    return A_OUT[h][o1]


def prob_B(h:int, i2:int, o2:int)->F:
    p=B_OUT1[h][i2]
    return p if o2==1 else 1-p


@dataclass(frozen=True)
class DiagonalCombLP:
    slots:int
    keys:tuple[tuple,...]
    eq:tuple[tuple[F,...],...]
    rhs:tuple[F,...]
    payoff:tuple[F,...]
    fixed_second_input:int|None

    @property
    def n_variables(self):return len(self.keys)
    @property
    def n_equalities(self):return len(self.rhs)
    @property
    def nnz_equalities(self):return sum(bool(v) for row in self.eq for v in row)


def build_diagonal_comb_lp(slots:int=2, *,fixed_second_input:int|None=None)->DiagonalCombLP:
    if slots not in (1,2):raise ValueError('Only one or two slots allowed')
    if slots==1 and fixed_second_input is not None:raise ValueError('Second slot absent')
    if fixed_second_input not in (None,0,1):raise ValueError('Second input must be binary')
    keys=[('W1',i1) for i1 in range(2)]
    if slots==2:
        keys += [('W2',i1,o1,i2) for i1,o1,i2 in product(range(2),repeat=3)
                 if fixed_second_input is None or i2==fixed_second_input]
        keys += [('WF',i1,o1,i2,o2,f) for i1,o1,i2,o2,f in product(range(2),repeat=5)
                 if fixed_second_input is None or i2==fixed_second_input]
    else:
        keys += [('WF',i1,o1,f) for i1,o1,f in product(range(2),repeat=3)]
    index={key:i for i,key in enumerate(keys)}
    def newrow(entries):
        row=[F(0)]*len(keys)
        for k,v in entries: row[index[k]]+=v
        return tuple(row)
    eq=[newrow([(('W1',i1),F(1)) for i1 in range(2)])]
    rhs=[F(1)]
    if slots==2:
        for i1,o1 in product(range(2),repeat=2):
            eq.append(newrow([(('W2',i1,o1,i2),F(1)) for i2 in range(2)
                              if fixed_second_input is None or i2==fixed_second_input]+[(('W1',i1),F(-1))]))
            rhs.append(F(0))
        for i1,o1,i2,o2 in product(range(2),repeat=4):
            if fixed_second_input is not None and i2!=fixed_second_input:continue
            eq.append(newrow([(('WF',i1,o1,i2,o2,f),F(1)) for f in range(2)]+[(('W2',i1,o1,i2),F(-1))]))
            rhs.append(F(0))
    else:
        for i1,o1 in product(range(2),repeat=2):
            eq.append(newrow([(('WF',i1,o1,f),F(1)) for f in range(2)]+[(('W1',i1),F(-1))]))
            rhs.append(F(0))
    payoff=[]
    for key in keys:
        if key[0]!='WF':payoff.append(F(0));continue
        if slots==2:
            _,i1,o1,i2,o2,f=key
            payoff.append(F(1,2)*prob_A(f,i1,o1)*prob_B(f,i2,o2))
        else:
            _,i1,o1,f=key
            payoff.append(F(1,2)*prob_A(f,i1,o1))
    return DiagonalCombLP(slots,tuple(keys),tuple(eq),tuple(rhs),tuple(payoff),fixed_second_input)


def _bounds(model):
    return [(0,None)]*model.n_variables


def _maxrss_mib()->float:
    # Linux reports KiB, macOS bytes. Both are cumulative process peaks.
    raw=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return raw/(1024**2) if sys.platform == "darwin" else raw/1024


def solve_diagonal_comb_lp(model:DiagonalCombLP,*,denominator_limit:int=100000)->dict:
    """Run actual HiGHS LP and serialize rationalized candidate primal/dual.

    Rationalized witnesses are NOT promoted until exact_verify_certificate passes.
    """
    import numpy as np
    from scipy.optimize import linprog
    a=np.asarray(model.eq,dtype=float)
    b=np.asarray(model.rhs,dtype=float)
    c=np.asarray(model.payoff,dtype=float)
    bounds=_bounds(model)
    t0=time.perf_counter();rss_before=_maxrss_mib()
    res=linprog(-c,A_eq=a,b_eq=b,bounds=bounds,method='highs')
    wall=time.perf_counter()-t0;rss_after=_maxrss_mib()
    if not res.success:raise RuntimeError('HiGHS did not solve: '+str(res.message))
    # For maximizing c.x with Ax=b, x>=0, dual min b.y, A^T y>=c.
    # Fixed-input restrictions remove columns entirely, keeping this dual exact.
    primal=tuple(F(float(v)).limit_denominator(denominator_limit) for v in res.x)
    dual=tuple(F(float(-v)).limit_denominator(denominator_limit) for v in res.eqlin.marginals)
    return {
        'schema_version':'QCL-FO-DIAGONAL-LP-1','scope':'CLASSICAL_DIAGONAL_FIXED_ORDER_COMB_NOT_QUANTUM_SWITCH',
        'slots':model.slots,'fixed_second_input':model.fixed_second_input,
        'algorithm':'scipy.optimize.linprog / HiGHS',
        'solver':{'success':bool(res.success),'status':int(res.status), 'message':res.message,
                  'float_objective':float(-res.fun),'reported_equality_residual':float(max(abs(a@res.x-b))),
                  'elapsed_seconds':wall,'peak_rss_mib_after':rss_after,
                  'peak_rss_mib_before':rss_before,'rss_peak_is_cumulative_process':True},
        'n_variables':model.n_variables,'n_equalities':model.n_equalities,
        'n_equality_nonzeros':model.nnz_equalities,
        'primal':[str(v) for v in primal], 'dual':[str(v) for v in dual],
        'exact_check':exact_verify_certificate(model,primal,dual),
    }


def exact_verify_certificate(model:DiagonalCombLP,primal,dual)->dict:
    """Rational primal/dual cone test with independently rebuilt A,b,c; no solver."""
    x=tuple(F(v) for v in primal);y=tuple(F(v) for v in dual)
    if len(x)!=model.n_variables or len(y)!=model.n_equalities:raise ValueError('Witness dimensions invalid')
    if any(v<0 for v in x):raise ValueError('Primal diagonal PSD violation')
    for i,(row,b) in enumerate(zip(model.eq,model.rhs)):
        if sum((a*v for a,v in zip(row,x)),F(0))!=b:raise ValueError('Causal equality failed '+str(i))
    dual_slacks=[]
    for j,c in enumerate(model.payoff):
        slack=sum((model.eq[i][j]*y[i] for i in range(len(y))),F(0))-c
        if slack<0:raise ValueError('Dual diagonal PSD slack negative '+str(j))
        dual_slacks.append(slack)
    p=sum((a*v for a,v in zip(model.payoff,x)),F(0))
    d=sum((a*v for a,v in zip(model.rhs,y)),F(0))
    if p!=d:raise ValueError('Primal/dual objective gap nonzero: '+str(d-p))
    return {'valid_exact':True,'exact_optimum':str(p),'primal_objective':str(p),'dual_objective':str(d),
            'exact_duality_gap':'0','minimum_primal_diagonal':str(min(x)),
            'minimum_dual_slack':str(min(dual_slacks)),
            'n_equalities':model.n_equalities,'n_variables':model.n_variables,
            'meaning':'exact rational global optimum within the diagonal-PSD fixed-order comb restriction'}


def verify_serialized_diagonal_comb_certificate(doc:dict)->dict:
    """Read serialized witness but reconstruct cost, constraints, and states."""
    if doc.get('schema_version')!='QCL-FO-DIAGONAL-LP-1' or doc.get('scope')!='CLASSICAL_DIAGONAL_FIXED_ORDER_COMB_NOT_QUANTUM_SWITCH':
        raise ValueError('Invalid certificate schema/scope')
    model=build_diagonal_comb_lp(int(doc['slots']),fixed_second_input=doc.get('fixed_second_input'))
    if (doc['n_variables'],doc['n_equalities'],doc['n_equality_nonzeros'])!=(model.n_variables,model.n_equalities,model.nnz_equalities):
        raise ValueError('Invalid model metadata')
    checked=exact_verify_certificate(model,doc['primal'],doc['dual'])
    if checked!=doc.get('exact_check'):raise ValueError('Declared exact check differs from reconstructed certificate')
    return checked


def deterministic_policy_benchmark(slots:int,*,fixed_second_input:bool=False)->dict:
    """Independent exact strategy enumeration; no LP solver or witness reuse."""
    if slots not in (1,2):raise ValueError('Supported 1-2 slots')
    best=F(-1);best_strategy=None;policies=0
    for i1 in range(2):
        i2_choices=[None] if slots==1 else ([(0,0),(1,1)] if fixed_second_input else list(product(range(2),repeat=2)))
        # Final guess is deterministic function of observations.
        for choose_i2 in i2_choices:
            n_inputs=2 if slots==1 else 4
            for decisions in product(range(2),repeat=n_inputs):
                policies+=1;score=F(0)
                for h,o1 in product(range(2),repeat=2):
                    if slots==1:
                        score+=F(1,2)*prob_A(h,i1,o1)*(decisions[o1]==h)
                    else:
                        i2=choose_i2[o1]
                        for o2 in range(2):
                            f=decisions[2*o1+o2]
                            score+=F(1,2)*prob_A(h,i1,o1)*prob_B(h,i2,o2)*(f==h)
                if score>best:
                    best=score;best_strategy={'i1':i1,'i2_given_o1':list(choose_i2) if choose_i2 is not None else None,'guess_after_outcomes':list(decisions)}
    return {'exact_optimum':str(best),'strategies_enumerated':policies,'best_deterministic_policy':best_strategy}


def primal_to_labeled_operators(model:DiagonalCombLP,x):
    """Convert the rational diagonal certificate to actual labeled Choi operators."""
    import numpy as np
    from .tensors import LabeledOperator
    x=[F(v) for v in x]
    def diag(prefix):
        return np.diag(np.array([float(v) for k,v in zip(model.keys,x) if k[0]==prefix],dtype=np.complex128))
    w1=LabeledOperator(diag('W1'),('P','I1'),(1,2))
    if model.slots==1:
        wf=LabeledOperator(diag('WF'),('P','I1','O1','F'),(1,2,2,2))
        return (w1,),wf
    w2=LabeledOperator(diag('W2'),('P','I1','O1','I2'),(1,2,2,2))
    wf=LabeledOperator(diag('WF'),('P','I1','O1','I2','O2','F'),(1,2,2,2,2,2))
    return (w1,w2),wf
