"""Exact, independent certificates for small *real symmetric* PSD SDPs.

These routines do NOT model QC-CC or prove results about QCS-01.  They verify
primal/dual witnesses by all principal minors over rational arithmetic, not
by solver status or floating-point eigenvalues.  The diamond SDP below uses
unnormalized Choi matrices with axis order input x output.
"""
from __future__ import annotations
from fractions import Fraction as F
from itertools import combinations


def scalar(value):
    if isinstance(value, bool):
        raise TypeError('Booleans are not valid rational entries')
    if isinstance(value, F):
        return value
    if isinstance(value, int):
        return F(value)
    if isinstance(value, str):
        return F(value)
    raise TypeError('Exact certificates accept integer/rational strings only, never float')


def matrix(rows):
    a = tuple(tuple(scalar(v) for v in row) for row in rows)
    if not a or any(len(row) != len(a) for row in a):
        raise ValueError('A nonempty square matrix is required')
    return a


def eye(n):
    if not isinstance(n, int) or n <= 0:
        raise ValueError('Dimension must be a positive integer')
    return matrix([[int(i == j) for j in range(n)] for i in range(n)])


def add(a, b):
    if len(a) != len(b):
        raise ValueError('Dimensions must agree')
    return matrix([[a[i][j]+b[i][j] for j in range(len(a))] for i in range(len(a))])


def scale(s, a):
    s = scalar(s)
    return matrix([[s*v for v in row] for row in a])


def sub(a,b):
    return add(a,scale(-1,b))


def trace(a):
    return sum((a[i][i] for i in range(len(a))), F(0))


def inner(a,b):
    if len(a) != len(b):
        raise ValueError('Dimensions must agree')
    return sum((a[i][j]*b[j][i] for i in range(len(a)) for j in range(len(a))),F(0))


def kron(a,b):
    return matrix([[a[i//len(b)][j//len(b)] * b[i%len(b)][j%len(b)]
                    for j in range(len(a)*len(b))]
                   for i in range(len(a)*len(b))])


def det(a):
    a=[list(row) for row in matrix(a)]
    n=len(a); sign=1; d=F(1)
    for j in range(n):
        p=next((i for i in range(j,n) if a[i][j]),None)
        if p is None: return F(0)
        if p != j:
            a[j],a[p]=a[p],a[j]; sign=-sign
        v=a[j][j];d*=v
        for i in range(j+1,n):
            factor=a[i][j]/v
            for k in range(j+1,n):
                a[i][k]-=factor*a[j][k]
            a[i][j]=F(0)
    return sign*d


def psd_exact(a):
    """Real symmetric PSD iff every principal minor is >= 0 (exact)."""
    a=matrix(a)
    if any(a[i][j] != a[j][i] for i in range(len(a)) for j in range(i)):
        return False
    if len(a)>8:
        raise ValueError('Exact principal-minor checker limited to 8x8 toy SDPs')
    for size in range(1,len(a)+1):
        for indices in combinations(range(len(a)),size):
            principal=matrix([[a[i][j] for j in indices] for i in indices])
            if det(principal)<0:
                return False
    return True


def trace_output(a,d_in,d_out):
    a=matrix(a)
    if len(a)!=d_in*d_out:
        raise ValueError('Choi dimension differs from declared ports')
    return matrix([[sum((a[x*d_out+y][u*d_out+y] for y in range(d_out)),F(0))
                    for u in range(d_in)] for x in range(d_in)])


def choi_identity(d=2):
    return matrix([[int(i//d==i%d and j//d==j%d) for j in range(d*d)] for i in range(d*d)])


def choi_depolarizing(d=2):
    return scale(F(1,d), eye(d*d))


def verify_diamond_primal(delta,rho,x,d_in=2,d_out=2):
    """Primal max <Delta,X>, 0<=X<=rho x I, rho>=0, Tr rho=1.

    For Delta = J(E-F), E,F CPTP, this objective is half diamond norm.
    """
    delta,rho,x=matrix(delta),matrix(rho),matrix(x)
    if len(delta)!=d_in*d_out or len(x)!=len(delta) or len(rho)!=d_in:
        raise ValueError('Incompatible primal matrix dimensions')
    constraints={'choi_difference_hermitian':delta==tuple(tuple(delta[j][i] for j in range(len(delta))) for i in range(len(delta))),
                 'trace_annihilating':trace_output(delta,d_in,d_out)==scale(0,eye(d_in)),
                 'rho_psd':psd_exact(rho),'rho_trace_one':trace(rho)==1,
                 'x_psd':psd_exact(x),'upper_slack_psd':psd_exact(sub(kron(rho,eye(d_out)),x))}
    return {'valid':all(constraints.values()),'constraints':constraints,'objective':inner(delta,x)}


def verify_diamond_dual(delta,y,mu,d_in=2,d_out=2):
    """Dual min mu: Y>=0, Y>=Delta, Tr_out(Y)<=mu I_in.

    When Delta is the difference of CPTP Choi matrices, its optimum is
    half the diamond norm. This certificate gives a rigorous UPPER bound.
    """
    delta,y=matrix(delta),matrix(y);mu=scalar(mu)
    if len(delta)!=d_in*d_out or len(y)!=len(delta):
        raise ValueError('Incompatible dual matrix dimensions')
    constraints={'choi_difference_hermitian':delta==tuple(tuple(delta[j][i] for j in range(len(delta))) for i in range(len(delta))),
                 'trace_annihilating':trace_output(delta,d_in,d_out)==scale(0,eye(d_in)),
                 'y_psd':psd_exact(y),'y_minus_delta_psd':psd_exact(sub(y,delta)),
                 'partial_trace_upper_psd':psd_exact(sub(scale(mu,eye(d_in)),trace_output(y,d_in,d_out)))}
    return {'valid':all(constraints.values()),'constraints':constraints,'objective':mu}


def verify_farkas_psd(a_matrices,b,y):
    """Independent A*(y)=sum y_i A_i and b.y<0 check, PSD-cone toy only."""
    a=[matrix(t) for t in a_matrices]
    b=[scalar(v) for v in b];y=[scalar(v) for v in y]
    if not a or len(a)!=len(b) or len(b)!=len(y) or len(set(map(len,a)))!=1:
        raise ValueError('A_i, b_i and y_i must have matching lengths and dimensions')
    dual=scale(0,a[0])
    for ai,yi in zip(a,y): dual=add(dual,scale(yi,ai))
    margin=sum((bi*yi for bi,yi in zip(b,y)),F(0))
    return {'valid':bool(psd_exact(dual) and margin<0), 'adjoint':dual,
            'dual_psd':psd_exact(dual),'margin':margin,'scope':'S_+^2 Farkas; not QC-CC'}


def toy_exact_optimal_pair(theta=F(1,10000)):
    """Id vs (1-theta)Id+theta D: exact 2x2 channel diamond SDP.

    Pair can arise from a fixed-order two-slot identity/identity fixture.
    It is NOT the quantum switch simulation task.
    """
    theta=scalar(theta)
    if not 0<=theta<=1:
        raise ValueError('Physical mixture requires theta in [0,1]')
    j_i=choi_identity();j_d=choi_depolarizing()
    delta=scale(theta,sub(j_i,j_d))
    rho=scale(F(1,2),eye(2))
    x=scale(F(1,4),j_i)
    y=scale(F(3,4)*theta,j_i)
    mu=F(3,4)*theta
    return {'theta':theta,'delta':delta,'rho':rho,'x':x,'y':y,'mu':mu}


def certify_toy_pair(theta=F(1,10000)):
    witness=toy_exact_optimal_pair(theta)
    primal=verify_diamond_primal(witness['delta'],witness['rho'],witness['x'])
    dual=verify_diamond_dual(witness['delta'],witness['y'],witness['mu'])
    if not primal['valid'] or not dual['valid'] or primal['objective']!=dual['objective']:
        raise AssertionError('Exact primal-dual certificate failed')
    return witness,primal,dual


def uniform_interpolation_bound(delta,kappa_a=63,kappa_b=63):
    """Upper bound, conditional on SAME linear comb and basis-error certificates.

    delta must be a rigorously verified upper bound on each finite-basis pair;
    merely reporting solver OPTIMAL/INFEASIBLE is not sufficient.
    """
    delta=scalar(delta);ka=scalar(kappa_a);kb=scalar(kappa_b)
    if not 0<=delta<=1 or ka<1 or kb<1:
        raise ValueError('Valid error and positive reconstruction upper bounds required')
    return min(F(1),ka*kb*delta)


def rational_to_str(value):
    return str(scalar(value))


def serialize_matrix(a):
    return [[str(v) for v in row] for row in matrix(a)]


def choi_real_unitary(name):
    """Exactly represent I, X, Z qubit unitaries for rational-only fixtures."""
    if name=='I':
        vec=[1,0,0,1]
    elif name=='X':
        vec=[0,1,1,0]
    elif name=='Z':
        vec=[1,0,0,-1]
    else:
        raise ValueError('Unknown rational unitary fixture')
    return matrix([[vec[i]*vec[j] for j in range(4)] for i in range(4)])


def compose_choi_rational(first,second,d=2):
    """Exact index link (first then second), J input x output (d=d)."""
    first,second=matrix(first),matrix(second)
    if len(first)!=d*d or len(second)!=d*d:
        raise ValueError('Expected matching square channel Choi matrices')
    return matrix([[sum((first[x*d+y][u*d+v]*second[y*d+z][v*d+w]
                         for y in range(d) for v in range(d)),F(0))
                   for uw in range(d*d)
                   for u,w in [(uw//d,uw%d)]]
                  for xz in range(d*d)
                  for x,z in [(xz//d,xz%d)]])


def toy_four_slot_certificate(theta=F(1,10000)):
    """Synthetic four-slot FO family, not a switch and not QCS-01.

    T = A2 o B2 o A1 o B1, C = (1-theta)T+theta D. Both are FO
    supermaps with repeated A1=A2=A, B1=B2=B on the promised diagonal.
    For any CPTP A,B: J_T>=0, Tr_out J_T=I. Hence Y=theta J_T
    certifies half diamond <=theta for every A,B, independent of sampling.
    """
    theta=scalar(theta)
    if theta<0 or theta>1: raise ValueError('Invalid theta')
    di=choi_depolarizing(); identity=choi_real_unitary('I')
    choices={'I':identity, 'X':choi_real_unitary('X'),
             'Z':choi_real_unitary('Z'),'D':di,
             'noisy-X':add(scale(F(1,2),choi_real_unitary('X')),scale(F(1,2),di))}
    results=[]
    for a_name,a in choices.items():
        for b_name,b in choices.items():
            target=b
            for channel in (a,b,a):
                target=compose_choi_rational(target,channel)
            assert psd_exact(target) and trace_output(target,2,2)==eye(2)
            delta=scale(theta,sub(target,di))
            y=scale(theta,target)
            dual=verify_diamond_dual(delta,y,theta)
            if not dual['valid']:
                raise AssertionError(f'Invalid exact dual for {a_name}/{b_name}')
            results.append({'a':a_name,'b':b_name,'dual_upper':str(dual['objective'])})
    return {'family':'synthetic fixed-order four-slot (not quantum switch)',
            'theta':theta, 'checked_pairs':len(results), 'pairs':results,
            'uniform_dual_bound':theta,
            'bound_valid_for_all_cptp':'Y=theta*J_target, Y-Delta=theta*J_D, Tr_out(Y)=theta*I',
            'conditional_icosahedral_bound':uniform_interpolation_bound(theta)}
