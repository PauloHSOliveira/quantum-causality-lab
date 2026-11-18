"""Exact arithmetic in Q(sqrt(5)) for the icosahedral rotation group.

Independent implementation: no source code imported from academic repositories.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations, product
from typing import Iterable


def f(x):
    return x if isinstance(x, Fraction) else Fraction(x)


@dataclass(frozen=True)
class Q5:
    a: Fraction = Fraction(0)
    b: Fraction = Fraction(0)

    def __post_init__(self):
        object.__setattr__(self, 'a', f(self.a))
        object.__setattr__(self, 'b', f(self.b))

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Q5) else Q5(f(x))

    def __add__(self, other):
        o = self.coerce(other)
        return Q5(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        o = self.coerce(other)
        return Q5(self.a*o.a + 5*self.b*o.b, self.a*o.b + self.b*o.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = self.coerce(other)
        denom = o.a*o.a - 5*o.b*o.b
        if denom == 0:
            raise ZeroDivisionError('noninvertible divisor')
        return Q5((self.a*o.a-5*self.b*o.b)/denom,
                  (self.b*o.a-self.a*o.b)/denom)

    def __rtruediv__(self, other):
        return self.coerce(other)/self

    def __repr__(self):
        return f'Q5({self.a},{self.b})'

    def serial(self):
        return [str(self.a), str(self.b)]


ZERO, ONE = Q5(0), Q5(1)
PHI = Q5(Fraction(1, 2), Fraction(1, 2))
PHI_INV = PHI - 1


def even_perm(p):
    return sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p))) % 2 == 0


def binary_icosahedral_quaternions():
    """120 unit quaternions from the 600-cell vertex construction."""
    quats = []
    # Eight coordinate axes
    for i in range(4):
        for sign in [-1, 1]:
            q = [ZERO]*4
            q[i] = Q5(sign)
            quats.append(tuple(q))
    # Sixteen hypercube corners
    for s in product([-1, 1], repeat=4):
        quats.append(tuple(Q5(Fraction(x, 2)) for x in s))
    # Ninety-six even permutations of (0, +/-1/2, +/-phi/2, +/-phi^-1/2)
    for perm in permutations(range(4)):
        if not even_perm(perm):
            continue
        for s in product([-1, 1], repeat=3):
            base = (ZERO, Q5(Fraction(s[0],2)), PHI*Q5(Fraction(s[1],2)), PHI_INV*Q5(Fraction(s[2],2)))
            quats.append(tuple(base[k] for k in perm))
    assert len(quats) == 120 and len(set(quats)) == 120
    assert all(sum(x*x for x in q) == ONE for q in quats)
    return tuple(quats)


def quaternion_to_rotation(q):
    """SO(3) matrix corresponding to unit quaternion (w,x,y,z)."""
    w,x,y,z=q
    return (
        (ONE-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)),
        (2*(x*y+z*w), ONE-2*(x*x+z*z), 2*(y*z-x*w)),
        (2*(x*z-y*w), 2*(y*z+x*w), ONE-2*(x*x+y*y)),
    )


def rotations_icosahedron():
    """The sixty exact rotation matrices, canonically sorted by rational pairs."""
    out={quaternion_to_rotation(q) for q in binary_icosahedral_quaternions()}
    if len(out)!=60:
        raise AssertionError(f'Expected 60 rotations, obtained {len(out)}')
    def key(m):
        return tuple((v.a, v.b) for row in m for v in row)
    return tuple(sorted(out,key=key))


def matmul3(a,b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def transpose3(a):
    return tuple(tuple(a[j][i] for j in range(3)) for i in range(3))


def identity3():
    return tuple(tuple(ONE if i==j else ZERO for j in range(3)) for i in range(3))


def det3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-
            a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+
            a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))


def cross3(u,v):
    return (u[1]*v[2]-u[2]*v[1],
            u[2]*v[0]-u[0]*v[2],
            u[0]*v[1]-u[1]*v[0])


def icosahedron_vertices(rotations=None):
    """Orbit of a five-fold rotation axis: exact icosahedron in this frame.

    The binary-icosahedral quaternion embedding uses a rotated coordinate
    frame relative to the common (0,+/-1,+/-phi) vertex convention.
    """
    group=rotations if rotations is not None else rotations_icosahedron()
    identity=identity3()
    for m in group:
        m2=matmul3(m,m)
        m5=m2
        for _ in range(3): m5=matmul3(m5,m)
        if m5!=identity or m==identity or m2==identity:
            continue
        d=tuple(tuple(m[i][j]-(ONE if i==j else ZERO) for j in range(3)) for i in range(3))
        v=cross3(d[0],d[1])
        if v==(ZERO,ZERO,ZERO): v=cross3(d[0],d[2])
        if v==(ZERO,ZERO,ZERO): v=cross3(d[1],d[2])
        if v==(ZERO,ZERO,ZERO): continue
        verts=frozenset(rotate_vector(g,v) for g in group)
        if len(verts)==12: return verts
    raise AssertionError('Could not identify an orbit of twelve vertices')

def rotate_vector(m,v):
    return tuple(sum(m[i][j]*v[j] for j in range(3)) for i in range(3))


def verify_group(rotations):
    """Independent exact checks, including closure and vertex preservation."""
    group=set(rotations)
    identity=identity3()
    vertices=icosahedron_vertices(rotations)
    assert len(group)==60 and len(vertices)==12 and identity in group
    for m in group:
        assert matmul3(m,transpose3(m))==identity
        assert det3(m)==ONE
        assert transpose3(m) in group
        assert frozenset(rotate_vector(m,v) for v in vertices)==vertices
    for a in group:
        for b in group:
            assert matmul3(a,b) in group
    return {'order': 60, 'vertices':12, 'identity': True, 'inverses': True, 'closure':True, 'det_positive':True, 'vertices_preserved':True}


def pauli_transfer_vector(m, eta=Fraction(1,2)):
    """Ten nonzero PTM coordinates [1, (1-eta)*R_ij], exact."""
    t=Q5(1)-Q5.coerce(eta)
    return (ONE,) + tuple(t*x for row in m for x in row)


def two_copy_coordinates(m,eta=Fraction(1,2)):
    """100 coordinates of repeated *same* unknown channel in PTM representation."""
    v=pauli_transfer_vector(m,eta)
    return tuple(x*y for x in v for y in v)


def q5_to_mod(q,p=101,root=45):
    """Evaluate Q(sqrt5) in a residue field, provided root**2 == 5 mod p."""
    assert (root*root-5)%p==0
    def frac_mod(v):
        n,d=v.numerator%p,v.denominator%p
        if d==0: raise ZeroDivisionError('Denominator divisible by chosen prime')
        return n*pow(d,-1,p)%p
    return (frac_mod(q.a)+root*frac_mod(q.b))%p


def pivot_columns_mod(columns,p=101,root=45):
    """Exact finite-field rank/pivots. A nonzero minor certifies Q(sqrt5) rank >= result."""
    if not columns: return []
    nrows=len(columns[0]); ncols=len(columns)
    a=[[q5_to_mod(columns[j][i],p,root) for j in range(ncols)] for i in range(nrows)]
    pivot_columns=[]; rank=0
    for col in range(ncols):
        row=next((r for r in range(rank,nrows) if a[r][col]),None)
        if row is None: continue
        a[rank],a[row]=a[row],a[rank]
        inv=pow(a[rank][col],-1,p)
        for c in range(col,ncols): a[rank][c]=a[rank][c]*inv%p
        for r in range(rank+1,nrows):
            factor=a[r][col]
            if factor:
                for c in range(col,ncols):
                    a[r][c]=(a[r][c]-factor*a[rank][c])%p
        pivot_columns.append(col)
        rank+=1
        if rank==nrows: break
    return pivot_columns


def matrix_serial(m):
    return [[v.serial() for v in row] for row in m]
