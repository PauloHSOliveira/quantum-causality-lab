"""Fixed-point rectangular complex enclosures, with uniform L1 entry error.

All midpoint operations use Python integers or overflow-bounded limb
products. A matrix X represents (R+iI+E)/S with |Re E_ij|+|Im E_ij|<=err.
No floating operation accepts an enclosure.
"""
from fractions import Fraction
from math import isqrt
import numpy as np
from s804_integer_psd import exact_product,complex_product,A_BITS,require

BITS=80
S=1<<BITS


def ceildiv(a,b):
    require(b>0,"Expected positive denominator")
    return -((-a)//b)


def maximum(a):
    if isinstance(a, (int, float)):
        return int(a)
    return int(np.max(a)) if a.size else 0


def zero(shape):
    return np.zeros(shape,dtype=object)


class Ball:
    def __init__(self,r,i=None,err=0):
        self.r=np.asarray(r,dtype=object)
        self.i=zero(self.r.shape) if i is None else np.asarray(i,dtype=object)
        self.err=int(err)
        require(self.r.shape==self.i.shape and self.err>=0,"Invalid enclosure")

    @property
    def shape(self):return self.r.shape

    def maxabs(self):
        return maximum(np.abs(self.r)+np.abs(self.i))

    def __add__(self,b):
        require(self.shape==b.shape,"Addition shape mismatch")
        return Ball(self.r+b.r,self.i+b.i,self.err+b.err)

    def __neg__(self):return Ball(-self.r,-self.i,self.err)
    def __sub__(self,b):return self+(-b)
    def conj(self):return Ball(self.r,-self.i,self.err)
    def T(self):return Ball(self.r.T,self.i.T,self.err)
    def H(self):return self.conj().T()
    def reshape(self,*s):return Ball(self.r.reshape(*s),self.i.reshape(*s),self.err)
    def take(self,ix):return Ball(self.r[ix],self.i[ix],self.err)

    def scale(self,q):
        q=Fraction(q);n,d=q.numerator,q.denominator
        # floor of both components costs strictly less than two grid units
        return Ball((self.r*n)//d,(self.i*n)//d,ceildiv(self.err*abs(n),d)+2)

    def mul(self,b):
        """Entrywise product; numpy broadcasting permitted."""
        e=self.maxabs()*b.err+b.maxabs()*self.err+self.err*b.err
        return Ball((self.r*b.r-self.i*b.i)//S,
                    (self.r*b.i+self.i*b.r)//S,ceildiv(e,S)+2)

    def matmul(self,b):
        require(len(self.shape)==len(b.shape)==2 and self.shape[1]==b.shape[0],
                "Product shape mismatch")
        r,i=complex_product((self.r,self.i),(b.r,b.i))
        e=self.shape[1]*(self.maxabs()*b.err+b.maxabs()*self.err+self.err*b.err)
        return Ball(r//S,i//S,ceildiv(e,S)+2)

    def kron(self,b):
        e=self.maxabs()*b.err+b.maxabs()*self.err+self.err*b.err
        r=np.kron(self.r,b.r)-np.kron(self.i,b.i)
        i=np.kron(self.r,b.i)+np.kron(self.i,b.r)
        return Ball(r//S,i//S,ceildiv(e,S)+2)

    def herm(self):return (self+self.H()).scale(Fraction(1,2))

    def sum(self):
        return Ball(np.array(int(self.r.sum()),dtype=object),
                    np.array(int(self.i.sum()),dtype=object),self.r.size*self.err)


def zeros(n,m=None):return Ball(zero((n,n if m is None else m)))


def scalar(q):
    q=Fraction(q)
    n=q.numerator*S;d=q.denominator
    return Ball(np.array(n//d,dtype=object),err=int(n%d!=0))


def sqrt_q(q):
    q=Fraction(q);require(q>=0,"Negative square root")
    n=isqrt((q.numerator*S*S)//q.denominator)
    return Ball(np.array(n,dtype=object),err=int(n*n*q.denominator!=q.numerator*S*S))


def matrix(entries):
    """Assemble a rectangular matrix from scalar Balls."""
    rows=len(entries);cols=len(entries[0])
    require(all(len(row)==cols for row in entries),"Ragged matrix")
    return Ball(np.array([[int(x.r) for x in row] for row in entries],dtype=object),
                np.array([[int(x.i) for x in row] for row in entries],dtype=object),
                max(x.err for row in entries for x in row))


def from_binary64(a):
    a=np.asarray(a)
    require(a.dtype==np.complex128 and a.ndim==2 and np.isfinite(a).all(),"Invalid dyadics")
    r=zero(a.shape);i=zero(a.shape);e=0
    for k,x in np.ndenumerate(a):
        re=scalar(Fraction(float(x.real)));im=scalar(Fraction(float(x.imag)))
        r[k]=int(re.r);i[k]=int(im.r);e=max(e,re.err+im.err)
    return Ball(r,i,e)


def exact_identity(n):
    return Ball(np.eye(n,dtype=object)*S)


def export_grid(a):
    """Export a Hermitian target enclosure on S8.4a's fixed grid.

    Construct a symmetric midpoint from upper entries and use an exact
    Hermitian target premise, not symmetry of the rounded input itself.
    """
    require(len(a.shape)==2 and a.shape[0]==a.shape[1],"Expected square matrix")
    n=a.shape[0];d=1<<(BITS-A_BITS)
    r=np.zeros((n,n),np.int64);i=r.copy();e=r.copy()
    for j in range(n):
        for k in range(j,n):
            x=int(a.r[j,k]);y=int(a.i[j,k])
            v=x//d;w=y//d if j!=k else 0
            radius=ceildiv(a.err+abs(x-v*d)+(abs(y-w*d) if j!=k else 0),d)
            require(max(abs(v),abs(w),radius)<2**62,"Export overflow")
            r[j,k]=r[k,j]=v;i[j,k]=w;i[k,j]=-w;e[j,k]=e[k,j]=radius
    return r,i,e
