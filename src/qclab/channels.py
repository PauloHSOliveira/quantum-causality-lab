"""Channel/Choi reference implementation, convention QCL-MATH-001/v0.2.1.

Choi axis order is input (X) before output (Y), and is unnormalised:
J_E[x,y;x',y'] = <y| E(|x><x'|) |y'>.
This implementation is independent of the GPL reference package.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Sequence
import numpy as np

CONVENTIONS_ID = 'QCL-MATH-001/v0.2.1'
I2 = np.eye(2, dtype=np.complex128)
X = np.array([[0,1],[1,0]], dtype=np.complex128)
Y = np.array([[0,-1j],[1j,0]], dtype=np.complex128)
Z = np.diag([1,-1]).astype(np.complex128)
H = (1 / np.sqrt(2)) * np.array([[1,1],[1,-1]], dtype=np.complex128)
PAULI = (I2, X, Y, Z)


@dataclass(frozen=True)
class Choi:
    data: np.ndarray
    input_label: str
    output_label: str
    d_in: int
    d_out: int
    conventions_id: str = CONVENTIONS_ID

    def __post_init__(self):
        mat = np.asarray(self.data, dtype=np.complex128)
        if mat.shape != (self.d_in*self.d_out, self.d_in*self.d_out):
            raise ValueError(f'Choi shape mismatch: {mat.shape} for {self.d_in}×{self.d_out}')
        if not self.input_label or not self.output_label or self.input_label==self.output_label:
            raise ValueError('Distinct nonempty input and output physical labels required')
        if self.conventions_id != CONVENTIONS_ID:
            raise ValueError('Different Choi conventions cannot be linked implicitly')
        object.__setattr__(self, 'data', mat)

    def relabel(self, input_label: str, output_label: str) -> 'Choi':
        return Choi(self.data, input_label, output_label, self.d_in,self.d_out)


def choi_from_kraus(kraus: Sequence[np.ndarray], input_label='X.in', output_label='Y.out') -> Choi:
    if not kraus:
        raise ValueError('At least one Kraus operator is required')
    ops = [np.asarray(k, dtype=np.complex128) for k in kraus]
    do,di = ops[0].shape
    if any(k.shape!=(do,di) for k in ops): raise ValueError('Inconsistent Kraus dimensions')
    mat = sum((np.outer(k.T.reshape(-1), k.T.reshape(-1).conj()) for k in ops),
              np.zeros((di*do, di*do), dtype=np.complex128))
    return Choi(mat,input_label,output_label,di,do)


def kraus_from_choi(j: Choi, tol=1e-10) -> list[np.ndarray]:
    lam, vec = np.linalg.eigh((j.data+j.data.conj().T)/2)
    if np.min(lam)<-tol: raise ValueError('Choi is not PSD')
    return [(np.sqrt(lam[i])*vec[:,i].reshape(j.d_in,j.d_out).T)
            for i in range(len(lam)) if lam[i]>tol]


def trace_output(j: Choi) -> np.ndarray:
    return np.einsum('xyuy->xu', j.data.reshape(j.d_in,j.d_out,j.d_in,j.d_out))


def is_cptp(j: Choi, tol=1e-9) -> bool:
    if np.linalg.norm(j.data-j.data.conj().T)>tol: return False
    if np.min(np.linalg.eigvalsh((j.data+j.data.conj().T)/2)) < -tol: return False
    return bool(np.allclose(trace_output(j),np.eye(j.d_in),atol=tol,rtol=0))


def apply_choi(j: Choi, rho: np.ndarray) -> np.ndarray:
    rho=np.asarray(rho, dtype=np.complex128)
    if rho.shape!=(j.d_in,j.d_in): raise ValueError('Density input dimension mismatch')
    arr=j.data.reshape(j.d_in,j.d_out,j.d_in,j.d_out)
    # E(rho)_{y,y'} = sum_{x,x'} rho_{x,x'} J_{x,y;x',y'}
    return np.einsum('xu,xyuv->yv', rho,arr)


def apply_kraus(ops: Sequence[np.ndarray],rho: np.ndarray) -> np.ndarray:
    return sum((k@rho@k.conj().T for k in ops),np.zeros((ops[0].shape[0],ops[0].shape[0]),dtype=complex))


def compose_kraus(first: Sequence[np.ndarray], second: Sequence[np.ndarray]) -> list[np.ndarray]:
    """E first, then F; Kraus list [F_j E_i]."""
    return [f@e for e in first for f in second]


def link_product(first: Choi, second: Choi, *, output_label: str='Z.out') -> Choi:
    """Serial link product, E:X->Y then F:Y->Z, contraction in two Choi Y axes.

    The caller must explicitly relabel E.out and F.in to match.
    """
    if first.output_label != second.input_label:
        raise ValueError(f'Link requires same physical port: {first.output_label} != {second.input_label}')
    if first.d_out != second.d_in: raise ValueError('Port dimensions mismatch')
    x,y,z=first.d_in,first.d_out,second.d_out
    je=first.data.reshape(x,y,x,y)
    jf=second.data.reshape(y,z,y,z)
    out=np.einsum('xyuv,yzvq->xzuq',je,jf,optimize=True)
    return Choi(out.reshape(x*z,x*z),first.input_label,output_label,x,z)


def link_product_partial_transpose(first: Choi,second: Choi,*,output_label='Z.out') -> Choi:
    """Independent expression using explicit transpose on the shared output Y."""
    if first.output_label != second.input_label: raise ValueError('Port label mismatch')
    if first.d_out != second.d_in: raise ValueError('Port dimension mismatch')
    x,y,z=first.d_in,first.d_out,second.d_out
    je_pt=first.data.reshape(x,y,x,y).transpose(0,3,2,1)
    jf=second.data.reshape(y,z,y,z)
    out=np.einsum('xvuy,yzvq->xzuq',je_pt,jf,optimize=True)
    return Choi(out.reshape(x*z,x*z),first.input_label,output_label,x,z)


def unitary(U: np.ndarray, *, name='U') -> Choi:
    """Construct a unitary channel, rejecting arbitrary non-unitary matrices."""
    U = np.asarray(U, dtype=np.complex128)
    if (U.ndim != 2 or U.shape[0] != U.shape[1] or
            not np.all(np.isfinite(U)) or
            not np.allclose(U.conj().T @ U, np.eye(U.shape[0]), atol=1e-10, rtol=0)):
        raise ValueError('U must be a finite square unitary matrix')
    return choi_from_kraus([U], f'{name}.in', f'{name}.out')


def depolarizing(d=2, *, name='D') -> Choi:
    return Choi(np.eye(d*d, dtype=complex)/d,f'{name}.in',f'{name}.out',d,d)


def noisy_unitary(U: np.ndarray, eta: float, *, name='A') -> Choi:
    if not 0<=eta<=1: raise ValueError('eta must be within [0, 1]')
    u=unitary(U,name=name)
    dep=depolarizing(u.d_in,name=name)
    return Choi((1-eta)*u.data+eta*dep.data,u.input_label,u.output_label,u.d_in,u.d_out)


def switch_kraus(kraus_A: Sequence[np.ndarray],kraus_B: Sequence[np.ndarray]):
    """Control first, target second. |0>: A then B, |1>: B then A."""
    if not kraus_A or not kraus_B:
        raise ValueError('Both channels require nonempty Kraus representations')
    d = np.asarray(kraus_A[0]).shape[0]
    if any(np.asarray(k).shape != (d,d) for k in (*kraus_A, *kraus_B)):
        raise ValueError('Switch requires equal-dimension square Kraus operators')
    p0=np.array([[1,0],[0,0]],dtype=complex)
    p1=np.array([[0,0],[0,1]],dtype=complex)
    return [np.kron(p0,b@a)+np.kron(p1,a@b) for a in kraus_A for b in kraus_B]


def switch_choi(A:Choi,B:Choi) -> Choi:
    if not (A.d_in == A.d_out == B.d_in == B.d_out): raise ValueError('Only equal-dimension square channels supported')
    return choi_from_kraus(switch_kraus(kraus_from_choi(A),kraus_from_choi(B)), 'CT.in','CT.out')


def switch_apply(A:Choi,B:Choi,rho_CT:np.ndarray) -> np.ndarray:
    return apply_kraus(switch_kraus(kraus_from_choi(A),kraus_from_choi(B)),rho_CT)


def sequential_four_slot(chois: Sequence[Choi], rho: np.ndarray | None=None) -> Choi:
    """Simple fixed-order four-slot comb fixture, each port independent."""
    if len(chois)!=4: raise ValueError('Exactly four independent slots are expected')
    cur=chois[0].relabel('T.in','link1')
    for i,next_ in enumerate(chois[1:],start=2):
        cur=link_product(cur,next_.relabel(cur.output_label,f'link{i}'),output_label=f'link{i}')
    return cur.relabel('T.in','T.out')


def adaptive_four_slot(A1: Choi,A2: Choi,B1: Choi,B2: Choi) -> Choi:
    """Explicit *fixture*, not a characterization of all QC-CC strategies.

    Apply A1; measure in computational basis. If 0, sequence A2 B1 B2;
    if 1, sequence B1 B2 A2. All four slots appear once on each branch.
    The result is multilinear in independent slots, and CPTP for CPTP inputs.
    """
    p0=np.diag([1,0]).astype(complex)
    p1=np.diag([0,1]).astype(complex)
    m0=choi_from_kraus([p0],'M.in','M.out')
    m1=choi_from_kraus([p1],'M.in','M.out')
    f0=sequential_chois([A1,m0,A2,B1,B2])
    f1=sequential_chois([A1,m1,B1,B2,A2])
    return Choi(f0.data+f1.data,'T.in','T.out',2,2)


def sequential_chois(chois: Sequence[Choi]) -> Choi:
    """Serially compose channels/CP maps through explicit temporary links."""
    if not chois: raise ValueError('At least one channel required')
    first=chois[0]
    cur=first.relabel('T.in','stage1')
    for i,nxt in enumerate(chois[1:],start=2):
        cur=link_product(cur,nxt.relabel(cur.output_label,f'stage{i}'),output_label=f'stage{i}')
    return cur.relabel('T.in','T.out')


def channel_to_choi(kraus: Sequence[np.ndarray], *, input_label='X.in', output_label='Y.out') -> Choi:
    """Explicit interface alias: a channel is represented here by Kraus operators."""
    return choi_from_kraus(kraus, input_label, output_label)


def choi_to_channel(j: Choi, *, tol: float = 1e-10) -> list[np.ndarray]:
    """Recover one Kraus representation; it is not unique."""
    if not is_cptp(j, tol=max(1e-9, tol)):
        raise ValueError('A CPTP Choi operator is required')
    return kraus_from_choi(j, tol=tol)


def compose_channels(first: Choi, second: Choi, *, output_label='Z.out') -> Choi:
    """Compose channels with explicit physical linked-port labels."""
    return link_product(first, second, output_label=output_label)
