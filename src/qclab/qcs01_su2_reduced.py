"""Exact SU(2) commutant PSD parameterization and link kernels for FO CT combs.

Full ten-spin CG basis without creating a 4096x4096 W. 4-slot link and
Hilbert--Schmidt adjoint are implemented for all commutant PSD blocks.
Small one/two-slot CT layouts support dense lift, causal A and A* for
independent verification and optional CVXPY feasibility/optimization.

No claim that 35x35 finite approximate objectives are SU(2)-invariant.
No QCS-01 four-slot SDP is assembled or solved in this milestone.
"""
from __future__ import annotations
from functools import lru_cache
from itertools import product
from math import comb
import numpy as np
from .qcs01_su2_covariance import EPSILON, su2, spin_multiplicities
from .qcs01_fo4_terminal_elimination import FOLayout, full_causal_linear_map, full_causal_adjoint

SCHEMA = 'QCL-S4-12-SU2-REDUCED-KERNELS-1'
SCOPE = 'SU2_COMMUTANT_PSD_FULL_10_SPIN_LINK_ADJOINT_AND_SMALL_CAUSAL_SDP; NOT_QCS01'
ORDER_TYPES = ('AABB','ABAB','ABBA','BAAB','BABA','BBAA')
MAX_SPIN_QUBITS = 10
MAX_DENSE_HILBERT_DIM = 256


def _validate_n(n):
    if type(n) is not int or n not in (4,6,10):
        raise ValueError('Expected 4, 6, or 10 spin qubits for CT and 1,2,4 slots')


@lru_cache(maxsize=3)
def _cg_standard(n):
    """CG coupling path basis of n spin-1/2 irreps. Shape 2**n,m_j,2j+1.

    For even n, path-labelled columns are a complete orthonormal basis.
    Independent of any solver and no 4096x4096 matrix is created.
    """
    _validate_n(n)
    sector = {(1, (1,)): {1:np.array([1,0],complex),-1:np.array([0,1],complex)}}
    for length in range(2,n+1):
        following={}
        for (two_j,path), states in sector.items():
            j=two_j/2
            for sign in (1,-1):
                two_J=two_j+sign
                if two_J<0:continue
                new={}
                for twice_m in range(-two_J,two_J+1,2):
                    m=twice_m/2
                    if sign==1:
                        up=np.sqrt(max(0,(j+m+.5)/(2*j+1)))
                        down=np.sqrt(max(0,(j-m+.5)/(2*j+1)))
                    else:
                        up=np.sqrt(max(0,(j-m+.5)/(2*j+1)))
                        down=-np.sqrt(max(0,(j+m+.5)/(2*j+1)))
                    vec=np.zeros(2**length,complex)
                    if twice_m-1 in states:
                        vec+=up*np.kron(states[twice_m-1],np.array([1,0],complex))
                    if twice_m+1 in states:
                        vec+=down*np.kron(states[twice_m+1],np.array([0,1],complex))
                    new[twice_m]=vec
                following[(two_J,path+(two_J,))]=new
        sector=following
    bundles={}
    for j in range(n//2+1):
        paths=sorted(key for key in sector if key[0]==2*j)
        arr=np.empty((2**n,len(paths),2*j+1),complex)
        for alpha,key in enumerate(paths):
            for mi,twice_m in enumerate(range(-2*j,2*j+1,2)):
                arr[:,alpha,mi]=sector[key][twice_m]
        expected=comb(n,n//2-j)-comb(n,n//2-j-1) if n//2-j-1>=0 else comb(n,n//2-j)
        assert arr.shape==(2**n,expected,2*j+1)
        arr.setflags(write=False)
        bundles[j]=arr
    return bundles


@lru_cache(maxsize=3)
def spin_bundles(n):
    """Physical-target axes: Ptarget*, I1, O1*, ..., Ftarget.

    Epsilon pseudoreality intertwiner converts all anti-fundamental to
    fundamental: eps @ conj(V) @ eps† = V for SU2. Original physical
    basis vectors = eps† @ standard CG basis on each even-indexed axis.
    """
    bundles={}
    b=EPSILON.conj().T
    for j,arr in _cg_standard(n).items():
        m,dj=arr.shape[1:]
        tensor=arr.reshape((2,)*n+(m,dj)).copy()
        for axis in range(0,n,2):
            tensor=np.moveaxis(np.tensordot(b,tensor,axes=(1,axis)),0,axis)
        result=tensor.reshape(2**n,m,dj)
        result.setflags(write=False)
        bundles[j]=result
    return bundles


def inventory(n_slots=4):
    if n_slots not in (1,2,4):raise ValueError('Only 1,2,4 CT slots supported')
    n=2*n_slots+2
    sectors=[]
    for item in spin_multiplicities(n):
        b=4*item['multiplicity']
        sectors.append({'spin':item['spin'],'irrep_dim':item['irrep_dim'],
                        'multiplicity':item['multiplicity'],'psd_block_dim':b,
                        'real_parameters':b*b})
    raw=sum(s['psd_block_dim']*s['irrep_dim'] for s in sectors)
    return {'n_slots':n_slots,'spin_qubits':n,'physical_terminal_dim':4*(2**n),
            'sectors':sectors,'max_psd_dim':max(s['psd_block_dim'] for s in sectors),
            'real_parameters':sum(s['real_parameters'] for s in sectors),
            'complete_representation_dim':raw,'full_dense_terminal_allocated':False}


def _blocks(n_slots,blocks,*,hermitian=False):
    specs=inventory(n_slots)['sectors']
    if not isinstance(blocks,dict) or set(blocks)!=set(s['spin'] for s in specs):
        raise ValueError('Missing or unexpected SU2 spin sectors')
    out={}
    for s in specs:
        j=s['spin']; d=s['psd_block_dim']
        x=np.asarray(blocks[j],complex)
        if x.shape!=(d,d) or not np.isfinite(x).all():
            raise ValueError(f'Malformed spin-{j} Hermitian block')
        if hermitian and np.linalg.norm(x-x.conj().T,'fro')>1e-9:
            raise ValueError('Expected Hermitian blocks')
        out[j]=x
    return out


def uniform_fo_blocks(n_slots=4):
    """A legitimate covariant FO circuit ignoring all boxes: W=I/(2**nslots*4).

    The external channel is completely depolarizing P (dim4) -> F (dim4).
    This is a calibration feasible witness, not a quantum switch simulation.
    """
    factor=1/(2**n_slots*4)
    return {s['spin']:factor*np.eye(s['psd_block_dim'],dtype=complex)
            for s in inventory(n_slots)['sectors']}


def _dense_intertwiners(n_slots):
    """Dense unitary sector embeddings for SMALL CT layouts only."""
    if n_slots not in (1,2):raise MemoryError('Cannot materialize any full four-slot CT sector embedding')
    n=2*n_slots+2
    total=4*2**n
    if total>MAX_DENSE_HILBERT_DIM:raise MemoryError('Dense terminal gate')
    output={}
    for j,Q in spin_bundles(n).items():
        m,dj=Q.shape[1:]
        U=np.zeros((total,4*m*dj),complex)
        for cin in range(2):
            for cout in range(2):
                for alpha in range(m):
                    for mz in range(dj):
                        tensor=np.zeros((2,)*(n+2),complex)
                        index=(cin,)+(slice(None),)*(n-1)+(cout,slice(None))
                        tensor[index]=Q[:,alpha,mz].reshape((2,)*n)
                        col=((2*cin+cout)*m+alpha)*dj+mz
                        U[:,col]=tensor.ravel()
        output[j]=U
    return output


def lift_small(n_slots,blocks):
    """W= ⊕_j (X_j⊗I_{2j+1}) in physical CT order. Small n only."""
    _blocks(n_slots,blocks)
    es=_dense_intertwiners(n_slots)
    dim=inventory(n_slots)['physical_terminal_dim']
    W=np.zeros((dim,dim),complex)
    for j,U in es.items():
        dj=2*j+1
        W+=U@np.kron(blocks[j],np.eye(dj))@U.conj().T
    return W


def extract_small(n_slots,W,*,adjoint=False):
    """Schur projection; adjoint=True takes trace of irrep, not normalized mean.

    For W invariant: X_j = (1/d_j) Tr_irrep(U_j† W U_j).
    For arbitrary G: E*(G)_j = Tr_irrep(U_j† G U_j).
    """
    es=_dense_intertwiners(n_slots)
    dim=inventory(n_slots)['physical_terminal_dim']
    W=np.asarray(W,complex)
    if W.shape!=(dim,dim) or not np.isfinite(W).all():raise ValueError('Invalid dense matrix')
    reduced={}
    for j,U in es.items():
        dj=2*j+1;block=U.shape[1]//dj
        B=(U.conj().T@W@U).reshape(block,dj,block,dj)
        out=np.einsum('aibi->ab',B,optimize=True)
        reduced[j]=out if adjoint else out/dj
    return reduced


def causal_small(n_slots,blocks):
    if n_slots not in (1,2):raise MemoryError('Four-slot full causal map not implemented matrix-free')
    return full_causal_linear_map(lift_small(n_slots,blocks),FOLayout(n_slots=n_slots,d_p=4,d_f=4))


def causal_adjoint_small(n_slots,multipliers):
    if n_slots not in (1,2):raise MemoryError('Four-slot full causal adjoint not implemented matrix-free')
    G=full_causal_adjoint(multipliers,FOLayout(n_slots=n_slots,d_p=4,d_f=4))
    return extract_small(n_slots,G,adjoint=True)


def link_small(n_slots,blocks,slots):
    if n_slots not in (1,2):raise MemoryError('Use link_kernel for full four-slot link')
    return link_dense_reference(lift_small(n_slots,blocks),slots,n_slots)


def link_dense_reference(W,slots,n_slots):
    """Small original, unrestricted Choi link. Requires W dense and n<=2."""
    if n_slots not in (1,2):raise MemoryError('Full CT dense link forbidden at four slots')
    dims=(4,)+(2,)*(2*n_slots)+(4,)
    W=np.asarray(W,complex)
    if W.shape!=(4*2**(2*n_slots)*4,)*2:raise ValueError('Wrong process matrix')
    if len(slots)!=n_slots:raise ValueError('Missing channel slots')
    count=len(dims)
    seq=[W.reshape(dims+dims),list(range(2*count))]
    for k,a in enumerate(slots):
        j=np.asarray(a,complex)
        if j.shape!=(4,4):raise ValueError('Wrong Choi shape')
        seq.extend((j.reshape(2,2,2,2),[1+2*k,2+2*k,count+1+2*k,count+2+2*k]))
    out=np.einsum(*seq,[0,count-1,count,2*count-1],optimize=True)
    return out.reshape(16,16)


def link_adjoint_small(n_slots,slots,Y):
    """HS adjoint in reduced spin coordinates, no shortcuts in bra/ket axes."""
    if n_slots not in (1,2):raise MemoryError('Use link_kernel for four slots')
    Y=np.asarray(Y,complex)
    if Y.shape!=(16,16):raise ValueError('Y must be 16x16')
    dims=(4,)+(2,)*(2*n_slots)+(4,)
    count=len(dims)
    seq=[Y.reshape(4,4,4,4),[0,count-1,count,2*count-1]]
    if len(slots)!=n_slots:raise ValueError('Missing slots')
    for k,j in enumerate(slots):
        j=np.asarray(j,complex)
        if j.shape!=(4,4):raise ValueError('Bad slot Choi')
        seq.extend((j.conj().reshape(2,2,2,2),[1+2*k,2+2*k,count+1+2*k,count+2+2*k]))
    dim=4*2**(2*n_slots)*4
    G=np.einsum(*seq,list(range(2*count)),optimize=True).reshape(dim,dim)
    return extract_small(n_slots,G,adjoint=True)


def _valid_slot_chois(slots,n_slots):
    if len(slots)!=n_slots:raise ValueError('Wrong slot count')
    result=[]
    for j in slots:
        a=np.asarray(j,complex)
        if a.shape!=(4,4) or not np.isfinite(a).all():raise ValueError('Finite 4x4 Choi required')
        result.append(a)
    return tuple(result)


def link_kernel(slots,*,n_slots=4):
    """Construct exact reduced Choi link coefficient tensors G_j.

    For 4 slots only 256x256 slot operator and (1024,m_j,dj) CG bundles
    are used; no CT terminal 4096x4096 matrix or full intertwiner exists.

    G_j[tp,tf,tp',tf',alpha,beta] contracts all four (I,O) channels,
    summing over the spin irrep m. It gives both forward L and adjoint L*.
    """
    if n_slots not in (1,2,4):raise ValueError('Unsupported number of slots')
    js=_valid_slot_chois(slots,n_slots)
    K=np.array([[1]],complex)
    for j in js:K=np.kron(K,j)
    K=K.T  # Choi link contracts SAME row and column indices, not conj.
    n=2*n_slots+2
    slot_dim=2**(2*n_slots)
    G={}
    for j,q in spin_bundles(n).items():
        m,dj=q.shape[1:]
        # Four external target basis choices (tp,tf), slot Hilbert index,
        # multiplicity alpha, irrep m_z.
        F=q.reshape(2,slot_dim,2,m,dj).transpose(0,2,1,3,4).reshape(4,slot_dim,m,dj)
        V=K@F.transpose(1,0,2,3).reshape(slot_dim,-1)
        V=V.reshape(slot_dim,4,m,dj).transpose(1,0,2,3)
        # G[p,q,a,b] = sum_{x,mz} V[p,x,a,mz] conj(F[q,x,b,mz]).
        G[j]=np.einsum('pxam,qxbm->pqab',V,F.conj(),optimize=True).reshape(2,2,2,2,m,m)
    return G


def link_forward(blocks,kernels,*,n_slots=4):
    blocks=_blocks(n_slots,blocks)
    if set(kernels)!=set(blocks):raise ValueError('Mismatched spin kernel sectors')
    out=np.zeros((2,)*8,complex)
    for j,X in blocks.items():
        m=inventory(n_slots)['sectors'][j]['multiplicity']
        G=np.asarray(kernels[j],complex)
        if G.shape!=(2,2,2,2,m,m):raise ValueError('Malformed link Gram tensor')
        out+=np.einsum(X.reshape(2,2,m,2,2,m),[0,1,2,3,4,5],
                       G,[6,7,8,9,2,5],[0,6,1,7,3,8,4,9],optimize=True)
    return out.reshape(16,16)


def link_adjoint(Y,kernels,*,n_slots=4):
    Y=np.asarray(Y,complex)
    if Y.shape!=(16,16) or not np.isfinite(Y).all():raise ValueError('Malformed external dual Y')
    yy=Y.reshape((2,)*8)
    out={}
    for s in inventory(n_slots)['sectors']:
        j=s['spin'];m=s['multiplicity']
        G=np.asarray(kernels[j],complex)
        if G.shape!=(2,2,2,2,m,m):raise ValueError('Malformed link Gram tensor')
        arr=np.einsum(yy,[0,6,1,7,3,8,4,9],G.conj(),[6,7,8,9,2,5],
                      [0,1,2,3,4,5],optimize=True)
        out[j]=arr.reshape(4*m,4*m)
    return out


def reduced_pairing(a,b):
    if set(a)!=set(b):raise ValueError('Different spin sectors')
    return sum((np.vdot(a[j],b[j]) for j in a),0j)


def basis_validation(n_slots=4):
    """Full CG Gram test in 1024 spin dims, never 4096 CT dims."""
    n=2*n_slots+2
    bundles=spin_bundles(n)
    columns=np.concatenate([v.reshape(2**n,-1) for v in bundles.values()],axis=1)
    gram=columns.conj().T@columns
    err=float(np.linalg.norm(gram-np.eye(2**n),'fro'))
    return {'n_slots':n_slots,'spin_qubits':n,'spin_basis_dim':2**n,
            'gram_frobenius_error':err,
            'sector_shapes':{str(j):list(v.shape) for j,v in bundles.items()},
            'full_4096_by_4096_allocated':False,
            'valid_numeric':err<2e-10}


def coherent_control_bypass_blocks(n_slots=4):
    """Explicit rank-one invariant FO comb with coherent control memory.

    Control P->F is identity; target runs through the n physical boxes in
    their fixed order with identity bridges. Its target process vector is
    |I>_{Ptarget,I1} |I>_{O1,I2} ... |I>_{On,Ftarget}, a diagonal SU2
    singlet (j=0). All other SU2 spin sectors are exactly zero.

    This is one feasible strategy in FO, not the general FO or switch cone.
    """
    if n_slots not in (1,2,4):raise ValueError('Expected 1,2,4 slots')
    n=2*n_slots+2
    bell=np.array([1.,0.,0.,1.],complex)
    v=bell.copy()
    for _ in range(n_slots):v=np.kron(v,bell)
    q=spin_bundles(n)[0][:,:,0]
    a=q.conj().T@v
    residual=float(np.linalg.norm(q@a-v))
    if residual>1e-10:
        raise AssertionError(f'Control-bypass process not in j=0 invariant subspace: {residual}')
    control=np.array([1.,0.,0.,1.],complex)
    vec=np.kron(control,a)
    blocks={s['spin']:np.zeros((s['psd_block_dim'],)*2,complex)
            for s in inventory(n_slots)['sectors']}
    blocks[0]=np.outer(vec,vec.conj())
    return blocks


def independent_control_bypass_unitary_choi(unitaries):
    """Independent physical CT circuit reference; no Schur functions used."""
    u=np.eye(2,dtype=complex)
    for item in unitaries:
        a=np.asarray(item,complex)
        if a.shape!=(2,2) or not np.allclose(a.conj().T@a,np.eye(2),atol=1e-12):
            raise ValueError('All slots must be unitary')
        u=a@u
    K=np.kron(np.eye(2),u)
    v=K.T.reshape(-1)
    return np.outer(v,v.conj())


def spin_covariance_sample(n_slots=4,*,seed=412):
    """Full n=10 CG representation test on selected vectors, no CT full W.

    Verifies that physical simultaneous SU2 action preserves the fixed
    spin/multiplicity sectors (acts only inside each irrep). This does not
    itself prove the QCS01 feasibility set is group invariant.
    """
    n=2*n_slots+2
    q=spin_bundles(n)
    v=su2(np.random.default_rng(seed).normal(size=4))
    out={}
    for j,arr in q.items():
        m,dj=arr.shape[1:]
        alpha=m//2
        column=arr[:,alpha,dj//2]
        t=column.reshape((2,)*n)
        for k in range(n):
            local=v.conj() if k%2==0 else v
            t=np.moveaxis(np.tensordot(local,t,axes=(1,k)),0,k)
        moved=t.reshape(2**n)
        allowed=arr[:,alpha,:]
        err=float(np.linalg.norm(moved-allowed@(allowed.conj().T@moved)))
        out[str(j)]=err
    return {'per_sector_residual':out,'max_residual':max(out.values()),
            'valid_numeric':max(out.values())<1e-11}
