"""SU(2) conjugation symmetry of the *universal exact* QCS-01 FO feasibility problem.

Assumptions: P=(C,T)_in, F=(C,T)_out, four qubit channel slots,
noise is fixed depolarizing mixture of arbitrary qubit unitaries, and
the external target is the coherent quantum switch. The symmetry is of the
CONTINUOUS channel family, NOT of an arbitrary 35-point frozen subgrid.

The consequence of twirling is an EXACT feasibility-preserving restriction to
a covariant FO comb, for each fixed order. It is not a constructed reduced SDP
and does not prove feasibility/infeasibility of QCS-01.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import comb
import numpy as np

SCHEMA='QCL-S4-FO4-SU2-COVARIANCE-1'
SCOPE='EXACT_UNIVERSAL_FO_SU2_TWIRL_SYMMETRY_AND_SYMBOLIC_COMMUTANT; NO_FOUR_SLOT_SDP; NOT_QCS01_SOLVED'
CONVENTIONS_ID='QCL-MATH-001/v0.2.1'
ORDER_TYPES=('AABB','ABAB','ABBA','BAAB','BABA','BBAA')
AXES=('P','I1','O1','I2','O2','I3','O3','I4','O4','F')
EPSILON=np.array([[0,1],[-1,0]],dtype=np.complex128)
I2=np.eye(2,dtype=np.complex128)
PAULI=(I2,np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.diag([1,-1]).astype(complex))


def su2(q):
    """Unit quaternion (w,x,y,z) -> fundamental SU(2) representation."""
    q=np.asarray(q,dtype=float)
    if q.shape!=(4,) or not np.isfinite(q).all() or np.linalg.norm(q)==0:
        raise ValueError('Expected four finite nonzero quaternion coordinates')
    q=q/np.linalg.norm(q)
    w,x,y,z=q
    u=w*I2-1j*(x*PAULI[1]+y*PAULI[2]+z*PAULI[3])
    if not np.allclose(u.conj().T@u,I2,atol=1e-13) or not np.isclose(np.linalg.det(u),1,atol=1e-13):
        raise AssertionError('Quaternion->SU2 failure')
    return u


def _unitary(u):
    u=np.asarray(u,dtype=complex)
    if u.shape!=(2,2) or not np.isfinite(u).all() or not np.allclose(u.conj().T@u,I2,atol=1e-12):
        raise ValueError('Expected finite qubit unitary')
    return u


def choi_of_kraus(kraus):
    """Unnormalized input⊗output Choi, vectorization U.T.reshape(-1)."""
    j=np.zeros((4,4),complex)
    for item in kraus:
        a=np.asarray(item,dtype=complex)
        if a.shape!=(2,2):raise ValueError('Kraus must be qubit map')
        v=a.T.reshape(-1)
        j+=np.outer(v,v.conj())
    return j


def noisy_unitary_choi(u,eta):
    _unitary(u)
    if not isinstance(eta,(int,float)) or not 0<=eta<=1:raise ValueError('Noise must be in [0,1]')
    return (1-eta)*choi_of_kraus((u,))+eta*np.eye(4)/2


def slot_action(v):
    """J_(V E V†) = (V*⊗V) J_E (V*⊗V)†."""
    return np.kron(v.conj(),v)


def external_action(v):
    """Conjugation on T in P=C,T and T out F=C,T."""
    p=np.kron(I2,v.conj())
    f=np.kron(I2,v)
    return np.kron(p,f)


def process_actions(v,n_slots=4,*,d_p=4,d_f=4):
    """R_W has dual channel-slot actions (V on I, V* on O)."""
    v=_unitary(v)
    if not np.isclose(np.linalg.det(v),1,atol=1e-11):raise ValueError('SU(2) rotation must have determinant one')
    if type(n_slots) is not int or not 1<=n_slots<=4:raise ValueError('1..4 slots required')
    if d_p not in (1,4) or d_f not in (1,4):raise ValueError('P,F must be scalar or CT')
    p=np.kron(I2,v.conj()) if d_p==4 else np.eye(1)
    f=np.kron(I2,v) if d_f==4 else np.eye(1)
    return (p,)+tuple(a for k in range(n_slots) for a in (v,v.conj()))+(f,)


def kron_mats(items):
    result=np.array([[1]],complex)
    for item in items:result=np.kron(result,item)
    return result


def transform_process(w,v,n_slots,*,d_p,d_f,max_hilbert_dim=256):
    if type(max_hilbert_dim) is not int or max_hilbert_dim<1:
        raise ValueError('max_hilbert_dim must be a positive integer')
    dims=(d_p,)+(2,)*(2*n_slots)+(d_f,)
    d=int(np.prod(dims))
    if d>max_hilbert_dim:raise MemoryError('No four-slot CT dense process allocation')
    a=np.asarray(w,complex)
    if a.shape!=(d,d):raise ValueError('Unexpected FO process shape')
    action=kron_mats(process_actions(v,n_slots,d_p=d_p,d_f=d_f))
    return action@a@action.conj().T


def covariant_choi(j,v):
    r=slot_action(_unitary(v))
    return r@j@r.conj().T


def link_one_slot(w,j,*,d_p=4,d_f=4):
    """Small independent Choi link fixture with unrestricted W."""
    w=np.asarray(w,complex)
    j=np.asarray(j,complex)
    if w.shape!=(d_p*2*2*d_f,)*2 or j.shape!=(4,4):raise ValueError('Dimension mismatch')
    tensor=w.reshape(d_p,2,2,d_f,d_p,2,2,d_f)
    return np.einsum('piofqjrg,iojr->pfqg',tensor,j.reshape(2,2,2,2),optimize=True).reshape(d_p*d_f,d_p*d_f)


def noisy_unitary_kraus(u,eta):
    _unitary(u)
    if not 0<=eta<=1:raise ValueError('Noise must be in [0,1]')
    return [np.sqrt(1-eta)*u]+[np.sqrt(eta/4)*p for p in PAULI]


def switch_choi(a,b,eta,lam):
    """Independent Kraus-switch reference with external coherent control."""
    A=noisy_unitary_kraus(a,eta);B=noisy_unitary_kraus(b,lam)
    p0=np.diag([1,0]).astype(complex);p1=np.diag([0,1]).astype(complex)
    j=np.zeros((16,16),complex)
    for ka in A:
        for kb in B:
            k=np.kron(p0,kb@ka)+np.kron(p1,ka@kb)
            vec=k.T.reshape(-1)
            j+=np.outer(vec,vec.conj())
    return j


def _choose(n,k):return comb(n,k) if 0<=k<=n else 0


def spin_multiplicities(n):
    """Schur-Weyl decomposition (C2)^⊗n for EVEN n, spins j=0..n/2."""
    if type(n) is not int or n<2 or n%2:raise ValueError('Positive even number of spins required')
    return tuple({'spin':j,'irrep_dim':2*j+1,
                  'multiplicity':_choose(n,n//2-j)-_choose(n,n//2-j-1)}
                 for j in range(n//2+1))


def commutant_inventory(*,n_slots=4,d_p=4,d_f=4):
    """For CT four slots: 10 fundamental/antifundamental spins plus 2 trivial controls.

    SU(2) pseudoreality E V* E†=V converts every antifundamental
    to fundamental; Schur-Weyl decomposition then applies exactly.
    """
    if n_slots!=4 or d_p!=4 or d_f!=4:
        raise ValueError('QCS-01 CT four-slot dimensions required for this inventory')
    n=2*n_slots+2
    sectors=[]
    for item in spin_multiplicities(n):
        block=4*item['multiplicity']  # two independent controls P/F = dimension 4
        sectors.append({**item,'control_factor':4,'psd_multiplicity_block_dim':block,
                        'hermitian_real_variables':block*block})
    total=sum(x['irrep_dim']*x['psd_multiplicity_block_dim'] for x in sectors)
    assert total==4096
    nvar=sum(x['hermitian_real_variables'] for x in sectors)
    assert nvar==268736
    return {'schema_version':SCHEMA,'scope':SCOPE,'conventions_id':CONVENTIONS_ID,
            'symmetry':'DIAGONAL_SU2_TARGET_CONJUGATION_UNIVERSAL_CONTINUOUS_FAMILY',
            'input_noise_model':'(1-eta) Ad_U + eta D; eta and lambda fixed under group',
            'physical_slots_independent_before_binding':True,
            'orders':list(ORDER_TYPES),'spin_qubits':n,'unrotated_control_qubits':2,
            'spin_sectors':sectors,'hilbert_dim_sum':total,
            'original_terminal_psd_dim':4096,'original_terminal_hermitian_real_variables':4096**2,
            'covariant_terminal_block_dims':[x['psd_multiplicity_block_dim'] for x in sectors],
            'covariant_terminal_hermitian_real_variables':nvar,
            'real_variable_reduction_percent':100*(1-nvar/(4096**2)),
            'largest_psd_dim_reduced_to':max(x['psd_multiplicity_block_dim'] for x in sectors),
            'covariant_psd_block_storage_bytes':nvar*16,
            'dense_original_psd_storage_bytes':4096**2*16,
            'mathematical_status':'PROVEN_IF_UNIVERSAL_EXACT_FEASIBILITY_AND_SU2_COVARIANT_CHANNEL_FAMILY',
            'finite_35_point_grid_invariant':'NOT_PROVEN_BY_THIS_SPRINT',
            'base35_exact_equality_extension_required':True,
            'basis35_approximate_constraints_not_preserved_by_twirling':True,
            'full_four_slot_schur_basis_materialized':False,
            'reduced_linear_causal_and_link_sdp_assembled':False,
            'solver_executed':False,'qcs01_status':'UNKNOWN'}


def pseudoreality_error(v):
    """Test E @ V.conj() @ E† = V, crucial for spin count."""
    v=_unitary(v)
    return float(np.linalg.norm(EPSILON@v.conj()@EPSILON.conj().T-v,'fro'))


def twirl_two_processes(w,unitaries,n_slots,*,d_p,d_f,max_hilbert_dim=256):
    """Finite empirical twirl for small fixtures only; not an SU(2) Haar integral."""
    unitaries=tuple(unitaries)
    if not unitaries:raise ValueError('Twirl requires at least one SU(2) sample')
    result=np.zeros_like(w,dtype=complex)
    for v in unitaries:
        result+=transform_process(w,v,n_slots,d_p=d_p,d_f=d_f,max_hilbert_dim=max_hilbert_dim)
    return result/len(unitaries)


def small_schur_basis(n,*,max_spins=6):
    """Independent finite CG construction for 2/4/6 spins, not CT 4096 matrix.

    Returns sector tensors Q_j of shape [2**n, multiplicity, (2j+1)],
    with orthonormal columns; SU2 action is I_multiplicity ⊗ D_j.
    This is a reference fixture, not the ten-spin solver embedding.
    """
    if type(n) is not int or n<2 or n%2 or n>max_spins or max_spins>6:
        raise ValueError('Only safe 2/4/6 spin reference construction permitted')
    # tuple (twice_j, path) -> {twice_m: ket}, starting from one qubit.
    sectors={(1,(1,)):{1:np.array([1,0],complex),-1:np.array([0,1],complex)}}
    for length in range(2,n+1):
        next_sectors={}
        for (two_j,path),states in sectors.items():
            j=two_j/2
            for sign in (1,-1):
                two_J=two_j+sign
                if two_J<0:continue
                J=two_J/2
                label=(two_J,path+(two_J,))
                target={}
                for two_M in range(-two_J,two_J+1,2):
                    M=two_M/2
                    if sign==1:
                        up=np.sqrt(max(0,(j+M+.5)/(2*j+1)))
                        down=np.sqrt(max(0,(j-M+.5)/(2*j+1)))
                    else:
                        up=np.sqrt(max(0,(j-M+.5)/(2*j+1)))
                        down=-np.sqrt(max(0,(j+M+.5)/(2*j+1)))
                    ket=np.zeros(2**length,complex)
                    old_up=two_M-1
                    old_down=two_M+1
                    if old_up in states:
                        ket+=up*np.kron(states[old_up],np.array([1,0],complex))
                    if old_down in states:
                        ket+=down*np.kron(states[old_down],np.array([0,1],complex))
                    assert abs(np.linalg.norm(ket)-1)<1e-11
                    target[two_M]=ket
                next_sectors[label]=target
        sectors=next_sectors
    bundles={}
    for j in range(n//2+1):
        paths=sorted(key for key in sectors if key[0]==2*j)
        arr=np.empty((2**n,len(paths),2*j+1),complex)
        for alpha,key in enumerate(paths):
            for mi,two_m in enumerate(range(-2*j,2*j+1,2)):
                arr[:,alpha,mi]=sectors[key][two_m]
        bundles[j]=arr
    return bundles


def small_schur_check(n,v):
    """Check unitarity and SU2 block separation in explicit small fixtures."""
    v=_unitary(v)
    b=small_schur_basis(n)
    cols=[b[j][:,a,m] for j in sorted(b) for a in range(b[j].shape[1]) for m in range(b[j].shape[2])]
    q=np.column_stack(cols)
    gram=float(np.linalg.norm(q.conj().T@q-np.eye(q.shape[0]),'fro'))
    action=kron_mats([v]*n)
    transformed=q.conj().T@action@q
    mask=np.zeros_like(transformed)
    offset=0
    for j in sorted(b):
        arr=b[j]
        m=arr.shape[2]
        for alpha in range(arr.shape[1]):
            s=slice(offset+alpha*m,offset+(alpha+1)*m)
            mask[s,s]=transformed[s,s]
        offset+=arr.shape[1]*m
    mixing=float(np.linalg.norm(transformed-mask,'fro'))
    multiplicities={j:b[j].shape[1] for j in b}
    expected={e['spin']:e['multiplicity'] for e in spin_multiplicities(n)}
    if multiplicities!=expected:raise AssertionError('CG multiplicity mismatch')
    return {'n_spins':n,'max_gram_frobenius_error':gram,
            'cross_irrep_or_multiplicity_mixing_frobenius_error':mixing,
            'irreducible_multiplicities':{str(j):count for j,count in multiplicities.items()},
            'valid_numeric':gram<1e-11 and mixing<1e-11}
