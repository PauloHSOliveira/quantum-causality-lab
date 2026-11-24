"""S6.3: independent labelled-history and physical covariance regressions.

Dense reference capped at three slots. These numerical tests supplement,
not replace, the analytic argument for universal feasibility reduction.
"""
from itertools import permutations
import numpy as np
import pytest
from qclab.qcs01_qccc_tree import histories
from qclab.qcs01_qccc_causal import causal_map, residual, rhs
from qclab.qcs01_qccc_dense_reference import residual as dense_residual
from qclab.qcs01_su2_fo4_causal import zero, trace_last, append_identity, scale, add
from qclab.qcs01_su2_reduced import lift_small, link_dense_reference


def labelled_levels(a,b):
    labels=tuple(f"{c}{i+1}" for c,n in (("A",a),("B",b)) for i in range(n))
    return tuple(tuple(permutations(labels,k)) for k in range(len(labels)+1))


def word(h):
    return "".join(x[0] for x in h)


def canonical(h):
    return tuple(c+str(h[:i+1].count(c)) for i,c in enumerate(h))


def random_hermitian(d,rng):
    m=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    return (m+m.conj().T)/2


def trace(x,d):
    n=x.shape[0]//d
    return np.einsum("aibi->ab",x.reshape(n,d,n,d))


def labelled_dense_map(w,levels):
    """Independent chronological dense reference; linear, not affine."""
    n=len(levels)-1
    r={};s={}
    for k in range(n,0,-1):
        for h in levels[k]:
            s[h]=trace(w[h],4) if k==n else sum(
                trace(r[g],2) for g in levels[k+1] if g[:-1]==h)
            r[h]=trace(s[h],2)/2
    out={():sum(trace(r[h],2) for h in levels[1])}
    out.update({h:s[h]-np.kron(r[h],np.eye(2)) for h in r})
    return out


def aggregate(values):
    ret={}
    for h,v in values.items():
        k=word(h)
        if k not in ret:ret[k]=v.copy()
        else:ret[k]+=v
    return ret


def test_labelled_full_tree_and_canonical_extensions():
    levels=labelled_levels(2,2)
    types=histories()
    assert [len(v) for v in levels]==[1,4,12,24,24]
    for k,lev in enumerate(levels):
        assert {word(h) for h in lev}==set(types[k])
        for h in types[k]:
            ch=canonical(h)
            assert ch in lev
            if k<4:
                expected={canonical(g) for g in types[k+1] if g[:-1]==h}
                actual={g for g in levels[k+1] if g[:-1]==ch and g==canonical(word(g))}
                assert actual==expected
        for h in lev:
            if h!=canonical(word(h)) and k<4:
                assert all(g!=canonical(word(g)) for g in levels[k+1] if g[:-1]==h)


@pytest.mark.parametrize("a,b",[(2,0),(1,1),(2,1)])
def test_labelled_dense_flow_aggregation(a,b):
    levels=labelled_levels(a,b);n=a+b
    rng=np.random.default_rng(630+a*10+b)
    # Low rank signed Hermitian operators, not necessarily physical.
    # This exercises the linear identity on arbitrary branch weights.
    d=16*4**n
    w={}
    for h in levels[-1]:
        v=rng.normal(size=d)+1j*rng.normal(size=d)
        u=rng.normal(size=d)+1j*rng.normal(size=d)
        w[h]=(np.outer(v,v.conj())-np.outer(u,u.conj()))/d
    labelled=aggregate(labelled_dense_map(w,levels))
    reduced=dense_residual(aggregate(w),a,b)
    reduced[""]+=np.eye(4)
    assert set(labelled)==set(reduced)
    for h in reduced:np.testing.assert_allclose(labelled[h],reduced[h],atol=1e-10,rtol=1e-11)


@pytest.mark.parametrize("a,b",[(2,0),(2,1)])
def test_canonical_embedding_zero_branches(a,b):
    levels=labelled_levels(a,b);n=a+b
    d=16*4**n
    types=histories(a,b)[-1]
    x={h:np.eye(d,dtype=complex)/(4*2**n*len(types)) for h in types}
    w={h:x[word(h)].copy() if h==canonical(word(h)) else np.zeros((d,d),complex)
       for h in levels[-1]}
    y=labelled_dense_map(w,levels)
    y[()]-=np.eye(4)
    assert max(np.linalg.norm(v) for v in y.values())<1e-12


def permute_ports(w,source,target,n):
    """Reorder complete slot input/output pairs, leaving P and F fixed."""
    axes=[0]+[i for lab in target for i in (1+2*source.index(lab),2+2*source.index(lab))]+[2*n+1]
    dims=(4,)+(2,)*(2*n)+(4,)
    k=len(dims)
    return w.reshape(dims+dims).transpose(axes+[i+k for i in axes]).reshape(w.shape)


def test_diagonal_link_invariant_under_label_permutation():
    # Two uses of the same unknown channel, with distinct physical ports.
    rng=np.random.default_rng(631)
    levels=labelled_levels(2,0)
    fixed=("A1","A2")
    w={h:random_hermitian(256,rng) for h in levels[-1]}
    # Non-real Hermitian coefficient suffices to test the algebra.
    a=random_hermitian(4,rng)
    named=sum(permute_ports(v,h,fixed,2) for h,v in w.items())
    physical=link_dense_reference(named,(a,a),2)
    chronological=link_dense_reference(aggregate(w)["AA"],(a,a),2)
    np.testing.assert_allclose(physical,chronological,rtol=1e-11,atol=1e-9)


def rotation(rng):
    q=rng.normal(size=4);q/=np.linalg.norm(q)
    a,b,c,d=q
    return np.array([[a-1j*d,-c-1j*b],[c-1j*b,a+1j*d]])


def kron_all(seq):
    result=np.ones((1,1),complex)
    for x in seq:result=np.kron(result,x)
    return result


def physical_rep(u,k,terminal=False):
    # P_target transforms by U*, I by U, O by U*.
    seq=[np.kron(np.eye(2),u.conj())]
    seq.extend(x for _ in range(k) for x in (u,u.conj()))
    if terminal:seq.append(np.kron(np.eye(2),u))
    return kron_all(seq)


@pytest.mark.parametrize("a,b",[(1,0),(1,1)])
def test_dense_flow_covariance(a,b):
    n=a+b;rng=np.random.default_rng(632+n)
    u=rotation(rng);v=physical_rep(u,n,terminal=True)
    w={h:random_hermitian(v.shape[0],rng) for h in histories(a,b)[-1]}
    moved={h:v@m@v.conj().T for h,m in w.items()}
    x=dense_residual(w,a,b);y=dense_residual(moved,a,b)
    for h in x:
        g=physical_rep(u,len(h))
        np.testing.assert_allclose(y[h],g@x[h]@g.conj().T,rtol=1e-11,atol=1e-9)


def test_link_covariance_and_invariant_lift():
    rng=np.random.default_rng(634);u=rotation(rng)
    g=physical_rep(u,2,terminal=True)
    w={j:random_hermitian(v.shape[0],rng) for j,v in zero(6,2).items()}
    W=lift_small(2,{j//2:m for j,m in w.items()})
    np.testing.assert_allclose(g@W@g.conj().T,W,atol=1e-10)
    # Channel Choi transforms oppositely to the process slot action.
    c=np.kron(u.conj(),u)
    js=[random_hermitian(4,rng) for _ in range(2)]
    result=link_dense_reference(W,js,2)
    moved=link_dense_reference(W,[c@j@c.conj().T for j in js],2)
    ext=np.kron(np.kron(np.eye(2),u.conj()),np.kron(np.eye(2),u))
    np.testing.assert_allclose(moved,ext@result@ext.conj().T,rtol=1e-11,atol=1e-9)


def test_full_reduced_labelled_aggregation():
    # Exercise all 24 labelled leaves at n=4 without dense 4096 matrices.
    levels=labelled_levels(2,2)
    rng=np.random.default_rng(635)
    w={h:{j:random_hermitian(v.shape[0],rng)/100 for j,v in zero(10,2).items()}
       for h in levels[-1]}
    r={};s={}
    for k in range(4,0,-1):
        for h in levels[k]:
            if k==4:s[h]=trace_last(w[h],10,2,trace_control=True)
            else:
                s[h]=zero(2*k+1,1)
                for g in levels[k+1]:
                    if g[:-1]==h:s[h]=add(s[h],trace_last(r[g],2*k+2,1))
            r[h]=scale(trace_last(s[h],2*k+1,1),.5)
    root=zero(1,1)
    for h in levels[1]:root=add(root,trace_last(r[h],2,1))
    labelled={():root}
    labelled.update({h:add(s[h],append_identity(r[h],2*len(h)),-1) for h in r})
    def group(values):
        out={}
        for h,v in values.items():
            k=word(h)
            out[k]=add(out[k],v) if k in out else {j:x.copy() for j,x in v.items()}
        return out
    expected=group(labelled)
    actual=causal_map(group(w))
    for h in expected:
        for j in expected[h]:
            np.testing.assert_allclose(actual[h][j],expected[h][j],rtol=1e-11,atol=1e-9)


def test_half_noise_switch_covariance():
    from qclab.qcs01_su2_covariance import switch_choi
    rng=np.random.default_rng(636)
    u,a,b=(rotation(rng) for _ in range(3))
    ext=np.kron(np.kron(np.eye(2),u.conj()),np.kron(np.eye(2),u))
    want=ext@switch_choi(a,b,.5,.5)@ext.conj().T
    got=switch_choi(u@a@u.conj().T,u@b@u.conj().T,.5,.5)
    np.testing.assert_allclose(got,want,rtol=1e-11,atol=1e-12)
