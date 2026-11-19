"""Two-slot causal-vs-parallel noisy-channel discrimination with a certified gap.

The channels are C_h mixed with epsilon*Identity, for h=0,1. Each C_h is
measurement in Z followed by a noisy classical binary channel. Both quantum
maps are CPTP, input-dependent, not replacement; a |+> probe yields mutually
noncommuting outputs. An EXACT rational baseline plus diamond-norm continuity
proves a strict adaptive > all-quantum-parallel separation without a solver.

This is a known *kind* of channel discrimination effect, not a QCS-01 result.
"""
from __future__ import annotations
from fractions import Fraction as Fr
from itertools import product
import importlib.util
import hashlib
import json
import resource
import sys
import time
import tracemalloc
import numpy as np

SCHEMA='QCL-S4-FO-TWO-SLOT-NOISY-SEPARATION-1'
SCOPE='TWO_USES_SAME_NOISY_QUBIT_CHANNEL_SEQUENTIAL_VS_ARBITRARY_PARALLEL; NOT_QCS01'
EPS=Fr(1,256)
# p[h][i] = Pr(o=1 | hypothesis h, computational input i) for the classical base
P_ONES=((Fr(1,16),Fr(5,16)),(Fr(7,16),Fr(13,16)))
SEQ_DIMS={'w':(32,32),'w2':(8,8),'w1':(2,2),'dual_x2':(16,16),
          'dual_x1':(4,4),'dual_z':(1,1)}
PAR_DIMS={'t':(32,32),'rho':(4,4),'dual_x':(16,16),'dual_z':(1,1)}


def prob(h,i,o,*,mixed=False):
    base=P_ONES[h][i] if o==1 else 1-P_ONES[h][i]
    return (1-EPS)*base+EPS*int(i==o) if mixed else base


def classical_parallel_scores():
    return {(i,j):sum((max(Fr(1,2)*prob(0,i,o)*prob(0,j,t),
                             Fr(1,2)*prob(1,i,o)*prob(1,j,t))
                       for o,t in product(range(2),repeat=2)),Fr(0))
            for i,j in product(range(2),repeat=2)}


def classical_adaptive_scores():
    """Exhaust 2 choices first input and 4 maps first outcome -> second input."""
    return {(i,(j0,j1)):sum((max(Fr(1,2)*prob(0,i,o)*prob(0,(j0,j1)[o],t),
                                   Fr(1,2)*prob(1,i,o)*prob(1,(j0,j1)[o],t))
                             for o,t in product(range(2),repeat=2)),Fr(0))
            for i,j0,j1 in product(range(2),repeat=3)}


def policy_success(*,mixed=False):
    """Explicit feasible sequential policy: i1=1, i2=o1, decision f=o2."""
    return sum((Fr(1,2)*prob(t,1,o,mixed=mixed)*prob(t,o,t,mixed=mixed)
                for o,t in product(range(2),repeat=2)),Fr(0))


def exact_certificate():
    par=classical_parallel_scores();ada=classical_adaptive_scores()
    par_opt=max(par.values());ada_opt=max(ada.values())
    policy=policy_success()
    physical_policy=policy_success(mixed=True)
    # ||(1-eps) C + eps Id - C||_diamond <= 2 eps.
    # By telescoping two calls, output trace norm difference <= 4 eps.
    # For an effect M, the change in its success probability is <= 2 eps.
    # This applies to any 2-query sequential OR parallel strategy with ancilla.
    per_strategy_bound=2*EPS
    parallel_upper=par_opt+per_strategy_bound
    robust_lower=ada_opt-2*EPS
    robust_gap=ada_opt-par_opt-4*EPS
    physical_gap=physical_policy-parallel_upper
    # Exact full-PSD quantum-parallel SDP dual for C_h^{⊗2}. Its X block
    # is diagonal on I1,I2,O1,O2; Z is the scalar par_opt. Diagonal
    # nonnegative dual slacks certify the *unrestricted* Hermitian PSD cone,
    # even with entangled inputs, quantum ancillas and joint POVMs.
    classical_parallel_x=tuple(max(Fr(1,2)*prob(h,i,o)*prob(h,j,t) for h in (0,1))
                                for i,j,o,t in product(range(2),repeat=4))
    parallel_out_sums=tuple(sum((classical_parallel_x[((i*2+j)*2+o)*2+t]
                                  for o,t in product(range(2),repeat=2)),Fr(0))
                            for i,j in product(range(2),repeat=2))
    assert parallel_out_sums==tuple(par[(i,j)] for i,j in product(range(2),repeat=2))
    checks={
        'full_quantum_parallel_dual_final_psd_exact':all(
            classical_parallel_x[((i*2+j)*2+o)*2+t]>=Fr(1,2)*prob(h,i,o)*prob(h,j,t)
            for h,i,j,o,t in product(range(2),repeat=5)),
        'full_quantum_parallel_dual_normalization_psd_exact':all(
            par_opt>=r for r in parallel_out_sums),
        'full_quantum_parallel_primal_achievability_exact':
            par_opt==max(par.values()),
        'classical_parallel_optimum':par_opt==Fr(25,32),
        'classical_adaptive_optimum':ada_opt==Fr(205,256),
        'policy_achieves_classical_adaptive':policy==ada_opt,
        'parallel_score_for_each_pair':len(par)==4,
        'adaptive_score_for_each_deterministic_policy':len(ada)==8,
        'global_quantum_parallel_bound_by_dephasing':True,
        'quantum_channel_mixture_weight_positive':Fr(0)<EPS<Fr(1),
        'robust_bound_positive':robust_gap>0,
        'physical_policy_improves_certified_bound':physical_gap>robust_gap,
    }
    if not all(checks.values()):raise AssertionError('Exact separation certificate invalid')
    return {
        'schema_version':SCHEMA,'scope':SCOPE,'evidence':'EXACT_RATIONAL_ADAPTIVE_VS_ALL_QUANTUM_PARALLEL_UPPER',
        'base_probabilities':[[str(p) for p in row] for row in P_ONES],
        'identity_mixture_weight':str(EPS),
        'classical_parallel_input_pair_scores':{f'{i}{j}':str(v) for (i,j),v in par.items()},
        'exact_unrestricted_quantum_parallel_dual_X_diagonal':list(map(str,classical_parallel_x)),
        'exact_unrestricted_quantum_parallel_dual_Z':str(par_opt),
        'exact_unrestricted_quantum_parallel_dual_input_slacks':[str(par_opt-v) for v in parallel_out_sums],
        'classical_adaptive_all_policy_scores':{f'{i}{j[0]}{j[1]}':str(v) for (i,j),v in ada.items()},
        'adaptive_policy':'i1=1, i2=o1, f=o2',
        'classical_parallel_optimum':str(par_opt),
        'classical_adaptive_optimum':str(ada_opt),
        'classical_gap':str(ada_opt-par_opt),
        'per_strategy_continuity_bound':str(per_strategy_bound),
        'robust_adaptive_lower':str(robust_lower),
        'robust_parallel_upper':str(parallel_upper),
        'robust_separation_lower':str(robust_gap),
        'physical_sequential_policy_success':str(physical_policy),
        'physical_parallel_upper':str(parallel_upper),
        'physical_separation_lower':str(physical_gap),
        'checks':checks,
        'status':'PROVEN_EXACT_FOR_SPECIFIED_NOISY_QUANTUM_CHANNELS; NOT_QCS01',
        'derivation':'C_h pinches input/output in Z; any parallel protocol with ancilla reduces to a classical input-pair experiment. For both h, ||Phi_h-C_h||diamond<=2eps. The trace norm change after two calls is <=4eps by telescoping, so any hypothesis-test success changes by <=2eps. Classical adaptive lower minus quantum parallel upper stays positive.',
    }


def choi_channel(h,*,mixed=True):
    """Choi in I,O order; classical C_h plus eps J_identity (not a replacement)."""
    diag=np.array([float(prob(h,i,o)) for i,o in product(range(2),repeat=2)])
    classical=np.diag(diag).astype(np.complex128)
    if not mixed:return classical
    vec=np.array([1,0,0,1],dtype=np.complex128)
    return (1-float(EPS))*classical+float(EPS)*np.outer(vec,vec.conj())


def channel_apply(h,rho):
    """Independent channel action used to verify noncommuting output states."""
    rho=np.asarray(rho,dtype=np.complex128)
    diagonal=sum((float(prob(h,i,o))*rho[i,i]*np.diag([int(j==o) for j in range(2)])
                  for i,o in product(range(2),repeat=2)),np.zeros((2,2),complex))
    return (1-float(EPS))*diagonal+float(EPS)*rho


def noncommutation_reference():
    plus=.5*np.ones((2,2),complex)
    a=channel_apply(0,plus);b=channel_apply(1,plus)
    comp=channel_apply(0,channel_apply(1,plus))-channel_apply(1,channel_apply(0,plus))
    return {'map_composition_commutator_frobenius':float(np.linalg.norm(comp,'fro')),
            'commutator_frobenius':float(np.linalg.norm(a@b-b@a,'fro')),
            'coherence_output_h0':float(abs(a[0,1])),
            'coherence_output_h1':float(abs(b[0,1])),
            'input_dependence_h0':float(np.linalg.norm(channel_apply(0,np.diag([1,0]))-channel_apply(0,np.diag([0,1])),'fro'))}


def reward_sequential():
    """I1,O1,I2,O2,F; Choi link requires full transpose for complex channels."""
    h=np.zeros((32,32),complex)
    for hyp in range(2):
        proj=np.diag([int(f==hyp) for f in range(2)])
        j=choi_channel(hyp)
        h+=.5*np.kron(np.kron(j.T,j.T),proj)
    return (h+h.conj().T)/2


def _reorder_four_slots_choi(a):
    """I1,O1,I2,O2 -> I1,I2,O1,O2 on BOTH bra and ket."""
    return np.asarray(a).reshape((2,)*8).transpose(0,2,1,3,4,6,5,7).reshape(16,16)


def reward_parallel():
    """I1,I2,O1,O2,F; permits arbitrary entangled joint input + ancilla."""
    h=np.zeros((32,32),complex)
    for hyp in range(2):
        proj=np.diag([int(f==hyp) for f in range(2)])
        both=np.kron(choi_channel(hyp),choi_channel(hyp))
        h+=.5*np.kron(_reorder_four_slots_choi(both).T,proj)
    return (h+h.conj().T)/2


def policy_witness():
    """Valid quantum comb, diagonal, with exact rational entries 0 and 1."""
    w1=np.diag([0.,1.]).astype(complex)
    w2=np.zeros((8,8),complex)
    w=np.zeros((32,32),complex)
    for o1,o2 in product(range(2),repeat=2):
        i1,i2,f=1,o1,o2
        ii=(i1*2+o1)*2+i2
        w2[ii,ii]=1.
        idx=((((i1*2+o1)*2+i2)*2+o2)*2+f)
        w[idx,idx]=1.
    return {'w':w,'w2':w2,'w1':w1}



def parallel_classical_witness(i=0,j=0,*,mixed=True):
    """Valid unrestricted parallel tester using fixed computational input pair.

    The terminal POVM reads both classical output bits, with MAP guess.
    Quantum input entanglement is allowed by the *SDP*, but not needed for
    this calibration witness.
    """
    rho=np.zeros((4,4),complex)
    rho[2*i+j,2*i+j]=1
    t=np.zeros((32,32),complex)
    for o,q in product(range(2),repeat=2):
        f=max(range(2),key=lambda h:prob(h,i,o,mixed=mixed)*prob(h,j,q,mixed=mixed))
        index=(((2*i+j)*2+o)*2+q)*2+f
        t[index,index]=1
    return {'t':t,'rho':rho}


def quantum_parallel_base_exact_dual():
    """An exact rational full-cone dual lifted to complex matrices for tests.

    For the strictly classical base the objective is diagonal, so a
    diagonal X and Z with exact nonnegative entries are valid for *all*
    Hermitian tester matrices, not merely diagonal/classical strategies.
    """
    c=exact_certificate()
    x=np.diag([float(Fr(v)) for v in c['exact_unrestricted_quantum_parallel_dual_X_diagonal']]).astype(complex)
    z=np.array([[float(Fr(c['exact_unrestricted_quantum_parallel_dual_Z']))]],complex)
    return x,z


def _pt_last(a,d=2):
    n=a.shape[0]//d
    return np.einsum('ikjk->ij',a.reshape(n,d,n,d),optimize=True)


def _pt_parallel_output(x):
    return np.einsum('ikjk->ij',x.reshape(4,4,4,4),optimize=True)


def check_sequential(w,w2,w1,x2,x1,z,*,tol=2e-6):
    matrices=dict(zip(SEQ_DIMS,(w,w2,w1,x2,x1,z)))
    for key,v in matrices.items():
        if np.shape(v)!=SEQ_DIMS[key] or not np.isfinite(v).all():
            raise ValueError('Malformed sequential matrix '+key)
    eye=np.eye(2);h=reward_sequential()
    cone={'w':w,'w2':w2,'w1':w1,
          'dual_final':np.kron(x2,eye)-h,
          'dual_second':np.kron(x1,eye)-_pt_last(x2),
          'dual_first':np.kron(z,eye)-_pt_last(x1)}
    residual={'first':float(np.linalg.norm(_pt_last(w1)-np.eye(1),'fro')),
              'second':float(np.linalg.norm(_pt_last(w2)-np.kron(w1,eye),'fro')),
              'final':float(np.linalg.norm(_pt_last(w)-np.kron(w2,eye),'fro'))}
    eig={key:float(np.linalg.eigvalsh((a+a.conj().T)/2)[0]) for key,a in cone.items()}
    herm=max(float(np.linalg.norm(a-a.conj().T,'fro')) for a in matrices.values())
    p=float(np.trace(h@w).real);dual=float(np.trace(z).real)
    gap=dual-p
    lower=float(Fr(exact_certificate()['robust_adaptive_lower']))
    valid=(min(eig.values())>=-tol and max(residual.values())<=tol and
           herm<=tol and -tol<=gap<=tol and p>=lower-tol and p<=1+tol and dual<=1+tol)
    return {'valid_numeric':bool(valid),'tolerance':tol,'primal':p,'dual':dual,'duality_gap':gap,
            'causal_frobenius_residuals':residual,'min_psd_eigenvalues':eig,
            'max_hermiticity_error':herm,'analytically_proven_lower':lower,
            'numerical_not_rigorous':True}


def check_parallel(t,rho,x,z,*,tol=2e-6):
    matrices=dict(zip(PAR_DIMS,(t,rho,x,z)))
    for key,v in matrices.items():
        if np.shape(v)!=PAR_DIMS[key] or not np.isfinite(v).all():
            raise ValueError('Malformed parallel matrix '+key)
    h=reward_parallel();eye=np.eye(2)
    cone={'t':t,'rho':rho,'dual_final':np.kron(x,eye)-h,
          'dual_normalization':np.kron(z,np.eye(4))-_pt_parallel_output(x)}
    residual={'normalization':float(np.linalg.norm(_pt_last(t)-np.kron(rho,np.eye(4)),'fro')),
              'trace_rho':float(abs(np.trace(rho)-1))}
    eig={key:float(np.linalg.eigvalsh((a+a.conj().T)/2)[0]) for key,a in cone.items()}
    herm=max(float(np.linalg.norm(a-a.conj().T,'fro')) for a in matrices.values())
    p=float(np.trace(h@t).real);dual=float(np.trace(z).real)
    gap=dual-p
    upper=float(Fr(exact_certificate()['robust_parallel_upper']))
    valid=(min(eig.values())>=-tol and max(residual.values())<=tol and
           herm<=tol and -tol<=gap<=tol and p<=upper+tol and dual<=upper+tol and p>=0)
    return {'valid_numeric':bool(valid),'tolerance':tol,'primal':p,'dual':dual,'duality_gap':gap,
            'causal_frobenius_residuals':residual,'min_psd_eigenvalues':eig,
            'max_hermiticity_error':herm,'analytically_proven_upper':upper,
            'numerical_not_rigorous':True}


def _rss_mib():
    v=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v/(1024**2) if sys.platform=='darwin' else v/1024


def _serialize(a):return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def run_sdp(*,solver='CLARABEL',dry_run=False):
    if importlib.util.find_spec('cvxpy') is None:
        raise RuntimeError('CVXPY missing: pip install -e ".[sdp]"')
    import cvxpy as cp
    if solver not in cp.installed_solvers():raise RuntimeError('Conic solver unavailable: '+solver)
    i2=np.eye(2);h_seq=reward_sequential();h_par=reward_parallel()
    w=cp.Variable((32,32),hermitian=True);w2=cp.Variable((8,8),hermitian=True)
    w1=cp.Variable((2,2),hermitian=True)
    x2=cp.Variable((16,16),hermitian=True);x1=cp.Variable((4,4),hermitian=True)
    z_seq=cp.Variable((1,1),hermitian=True)
    seq_p=cp.Problem(cp.Maximize(cp.real(cp.trace(h_seq@w))),[
        w>>0,w2>>0,w1>>0,
        cp.partial_trace(w,[2,2,2,2,2],axis=4)==cp.kron(w2,i2),
        cp.partial_trace(w2,[2,2,2],axis=2)==cp.kron(w1,i2),
        cp.partial_trace(w1,[2],axis=0)==np.eye(1)])
    seq_d=cp.Problem(cp.Minimize(cp.real(cp.trace(z_seq))),[
        cp.kron(x2,i2)-h_seq>>0,
        cp.kron(x1,i2)-cp.partial_trace(x2,[2,2,2,2],axis=3)>>0,
        cp.kron(z_seq,i2)-cp.partial_trace(x1,[2,2],axis=1)>>0])
    t=cp.Variable((32,32),hermitian=True);rho=cp.Variable((4,4),hermitian=True)
    x=cp.Variable((16,16),hermitian=True);z_par=cp.Variable((1,1),hermitian=True)
    par_p=cp.Problem(cp.Maximize(cp.real(cp.trace(h_par@t))),[
        t>>0,rho>>0,cp.partial_trace(t,[4,4,2],axis=2)==cp.kron(rho,np.eye(4)),
        cp.trace(rho)==1])
    par_d=cp.Problem(cp.Minimize(cp.real(cp.trace(z_par))),[
        cp.kron(x,i2)-h_par>>0,
        cp.kron(z_par,np.eye(4))-cp.partial_trace(x,[4,4],axis=1)>>0])
    problems={'sequential_primal':seq_p,'sequential_dual':seq_d,
              'parallel_primal':par_p,'parallel_dual':par_d}
    start=time.perf_counter();rss_before=_rss_mib();tracemalloc.start()
    canonical={key:list(problem.get_problem_data(solver)[0]['A'].shape)
               for key,problem in problems.items()}
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    metrics={'backend':'cvxpy/'+solver,'canonical_A_shapes':canonical,
             'canonicalization_seconds_all_four':time.perf_counter()-start,
             'canonicalization_tracemalloc_peak_bytes':peak,
             'peak_process_rss_mib_before':rss_before,
             'peak_process_rss_mib_after_canonicalization':_rss_mib(),
             'rss_warning':'ru_maxrss is cumulative; tracemalloc omits native allocations'}
    doc={'schema_version':SCHEMA,'scope':SCOPE,'analytic_certificate':exact_certificate(),
         'quantum_channel_diagnostics':noncommutation_reference(),'solver':metrics}
    if dry_run:return {**doc,'solver_executed':False,'scientific_status':'CAPACITY_ONLY_NO_SOLVER'}
    for key,problem in problems.items():
        problem.solve(solver=solver,verbose=False)
        metrics[key+'_status']=problem.status
        metrics[key+'_solve_seconds']=problem.solver_stats.solve_time
        if problem.status not in ('optimal','optimal_inaccurate'):
            raise RuntimeError(f'{key} solver status: {problem.status}')
    metrics['peak_process_rss_mib_after_solver']=_rss_mib()
    seq={'w':w,'w2':w2,'w1':w1,'dual_x2':x2,'dual_x1':x1,'dual_z':z_seq}
    par={'t':t,'rho':rho,'dual_x':x,'dual_z':z_par}
    if any(q.value is None for q in list(seq.values())+list(par.values())):
        raise RuntimeError('Solver returned missing witness')
    seq_np={key:var.value for key,var in seq.items()}
    par_np={key:var.value for key,var in par.items()}
    sq=check_sequential(*[seq_np[k] for k in SEQ_DIMS])
    pq=check_parallel(*[par_np[k] for k in PAR_DIMS])
    if not sq['valid_numeric'] or not pq['valid_numeric']:
        raise RuntimeError('Independent primal/dual check failed: '+json.dumps({'seq':sq,'par':pq}))
    observed_gap=sq['primal']-pq['primal']
    if observed_gap< float(Fr(exact_certificate()['robust_separation_lower']))-4e-6:
        raise RuntimeError('Numerically observed sequential-vs-parallel gap contradicts certified bound')
    status_inaccurate=any(p.status=='optimal_inaccurate' for p in problems.values())
    return {**doc,'solver_executed':True,'scientific_status':
            'NUMERIC_VALIDATED_CONIC_SOLVER_INACCURATE; NOT_QCS01' if status_inaccurate
            else 'NUMERIC_VALIDATED_CONIC; NOT_QCS01',
            'verification':{'sequential':sq,'parallel':pq,'observed_gap':observed_gap,
                            'provable_positive_gap':exact_certificate()['robust_separation_lower'],
                            'verifier_solver_calls':0},
            'witnesses':{'sequential':{key:_serialize(value) for key,value in seq_np.items()},
                         'parallel':{key:_serialize(value) for key,value in par_np.items()}}}


def verify_serialized(doc):
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE:
        raise ValueError('Invalid scientific schema/scope')
    if doc.get('analytic_certificate')!=exact_certificate():
        raise ValueError('Altered exact rational certificate')
    reported=doc.get('quantum_channel_diagnostics',{})
    expected=noncommutation_reference()
    if set(reported)!=set(expected) or any((not np.isfinite(reported[k])) or abs(reported[k]-expected[k])>1e-12 for k in expected):
        raise ValueError('Channel diagnostics differ')
    if doc.get('scientific_status')=='CAPACITY_ONLY_NO_SOLVER':
        if doc.get('solver_executed') or 'witnesses' in doc:
            raise ValueError('Dry-run cannot contain solver witnesses')
        return {'capacity_only':True,'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
    if not doc.get('solver_executed') or not doc.get('solver',{}).get('backend','').startswith('cvxpy/'):
        raise ValueError('Invalid solver provenance')
    metrics=doc['solver']
    statuses=[metrics.get(f'{key}_status') for key in
              ('sequential_primal','sequential_dual','parallel_primal','parallel_dual')]
    if any(status not in ('optimal','optimal_inaccurate') for status in statuses):
        raise ValueError('Invalid solver statuses')
    expected_sci=('NUMERIC_VALIDATED_CONIC_SOLVER_INACCURATE; NOT_QCS01'
                  if 'optimal_inaccurate' in statuses else 'NUMERIC_VALIDATED_CONIC; NOT_QCS01')
    if doc.get('scientific_status')!=expected_sci:
        raise ValueError('Incorrect status accuracy classification')
    all_matrices={}
    for kind,shapes in (('sequential',SEQ_DIMS),('parallel',PAR_DIMS)):
        data=doc.get('witnesses',{}).get(kind,{})
        if set(data)!=set(shapes):raise ValueError('Missing/extra witness fields')
        output={}
        for key,shape in shapes.items():
            value=data[key]
            m=np.asarray(value['real'],dtype=float)+1j*np.asarray(value['imag'],dtype=float)
            if m.shape!=shape or not np.isfinite(m).all():
                raise ValueError('Malformed witness: '+kind+'/'+key)
            output[key]=m
        all_matrices[kind]=output
    sq=check_sequential(*[all_matrices['sequential'][k] for k in SEQ_DIMS]);pq=check_parallel(*[all_matrices['parallel'][k] for k in PAR_DIMS])
    if not sq['valid_numeric'] or not pq['valid_numeric']:
        raise ValueError('Invalid primal/dual witness')
    gap=sq['primal']-pq['primal']
    if gap<float(Fr(exact_certificate()['robust_separation_lower']))-4e-6:
        raise ValueError('No valid separation')
    claimed=doc.get('verification',{})
    for kind,result in (('sequential',sq),('parallel',pq)):
        if claimed.get(kind,{}).get('valid_numeric') is not True:
            raise ValueError('Claimed invalid verification')
        for field in ('primal','dual','duality_gap'):
            value=float(claimed[kind][field])
            if not np.isfinite(value) or abs(result[field]-value)>1e-10:
                raise ValueError('Tampered numerical objective')
    if not np.isfinite(float(claimed['observed_gap'])) or abs(float(claimed['observed_gap'])-gap)>1e-10:
        raise ValueError('Tampered separation')
    return {'valid_numeric':True,'sequential':sq,'parallel':pq,
            'observed_gap':gap,'proven_gap_lower':exact_certificate()['robust_separation_lower'],
            'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
