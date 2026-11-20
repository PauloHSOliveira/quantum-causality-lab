"""Sparse SU2 FO causal expressions and isolated small Clarabel calibration.

Full four-slot causal linear maps A/A* exist independently in
qcs01_su2_fo4_causal. Here each elementary map is represented by a sparse
COO/CSR operator on Schur-coordinate block entries, so CVXPY can build
small 1/2-slot benchmarks without dense full-W embeddings. FOUR-SLOT
canonicalization and solver are fail-closed until RAM has been measured.
"""
from __future__ import annotations
from functools import lru_cache
from pathlib import Path
import importlib.util
import resource
import sys
import time
import tracemalloc
import numpy as np
from scipy.sparse import coo_matrix
from .qcs01_su2_fo4_causal import (
    SCHEMA as CAUSAL_SCHEMA, paths,layout,_parent_groups,trace_last,
    append_identity,causal_rhs,causal_residuals,zero
)
from .qcs01_su2_reduced import (
    link_kernel,link_adjoint,link_forward,independent_control_bypass_unitary_choi,
    coherent_control_bypass_blocks
)
from .qcs01_su2_covariance import choi_of_kraus

SCHEMA='QCL-S4-13-SU2-FO4-SPARSE-CONIC-CALIBRATION-1'
SCOPE='SU2_FULL_FO4_CAUSAL_SPARSE_MAP_AND_FO1_FO2_CONIC_CALIBRATION; NOT_QCS01'
TOL=1e-5
IDENTITY_OPTIMUM=16.


def _rss_mib():
    v=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v/(1024**2) if sys.platform=='darwin' else v/1024


@lru_cache(maxsize=20)
def elementary_maps(n,controls,kind,trace_control=False):
    """Maps (output_j2,input_j2)->CSR for C-order vec of sector matrices."""
    if kind not in ('trace_last','append_identity'):
        raise ValueError('Unknown sparse causal operation')
    if kind=='append_identity' and trace_control:
        raise ValueError('Identity append cannot trace a control')
    if kind=='trace_last':
        if not 2<=n<=10:raise ValueError('trace requires n>=2')
        out_n=n-1;out_c=controls-int(trace_control)
        if trace_control and controls!=2:raise ValueError('Only last of two controls can be traced')
        groups=_parent_groups(n)
    else:
        if not 1<=n<=9:raise ValueError('append requires n<=9')
        out_n=n+1;out_c=controls
        groups=_parent_groups(n+1)
    if controls not in (1,2) or out_c<1:raise ValueError('Invalid controls')
    src_paths=paths(n);dst_paths=paths(out_n)
    data={}
    for child,group in groups.items():
        for parent,pairs in group.items():
            if kind=='trace_last':
                src_j=child;dst_j=parent
                src_m=len(src_paths[src_j]);dst_m=len(dst_paths[dst_j]);coef=(child+1)/(parent+1)
            else:
                src_j=parent;dst_j=child
                src_m=len(src_paths[src_j]);dst_m=len(dst_paths[dst_j]);coef=1.
            key=(dst_j,src_j)
            if key not in data:data[key]=([],[],[])
            rows,cols,vals=data[key]
            for cin in range(2**out_c):
                for cout in range(2**out_c):
                    for i,oi in pairs:
                        for k,ok in pairs:
                            if kind=='trace_last':
                                in_i,in_k=i,k;out_i,out_k=oi,ok
                            else:
                                in_i,in_k=oi,ok;out_i,out_k=i,k
                            row=(cin*dst_m+out_i)*(2**out_c*dst_m)+(cout*dst_m+out_k)
                            for trace_z in range(2 if trace_control else 1):
                                if trace_control:
                                    rsrc=(cin*2+trace_z)*src_m+in_i
                                    csrc=(cout*2+trace_z)*src_m+in_k
                                else:
                                    rsrc=cin*src_m+in_i
                                    csrc=cout*src_m+in_k
                                col=rsrc*(2**controls*src_m)+csrc
                                rows.append(row);cols.append(col);vals.append(coef)
    result={}
    for (outj,inj),(rows,cols,vals) in data.items():
        dout=2**out_c*len(dst_paths[outj]);din=2**controls*len(src_paths[inj])
        result[(outj,inj)]=coo_matrix((vals,(rows,cols)),shape=(dout*dout,din*din)).tocsr()
    return result


def numeric_sparse_apply(blocks,n,controls,kind,trace_control=False):
    mats=elementary_maps(n,controls,kind,trace_control)
    dst_n=n-1 if kind=='trace_last' else n+1
    dst_c=controls-int(trace_control) if kind=='trace_last' else controls
    dest=zero(dst_n,dst_c)
    for (outj,inj),T in mats.items():
        dest[outj]+=np.asarray(T@np.asarray(blocks[inj]).reshape(-1)).reshape(dest[outj].shape)
    return dest


def _cvx_apply(exprs,n,controls,kind,trace_control=False):
    import cvxpy as cp
    mats=elementary_maps(n,controls,kind,trace_control)
    dst_n=n-1 if kind=='trace_last' else n+1
    dst_c=controls-int(trace_control) if kind=='trace_last' else controls
    output={}
    for j,p in paths(dst_n).items():
        d=2**dst_c*len(p)
        terms=[]
        for (outj,inj),T in mats.items():
            if outj==j:
                terms.append(cp.reshape(T@cp.vec(exprs[inj],order='C'),(d,d),order='C'))
        output[j]=sum(terms) if terms else cp.Constant(np.zeros((d,d)))
    return output


def _cvx_add(a,b,coefficient=-1):return {j:a[j]+coefficient*b[j] for j in a}


def cvx_causal_map(term,n_slots):
    """Affinely assembled A_red from sparse ops; only called for 1/2 slots."""
    if n_slots not in (1,2):
        raise MemoryError('FO4 CVXPY integration is deliberately blocked pending solver memory measurements')
    total=2*n_slots+2
    tail=_cvx_apply(term,total,2,'trace_last',True)
    r={n_slots: {j:x/2 for j,x in _cvx_apply(tail,total-1,1,'trace_last').items()}}
    for k in range(n_slots,1,-1):
        one=_cvx_apply(r[k],2*k,1,'trace_last')
        r[k-1]={j:x/2 for j,x in _cvx_apply(one,2*k-1,1,'trace_last').items()}
    outputs=[_cvx_apply(r[1],2,1,'trace_last')]
    for k in range(2,n_slots+1):
        outputs.append(_cvx_add(_cvx_apply(r[k],2*k,1,'trace_last'),
                                _cvx_apply(r[k-1],2*k-2,1,'append_identity')))
    outputs.append(_cvx_add(tail,_cvx_apply(r[n_slots],2*n_slots,1,'append_identity')))
    return tuple(outputs)


def analytic_identity_calibration(n_slots):
    if n_slots not in (1,2,4):raise ValueError('Expected 1,2,4 slots')
    j=choi_of_kraus((np.eye(2),))
    J=independent_control_bypass_unitary_choi([np.eye(2)]*n_slots)
    k=link_kernel([j]*n_slots,n_slots=n_slots)
    H={2*spin:x for spin,x in link_adjoint(J,k,n_slots=n_slots).items()}
    witness={2*spin:x for spin,x in coherent_control_bypass_blocks(n_slots).items()}
    computed=float(sum(np.vdot(H[spin],x) for spin,x in witness.items()).real)
    if abs(computed-IDENTITY_OPTIMUM)>1e-9:
        raise AssertionError('Identity CT calibration must achieve analytic bound 16')
    return H,witness,computed


def sparse_inventory(n_slots=4):
    if n_slots not in (1,2,4):raise ValueError('Expected 1,2,4 slots')
    total=2*n_slots+2
    steps=[('final',total,2,'trace_last',True),
           ('final_o',total-1,1,'trace_last',False)]
    for k in range(n_slots,1,-1):
        steps.extend(((f'R{k}_a',2*k,1,'trace_last',False),
                      (f'R{k}_b',2*k-1,1,'trace_last',False)))
    for k in range(1,n_slots+1):
        steps.append((f'causal_left_{k}',2*k,1,'trace_last',False))
        steps.append((f'causal_right_{k}',2*k,1,'append_identity',False))
    unique={}
    for name,n,c,op,trace_control in steps:
        key=(n,c,op,trace_control)
        unique[key]=elementary_maps(n,c,op,trace_control)
    matrices=[T for mm in unique.values() for T in mm.values()]
    return {'schema':SCHEMA,'n_slots':n_slots,
            'terminal_real_hermitian_parameters':layout(total,2)['real_hermitian_variables'],
            'causal_coordinate_scalar_entries':sum(layout(s,1)['real_hermitian_variables'] for s in (1,)+tuple(2*k-1 for k in range(2,n_slots+2))),
            'cached_elementary_operators':len(unique),
            'csr_submatrices':len(matrices),
            'csr_nonzero_coefficients':sum(int(m.nnz) for m in matrices),
            'csr_storage_bytes':sum(int(m.data.nbytes+m.indices.nbytes+m.indptr.nbytes) for m in matrices),
            'solver_ram_measured':False,'four_slot_conic_canonicalized':False,
            'qcs01_status':'UNKNOWN'}


def run_calibration(*,n_slots=2,solver='CLARABEL',dry_run=False):
    if n_slots==4:
        if not dry_run:raise MemoryError('FO4 full conic solve blocked until independent four-slot RAM validation')
        return {'schema_version':SCHEMA,'scope':SCOPE,'status':'FO4_SPARSE_LINEAR_MAP_CAPACITY_ONLY_NO_SOLVER',
                'solver_executed':False,'canonicalization_executed':False,'sparse':sparse_inventory(4),
                'analytic_identity_bound':16.,'qcs01_status':'UNKNOWN'}
    if n_slots not in (1,2):raise ValueError('Supported solver n_slots=1 or2')
    if importlib.util.find_spec('cvxpy') is None:
        raise RuntimeError('CVXPY not installed in this environment; run conic benchmark on Mac')
    import cvxpy as cp
    if solver not in cp.installed_solvers():raise RuntimeError('Conic solver not installed: '+solver)
    H,witness,bound=analytic_identity_calibration(n_slots)
    variables={j:cp.Variable(x.shape,hermitian=True) for j,x in witness.items()}
    causal=cvx_causal_map(variables,n_slots)
    b=causal_rhs(n_slots=n_slots)
    constraints=[x>>0 for x in variables.values()]
    for stage,z in zip(causal,b):
        for j in stage:constraints.append(stage[j]==z[j])
    objective=cp.real(sum(cp.trace(H[j].conj().T@variables[j]) for j in variables))
    model=cp.Problem(cp.Maximize(objective),constraints)
    rss_before=_rss_mib();start=time.perf_counter();tracemalloc.start()
    data=model.get_problem_data(solver)[0]
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    metrics={'canonical_A_shape':list(data['A'].shape),
             'canonicalization_seconds':time.perf_counter()-start,
             'tracemalloc_canonicalization_peak_bytes':peak,
             'peak_process_rss_mib_before':rss_before,
             'peak_process_rss_mib_after_canonicalization':_rss_mib(),
             'process_rss_is_cumulative':True}
    base={'schema_version':SCHEMA,'scope':SCOPE,'model':'SYNTHETIC_FO_CT_IDENTITY_CHANNEL_CALIBRATION',
          'n_slots':n_slots,'solver':solver,'solver_metrics':metrics,
          'analytic_global_optimum':16.,'objective_upper_bound_argument':'For every CPTP CT output J, Tr(J)=4 and lambda_max(J_id)=4; hence Tr(J_id J)<=16.',
          'qcs01_status':'UNKNOWN','full_four_slot_sdp_solved':False}
    if dry_run:
        return {**base,'status':'CANONICALIZED_ONLY_NO_SOLVE','solver_executed':False}
    model.solve(solver=solver,verbose=False)
    metrics['solver_status']=model.status
    metrics['solve_seconds']=model.solver_stats.solve_time
    metrics['peak_process_rss_mib_after_solver']=_rss_mib()
    if model.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError('Unexpected Clarabel status: '+model.status)
    if any(x.value is None for x in variables.values()):raise RuntimeError('Missing covariant solution')
    X={j:np.asarray(x.value,complex) for j,x in variables.items()}
    errs=causal_residuals(X,n_slots=n_slots,tol=TOL)
    success=float(sum(np.vdot(H[j],X[j]) for j in H).real)
    if not errs['valid_numeric'] or not (16.-2e-4<=success<=16.+2e-4):
        raise RuntimeError('Invalid conic objective/casuality/PSD certificate')
    return {**base,'status':('NUMERIC_VALIDATED_CONIC_INACCURATE; NOT_QCS01' if model.status=='optimal_inaccurate'
                           else 'NUMERIC_VALIDATED_CONIC; NOT_QCS01'),
            'solver_executed':True,'verification':{'valid_numeric':True,'objective':success,
                'objective_abs_gap_to_proven_bound':abs(16.-success),
                'causal':errs,'verifier_solver_calls':0},
            'witness':{str(j):{'real':x.real.tolist(),'imag':x.imag.tolist()} for j,x in X.items()}}


def verify_result(report):
    if report.get('schema_version')!=SCHEMA or report.get('scope')!=SCOPE or report.get('qcs01_status')!='UNKNOWN':
        raise ValueError('Wrong schema/scope/conclusion')
    n=report.get('n_slots')
    if report.get('status')=='FO4_SPARSE_LINEAR_MAP_CAPACITY_ONLY_NO_SOLVER':
        if report.get('solver_executed') is not False or report.get('canonicalization_executed') is not False:
            raise ValueError('Misrepresented FO4 solver execution')
        expected=sparse_inventory(4)
        if report.get('sparse')!=expected:raise ValueError('Altered FO4 sparse inventory')
        return {'valid_symbolic_sparse_preflight':True,'solver_calls':0,'qcs01_status':'UNKNOWN'}
    if n not in (1,2):raise ValueError('Unknown conic benchmark slot count')
    if report.get('full_four_slot_sdp_solved') is not False or report.get('analytic_global_optimum')!=16.:
        raise ValueError('Fake QCS01 / optimum claim')
    if report.get('status')=='CANONICALIZED_ONLY_NO_SOLVE':
        if report.get('solver_executed') is not False or 'witness' in report:raise ValueError('Wrong no-solver status')
        return {'canonicalized_only':True,'solver_calls':0,'qcs01_status':'UNKNOWN'}
    if report.get('solver_executed') is not True:raise ValueError('No confirmed conic execution')
    status=report['solver_metrics'].get('solver_status')
    if status not in ('optimal','optimal_inaccurate') or report.get('status') != (('NUMERIC_VALIDATED_CONIC_INACCURATE; NOT_QCS01') if status=='optimal_inaccurate' else ('NUMERIC_VALIDATED_CONIC; NOT_QCS01')):
        raise ValueError('Conic status inconsistent')
    H,_,_=analytic_identity_calibration(n)
    try:
        x={int(k):np.asarray(v['real'],float)+1j*np.asarray(v['imag'],float) for k,v in report['witness'].items()}
        st=causal_residuals(x,n_slots=n,tol=TOL)
        value=float(sum(np.vdot(H[j],x[j]) for j in H).real)
    except (KeyError,TypeError,ValueError) as e:
        raise ValueError('Invalid serialized block witness') from e
    if not st['valid_numeric'] or abs(value-16.)>2e-4:raise ValueError('Invalid conic witness')
    rep=report.get('verification',{})
    if rep.get('valid_numeric') is not True or abs(rep.get('objective',float('nan'))-value)>1e-8:
        raise ValueError('Reported conic objective inconsistent')
    if abs(rep.get('objective_abs_gap_to_proven_bound',float('nan'))-abs(value-16.))>1e-8:
        raise ValueError('Reported optimum gap tampered')
    if abs(rep.get('causal',{}).get('max_causal_block_frobenius_residual',float('nan'))-st['max_causal_block_frobenius_residual'])>1e-8:
        raise ValueError('Reported causal residual tampered')
    return {'valid_numeric':True,'n_slots':n,'objective':value,'analytic_optimum':16.,
            'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
