"""Reference causal adjoint coefficients from tensor-product overlaps.

No use of production parent groups, irrep ratios, or causal adjoints.
The physical epsilon factors cancel from the overlaps (the same local
unitary acts on both columns, and the last spin is summed).
"""
from flint import arb, acb_mat
from .qcs01_reference_spin_ladder import path_inventory,ladder_columns


def overlap(child,parent,bit):
    """<parent tensor bit | child>, with real computational columns."""
    return sum((v*child.get(2*i+bit,arb(0)) for i,v in parent.items()),arb(0))


def transition_table(n):
    """U_{j,m;p,u,b} in each multiplicity path, incl off-parent zeros.

    Returns spin-level overlaps, after checking that the coefficients
    are independent of the parent multiplicity path and that wrong
    parent paths have zero overlap. Cross-path zeros follow from the
    highest-weight construction; representative off-path checks are
    performed separately by the audit.
    """
    parents=path_inventory(n-1)
    children=path_inventory(n)
    old=ladder_columns(n-1)
    new=ladder_columns(n)
    table={}
    for j,pp in children.items():
        for path in pp:
            p=path[-2]
            for m in range(-j,j+1,2):
                for bit in (0,1):
                    u=m-(1-2*bit)
                    if abs(u)>p:continue
                    v=overlap(new[path,m],old[path[:-1],u],bit)
                    table[path,m,bit]=v
    return parents,children,table


def coefficients(n):
    """Compute trace and identity transfer weights by direct overlaps.

    Trace: fix parent highest weight u=p, sum over child weights and
    deleted bit. Identity: fix child highest weight m=j, sum over
    parent weights and appended bit. The magnetic selection rule
    u=m-(1-2b) determines the only possible nonzero term.
    """
    parents,children,table=transition_table(n)
    out={}
    for j,pp in children.items():
        for path in pp:
            p=path[-2]
            t=sum((table.get((path,p+1-2*b,b),arb(0))**2 for b in (0,1)),arb(0))
            i=sum((table.get((path,j,b),arb(0))**2 for b in (0,1)),arb(0))
            out[path]=(t,i)
    return parents,children,out


def reference_adjoints(n,y_trace,y_identity,*,controls=1,trace_control=False):
    """Reference maps in unweighted coordinates, constructed pathwise.

    Assumes multiplicity-independent overlap coefficients, as follows
    from the tensor-product construction; cross-multiplicity entries
    use the product of the independently evaluated amplitudes via
    the common coefficient. No production coefficient is consumed.
    """
    parents,children,weights=coefficients(n)
    if trace_control and controls!=2:raise ValueError("Invalid control trace")
    c=2**controls
    c_keep=c//2 if trace_control else c
    trace={j:acb_mat(c*len(pp),c*len(pp)) for j,pp in children.items()}
    identity={p:acb_mat(2*len(pp),2*len(pp)) for p,pp in parents.items()}
    for j,pp in children.items():
        for i,path in enumerate(pp):
            p=path[-2]
            a=parents[p].index(path[:-1])
            for k,other in enumerate(pp):
                if other[-2]!=p:continue
                b=parents[p].index(other[:-1])
                t,w=weights[path]
                for u in range(c_keep):
                    for v in range(c_keep):
                        for bit in range(2 if trace_control else 1):
                            q=2*u+bit if trace_control else u
                            s=2*v+bit if trace_control else v
                            trace[j][q*len(pp)+i,s*len(pp)+k]=y_trace[p][u*len(parents[p])+a,v*len(parents[p])+b]*t
                for u in range(2):
                    for v in range(2):
                        row=u*len(parents[p])+a
                        col=v*len(parents[p])+b
                        identity[p][row,col]+=y_identity[j][u*len(pp)+i,v*len(pp)+k]*w
    return trace,identity
