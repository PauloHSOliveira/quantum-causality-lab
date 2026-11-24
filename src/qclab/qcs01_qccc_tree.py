"""S6.1: chronological type-history topology and exact size accounting.

No process feasibility, solver or interval certificate. Histories are
only a combinatorial index; their equivalence to repeated labelled
calls is argued in the accompanying mathematical design.
"""
from math import comb


def histories(a=2,b=2):
    if type(a) is not int or type(b) is not int or not (0<=a<=2 and 0<=b<=2) or a+b==0:
        raise ValueError("Expected nonzero budget with 0..2 calls per channel")
    levels=[("",)]
    for _ in range(a+b):
        levels.append(tuple(p+c for p in levels[-1] for c,cap in (("A",a),("B",b))
                            if p.count(c)<cap))
    return tuple(levels)


def children(p,levels):
    if not isinstance(p,str) or len(p)>=len(levels) or p not in levels[len(p)]:
        raise ValueError("Invalid history")
    if len(p)==len(levels)-1:
        return ()
    return tuple(q for q in levels[len(p)+1] if q.startswith(p))


def block_dims(n,controls):
    """Multiplicity from binomial difference for n spin-1/2 factors."""
    if type(n) is not int or not 1<=n<=10 or controls not in (1,2):
        raise ValueError("Invalid Schur layout")
    return {j:(2**controls)*(comb(n,k)-(comb(n,k-1) if k else 0))
            for j in range(n%2,n+1,2) for k in ((n-j)//2,)}


def inventory(a=2,b=2):
    levels=histories(a,b)
    n=a+b
    terminal=block_dims(2*n+2,2)
    # Prefix R_h ends at the input of the final call of h.
    prefixes={k:block_dims(2*k,1) for k in range(1,n+1)}
    # Root plus one flow equation for every nonempty history.
    residuals={k:block_dims(2*k+1,1) for k in range(n+1)}
    size=lambda dims:sum(d*d for d in dims.values())
    leaf_count=len(levels[-1])
    return {"budget":[a,b],"histories_by_depth":[list(v) for v in levels],
            "history_counts":[len(v) for v in levels],
            "terminal_count":leaf_count,"prefix_count":sum(map(len,levels[1:])),
            "residual_family_count":sum(map(len,levels)),
            "terminal_sector_dimensions":terminal,
            "prefix_sector_dimensions":prefixes,"residual_sector_dimensions":residuals,
            "leaf_only_real_hermitian_coordinates":leaf_count*size(terminal),
            "explicit_prefix_real_hermitian_coordinates":sum(len(levels[k])*size(prefixes[k]) for k in prefixes),
            "raw_residual_real_coordinates":sum(len(levels[k])*size(residuals[k]) for k in residuals),
            "global_physical_trace":4*2**n,"qcs01_status":"UNKNOWN"}
