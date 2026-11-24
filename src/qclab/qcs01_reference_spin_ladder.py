"""Alternative real Schur columns by highest weight and total lowering.

No imports from the production path enumeration, CG coefficients or
pseudoreality conversion. All operations are Arb enclosures at the
caller's current precision. A column is a sparse map of basis indices.
"""
from flint import arb


def path_inventory(n):
    if type(n) is not int or not 1<=n<=10:
        raise ValueError("Expected 1..10 spins")
    level=[(1,)]
    for _ in range(n-1):
        level=[p+(j,) for p in level for j in range(max(0,p[-1]-1),p[-1]+2)
               if (j-p[-1])%2==1]
    return {j:tuple(sorted(p for p in level if p[-1]==j))
            for j in sorted({p[-1] for p in level})}


def lower(column,n):
    """J_- = sum_r |1><0|_r, in computational-basis coordinates."""
    out={}
    for row,value in column.items():
        for k in range(n):
            bit=1<<k
            if row&bit==0:
                dest=row|bit
                out[dest]=out.get(dest,arb(0))+value
    return out


def ladder_columns(n):
    """Return {(path, twice_m): sparse column} at current precision.

    For the low-spin branch, annihilation by J_+ fixes the relative
    coefficient of |parent-high, down> and J_-|parent-high, up>.
    The negative parent-high/down coefficient fixes the archived phase.
    The parent-lowered/up coefficient is positive.
    All other weights are obtained by normalized total lowering.
    """
    inventory=path_inventory(n)
    highest={(1,):{0:arb(1)}}
    for k in range(2,n+1):
        next_high={}
        for p,v in highest.items():
            old=p[-1]
            next_high[p+(old+1,)]={2*i:x for i,x in v.items()}
            if old:
                c=(arb(old)/(old+1)).sqrt()
                w={2*i+1:-c*x for i,x in v.items()}
                for i,x in lower(v,k-1).items():
                    w[2*i]=c*x/old
                next_high[p+(old-1,)]=w
        highest=next_high
    result={}
    for j,pp in inventory.items():
        for p in pp:
            v=highest[p]
            for m in range(j,-j-1,-2):
                result[p,m]=v
                if m>-j:
                    norm=arb(((j+m)//2)*((j-m)//2+1)).sqrt()
                    v={i:x/norm for i,x in lower(v,n).items()}
    return result


def physical_column_reference(column,n):
    """Apply epsilon-dagger on even chronological axes explicitly."""
    out={}
    for row,value in column.items():
        bits=[(row>>(n-1-k))&1 for k in range(n)]
        v=value
        for k in range(0,n,2):
            if bits[k]:v=-v
            bits[k]=1-bits[k]
        dest=0
        for bit in bits:dest=2*dest+bit
        out[dest]=v
    return out
