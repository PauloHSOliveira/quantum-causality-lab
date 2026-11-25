"""Exhaustive combinatorial audit; not a proof of quantum instrument semantics."""
import argparse
from collections import Counter
from itertools import permutations,product
from hashlib import sha256
import json
from pathlib import Path

LABELS=("A1","A2","B1","B2")


def require(ok,msg):
    if not ok:raise ValueError(msg)


def typ(s):return "".join(x[0] for x in s)


def lift(h):
    require(set(h)<=set("AB") and h.count("A")<=2 and h.count("B")<=2,"Invalid type")
    counts=Counter()
    out=[]
    for c in h:
        counts[c]+=1;out.append(c+str(counts[c]))
    return tuple(out)


def audit():
    labelled=[set(permutations(LABELS,k)) for k in range(5)]
    types=[{"".join(p) for p in product("AB",repeat=k)
            if p.count("A")<=2 and p.count("B")<=2} for k in range(5)]
    require(list(map(len,labelled))==[1,4,12,24,24],"Labelled inventory")
    require(list(map(len,types))==[1,2,4,6,6],"Type inventory")
    fibers={h:{s for s in labelled[len(h)] if typ(s)==h}
            for level in types for h in level}
    edges=0;canonical=0;zero=0;rows=[]
    for k in range(5):
        require({typ(s) for s in labelled[k]}==types[k],"Quotient not surjective")
        for h in sorted(types[k]):
            f=fibers[h];c=lift(h)
            require(c in f and typ(c)==h,"Canonical lift")
            require(len(f)==(1 if not h.count("A") else 2)*(1 if not h.count("B") else 2),"Fiber multiplicity")
            g=sorted(x for x in types[k+1] if x[:-1]==h) if k<4 else []
            for child in g:
                pre=[s+(l,) for s in f for l in LABELS if l not in s and typ(s+(l,))==child]
                require(len(pre)==len(set(pre)) and set(pre)==fibers[child],"Child fiber identity")
                edges+=len(pre)
            for s in sorted(f):
                cc=[s+(l,) for l in LABELS if l not in s]
                live=[x for x in cc if x==lift(typ(x))]
                if s==c:
                    require(set(live)=={lift(x) for x in g},"Canonical children mismatch")
                    canonical+=len(live)
                else:
                    require(not live,"Noncanonical prefix has live child")
                zero+=len(cc)-len(live)
            rows.append({"history":h,"labelled_fiber_size":len(f),"canonical":list(c),"children":g})
    require((edges,canonical,zero)==(64,18,46),"Edge inventory")
    return {"schema":"QCL-S806A-TYPE-QUOTIENT-1","status":"S806A_TOPOLOGY_AUDIT_PASS",
            "labelled_nodes":65,"type_nodes":19,"labelled_edges":edges,
            "canonical_edges":canonical,"zero_edges":zero,"terminal_trace":4*2**4,
            "rows":rows,"source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "quantum_reduction_formally_verified":False,"optimizer_calls":0,
            "independent_external_review":False,"novelty_established":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();result=audit()
    with a.output.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
    print(json.dumps(result,indent=2))
