"""Exact finite checks, Python 3 standard library."""
from itertools import product, combinations, accumulate
from math import comb
from bisect import bisect_left
if not __debug__: raise RuntimeError("Enable assertions.")

def interpolate(q, values):
    diag = list(values[:q])
    cross = [z-diag[i]-diag[j] for z,(i,j) in
             zip(values[q:], combinations(range(q),2))]
    return diag + cross

def terms(x):
    return [v*v for v in x]+[a*b for a,b in combinations(x,2)]

count = 0
for q in range(1,13):
    B = comb(q+1,2)
    unit = [[int(i==j) for j in range(q)] for i in range(q)]
    nodes = unit+[[a+b for a,b in zip(v,w)] for v,w in combinations(unit,2)]
    assert len(nodes)==B
    V = list(map(terms,nodes))
    for j,column in enumerate(zip(*V)):
        assert interpolate(q,column)==[int(i==j) for i in range(B)]
        count+=1
    powers = [3**i for i in range(q)]
    exps = [2*e for e in powers]+[a+b for a,b in combinations(powers,2)]
    D = 2*3**(q-1)+1
    assert len(set(exps))==B and min(exps)>0 and max(exps)<D
    if q<=4:
        bad=0
        for vals in product((-1,0,1),repeat=B):
            if not any(vals): continue
            coeff = interpolate(q,vals)
            poly = [0]*D
            for c,e in zip(coeff,exps): poly[e]+=c
            assert any(poly[1:])
            bad+=1
        print("q =",q,"nonzero labelings rejected by final probe:",bad)
print("q = 1..12, inverse interpolation columns:",count)
print("All 12 exponent patterns distinct within their own degree bound.")

N=6
past=[tuple(accumulate(bits)) for bits in product((1,2),repeat=N)]
paths=0
largest=0
for future in product((1,2),repeat=2*N):
    elapsed=list(accumulate(future))
    for targets in past:
        js=[bisect_left(elapsed,t) for t in targets]
        assert js[-1]<2*N
        for j in set(js):
            assert js.count(j)<=future[j]
            largest=max(largest,js.count(j))
        paths+=1
assert largest==2
print("Clock path pairs:",paths,"max hits at one step:",largest)
print("PASS. These are finite identities, not tests of weak convergence.")
