"""Independent dimension-four enumeration of the necessary support conditions."""
from itertools import product, permutations, combinations
if not __debug__: raise RuntimeError("Enable assertions.")
edges = tuple(permutations(range(4), 2))
pairs = [sum(1<<j for j in c) for c in combinations(range(4),2)]

def spreads(word):
    rows = [1,2,4,8]
    for i,j in word:
        rows[i] |= rows[j]
    return all(r==15 for r in rows)

def reachable(word,initial):
    have = {initial}
    for i,j in word:
        have |= {b^(1<<i)^(1<<j) for b in have if b&(1<<j) and not b&(1<<i)}
    return have

def obstruction(word):
    for source in pairs:
        reach = reachable(word,source)
        for dest in pairs:
            if (source & dest) in (1,2,4,8) and dest not in reach:
                return source,dest
    return None

total=both=survive=0
for tail in product(edges,repeat=6):
    total+=1
    w=((0,1),)+tail
    if not spreads(w) or not spreads(w[::-1]): continue
    both+=1
    missing=obstruction(w)
    print("Candidate",w,"missing input-output masks",missing)
    if missing is None: survive+=1
print("Normalized words:",total,"pass both directions:",both,"pass two-token test:",survive)
assert (total,both,survive)==(12**6,8,0)
