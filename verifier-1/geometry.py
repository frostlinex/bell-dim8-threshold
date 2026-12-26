"""Construct the incidence data directly from the ray prescriptions, in Z[omega]."""
from fractions import Fraction as Q
from itertools import combinations, product

# (x,y) represents x + y*omega, with omega**2 = -1 - omega.
def add(a,b):
    return a[0]+b[0], a[1]+b[1]

def mul(a,b):
    x,y = a
    u,v = b
    return x*u-y*v, x*v+y*u-y*v

def conj(a):
    return a[0]-a[1], -a[1]

def norm(a):
    x,y = a
    return x*x-x*y+y*y

def dot(v,w):
    z = (0,0)
    for a,b in zip(v,w,strict=True):
        z = add(z,mul(conj(a),b))
    return z

def rays():
    for i in range(4):
        yield tuple((int(i==j),0) for j in range(4))
    phases = [(1,0),(0,1),(-1,-1)]
    for row in ((0,1,1,1),(1,0,1,-1),(1,-1,0,1),(1,1,-1,0)):
        for a,b in product(range(3),repeat=2):
            powers = iter([0,a,b])
            yield tuple(mul((e,0),phases[next(powers)]) if e else (0,0) for e in row)

R = list(rays())
N = range(len(R))
D = [dot(v,v)[0] for v in R]
G = [[Q(norm(dot(v,w)),D[i]*D[j]) for j,w in enumerate(R)] for i,v in enumerate(R)]
assert len(R)==40 and D==[1]*4+[3]*36
for i in N:
    assert [j for j in N if G[i][j]==1]==[i]
    assert G[i].count(0)==12 and G[i].count(Q(1,3))==27
B = [t for t in combinations(N,4) if all(not G[i][j] for i,j in combinations(t,2))]
T = range(len(B))
assert len(B)==40
assert all(sum(i in t for t in B)==4 for i in N)
assert all(sum(i in t and j in t for t in B)==int(not G[i][j]) for i,j in combinations(N,2))
dis = [[set(a).isdisjoint(b) for b in B] for a in B]
assert all(sum(row)==27 for row in dis)
bits = lambda t: sum(1<<i for i in t)
masks = [bits(t) for t in B]
allow = [bits(j for j in N if G[i][j]) for i in N]
full = bits(N)

def members(x):
    while x:
        lsb = x & -x
        yield lsb.bit_length()-1
        x -= lsb

def common(x):
    c = full
    for i in members(x):
        c &= allow[i]
    return c

def all_closed():
    # All common nonorthogonal neighborhoods by induction on input prefix.
    collection = {full}
    for a in allow:
        collection |= {c&a for c in collection}
    return collection

def key(v):
    # Ratio to the first nonzero coordinate, using exact rationals.
    p = next(a for a in v if norm(a))
    return tuple(Q(b,norm(p)) for x in v for b in mul(x,conj(p)))

def action():
    # Use some order-three unitary reflections and complex conjugation.
    lookup = {key(r): i for i,r in enumerate(R)}
    for i in [0,1,2,3,4,13]:
        a = R[i]
        def reflect(v):
            factor = mul((-1,1),dot(a,v))
            return tuple(add(mul((D[i],0),x),mul(factor,y)) for x,y in zip(v,a,strict=True))
        yield tuple(lookup[key(reflect(r))] for r in R)
    yield tuple(lookup[key(tuple(map(conj,r)))] for r in R)

perms = list(action())
base_perms = []
for p in perms:
    assert sorted(p)==list(N)
    assert all(G[p[i]][p[j]]==G[i][j] for i,j in product(N,repeat=2))
    pb = [B.index(tuple(sorted(p[i] for i in t))) for t in B]
    assert sorted(pb)==list(T)
    base_perms.append(pb)

def orbits(universe, arrows):
    todo = set(universe)
    for seed in sorted(todo):
        if seed not in todo: continue
        todo.remove(seed)
        queue = [seed]
        for a in queue:
            for g in arrows:
                b = g(a)
                if b in todo:
                    todo.remove(b)
                    queue.append(b)
        yield queue

def covers():
    sets = all_closed()
    assert all(common(u) in sets and common(common(u))==u for u in sets)
    images = [[1<<j for j in p] for p in perms]
    for orbit in orbits(sets, [lambda u, p=p: sum(p[i] for i in members(u)) for p in images]):
        u = orbit[0]
        yield u, common(u), len(orbit)
