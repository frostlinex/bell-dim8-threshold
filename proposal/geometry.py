"""The Witting rays. All arithmetic uses integers, counts or rational numbers."""
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from operator import and_
from pathlib import Path

if not __debug__:
    raise RuntimeError('Run with Python assertions enabled.')
root = Path(__file__).resolve().parent

# Represent each nonzero entry by sign and exponent of a primitive cube root.
def rays():
    ans=[]
    for k in range(4):
        ans.append([(int(i==k),0) for i in range(4)])
    for row in [(0,1,1,1),(1,0,1,-1),(1,-1,0,1),(1,1,-1,0)]:
        for a,b in product(range(3),repeat=2):
            phases=iter((0,a,b))
            ans.append([(v,next(phases) if v else 0) for v in row])
    return ans

def inner2(x,y):
    # Sum A + B omega + C omega^2. Multiply by its conjugate and normalize.
    w=[0]*3
    for (u,e),(v,f) in zip(x,y):
        w[(f-e)%3] += u*v
    A,B,C=w
    numerator=A*A+B*B+C*C-A*B-A*C-B*C
    return Q(numerator,sum(u*u for u,e in x)*sum(v*v for v,f in y))

R=rays()
G=[[inner2(x,y) for y in R] for x in R]
assert len(G)==40 and all(G[i][i]==1 and Counter(g)=={1:1,0:12,Q(1,3):27} for i,g in enumerate(G))
B=[block for block in combinations(range(40),4) if all(not G[i][j] for i,j in combinations(block,2))]
assert len(B)==40
E=[(a,i) for a,b in enumerate(B) for i in b]
assert len(E)==160
H=[[len(set(x)&set(y)) for y in B] for x in B]
assert all(Counter(r)=={0:27,1:12,4:1} for r in H)

def kind(x,y):
    """0 same context and mark, 1 same mark elsewhere, 2 & 3 distinct
    nonorthogonal in meeting or disjoint contexts, 4 orthogonal."""
    a,i=x
    b,j=y
    if not G[i][j]:return 4
    if i==j:return int(a!=b)
    return 2+int(H[a][b]==0)

def generators():
    out=[]
    for line in (root/'generators.txt').read_text().splitlines():
        g=tuple(map(int,line.split()))
        assert sorted(g)==list(range(40))
        assert all(G[i][j]==G[g[i]][g[j]] for i,j in product(range(40),repeat=2))
        t=tuple(B.index(tuple(sorted(g[i] for i in block))) for block in B)
        assert sorted(t)==list(range(40))
        out.append((g,t))
    return out

generating_set=generators()

def symmetry_check():
    """Only transitivity in the four nonorthogonal types is needed."""
    acts=[{(a,i):(t[a],g[i]) for a,i in E} for g,t in generating_set]
    def reach(seed,pair):
        seen={seed}
        queue=[seed]
        while queue:
            v=queue.pop()
            for p in acts:
                w=(p[v[0]],p[v[1]]) if pair else p[v]
                if w not in seen:
                    seen.add(w)
                    queue.append(w)
        return seen
    assert reach(E[0],False)==set(E)
    counts=[]
    for k in range(4):
        goal={(x,y) for x,y in product(E,repeat=2) if kind(x,y)==k}
        assert reach(min(goal),True)==goal
        counts.append(len(goal))
    assert counts==[160,480,4320,12960]
    print('Ordered event-pair orbit sizes',counts)
    return counts

ALL=(1<<40)-1
masks=[sum(1<<j for j,p in enumerate(g) if p) for g in G]
blocks=[sum(1<<i for i in b) for b in B]

def bits(x):
    while x:
        y=x&-x
        yield y.bit_length()-1
        x-=y

def common(s):
    return reduce(and_,(masks[j] for j in bits(s)),ALL)

def representatives():
    # Every C(S) is the intersection of some subset of the 40 masks. Build
    # these by taking one additional mask at a time, including the empty subset.
    candidates={ALL}
    for v in masks:
        candidates |= {x&v for x in candidates}
    total=len(candidates)
    assert total==858300
    print('Distinct intersections',total,flush=True)
    # Tabulate the action of a permutation on nonzero bits of each byte.
    tables=[[[sum(1<<g[i+8*j] for i in bits(k)) for k in range(256)] for j in range(5)]
              for g,t in generating_set]
    orbits=[]
    sizes=[]
    while candidates:
        # V=C(S). For U=C(V), U contains S and C(U)=V.
        v=candidates.pop()
        u=common(v)
        queue=[v]
        rep=v
        size=1
        while queue:
            y=queue.pop()
            rep=min(rep,y)
            for a,b,c,d,e in tables:
                z=a[y&255]|b[y>>8&255]|c[y>>16&255]|d[y>>24&255]|e[y>>32]
                if z in candidates:
                    candidates.remove(z)
                    queue.append(z)
                    size+=1
        orbits.append((common(rep),rep))
        sizes.append(size)
    assert sum(sizes)==total and len(orbits)==89
    assert all(common(u)==v for u,v in orbits)
    print('Checked representatives',len(orbits),'orbit sizes',dict(sorted(Counter(sizes).items())))
    return sorted(orbits)
