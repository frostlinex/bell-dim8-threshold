"""Run in this directory after compiling local.cpp to ./local."""
import subprocess, sys
from geometry import *

C = 33588
assert 27*1244 == 9*3732 == C

def coeff(i,r,j,s):
    assert G[r][s]
    if r==s:
        return -369
    return 3732 if dis[i][j] else -3528

def reduce_case(u,v):
    A = {i:[r for r in B[i] if u&(1<<r)] for i in T if masks[i]&u}
    H = {j:[s for s in B[j] if v&(1<<s)] for j in T if masks[j]&v}
    a = [-C + 1244*sum(dis[i][j] for j in H) for i in A]
    b = [-C] * len(H)
    W = []
    for i in A:
        row = []
        for j in H:
            c, = {coeff(i,r,j,s) for r in A[i] for s in H[j]}
            row.append(c)
        W.append(row)
    if len(a)>len(b):
        a,b,W = b,a,[list(col) for col in zip(*W,strict=True)]
    assert all(-C<=c<=0 for c in a+b)
    assert len(W)==len(a) and all(len(row)==len(b) for row in W)
    return a,b,W

def brute(a,b,W):
    # No Gray code: scan ordinary binary strings, recompute all gains.
    best=-10**9
    ties=0
    for mask in range(1<<len(a)):
        I = list(members(mask))
        score=sum(a[i] for i in I)+sum(max(0,y+sum(W[i][j] for i in I)) for j,y in enumerate(b))
        if score>best:
            best,ties=score,1
        elif score==best:
            ties+=1
    return best,ties

def run(cases):
    data = [str(len(cases))]
    for a,b,W in cases:
        for row in [[len(a),len(b)],a,b,*W]:
            data.append(' '.join(map(str,row)))
    result = subprocess.run([sys.argv[1] if len(sys.argv)>1 else './local'],input='\n'.join(data)+'\n',text=True,capture_output=True,check=True)
    records = [tuple(map(int,line.split())) for line in result.stdout.splitlines()]
    assert len(records)==len(cases)
    return records

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    # Negative controls include signed matrices with positive optima.
    from random import Random
    rng=Random(2001)
    def rand(k):
        return [rng.randrange(-5000,5001) for _ in range(k)]
    controls = [(rand(m),rand(n),[rand(n) for _ in range(m)]) for m in range(10) for n in range(m,41,7)]
    for case,(i,best,mask,ties,runner,limit) in zip(controls,run(controls),strict=True):
        assert (best,ties)==brute(*case)
    print('Signed test matrices matched independent brute force',len(controls))
    # Seed 3 restricted to its marked contexts gives the complete 9-by-2
    # disjoint block. Raising its PP coupling by one gives an optimum of +18.
    perturbations=[([-C]*2,[0]*9,[[c]*9 for _ in range(2)]) for c in (3732,3733)]
    assert [row[1] for row in run(perturbations)]==[0,18]
    print('Restricted seed 3 before and after disjoint PP change',0,18)
    reps=list(covers())
    cases=[reduce_case(u,v) for u,v,k in reps]
    assert sum(k for u,v,k in reps)==858300 and len(reps)==89
    print('Covered closed ordered pairs',sum(k for u,v,k in reps),'orbits',len(reps))
    print('Total complete row subsets',sum(1<<len(a) for a,b,W in cases),flush=True)
    print('case U_mask V_mask orbit_size rows cols max row_subsets_attaining_max next_lower_best_response')
    for h,((u,v,k),(a,b,W),(i,best,mask,ties,runner,limit)) in enumerate(zip(reps,cases,run(cases),strict=True)):
        assert i==h and limit==1<<len(a)
        if len(a)<=10:
            assert (best,ties)==brute(a,b,W)
        print(i,hex(u),hex(v),k,len(a),len(b),best,ties,runner if runner>-10**8 else '-')
        assert best==0, (i,u,v,best,mask)
    print('Every orbit has exact maximum zero')
