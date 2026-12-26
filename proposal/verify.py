"""Stand-alone Witting Bell experiment audit. Python 3.10+, C++17. No LP solver."""
from geometry import *
from local_model import check_decomposition
import tempfile
import os
import shutil
import subprocess
from math import sqrt
from collections import defaultdict

PEN=33588
PP=(-369,-369,-3528,3732,-67176)
PF=(0,0,0,1244,-33588)
FF=-33588

def reduction():
    # F on both sides can only hurt one party's total F contribution.
    # After deleting that party's F marks, all nonzero terms contain an
    # opposite P mark. Bob can default rather than mark any orthogonal pair.
    for a in range(40):
        disjoint=sum(t==0 for t in H[a])
        assert FF+disjoint*max(PF)<=0
        assert PP[4]+disjoint*max(PP)-PEN<=0
        assert PF[4]+disjoint*max(PF)<=0
    assert min(PF[:4])>=0

def pair_problem(u,v,perturb=0):
    A=[[(a,i) for i in bits(u&b)] for a,b in enumerate(blocks) if u&b]
    D=[[(a,i) for i in bits(v&b)] for a,b in enumerate(blocks) if v&b]
    values=[]
    for s in A:
        row=[]
        for t in D:
            cases={kind(x,y) for x in s for y in t}
            assert len(cases)==1 and 4 not in cases
            row.append(cases.pop())
        values.append(row)
    # Bob takes all eligible F responses for this rectangle. Any subset of
    # paid settings is legal. All additional bonuses in the control are PP.
    C=[[PP[e]+(perturb if e==3 else 0) for e in row] for row in values]
    a=[-PEN+sum(PF[e] for e in row) for row in values]
    b=[-PEN]*len(D)
    assert all(t<=0 for t in a+b)
    if len(a)>len(b):
        C=[list(row) for row in zip(*C)]
        a,b=b,a
    return a,b,C

def test_local(reps):
    reduction()
    cases=[pair_problem(u,v) for u,v in reps]
    # Deliberately reward all disjoint PP marks one unit too much.
    cases2=[pair_problem(u,v,1) for u,v in reps]
    rows=[]
    for i,(a,b,M) in enumerate(cases+cases2):
        assert len(M)==len(a) and all(len(r)==len(b) for r in M)
        rows.append(' '.join(map(str,[i,len(a),len(b),*a,*b,*sum(M,[])])))
    with tempfile.TemporaryDirectory() as t:
        exe=str(Path(t)/'classical')
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(root/'classical.cpp'),'-o',exe],check=True)
        got=subprocess.run([exe],text=True,input='\n'.join(rows)+'\n',stdout=subprocess.PIPE,check=True)
    out=[list(map(int,r.split())) for r in got.stdout.splitlines()]
    assert len(out)==len(rows)
    for i,(k,n,m,val,mask,nodes,easy,secant) in enumerate(out):
        a,b,M=(cases+cases2)[i]
        assert k==i and n==len(a) and m==len(b)
        assert 2*(easy+secant)==nodes+1 and 0<=mask<2**n
        placed=list(bits(mask))
        assert val==sum(a[j] for j in placed)+sum(max(0,b[l]+sum(M[j][l] for j in placed)) for l in range(m))
    normal=out[:len(reps)]
    assert all(r[3]==0 for r in normal)
    print('Local maximum 0. Subdivision nodes',sum(r[5] for r in normal),', simple and secant prunes',sum(r[6] for r in normal),sum(r[7] for r in normal))
    control=max(r[3] for r in out[len(reps):])
    print('Bad PP bonus +1, maximum',control)
    assert control>0

def conditional(e,eta,sign=-1):
    # Flag part of shared state has real Schmidt amplitudes proportional to (e,1).
    # Unnormalized mark flag kets are (1,r sqrt(e)) and (1,s sqrt(e)).
    # Register part is maximally entangled in dimension 4.
    def single(r):return eta*(e**2+r*r*e)/(4*(1+e**2)*(1+r*r*e))
    def joint(r,s):return eta**2*(e+e*r*s)**2/(4*(1+e**2)*(1+e*r*r)*(1+e*s*s))
    m={0:single(0),1:single(1)}
    z={(p,f):joint(p,f*sign) for p,f in product(range(2),repeat=2)}
    return m,z

def score(e,eta,sign=-1):
    m,z=conditional(e,eta,sign)
    total=-320*PEN*m[0]
    for x,y in product(E,repeat=2):
        k=kind(x,y);g=G[x[1]][y[1]]
        total+=g*(z[0,0]*PP[k]+(z[0,1]+z[1,0])*PF[k]+z[1,1]*FF)
    return total

def noise():
    # A rank-one product projector has trace one. White noise here means
    # admixture of I/64 before independent erasure.
    J=sum(PP[k]+2*PF[k]+FF for k in (kind(x,y) for x,y in product(E,repeat=2)))
    return J

def all_tables(e,eta):
    # Includes the unobserved complement in each four-projector PVM,
    # coalesced with independent erasures. All arithmetic is exact.
    m,z=conditional(e,eta)
    cells=0
    for p,f in product(range(2),repeat=2):
        for a,b in product(B,repeat=2):
            T=[[z[p,f]*G[i][j] for j in b] for i in a]
            for r in T:r.append(m[p]-sum(r))
            T.append([m[f]-sum(r[j] for r in T) for j in range(4)])
            T[-1].append(1-sum(map(sum,T)))
            assert min(min(r) for r in T)>=0
            assert [sum(r) for r in T]==[m[p]]*4+[1-4*m[p]]
            assert [sum(r) for r in zip(*T)]==[m[f]]*4+[1-4*m[f]]
            cells+=sum(map(len,T))
    assert cells==160000
    return cells

def stats(e,eta):
    m,z=conditional(e,eta)
    # Uniform settings. Per trial use 80^2 J - 80 PEN (# P marks).
    # Default-default makes no contribution. Only PP and PF have any
    # nonzero joint mark probability. Include a single P with default partner.
    E1=E2=0
    for p,f in [(0,0),(0,1),(1,0)]:
        sc=PP if p+f==0 else PF
        single=2-p-f
        for x,y in product(E,repeat=2):
            g=G[x[1]][y[1]]
            a=80*80*sc[kind(x,y)]-80*PEN*single
            w=z[p,f]*g/6400
            E1+=w*a;E2+=w*a*a
        w=4*single*(m[0]-z[p,f])/4
        E1-=w*80*PEN;E2+=w*(80*PEN)**2
    assert E1==score(e,eta)
    return sqrt(float(E2-E1**2)),float(E2/E1**2-1)

def experiment():
    for e,eta in [(Q(1,256),Q(1,2)),(Q(1,1024),Q(499,1000)),(Q(1,32),Q(52,100))]:
        q=e*e/(4*(1+e*e))
        h=1/(1+e)
        target=1/(Q(938,933)+h)
        B=score(e,eta)
        assert B==320*PEN*q*eta*(eta/target-1) and B>0
        assert score(e,target)==0
        assert score(e,target-Q(1,1000000))<0
        assert score(e,eta,+1)<0
        mixed=noise()*eta**2/64-320*PEN*eta/8
        white=B/(B-mixed)
        print('epsilon',e,'eta',eta,'threshold',target,float(target),'score',B)
        print('  cells',all_tables(e,eta),'white threshold',white,float(white),'uniform SD, one-SE IID trials',stats(e,eta))
    assert score(Q(1,256),Q(1,2))==Q(253440,16843009)
    assert score(Q(1,1024),Q(499,1000))==Q(804598578,3358723203125)
    print('Limiting threshold',Q(933,1871),float(Q(933,1871)))

if __name__=='__main__':
    check_decomposition()
    test_local(representatives())
    experiment()
    print('PASS')
