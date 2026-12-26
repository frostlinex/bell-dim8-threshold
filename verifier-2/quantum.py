# Exact quantum check from PROPOSAL.md only: explicit 8x8 projectors in Z[w], explicit state, all 160,000 probabilities, explicit loss branches.
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
def mul(x,y): return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]-x[1]*y[1])
def conj(x): return (x[0]-x[1],-x[1])
W=[(1,0),(0,1),(-1,-1)]
rays=[tuple((1,0) if i==j else (0,0) for j in range(4)) for i in range(4)]
for r in [(0,1,1,1),(1,0,1,-1),(1,-1,0,1),(1,1,-1,0)]:
    for a,b in product(range(3),repeat=2):
        k=0; v=[]
        for c in r:
            z=(c,0)
            if c:
                k+=1
                if k==2: z=mul(z,W[a])
                if k==3: z=mul(z,W[b])
            v.append(z)
        rays.append(tuple(v))
assert len(rays)==40
def ip(u,v):
    s=(0,0)
    for x,y in zip(u,v):
        z=mul(conj(x),y); s=(s[0]+z[0],s[1]+z[1])
    return s
n2=[ip(v,v)[0] for v in rays]; assert all(ip(v,v)[1]==0 for v in rays) and set(n2)=={1,3}
ov=[[None]*40 for _ in range(40)]
for i in range(40):
    for j in range(40):
        s=ip(rays[i],rays[j]); a,b=s; ov[i][j]=F(a*a-a*b+b*b,n2[i]*n2[j])
assert {ov[i][j] for i in range(40) for j in range(40)}=={F(0),F(1,3),F(1)}
adj=[{j for j in range(40) if ov[i][j]==0} for i in range(40)]
B=[t for t in combinations(range(40),4) if all(y in adj[x] for x,y in combinations(t,2))]
assert len(B)==40 and B==sorted(B)
def run(se,eta): # se = 1/sqrt(eps), integer
    E=se*se; eps=F(1,E); h=1/(1+eps); q=eps**2/(4*(1+eps**2))
    D=3*(E+1) # common scale of all projector entries
    # scaled 8x8 matrices with entries in Z[w]
    def proj(vec,den): # vec 8 entries in Z[w], projector vec vec^dagger/den, times D
        assert D%den==0; m=D//den
        return [[tuple(m*c for c in mul(vec[i],conj(vec[j]))) for j in range(8)] for i in range(8)]
    I=[[(D if i==j else 0,0) for j in range(8)] for i in range(8)]
    def sub(X,Y): return [[(X[i][j][0]-Y[i][j][0],X[i][j][1]-Y[i][j][1]) for j in range(8)] for i in range(8)]
    def mm(X,Y):
        R=[]
        for i in range(8):
            row=[]
            for j in range(8):
                a=b=0
                for k in range(8):
                    z=mul(X[i][k],Y[k][j]); a+=z[0]; b+=z[1]
                row.append((a,b))
            R.append(row)
        return R
    def setting(A,kind,party):
        out=[]
        for r in A:
            v=rays[r] if party==0 else tuple(conj(x) for x in rays[r])
            if kind=='P': vec=[(x[0],x[1]) for x in v]+[(0,0)]*4; den=n2[r]
            else:
                sg=1 if party==0 else -1
                vec=[(se*x[0],se*x[1]) for x in v]+[(sg*x[0],sg*x[1]) for x in v]; den=n2[r]*(E+1)
            assert sum(mul(x,conj(x))[0] for x in vec)==den
            out.append(proj(vec,den))
        rest=I
        for M in out: rest=sub(rest,M)
        out.append(rest)
        Z=[[(0,0)]*8 for _ in range(8)]
        for i in range(5):
            for j in range(8):
                for k in range(8): assert out[i][j][k]==conj(out[i][k][j])   # hermitian
            for j in range(5):
                R=mm(out[i],out[j]); T=[[tuple(D*c for c in e) for e in row] for row in out[i]] if i==j else Z
                assert R==T   # idempotent and mutually orthogonal
        tr=[sum(M[i][i][0] for i in range(8)) for M in out]; assert tr==[D]*4+[4*D]
        return out
    S=[(A,k) for k in 'PF' for A in B]
    MA=[setting(A,k,0) for A,k in S]; MB=[setting(A,k,1) for A,k in S]
    c=[1]*4+[E]*4; N=sum(x*x for x in c) # state eps*sum|ii>_{0..3}+sum|ii>_{4..7}, scaled by 1/eps
    # flatten: prob = sum_ij c_i c_j A_ij B_ij /(N D^2); real part check
    idx=[(i,j) for i in range(8) for j in range(8)]
    def flat(M,wt): return [ (M[i][j][0]*(c[i]*c[j] if wt else 1), M[i][j][1]*(c[i]*c[j] if wt else 1)) for i,j in idx]
    fa=[[ [(k,x) for k,x in enumerate(flat(M,True)) if x!=(0,0)] for M in s] for s in MA]
    fb=[[flat(M,False) for M in s] for s in MB]
    den=N*D*D
    n=80; PQ=[[None]*n for _ in range(n)]
    for s in range(n):
        for t in range(n):
            tab=[]
            for a in range(5):
                row=[]
                for b in range(5):
                    re=im=0; y=fb[t][b]
                    for k,(xa,xb) in fa[s][a]:
                        ya,yb=y[k]; m=xb*yb; re+=xa*ya-m; im+=xa*yb+xb*ya-m
                    assert im==0 and re>=0; row.append(re)
                tab.append(row)
            assert sum(map(sum,tab))==den
            PQ[s][t]=tab
    # no signalling, exact
    mA=[[sum(PQ[s][0][a]) for a in range(5)] for s in range(n)]; mB=[[sum(PQ[0][t][a][b] for a in range(5)) for b in range(5)] for t in range(n)]
    for s in range(n):
        for t in range(n):
            for a in range(5): assert sum(PQ[s][t][a])==mA[s][a] and sum(PQ[s][t][x][a] for x in range(5))==mB[t][a]
    # closed forms
    for s in range(n):
        for a in range(4):
            tgt=q if s<40 else q/eps
            assert F(mA[s][a],den)==tgt and F(mB[s][a],den)==tgt
    for s,(A,ks) in enumerate(S):
        for t,(Bb,kt) in enumerate(S):
            f={'PP':F(1),'PF':h,'FP':h,'FF':F(0)}[ks+kt]
            for a in range(4):
                for b in range(4): assert F(PQ[s][t][a][b],den)==q*f*ov[A[a]][Bb[b]]
    # losses: explicit 4 branches, integer arithmetic; eta=en/ed
    en,ed=eta.numerator,eta.denominator; L=ed-en; dt=den*ed*ed
    cnt=0; OUT=[[None]*n for _ in range(n)]; br=[0,0,0,0]
    for s in range(n):
        for t in range(n):
            R=[[0]*5 for _ in range(5)]; T=PQ[s][t]
            for a in range(5):
                for b in range(5):
                    p=T[a][b]
                    R[a][b]+=en*en*p; R[a][4]+=en*L*p; R[4][b]+=L*en*p; R[4][4]+=L*L*p
                    if s==t==0: br[0]+=en*en*p; br[1]+=en*L*p; br[2]+=L*en*p; br[3]+=L*L*p
            assert sum(map(sum,R))==dt and min(map(min,R))>=0; cnt+=25; OUT[s][t]=R
    assert [F(x,dt) for x in br]==[eta**2,eta*(1-eta),eta*(1-eta),(1-eta)**2]
    # score from the merged table: P singles as marginals (checked independent of the far setting) + joint marks
    rel=[[len(set(x)&set(y)) for y in B] for x in B]
    sc=0
    for s in range(40):
        for a in range(4):
            va={sum(OUT[s][t][a]) for t in range(n)}; vb={sum(OUT[t][s][x][a] for x in range(5)) for t in range(n)}
            assert len(va)==len(vb)==1; sc+= -33588*(va.pop()+vb.pop())
    parts={}
    for s,(A,ks) in enumerate(S):
        for t,(Bb,kt) in enumerate(S):
            meet=rel[s%40][t%40]>0
            for a in range(4):
                for b in range(4):
                    u,v=A[a],Bb[b]; o=ov[u][v]==0
                    if ks=='P'==kt: co=-67176 if o else (-369 if u==v else (-3528 if meet else 3732))
                    elif ks=='F'==kt: co=-33588
                    else: co=-33588 if o else (0 if meet else 1244)
                    x=co*OUT[s][t][a][b]; sc+=x; parts[ks+kt]=parts.get(ks+kt,0)+x
    score=F(sc,dt); pred=320*33588*q*eta*(eta*(F(938,933)+h)-1)
    print(f"eps=1/{E} eta={eta}: {cnt} merged probabilities, exact; valid projective measurements 160; score = {score} = {float(score):.6e}  sign {'POSITIVE' if score>0 else 'NOT POSITIVE'}  formula match {score==pred}")
    print("   critical efficiency at this eps:",1/(F(938,933)+h), float(1/(F(938,933)+h)), " FF contribution", parts['FF'], " P-click prob after loss", float(eta*q))
    print("   q=",q," h=",h," bracket eta*(938/933+h)-1 =",eta*(F(938,933)+h)-1)
se,num,d=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
run(se,F(num,d))
