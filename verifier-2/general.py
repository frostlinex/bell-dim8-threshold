# General flag lift on arbitrary COMPLETE bases in R^D (rational), exact. State (eps|00>+|11>)/.. tensor Phi_D, P=(v,0), F=(v,+-sqrt(eps)v)/sqrt(1+eps).
from fractions import Fraction as F
from itertools import product
import random
def matinv(M):
    n=len(M); A=[list(r)+[F(int(i==j)) for j in range(n)] for i,r in enumerate(M)]
    for i in range(n):
        p=next(k for k in range(i,n) if A[k][i]!=0); A[i],A[p]=A[p],A[i]; t=A[i][i]; A[i]=[x/t for x in A[i]]
        for k in range(n):
            if k!=i and A[k][i]!=0: f=A[k][i]; A[k]=[x-f*y for x,y in zip(A[k],A[i])]
    return [r[n:] for r in A]
def cayley(D,rng): # random rational orthogonal matrix
    S=[[F(0)]*D for _ in range(D)]
    for i in range(D):
        for j in range(i): S[i][j]=F(rng.randint(-4,4),rng.randint(1,3)); S[j][i]=-S[i][j]
    I=[[F(int(i==j)) for j in range(D)] for i in range(D)]; A=[[I[i][j]-S[i][j] for j in range(D)] for i in range(D)]; Bm=matinv([[I[i][j]+S[i][j] for j in range(D)] for i in range(D)])
    return [[sum(A[i][k]*Bm[k][j] for k in range(D)) for j in range(D)] for i in range(D)]
def test(D,n,seed):
    rng=random.Random(seed); bases=[cayley(D,rng) for _ in range(n)]
    G=[[[[sum(a*b for a,b in zip(u,v))**2 for v in Y] for u in X] for Y in bases] for X in bases]
    # Born rule check from explicit 2D-dimensional vectors, eps=1/m^2
    m=rng.choice([2,3,5]); e=F(1,m*m); h=1/(1+e); q=e*e/(D*(1+e*e)); amp=[e]*D+[F(1)]*D; N=D*(1+e*e)
    vec=lambda v,k,sg:(list(v)+[F(0)]*D,F(1)) if k=='P' else (list(v)+[sg*x/m for x in v],1+e)
    for i,j in product(range(n),repeat=2):
        for a,b in product(range(D),repeat=2):
            for ka,kb in product('PF',repeat=2):
                (x,nx),(y,ny)=vec(bases[i][a],ka,1),vec(bases[j][b],kb,-1); p=sum(c*s*t for c,s,t in zip(amp,x,y))**2/(N*nx*ny); assert p==q*G[i][j][a][b]*{'PP':1,'PF':h,'FP':h,'FF':0}[ka+kb]
    # functional: s=1 per P mark, f=1/n on nonorthogonal PF, -penalty on orthogonal PF/PP and on FF; PP reward c, constant on nonorthogonal pairs
    # local maximum by exhaustion over all Alice P,F strategies, Bob exact best response. Find the largest c with maximum 0 for the FULL game and for the P-only game.
    pen=50; T=2*n*D; tot=sum(G[i][j][a][b] for i,j in product(range(n),repeat=2) for a,b in product(range(D),repeat=2)); assert tot==n*n*D
    orth=lambda i,a,j,b:G[i][j][a][b]==0
    def worst(full):
        best=None # minimal c making some strategy positive: score = base + c*k
        for al in product(range(D+1),repeat=n*(2 if full else 1)):
            ap=al[:n]; af=al[n:] if full else (D,)*n; na=sum(x<D for x in ap); nf=sum(x<D for x in af)
            # per Bob setting list of (gain constant, multiplicity of c); P settings first
            opts=[]
            for j in range(n):
                o=[(F(0),0)]
                for b in range(D):
                    if any(ap[i]<D and orth(i,ap[i],j,b) for i in range(n)): continue
                    g=F(-1)+sum(F(1,n) if not orth(i,af[i],j,b) else -pen for i in range(n) if af[i]<D); o.append((g,na))
                opts.append(o)
            fb=F(0)
            if full:
                for j in range(n): fb+=max([F(0)]+[sum(F(1,n) if not orth(i,ap[i],j,b) else -pen for i in range(n) if ap[i]<D)-pen*nf for b in range(D)])
            base=-na+fb
            for sel in product(*[sorted(set(o)) for o in opts]):
                b0=base+sum(x[0] for x in sel); k=sum(x[1] for x in sel)
                assert k>0 or b0<=0
                if k>0:
                    c=-b0/k
                    if best is None or c<best: best=c
        return best
    c=worst(True); cp=worst(False); r=c*tot/T; rp=cp*tot/T
    S=2*sum(F(1,n)*G[i][j][a][b] for i,j in product(range(n),repeat=2) for a,b in product(range(D),repeat=2)); assert S==T
    print(f"D={D} n={n} seed={seed}: S==T yes; certified r (full P+F game)={r} -> eta 1/(1+r)={float(1/(1+r)):.4f} ; r from P-only game={rp} would wrongly promise {float(1/(1+rp)):.4f}")
test(1,1,0)
for D,n,sd in ((2,1,1),(2,2,2),(3,2,3)): test(D,n,sd)
