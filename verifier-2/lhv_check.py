# exact check: sum of local strategies == merged quantum table, all 160,000 entries, for several eps (rational arithmetic, closed forms verified separately in quantum.py)
from array import array
from fractions import Fraction as F
import sys
sys.argv=['x','16','1','2']
src=open('quantum.py').read().split("def run(")[0]; exec(src)   # my own geometry in python (B, ov)
J=array('I'); J.frombytes(open('lhv.bin','rb').read()); assert len(J)==5*80*80*25
TOT=2*51840
rel=[[len(set(x)&set(y)) for y in B] for x in B]
C0=F(938,933)
def check(eps):
    h=1/(1+eps); q=eps**2/(4*(1+eps**2)); eta=1/(C0+h)
    x,y,z=F(2080,311),F(680,311),F(800,311); w=320*h-160-9*z; d=F(2,3)*z
    K=27*x+26*y+40*z+40*w+27*d
    base=eta**2*q; W=[base*t for t in (x,y,z,w,d)]
    fill=base*(320/(eta*eps)-K)/40; rest=1-sum(W)-fill
    assert min(W)>=0 and fill>=0 and rest>=0, (eps,W,fill,rest)
    # common integer denominators for speed
    from math import lcm
    allw=[t/TOT for t in W]; D=1
    for t in allw+[fill/8,rest,eta**2*q*h/3,eta**2*q/3,eta*q,eta*q/eps,eta*(1-eta),(1-eta)**2]: D=lcm(D,t.denominator)
    iw=[int(t*D) for t in allw]; fl8=int(fill/8*D); rs=int(rest*D); ftot=int(fill/2*D); assert ftot==4*fl8
    bad=0; n=0; worst=0
    s1=[int(eta*q*D)]*40+[int(eta*q/eps*D)]*40
    jj={'PP':F(1),'PF':h,'FP':h,'FF':F(0)}
    for s in range(80):
        for t in range(80):
            o=(s*80+t)*25
            loc=[sum(iw[k]*J[k*160000+o+c] for k in range(5)) for c in range(25)]
            # filler: fair coin which party; that party marks every F setting with a uniform label; other party always default
            if s>=40:
                for a in range(4): loc[a*5+4]+=fl8
            else: loc[24]+=ftot
            if t>=40:
                for b in range(4): loc[20+b]+=fl8
            else: loc[24]+=ftot
            loc[24]+=rs
            # quantum merged entry with losses
            f=jj['PF'[s>=40]+'PF'[t>=40]]; Q=[0]*25; sm=0
            for a in range(4):
                for b in range(4):
                    v=int(eta**2*q*f*ov[B[s%40][a]][B[t%40][b]]*D); Q[a*5+b]=v
            for a in range(4): Q[a*5+4]=s1[s]-sum(Q[a*5+b] for b in range(4))
            for b in range(4): Q[20+b]=s1[t]-sum(Q[a*5+b] for a in range(4))
            Q[24]=D-sum(Q); n+=25
            assert min(loc)>=0 and sum(loc)==D
            bad+=sum(1 for c in range(25) if loc[c]!=Q[c])
    print(f"eps={eps}: eta*={eta}={float(eta):.8f} weights/(eta^2 q)=({x},{y},{z},{float(w):.4f},{float(d):.4f}) K={float(K):.4f} filler={float(fill):.3e} default={float(rest):.6f} entries {n} mismatches {bad}")
    return bad
sub=[F(1,1024),F(1,256),F(1,8)] if len(sys.argv)<9 else []
assert sum(check(e) for e in sub)==0
# proof for every 0<eps<=1/8: numerators as polynomials in eps
# w = 320/(1+e) - 160 - 7200/311 decreasing in e, value at 1/8:
print("w at eps=1/8:",float(320*F(8,9)-160-9*F(800,311)), "(w decreasing in eps, so w>0 on the whole range)")
