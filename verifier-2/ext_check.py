# Local model at eta0=933/1871 exactly, for eps up to 1 (beyond the spec's 1/8). Compare all 160,000 entries exactly.
from array import array
from math import lcm
src=open('quantum.py').read().split("def run(")[0]; exec(src)
from fractions import Fraction as F
J=array('I'); J.frombytes(open('lhv.bin','rb').read()); X=array('I'); X.frombytes(open('ext.bin','rb').read()); TOT=2*51840
T=[J[k*160000:(k+1)*160000] for k in (0,1,2,4)]+[X]
C0=F(938,933); eta=1/(C0+1); assert eta==F(933,1871)
x,y,z=F(2080,311),F(680,311),F(800,311); d=F(2,3)*z; w1=160-9*z; W=[x,y,z,d,w1/12]; K=27*x+26*y+40*z+27*d+40*w1/12
print("weights",[float(t) for t in W],"K =",float(K))
def check(eps):
    h=1/(1+eps); q=eps**2/(4*(1+eps**2)); base=eta**2*q; ws=[base*t for t in W]; fill=base*(320/(eta*eps)-h*K)/40; rest=1-sum(ws)-fill
    if min(ws)<0 or fill<0 or rest<0: return f"eps={eps}: NOT a probability distribution (fill {float(fill):.3f}, rest {float(rest):.3f})"
    D=1
    for t in [v/TOT for v in ws]+[v*h/TOT for v in ws]+[fill/8,rest,eta**2*q*h/3,eta**2*q/3,eta*q,eta*q/eps]: D=lcm(D,t.denominator)
    full=[int(v/TOT*D) for v in ws]; thin=[int(v*h/TOT*D) for v in ws]; fl=int(fill/8*D); rs=int(rest*D); bad=n=0
    s1=[int(eta*q*D)]*40+[int(eta*q/eps*D)]*40; jj={(0,0):F(1),(0,1):h,(1,0):h,(1,1):F(0)}
    for s in range(80):
        for t in range(80):
            o=(s*80+t)*25; L=[0]*25; fs,ft=s>=40,t>=40
            for k,tab in enumerate(T):
                for a in range(5):
                    for b in range(5):
                        c=tab[o+a*5+b]
                        if not c: continue
                        ma,mb=fs and a<4, ft and b<4
                        assert not(ma and mb)
                        if ma or mb:
                            L[a*5+b]+=thin[k]*c; e=(full[k]-thin[k])*c
                            if ma: L[20+b]+=e
                            else: L[a*5+4]+=e
                        else: L[a*5+b]+=full[k]*c
            for on,off in ((fs,'a'),(ft,'b')):
                if on:
                    for u in range(4): L[(u*5+4) if off=='a' else 20+u]+=fl
                else: L[24]+=4*fl
            L[24]+=rs; Q=[0]*25; f=jj[fs,ft]
            for a in range(4):
                for b in range(4): Q[a*5+b]=int(eta**2*q*f*ov[B[s%40][a]][B[t%40][b]]*D)
            for a in range(4): Q[a*5+4]=s1[s]-sum(Q[a*5:a*5+4])
            for b in range(4): Q[20+b]=s1[t]-sum(Q[a*5+b] for a in range(4))
            Q[24]=D-sum(Q); assert min(L)>=0 and min(Q)>=0 and sum(L)==D; n+=25; bad+=sum(p!=r for p,r in zip(L,Q))
    return f"eps={eps}: entries {n} mismatches {bad}; filler {float(fill):.4f} default {float(rest):.4f}"
import sys
from concurrent.futures import ProcessPoolExecutor
if __name__=='__main__':
    import multiprocessing as mp; mp.set_start_method('fork')
    with ProcessPoolExecutor(5) as ex:
        for r in ex.map(check,[F(1,1024),F(1,8),F(1,4),F(1,2),F(1)]): print(r)
    # range proof on (0,1]: multiply out. rest*(1+e)(1+e^2) and filler numerator via Bernstein coefficients
    def mulp(a,b):
        r=[F(0)]*(len(a)+len(b)-1)
        for i,p in enumerate(a):
            for j,q in enumerate(b): r[i+j]+=p*q
        return r
    def addp(a,b): n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
    from math import comb
    def bern(p,a,b):
        n=len(p)-1; q=[F(0)]*(n+1)
        for k,ck in enumerate(p):
            for i in range(k+1): q[i]+=ck*comb(k,i)*a**(k-i)*(b-a)**i
        return [sum(F(comb(i,j),comb(n,j))*q[j] for j in range(i+1)) for i in range(n+1)]
    fn=addp([320/eta,320/eta],[F(0),-K]) # 320(1+e)/eta - e K  >=0  <=> filler >=0
    print("filler numerator on [0,1]:",[float(t) for t in bern(fn,F(0),F(1))])
    # rest = 1 - eta^2 e^2/(4(1+e^2)) * ( sumW + 8/(eta e) - K/(40(1+e)) ); times (1+e)(1+e^2)
    sW=sum(W); A=mulp([F(1),F(1)],[F(1),F(0),F(1)]); t1=[F(0),F(0),-eta**2/4*sW,-eta**2/4*sW]; t2=[F(0),-2*eta,-2*eta]; t3=[F(0),F(0),eta**2*K/160]
    r=addp(addp(A,t1),addp(t2,t3)); pts=[F(i,8) for i in range(9)]; mn=min(min(bern(r,pts[i],pts[i+1])) for i in range(8)); print("default mass * (1+e)(1+e^2): min Bernstein coefficient over [0,1] =",float(mn),"(>0 proves validity for every 0<eps<=1)")
