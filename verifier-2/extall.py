# Independent exact check (160,000 entries each) of the note's all-epsilon local models, including eps>1.
from array import array
from math import lcm
from fractions import Fraction as F
src=open('quantum.py').read().split("def run(")[0]; exec(src)
def load(fn,n): a=array('I'); a.frombytes(open(fn,'rb').read()); assert len(a)==n*160000; return [a[i*160000:(i+1)*160000] for i in range(n)]
L5=load('lhv.bin',5); X=load('ext.bin',1)[0]; T3=load('tail.bin',3); TOT=2*51840
x,y,z=F(2080,311),F(680,311),F(800,311); d=F(2,3)*z; rho=F(938,933); h0=F(178,311); r0=rho+h0
def P(tab): # P and F mark counts of the base strategy (both parties)
    p=f=0
    for s in range(80):
        row=tab[(s*80)*25:(s*80+1)*25]; m=sum(row[a*5+b] for a in range(4) for b in range(5)); p,f=(p+m,f) if s<40 else (p,f+m)
    return F(2*p,TOT),F(2*f,TOT)
cnt=[P(t) for t in L5+[X]+T3]
def model(case,eps):
    h=1/(1+eps); q=eps**2/(4*(1+eps**2))
    if case==1: eta=1/(rho+h); seeds=[(x,1,L5[0],cnt[0]),(y,1,L5[1],cnt[1]),(z,1,L5[2],cnt[2]),(d,1,L5[4],cnt[4]),(320*(h-h0)/12,1,X,cnt[5])]
    if case==2: eta=F(1,2); seeds=[(w,h/h0,t,c) for w,t,c in ((x,L5[0],cnt[0]),(y,L5[1],cnt[1]),(z,L5[2],cnt[2]),(d,L5[4],cnt[4]))]
    if case==3: eta=F(1,2); seeds=[(w,2*h,t,c) for w,t,c in ((x,T3[0],cnt[6]),(y,T3[1],cnt[7]),(z,T3[2],cnt[8]))]
    lam=eta**2*q; ws=[lam*w for w,*_ in seeds]; keep=[k for _,k,*_ in seeds]
    # deficits in single-mark counts, filled by one-party uniform 40-mark responses
    p=sum(w*c[0] for w,(_,_,_,c) in zip(ws,seeds)); f=sum(w*k*c[1] for w,k,(_,_,_,c) in zip(ws,keep,seeds))
    fp=(320*eta*q-p)/40; ff=(320*eta*q/eps-f)/40; rest=1-sum(ws)-fp-ff
    assert min(ws+keep+[fp,ff,rest,1-max(keep)])>=0,(case,eps,float(fp),float(ff),float(rest))
    D=1
    for t in [w*k/TOT for w,k in zip(ws,keep)]+[w/TOT for w in ws]+[fp/8,ff/8,rest,lam*h/3,lam/3,eta*q,eta*q/eps]: D=lcm(D,t.denominator)
    full=[int(w/TOT*D) for w in ws]; thin=[int(w*k/TOT*D) for w,k in zip(ws,keep)]; A=int(fp/8*D); C=int(ff/8*D); rs=int(rest*D); bad=n=0
    s1=[int(eta*q*D)]*40+[int(eta*q/eps*D)]*40; jj={(0,0):F(1),(0,1):h,(1,0):h,(1,1):F(0)}; Qv={(k,o):int(lam*jj[k]*o*D) for k in jj for o in (F(0),F(1,3),F(1))}
    for s in range(80):
        for t in range(80):
            o=(s*80+t)*25; L=[0]*25; fs,ft=s>=40,t>=40
            for k,(_,_,tab,_) in enumerate(seeds):
                sl=tab[o:o+25]
                for a in range(5):
                    for b in range(5):
                        c=sl[a*5+b]
                        if not c: continue
                        ma,mb=fs and a<4,ft and b<4; assert not(ma and mb)
                        if ma or mb: L[a*5+b]+=thin[k]*c; L[20+b if ma else a*5+4]+=(full[k]-thin[k])*c
                        else: L[a*5+b]+=full[k]*c
            # P filler (one party marks all P) and F filler (one party marks all F), fair choice of party, uniform label
            for m,isF in ((A,0),(C,1)):
                if fs==isF:
                    for u in range(4): L[u*5+4]+=m
                else: L[24]+=4*m
                if ft==isF:
                    for u in range(4): L[20+u]+=m
                else: L[24]+=4*m
            L[24]+=rs; Q=[0]*25
            for a in range(4):
                for b in range(4): Q[a*5+b]=Qv[(fs,ft),ov[B[s%40][a]][B[t%40][b]]]
            for a in range(4): Q[a*5+4]=s1[s]-sum(Q[a*5:a*5+4])
            for b in range(4): Q[20+b]=s1[t]-sum(Q[a*5+b] for a in range(4))
            Q[24]=D-sum(Q); assert min(L)>=0 and min(Q)>=0 and sum(L)==D; n+=25; bad+=sum(u!=v for u,v in zip(L,Q))
    return f"case {case} eps={str(eps):8s} eta={float(eta):.6f}: entries {n} mismatches {bad} default mass {float(rest):.4f}"
if __name__=='__main__':
    import multiprocessing as mp; from concurrent.futures import ProcessPoolExecutor
    mp.set_start_method('fork'); jobs=[(1,F(1,256)),(1,F(1,2)),(1,F(133,178)),(2,F(133,178)),(2,F(9,10)),(2,F(1)),(3,F(1)),(3,F(2)),(3,F(10)),(3,F(1000))]
    with ProcessPoolExecutor(6) as ex:
        for r in ex.map(model,*zip(*jobs)): print(r)
    # trial-count bound of the note, high precision
    from decimal import Decimal as Dm, getcontext; getcontext().prec=60
    dec=lambda f:Dm(f.numerator)/Dm(f.denominator)
    for eps,eta in ((F(1,256),F(1,2)),(F(1,1024),F(499,1000))):
        h=1/(1+eps); q=eps**2/(4*(1+eps**2)); t=1/(rho+h); best=0
        for nm,pa,pb,b in (('PP',q,q,q),('PF',q,q/eps,q*h),('FF',q/eps,q/eps,F(0))):
            a,bb=4*eta*pa,4*eta*pb; v=lambda j:(j,a-j,bb-j,1-a-bb+j); Q=v(4*eta**2*b); N=v(4*eta*t*b)
            D=sum(dec(u)*(dec(u)/dec(w)).ln() for u,w in zip(Q,N) if u); best=max(best,D)
        al,be=Dm('1e-6'),Dm('0.9'); num=be*(be/al).ln()+(1-be)*((1-be)/(1-al)).ln(); print("eps",eps,"max nats/trial",f"{best:.8e}","pairs needed at least",int((num/best).to_integral_value(rounding='ROUND_CEILING')))
