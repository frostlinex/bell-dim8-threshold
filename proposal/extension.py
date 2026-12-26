"""Supplement. A lower bound for all epsilon and exact critical curve for
0 < epsilon <= 133/178, leaving the frozen model unchanged. See note.md.
"""
from local_model import *

X,Y,Z=(Q(a,311) for a in (2080,680,800))
D=2*Z/3
rho=Q(938,933)
h0=Q(178,311)
r0=rho+h0
# Strategy 4' replaces the singleton. Its P count is 12 times the old one.
S4=mark({33,34,38})
U4=strategy_list()[2][2]

def check():
    A=strategy_list()
    assert len(S4)==12 and len(U4)==40 and classes(S4,U4)==[12,36,108,324]
    assert len(A[0][0])==len(A[0][1])==len(A[0][2])==27
    assert len(A[1][0])==len(A[1][1])==len(A[1][2])==26
    assert [len(b) for b in A[2]]==[9,2,40]
    assert [len(b) for b in A[4]]==[1,0,27]
    W=54*X+52*Y+11*Z
    T=27*X+26*Y+2*Z
    K0=27*X+26*Y+40*Z+27*D
    assert W+D==320*r0 and r0==Q(1472,933)
    assert h0*320==160+9*Z
    assert 320*r0*h0/(1-h0)>K0
    assert 320*r0/(1-h0)**2>Q(3200,3)
    assert X+Y+Z+D-K0/40==Q(3262,933)
    assert Q(3262,933)/(4*r0*r0)+1/r0<1
    # In the middle interval, all P and F deficits can be filled.
    assert K0<640 and W+D<640
    assert X+Y+Z+D+(640-W-D)/40-K0*Q(1,2)/h0/40<16
    # Last interval. With t=1/epsilon, h=t/(1+t), the mass slack,
    # divided by eta^2 q and multiplied by 1+t, is bounded below by
    # 1-3t+16t^3 = 1/2 + (4t-1)^2(t+1/2) for t >= 0.
    assert X+Y+Z+(640-W)/40<15 and 12<T/20<16
    print('Constant checks',W,T,K0,'h0',h0,'r0',r0)

    EPP=[160,480,1440,4320]
    # Check PP, PF and singles for the endpoints of each piece.
    # Per case the underlying seed totals are affine in h. The fractional
    # filler and probability constraints are proved by the bounds above.
    for which,(left,right) in enumerate(((h0,Q(1)),(Q(1,2),h0),(Q(0),Q(1,2)))):
        for h in [left,right]:
            if which==0:
                b=320*(h-h0)/12
                seeds=[(X,*A[0]),(Y,*A[1]),(Z,*A[2]),(b,S4,(),U4),(D,*A[4])]
            elif which==1:
                seeds=[]
                for w,i in [(X,0),(Y,1),(Z,2),(D,4)]:
                    s,t,f=A[i]
                    seeds += [(w*h/h0,s,t,f),(w*(1-h/h0),s,t,())]
            else:
                seeds=[]
                for w,i in [(X,0),(Y,1),(Z,2)]:
                    s,t,f=A[i]
                    seeds += [(2*h*w,s,t,t),((1-2*h)*w,s,t,())]
            assert all(w>=0 for w,*_ in seeds)
            for k,n in enumerate(EPP):
                assert sum(w*classes(s,t)[k] for w,s,t,f in seeds)==n
                assert sum(w*classes(s,f)[k] for w,s,t,f in seeds)==2*h*n
            P=sum(w*(len(s)+len(t)) for w,s,t,f in seeds)
            F=sum(w*len(f) for w,s,t,f in seeds)
            N=sum(w for w,s,t,f in seeds)
            assert P==[320*(rho+h),W+D,W][which]
            assert F==[K0+Q(3200,3)*(h-h0),h*K0/h0,2*h*T][which]
            assert N==[X+Y+Z+D+320*(h-h0)/12,X+Y+Z+D,X+Y+Z][which]
    print('All three seed families have the required marked joints and single counts.')
if __name__=='__main__':
    check_decomposition()
    check()
