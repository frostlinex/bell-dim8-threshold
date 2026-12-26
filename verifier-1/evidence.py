"""Certified information bounds for arbitrary fixed-budget, valid tests of locality."""
from fractions import Fraction as Q
from math import ceil

rho = Q(938,933)
def log_interval(x):
    # log x = k log 2 + 2 atanh((u-1)/(u+1)) with 1 <= u < 2.
    assert x>0
    if x<1:
        l,h=log_interval(1/x)
        return -h,-l
    k=0
    while x>=2:
        x/=2
        k+=1
    def series(u):
        z=(u-1)/(u+1)
        assert 0<=z<=Q(1,3)
        s=sum(2*z**j/j for j in range(1,81,2))
        return s,s+2*z**81/(81*(1-z**2))
    a,b=series(x)
    c,d=series(Q(2))
    return a+k*c,b+k*d

def entropy(P,L):
    assert all(v>=0 for v in [*P,*L]) and sum(P)==sum(L)==1
    lo=hi=Q()
    for p,l in zip(P,L,strict=True):
        if p:
            a,b=log_interval(p/l)
            lo+=p*a
            hi+=p*b
    assert hi-lo < Q(1,10**36)
    return lo,hi

def four(a,b,joint):
    return joint,a-joint,b-joint,1-a-b+joint

def bounds(e,eta,alpha=Q(1,10**6),power=Q(9,10)):
    q=e**2/(4*(1+e**2))
    h=1/(1+e)
    t=1/(rho+h)
    assert t<eta<=1 and 0<e<=Q(1,8)
    null_mass=eta/t*(t*t*q*Q(3262,933)+2*t*e/(1+e**2))
    assert 0<null_mass<1
    print('epsilon',e,'eta',eta,'rescaled mass',float(null_mass))
    lows,highs=[],[]
    for pair,m,n,g in [('PP',q,q,q),('PF',q,q/e,q*h),('FP',q/e,q,q*h),('FF',q/e,q/e,0)]:
        P=four(4*eta*m,4*eta*n,4*eta*eta*g)
        L=four(4*eta*m,4*eta*n,4*eta*t*g)
        lo,hi=entropy(P,L)
        print(' ',pair,'KL nats',float(hi))
        lows.append(lo)
        highs.append(hi)
    a,b=entropy([power,1-power],[alpha,1-alpha])
    n=ceil(a/max(highs))
    assert n==ceil(b/max(lows))
    print('  power',power,'size',alpha,'binary KL',float(a),'necessary trials',n)
    return n

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    bounds(Q(1,256),Q(1,2))
    bounds(Q(1,1024),Q(499,1000))
