"""A hidden-variable decomposition at eta=1/(938/933+h) for 0<epsilon<=1/8.
See PROPOSAL.md. All weights and cell totals before eta^2*q are affine in h.
"""
from geometry import *

def mark(labelset,allowed=range(40)):
    labelset=set(labelset)
    ans={}
    for a in allowed:
        options=sorted(set(B[a])&labelset)
        if options:ans[a]=options[0]
    return tuple(ans.items())

def strategy_list():
    s1=mark({2,4,6,32,33,36,38})
    t1=mark({2,4,5,6,14,32,33})
    s2=mark({5,7,8,10,24,25,29})
    t2=mark({1,3,4,11,24,25,29})
    s3=mark({33,34,38},[10,11,12,31,33,34,35,38,39])
    u3={0,1,2,4,5,6,7,8,9,33,34,38}
    s4=((0,0),)
    f4=mark(bits(masks[0]))
    f5=tuple((a,i) for a,i in f4 if H[a][0]==0)
    return [(s1,t1,t1),(s2,t2,t2),(s3,mark(u3,[4,8]),mark(u3)),(s4,(),f4),(s4,(),f5)]

def classes(s,t):
    counts=Counter(kind(a,b) for a in s for b in t)
    assert counts[4]==0
    return [counts[k] for k in range(4)]

def check_decomposition():
    sizes=symmetry_check()
    base=strategy_list()
    for i,(s,t,f) in enumerate(base,1):
        for marks in (s,t,f):
            assert all(j in B[a] for a,j in marks)
            assert len(set(a for a,j in marks))==len(marks)
        print('Seed',i,'P,P,F',len(s),len(t),len(f),'PP',classes(s,t),'PF',classes(s,f))
    # Testing endpoints suffices for the affine identities and nonnegativity.
    # h=1 is an algebraic endpoint only. It is never used as a violating state.
    for h in (Q(8,9),Q(1)):
        inv=Q(938,933)+h
        z=Q(800,311)
        weights=[Q(2080,311),Q(680,311),z,320*h-160-9*z,2*z/3]
        assert min(weights)>0
        assert sum(weights)==320*h-Q(158600,933)<151
        W=sum(w*(len(s)+len(t)) for w,(s,t,f) in zip(weights,base))
        K=sum(w*len(f) for w,(s,t,f) in zip(weights,base))
        assert W==320*inv and K==12800*h-Q(2158160,311)
        # A fair party swap splits each PF orbit sum equally. All PP classes
        # are symmetric. Uniform relabeling makes every event in an orbit equiprobable.
        for i in range(4):
            pp=sum(w*classes(s,t)[i] for w,(s,t,f) in zip(weights,base))
            pf=sum(w*classes(s,f)[i] for w,(s,t,f) in zip(weights,base))
            assert pp==sizes[i]*Q(1,1 if i<2 else 3)
            assert pf==2*h*pp
        print('Affine check h =',h,'total P singles',W,'total F singles',K)
    # D(e)=320/(eta*e)-K. e(1+e)D(e) is a quadratic.
    # D is nonnegative throughout 0 < e <= 1/8.
    c,b,a=(Q(80*i,933) for i in (7484,-64597,80931))
    assert c==320*(1+Q(938,933))
    assert b==320*Q(938,933)-12800+Q(2158160,311)
    assert a==Q(2158160,311)
    assert 2*a/8+b<0 and a/64+b/8+c>0
    # A one-party, all-F filler uses mass eta^2*q*D/40 <= 2e.
    # The first five seeds use at most 151e^2/4. Rest is all-default.
    assert Q(151,4*64)+Q(2,8)<1
    print('All weights, filler and all-default residual valid on 0 < epsilon <= 1/8')

if __name__=='__main__':
    check_decomposition()
