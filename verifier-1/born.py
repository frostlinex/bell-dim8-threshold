"""Direct eight-coordinate Born probabilities and independent erasure on both sides.

Only uses the reconstructed rays and bases. Each complementary projector is
refined into four vectors, then merged after the Born calculation.
"""
from geometry import R,B,T,G,dot,norm,conj,mul,Q,product
from functional import C, coeff

def vector_table(m,side):
    z=(0,0)
    vec={}
    for i,r in enumerate(R):
        if side=='B':
            r=tuple(map(conj,r))
        sig=1 if side=='A' else -1
        def pair(a,b):
            return tuple(mul((k,0),y) for k in [a,b] for y in r)
        vec['P',i,True]=pair(1,0)
        vec['P',i,False]=pair(0,1)
        vec['F',i,True]=pair(m,sig)
        vec['F',i,False]=pair(-sig,m)
    for t in B:
        for kind in ['P','F']:
            table=[vec[kind,i,mark] for i in t for mark in (False,True)]
            for j,v in enumerate(table):
                assert dot(v,v)[0]>0 and dot(v,v)[1]==0
                assert all(dot(u,v)==z for u in table[:j])
    return vec

def basis(X,i):
    return [(X,r,mark) for mark in [True,False] for r in B[i]]

def trial(m,eta,expected):
    # State amplitudes before normalization: (1,1,1,1,m²,m²,m²,m²).
    A=vector_table(m,'A')
    H=vector_table(m,'B')
    schmidt=[1]*4+[m*m]*4
    norm2=sum(c*c for c in schmidt)
    ideal={}
    for a,u in A.items():
        aa=dot(u,u)[0]
        left=tuple(mul((c,0),x) for c,x in zip(schmidt,u,strict=True))
        for b,v in H.items():
            bb=dot(v,v)[0]
            numer=norm(dot(left,tuple(map(conj,v))))
            ideal[a,b]=Q(numer,norm2*aa*bb)
    # Exposure counts let us compare all 160,000 output probabilities exactly.
    e=Q(1,m*m)
    h=1/(1+e)
    q=e**2/(4*(1+e**2))
    one={'P':eta*q,'F':eta*q/e}
    both={'PP':eta**2*q,'PF':eta**2*q*h,'FP':eta**2*q*h,'FF':0}
    # Common integer denominator for the direct Born table and erasure map.
    import math
    base=math.lcm(*(p.denominator for p in set(ideal.values())))
    den=base*eta.denominator**2
    counts={k:int(p*base) for k,p in ideal.items()}
    out=[[(j,eta.numerator),(4,eta.denominator-eta.numerator)] if j<4 else [(4,eta.denominator)] for j in range(8)]
    si={k:int(v*den) for k,v in one.items()}
    bi={k:int(v*den) for k,v in both.items()}
    assert all(si[k]==v*den for k,v in one.items())
    assert all(bi[k]==v*den for k,v in both.items())
    assert all(v%3==0 for v in bi.values())
    numerator=total=0
    for X,Y in product('PF',repeat=2):
        for i,j in product(T,repeat=2):
            ax,by=basis(X,i),basis(Y,j)
            obs=[[0]*5 for _ in range(5)]
            for r,a in enumerate(ax):
                for s,b in enumerate(by):
                    p=counts[a,b]
                    for u,c in out[r]:
                        for v,d in out[s]:
                            obs[u][v]+=p*c*d
            assert sum(sum(row) for row in obs)==den
            for r,u in enumerate(B[i]):
                for s,v in enumerate(B[j]):
                    assert obs[r][s]==bi[X+Y]*G[u][v]
                    numerator+=80*obs[r][s]*coeff(X,Y,(i,u),(j,v))
                assert obs[r][4]==si[X]-bi[X+Y]
                assert obs[4][r]==si[Y]-bi[X+Y]
            assert obs[4][4]==den-4*si[X]-4*si[Y]+4*bi[X+Y]
            total+=25
            # Non-signaling permits spreading each single term over 80 settings.
            if X=='P':
                numerator-=C*sum(sum(row) for row in obs[:4])
            if Y=='P':
                numerator-=C*sum(sum(row[:4]) for row in obs)
    assert Q(numerator,80*den)==expected and total==160000
    print('All',total,'Born/erasure cells agree at epsilon',e,'eta',eta,'score',expected)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    trial(16,Q(1,2),Q(253440,16843009))
    trial(32,Q(499,1000),Q(804598578,3358723203125))
