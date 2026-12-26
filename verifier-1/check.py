"""Check the twirl, exact score, examples, noise margins and controls."""
from collections import Counter
from math import asin, degrees, sqrt
from geometry import *

if not __debug__:
    raise RuntimeError('Enable Python assertions')
from functional import C, coeff
rho = Q(938,933)
flags = [(i,r) for i,t in enumerate(B) for r in t]
maps = [{(i,r):(pb[i],p[r]) for i,r in flags} for p,pb in zip(perms,base_perms,strict=True)]
assert len(list(orbits(flags,[g.__getitem__ for g in maps])))==1
classes = list(orbits(product(flags,repeat=2), [lambda pair,g=g: (g[pair[0]],g[pair[1]]) for g in maps]))
index = {pair:h for h,o in enumerate(classes) for pair in o}
assert len(index)==160**2 and len(classes)==8
J = range(len(classes))

def labels(L,contexts=T):
    return [(i,min(set(B[i])&L)) for i in contexts if set(B[i])&L]

def seeds():
    b = labels({2,4,5,6,14,32,33})
    yield labels({2,4,6,32,33,36,38}),b,b
    b = labels({1,3,4,11,24,25,29})
    yield labels({5,7,8,10,24,25,29}),b,b
    L = {0,1,2,4,5,6,7,8,9,33,34,38}
    yield labels({33,34,38},[10,11,12,31,33,34,35,38,39]),labels(L,[4,8]),labels(L)
    f = [(i,min(r for r in B[i] if G[0][r])) for i in T]
    yield [(0,0)],[],f
    yield [(0,0)],[],[(i,r) for i,r in f if dis[0][i]]

def incidence(seed):
    a,b,f=seed
    for group in seed:
        assert len(group)==len({i for i,r in group})
        assert all(r in B[i] for i,r in group)
    # Symmetrization factors are applied later.
    direct = Counter(index[u,v] for u,v in product(a,b))
    reverse = Counter(index[v,u] for u,v in product(a,b))
    cross = Counter(index[u,v] for u,v in product(a,f))
    return [direct[j]+reverse[j] for j in J],[cross[j] for j in J]

def score(seed):
    a,b,f=seed
    return (sum(coeff('P','P',u,v) for u,v in product(a,b))
            +sum(coeff('P','F',u,v) for u,v in product(a,f))-C*(len(a)+len(b)))

overlaps=[]
print('Orbit  representative  size  overlap  disjoint')
for j,o in enumerate(classes):
    g, = {G[r][s] for (i,r),(k,s) in o}
    sep, = {dis[i][k] for (i,r),(k,s) in o}
    overlaps.append(g)
    print(j,o[0],len(o),g,sep)

S = list(seeds())
M = list(map(incidence,S))
print('Seed  #AP #BP #BF  score  PP(+swap)  PF  #disjoint_PP')
for h,seed in enumerate(S):
    a,b,f=seed
    assert score(seed)==0
    print(h+1,len(a),len(b),len(f),score(seed),*M[h],sum(dis[i][j] for (i,r),(j,s) in product(a,b)))

x,y,z = (Q(n,311) for n in (2080,680,800))
d = 2*z/3
# Every identity after removing eta^2 q is affine in h. Test both endpoints.
def match(h,seeds_to_test=S):
    weights = x,y,z,320*h-160-9*z,d
    counts = list(map(incidence,seeds_to_test))
    singles = sum(w*(len(a)+len(b)) for w,(a,b,f) in zip(weights,seeds_to_test,strict=True))
    if singles!=320*(rho+h):
        return False
    for j in J:
        for kind,scale in enumerate((1,h)):
            total = sum(w*t[kind][j] for w,t in zip(weights,counts,strict=True))
            if total != 2*len(classes[j])*overlaps[j]*scale:
                return False
    return True

def K(h):
    w = 320*h-160-9*z
    weights = x,y,z,w,d
    assert min(weights)>0
    total = sum(wt*len(seed[2]) for wt,seed in zip(weights,S,strict=True))
    assert total == (27*x+26*y+40*z+40*w+27*d)
    assert total-12800*h == Q(-2158160,311)
    assert sum(weights)-total/40==Q(3262,933)
    return total

for h in (Q(8,9),Q(1)):
    assert match(h)
    print('Twirl passes at h =',h,'K =',K(h))
assert 320*(rho+1)*64 > 13120
assert 320*(rho+Q(8,9))*8-K(Q(8,9))==Q(1150160,2799)
assert Q(3262,933)/256+Q(1,4)<1

# Further domain on which the same weights work. Check each polynomial
# coefficient after multiplying the F deficit by 933 e(1+e).
assert (160+9*z)/320==Q(178,311)
poly=[320*1871,320*1871-13120*933+3*2158160,3*2158160]
assert poly==[80*k for k in [7484,-64597,80931]]
rootpoly=lambda e: 7484-64597*e+80931*e*e
assert rootpoly(Q(1,8))>0>rootpoly(Q(1,5)) and rootpoly(Q(133,178))>0
assert match(Q(178,311))
assert 1/(rho+Q(178,311))<Q(16,25)
assert Q(3262,933)<Q(7,2)
assert Q(16,25)**2*Q(9,100)*Q(7,2)+Q(16,25)<1
print('F deficit after multiplying by 933 epsilon (1+epsilon):',poly)


# Negative controls. Tamper with one fixed-context response only.
a,b,f=S[2]
b_bad=[(4,13),*b[1:]]
assert b_bad!=b and not match(Q(1),[*S[:2],(a,b_bad,f),*S[3:]])
# Increasing disjoint PP by one invalidates the supposed local bound.
assert score(S[0])+sum(dis[i][j] for (i,r),(j,s) in product(S[0][0],S[0][1]))==486
print('Controls detect one changed Bob mark and a +1 disjoint PP coefficient.')

# Integrate all 102,400 conditional marked entries, independently of the twirl.
plain,projected={},{}
kinds=['PP','PF','FP','FF']
for X,Y in kinds:
    t=0
    u=Q()
    for a,b in product(flags,repeat=2):
        c=coeff(X,Y,a,b)
        t+=c
        u+=c*G[a[1]][b[1]]
    plain[X+Y],projected[X+Y]=t,u
    print(X+Y,'coefficient sum',t,'overlap-weighted',u)
scale=320*C
assert projected['PP']==scale*rho
assert projected['PF']==projected['FP']==scale/2
assert projected['FF']==-20*scale

def example(e,eta):
    q=e*e/(4*(1+e*e))
    h=1/(1+e)
    threshold=1/(rho+h)
    assert threshold<eta
    # e in the top Schmidt block, signed sqrt(e) in the lower F block.
    # Squared amplitude computed blockwise before using the score factorization.
    prob={'P':q,'F':(e*e+e)/(4*(1+e*e)*(1+e))}
    assert prob['F']==q/e
    dist={s:(e-e*(s=='FF'))**2*h**s.count('F')/(4*(1+e*e)) for s in kinds}
    target=eta**2*sum(projected[s]*dist[s] for s in kinds)-scale*eta*q
    assert target==scale*eta*q*(eta*(rho+h)-1)>0
    assert target+eta**2*projected['FF']*4*q*h**2<0 # wrong Bob sign
    W=sum(plain.values())*eta**2/64-scale*eta/8
    alpha=target/(target-W)
    assert (1-alpha)*target+alpha*W==0 and W<0
    # Independent per-erasure false mark, uniformly distributed over four labels.
    L=(1-eta)/4*(eta*sum(plain[X+Y]*(prob[X]+prob[Y]) for X,Y in kinds)-scale)
    D2=((1-eta)/4)**2*sum(plain.values())
    assert L<0 and D2<0
    dark=lambda t: target+t*L+t**2*D2
    lo,hi=Q(),Q(1)
    for _ in range(96):
        mid=(lo+hi)/2
        if dark(mid)>0: lo=mid
        else: hi=mid
    assert dark(lo)>0>=dark(hi)
    # Only conversion to degrees and the printed decimals are approximate.
    phase=(rho+h-1/eta)/(20*h*h)
    print('epsilon',e,'eta',eta,'threshold',threshold,float(threshold))
    print('  q',q,'relative excess',eta*(rho+h)-1,'B',target,float(target))
    print('  white B',W,'critical white fraction',alpha,float(alpha))
    print('  per-erasure uniform false-mark cutoff',float(lo),float(hi))
    print('  coherent F phase |1-exp(i theta)|^2 cutoff',phase,'degrees',degrees(2*asin(sqrt(float(phase))/2)))
    # For the specified merged test, verify all default probabilities are nonnegative.
    for X,Y in kinds:
        assert eta*prob[X]>=eta**2*dist[X+Y] and eta*prob[Y]>=eta**2*dist[X+Y]
        assert 1-4*eta*(prob[X]+prob[Y])+4*eta**2*dist[X+Y]>=0

example(Q(1,256),Q(1,2))
example(Q(1,1024),Q(499,1000))
print('Infimum',1/(rho+1),float(1/(rho+1)))
