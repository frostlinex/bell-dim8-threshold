# Exhaustive check of the per-mark maxima used in the closure lemma, for every one of the 160 labels and every context.
src=open('quantum.py').read().split("def run(")[0]; exec(src)
from fractions import Fraction as F
rel=[[len(set(x)&set(y)) for y in B] for x in B]
def pp(A,u,Bb,v): return -67176 if ov[u][v]==0 else (-369 if u==v else (-3528 if rel[A][Bb] else 3732))
def pf(A,u,Bb,v): return -33588 if ov[u][v]==0 else (0 if rel[A][Bb] else 1244)
marks=[(A,u) for A in range(40) for u in B[A]]
# (a) an Alice F mark: best possible sum over ALL Bob P strategies, then add one FF penalty
a=[sum(max(0,max(pf(Bb,v,A,u) for v in B[Bb])) for Bb in range(40)) for A,u in marks]; print("(a) max gain of an F mark from all opposite P marks:",set(a)," minus one FF penalty ->",{x-33588 for x in a})
# (b) Bob P mark v at Bb with an orthogonal Alice mark (A,u): best completion of the other 39 Alice P settings (Alice has no F marks after step a)
w=set(); wf=set(); tot=0
for Bb,v in marks:
    best=[max(0,max(pp(A,u,Bb,v) for u in B[A])) for A in range(40)]; bf=[max(0,max(pf(A,u,Bb,v) for u in B[A])) for A in range(40)]; S,Sf=sum(best),sum(bf)
    for A in range(40):
        for u in B[A]:
            if ov[u][v]==0: tot+=1; w.add((rel[A][Bb],-33588-67176+S-best[A])); wf.add((rel[A][Bb],-33588+Sf-bf[A]))
print("(b) orthogonal pairs",tot,"; Bob P mark best total contribution by |A∩B|:",sorted(w)); print("    Bob F mark best total contribution by |A∩B|:",sorted(wf))
# label independence inside closures is by geometry: list all (relation, nonorthogonal) types
t={}
for A,u in marks:
    for Bb,v in marks:
        if ov[u][v]: t.setdefault((rel[A][Bb],u==v),set()).add((pp(A,u,Bb,v),pf(A,u,Bb,v)))
print("types of legal pairs (|A∩B|, same ray) -> (PP,PF):",t)
bad=0
for A in range(40):
    for Bb in range(40):
        if rel[A][Bb]==1:
            r=(set(B[A])&set(B[Bb])).pop()
            for u in B[A]:
                for v in B[Bb]:
                    if ov[u][v]!=0 and (u==r)!=(v==r): bad+=1
print("meeting contexts where only one side is the common ray yet the pair is legal:",bad,"(must be 0 for label independence)")
# noise: white noise p mixes in I/64; exact critical p at eta=499/1000 as a function of eps, and at higher efficiencies
from math import isqrt
cnt={}
for A,u in marks:
    for Bb,v in marks: c=pp(A,u,Bb,v); cnt['PP']=cnt.get('PP',0)+c; cnt['PF']=cnt.get('PF',0)+2*pf(A,u,Bb,v); cnt['FF']=cnt.get('FF',0)-33588
def score(eps,eta):
    h=1/(1+eps); q=eps**2/(4*(1+eps**2)); return 320*33588*q*eta*(eta*(F(938,933)+h)-1)
def noise(eta): return -320*33588*eta/8+eta**2*F(cnt['PP']+cnt['PF']+cnt['FF'],64)
for eta in (F(499,1000),F(1,2),F(11,20),F(3,5),F(618,1000),F(2,3),F(4,5),F(1)):
    best=max((score(F(k,20000),eta),F(k,20000)) for k in range(1,20001)); s=best[0]; n=noise(eta); p=s/(s-n) if s>0 else 0
    print(f"eta={float(eta):.3f}: best eps={float(best[1]):.5f} score={float(s):.3e} white-noise tolerance p_crit={float(p):.2e}")
