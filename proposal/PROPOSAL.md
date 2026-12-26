# A proposed exact bipartite detection threshold at dimension eight

Exploration freeze, 24 Dec 2026. The 80-setting construction and its score were selected using the geometry, floating-point optimization and a preliminary integer check. A check after this freeze is deterministic verification of the stated objects.

## Experiment

Take the four coordinate vectors of C⁴ followed by the rows below in order. Replace the *second and third nonzero coordinates* of each row with their product with ω^a and ω^b respectively, where ω is a fixed primitive cube root of unity and (a,b) run over {0,1,2}² in lexicographic order. Normalize. Label the resulting 40 rays 0 to 39.

    0  1  1  1
    1  0  1 -1
    1 -1  0  1
    1  1 -1  0

Let B be the list of all orthonormal tetrads of these rays, sorted lexicographically, each tuple in increasing order (indices 0 to 39). For each basis A we have a P setting and an F setting. The state is proportional to ε times the sum of |i,i> over the first four labels of an eight-dimensional computational basis, plus the sum of |i,i> over the last four. For Alice, rank-one P and F click projectors use (v,0) and (v,√ε v)/√(1+ε) respectively for each of the four rays v in A. Bob uses complex conjugates, changing the √ε sign first. Complete by the complementary projector. Each party independently erases with probability 1−η. Every erasure merges into the fifth, complementary outcome, with no postselection. All measurements can be freely chosen.

## Functional

Sum on both parties all P single-mark marginals with coefficient −33588. Sum the following coefficients times joint mark probabilities conditional on settings. Default contributes zero to each joint coefficient.
* P,P. If orthogonal give −67176. If identical give −369. For distinct nonorthogonal outputs give +3732 when bases are disjoint as sets of rays, −3528 when they intersect.
* P,F in either order. If orthogonal give −33588. Otherwise give +1244 when bases are disjoint, zero when they meet.
* F,F. Give −33588 regardless of labels.

Claims. Local score at most zero allowing each response to depend on its full local setting, even for repeated rays. With h=1/(1+ε), q=ε²/[4(1+ε²)] the quantum score is

    320·33588·q·η [η(938/933+h)−1].

Examples at ε=1/256 and η=1/2, and at ε=1/1024 and η=499/1000. Limiting critical efficiency 933/1871 at vanishing signal. No assertion that all d=8 tests admit such a lower bound.

## Proposed hidden-variable model at the threshold for 0<ε≤1/8

At η=1/(938/933+h), each of five strategies below has probability η²q times the indicated weight. Apply a uniformly random incidence automorphism (preserving point and tetrad types) and symmetrize parties by a fair coin. A label set L specifies marks in all contexts intersecting L at the smallest indexed element of L in the context, with later relabeling of the chosen marks. Responses otherwise default. Alice marks only P. Both Bob lists use the same ray set unless further restricted.

1. Weight x=2080/311. Alice {2,4,6,32,33,36,38}, Bob P and F {2,4,5,6,14,32,33}.
2. Weight y=680/311. Alice {5,7,8,10,24,25,29}, Bob P and F {1,3,4,11,24,25,29}.
3. Weight z=800/311. Alice {33,34,38} restricted to contexts numbered 10,11,12,31,33,34,35,38,39. Bob {0,1,2,4,5,6,7,8,9,33,34,38}, his P marks restricted to context numbers 4 and 8, his F marks unrestricted.
4. Weight w=320h−160−9z. Alice only P label 0 in context 0. Bob F only. In every F context choose its least label nonorthogonal to 0.
5. Weight d=2z/3. As 4 but restrict Bob's F contexts to those disjoint from context 0.

The above should match every P single and every joint marked pair but leave a deficit for F singles. Total F marks in the mixture, counting both parties, before the factor η²q, are K=27x+26y+40z+40w+27d. Fill the remaining F single marginals with a strategy marking all 40 F settings of only one party uniformly and that party chosen fairly, with mass η²q·(320/(ηε)−K)/40. Assign the rest to all-default. Lower η follows by additional local erasures.

## Optional route to check the classical claim

At most 27 settings are disjoint from any tetrad. It suffices to consider Alice answering only P, Bob answering P and F, with no orthogonal cross-pairs. For any set of Alice's P ray labels S let C(S) be the ray labels nonorthogonal to every ray in S. The allowed labels on the two sides are contained in U=C(C(S)) and V=C(S), all pairs across U,V nonorthogonal. Classify all pairs of this form under incidence automorphisms. In any two contexts meeting U and V the score between legal marks is independent of which eligible label is chosen. Bob can answer F on every eligible setting. A binary optimization on subsets of the two available P setting lists remains. An independent check may use any correct algorithm. The exact arithmetic proof is the aim. An LP relaxation that finds a positive score is not a counterexample without legal deterministic outcomes.
