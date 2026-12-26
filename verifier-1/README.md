# Independent review of the 80-setting Bell experiment

**24 December 2026.** I used only [the frozen proposal](../proposal/PROPOSAL.md) as the local specification. The code here was written independently. The exact mathematical claims in the proposal pass. I would describe the result as a **symmetric, two-party, single-pair test in local dimension eight with a strict violation at 49.9% efficiency and an exact infimum of 933/1871 over the family with \(0<\epsilon\le 1/8\)**. The infimum is about 49.86638%. The priority search below supports a qualified “we are unaware of an earlier explicit example” at this dimension. It cannot prove priority.

The exact threshold concerns the specified state, projectors and five recorded outcomes per setting, with erasures merged into the unmarked outcome. A violation of this coarse-graining also rules out locality of the finer data. A local model for the coarse-graining gives no such converse for separately recorded erasures. The result leaves open the optimum over measurements, states, functionals and dimensions. In particular, dimension eight is sufficient. Minimality is open.

## Reproduce the calculation

Run `./verify.sh` here with Python 3.10 or newer and Clang or GCC supporting C++17. I used Homebrew Python 3.15.0 and Apple Clang on arm64. No packages, downloads, group libraries or solvers are required. Keep assertions enabled. The script runs one process at a time at lower priority, compiles to a temporary directory and prints the checks. [The saved transcript](transcript.txt) includes all 89 local optimizations and exact fractions. In the local table, masks use bit 0 for ray 0. Each tie count counts subsets of the smaller side, each scored with an optimal opposite-side response. The “next lower” column is the next distinct score after this optimization.

* [geometry.py](geometry.py) reconstructs every ray, overlap and basis, the symmetry maps, and the full family of common neighborhoods.
* [local.py](local.py) and [local.cpp](local.cpp) compute the local maximum. [functional.py](functional.py) independently encodes the unabridged coefficients used in [check.py](check.py) and [born.py](born.py).
* [check.py](check.py) checks the local mixture, score, sensitivity and negative controls. [born.py](born.py) works directly in eight coordinates at both examples.
* [evidence.py](evidence.py) certifies lower bounds on how much data the two examples would require.

## Measurement and quantum score

Write \(e=\epsilon>0\), \(h=1/(1+e)\), \(q=e^2/[4(1+e^2)]\), \(C=33588\), \(r=938/933\) and \(G_{uv}=|\langle u,v\rangle|^2\) for normalized rays. The state normalization divisor is \(2\sqrt{1+e^2}\). Each map into the P or F subspace is an isometry. The four click vectors in one setting are orthonormal, leaving a rank-four complement. On Bob's F side the lower block has a relative minus sign and the vectors are conjugated. Among 40 rays each has 12 orthogonal partners and 27 distinct partners of overlap \(1/3\). The 40 tetrads use each ray four times and each orthogonal pair once. Every tetrad is disjoint from exactly 27 others. I obtained this by enumerating all four-subsets, working with \(x+y\omega\) and norm \(x^2-xy+y^2\).

Before erasure, the single probability per mark is \(p_P=q\) and \(p_F=q/e\). For settings of types X and Y the marked joint probability is \(b_{XY}G_{uv}\) where
\[
  b_{PP}=q,\qquad b_{PF}=b_{FP}=qh,\qquad b_{FF}=0.
\]
The FF amplitude contains \(e-\sqrt e\sqrt e=0\). Independent erasure multiplies the singles by \(\eta\) and marked pairs by \(\eta^2\). Each overlap matrix between two bases has row and column sums one. Consequently one-mark probabilities against a default are \(\eta p_X-\eta^2b_{XY}\), and the double default has probability \(1-4\eta(p_X+p_Y)+4\eta^2b_{XY}\). This includes every trial.

Directly summing coefficients over 160 by 160 ordered marked flags per block gives the following integers.

| Block | Sum of coefficients | Sum weighted by \(G_{uv}\) |
|---|---:|---:|
| PP | −483,022,080 | 10,805,760 |
| PF | −241,833,600 | 5,374,080 |
| FP | −241,833,600 | 5,374,080 |
| FF | −859,852,800 | −214,963,200 |

Hence \(B_Q=320Cq\eta[\eta(r+h)-1]\). The infimum \(1/(r+1)\) is approached as \(e\downarrow 0\). At zero all marks disappear. For a strict violation at \(\eta=1/2\) one needs \(0<e<5/928\), and at \(\eta=499/1000\) one needs \(0<e<629/464938\).

| \(e\) | \(\eta\) | \(t=1/(r+h)\) | \(B_Q\) |
|---|---:|---:|---:|
| 1/256 | 1/2 | 239781/479914 | 253440/16843009 |
| 1/1024 | 499/1000 | 956325/1916842 | 804598578/3358723203125 |

As a separate check, for \(e=1/m^2\) I used integer Schmidt weights \((1,1,1,1,m^2,m^2,m^2,m^2)\), unnormalized F vectors \((mv,\pm v)\), and complementary vectors \((\mp v,mv)\) with conjugation on Bob. I verified orthogonality of each refined eight-vector basis, computed every refined Born probability, applied independent erasures and merged the complement. All 160,000 recorded probabilities per example agree exactly, as do the scores with each single distributed over the other party's 80 settings.

## Local maximum

A deterministic response is a separate output for **each full local setting**. The following reductions preserve an upper bound on every such response.

1. When both parties mark F somewhere, any Alice F mark contributes at most \(27(1244)-C=0\) from Bob's P and F marks combined. Remove all Alice F marks. If only Alice had F marks, exchange parties first.
2. An orthogonal cross-pair involving Bob P lets us delete that Bob mark. Its total contribution is at most \(27(3732)-2C-C=0\), counting its single. For a Bob F mark with an orthogonal cross-pair the bound is \(27(1244)-C=0\). These deletions do not add any pairs.
3. Let \(N(S)\) be the rays nonorthogonal to every ray in Alice's remaining P label set S. Put \(V=N(S)\) and \(U=N(V)\). Alice's marks lie in U and Bob's in V. All cross-pairs are nonorthogonal. Every legal Bob F setting meeting V may now be marked with no loss. In a pair of available P contexts the coefficient is fixed. If the two local menus share an eligible ray, every other ray in either context is excluded by orthogonality to it. Otherwise the labels must be distinct and only disjointness of the two contexts matters. The code also checks every eligible label pair for coefficient equality.
4. Let A and H be the contexts meeting U and V respectively. Choose any subsets of A and H for P marks. Alice's linear coefficient is \(-C+1244\#\{j\in H:j\cap i=\varnothing\}\) at i, and Bob's is \(-C\). Let W contain the fixed PP couplings. Transpose when needed so the row side is smaller, carrying its linear coefficients with it. For each subset I of rows, maximize independently in every column. The result is
\[
 \sum_{i\in I} a_i + \sum_j \max\left(0,b_j+\sum_{i\in I}W_{ij}\right).
\]
No other response-consistency constraint has been assumed.

To cover the cases, start with the full ray set. For each ray add all intersections of current sets with its nonorthogonality neighborhood. Induction gives exactly all \(N(S)\) and the identity \(N^3=N\) gives every ordered pair \((U,N(U))\). There are **858,300** such pairs. I generated permutations using conjugation and the six maps \(I+(\omega-1)vv^\dagger/(v^\dagger v)\) for rays 0, 1, 2, 3, 4 and 13. Every permutation is checked against all overlaps and contexts. Orbit traversal leaves **89** ordered representatives. Only verified symmetries are needed here.

The smaller list has at most 28 entries. I enumerated **730,268,450** complete row subsets in reflected binary Gray order. On step k the least significant set bit changes, so only one signed row is added to the column gains. Scores fit in signed 32-bit arithmetic since even \(80C+1600(3732)<9.1\times10^6\). All 89 maxima are exactly zero. The all-default strategy attains zero.

Negative controls include 56 random signed problems, all checked by a separate ordinary binary enumeration, and the actual cases with at most 10 rows. Increasing disjoint PP by one makes seed 1 score +486 and changes the optimum on the 9-by-2 restriction of seed 3 from zero to +18. Changing Bob's P mark in context 4 of seed 3 from 1 to 13 breaks the twirl. Using the wrong relative F sign destroys both quantum violations.

## Exact model at equality

A flag is a chosen ray and its context. The verified subgroup above acts transitively on the 160 flags. The ordered flag-pair orbit sizes are 160, 480, 480, 1440, 1440, 4320, 4320 and 12960, in the order printed in the transcript. Four orbits have zero overlap. No seed places a marked pair on them. The four nonzero orbits, in order of increasing size, correspond to the same flag, the same ray in different contexts, distinct nonorthogonal marks in intersecting contexts, and nonorthogonal marks in disjoint contexts.

For each seed the table counts marked pairs on these four orbits before random relabeling. The PP column includes both party orders added together. The PF column uses only the original orientation because Alice never marks F.

| Seed | Total P | Total F | PP including swap | PF |
|---|---:|---:|---|---|
| 1 | 54 | 27 | 40, 120, 326, 972 | 20, 60, 163, 486 |
| 2 | 52 | 26 | 24, 72, 320, 936 | 12, 36, 160, 468 |
| 3 | 11 | 40 | 0, 0, 0, 36 | 9, 27, 81, 243 |
| 4 | 1 | 40 | 0, 0, 0, 0 | 1, 3, 9, 27 |
| 5 | 1 | 27 | 0, 0, 0, 0 | 0, 0, 0, 27 |

Using the proposed weights \((x,y,z,w,d)\), the weighted PP vector equals \(2(160,480,1440,4320)\) and the PF vector equals h times that vector. Divide by twice each orbit size and restore \(t^2q\). This gives every joint marked probability. By exchange the FP entries agree, and FF never occurs. The weighted total P count is \(320(r+h)=320/t\). These are affine identities in h, verified at two distinct rationals. With this transitive action all P singles match. The target is invariant under the full incidence automorphism group, since orthogonality means sharing a tetrad for distinct rays. Averaging the already correct subgroup mixture over this larger group therefore also works.

The weighted F count is \(K=12800h-2158160/311\). The proposed uniform one-sided F filler contributes no marked pairs. Its required count before the common probability factor is
\[
 R=\frac{320}{te}-K
  =\frac{80(80931e^2-64597e+7484)}{933e(1+e)}.
\]
The filler has probability \(t^2qR/40\). The total mass including it, before assigning all remaining probability to the all-default strategy, is
\[
 M=t^2q\frac{3262}{933}+\frac{2te}{1+e^2}.
\]
In particular \(R>0\) through \(e=1/8\), where \(R=1150160/2799\).

**The same construction extends further.** Write \(e_-<e_+\) for the two roots of the numerator quadratic, approximately 0.1406366893 and 0.6575370636. We have \(w=320(h-178/311)\), so the five weights and filler are nonnegative exactly for \(0<e\le e_-\) or \(e_+\le e\le133/178\). Throughout these intervals \(e<3/4\), \(t<0.64\), \(q<0.09\), and \(M<0.64^2(0.09)(3.5)+0.64<1\). Outside these intervals this specific list of probabilities fails. No inference about other local decompositions follows. Thinning marks independently with survival \(\eta/t\) proves locality for every \(\eta\le t\) on the verified intervals. Above t the Bell violation is strict.

## Sensitivity and statistical cost

These sensitivity numbers are thresholds for this **fixed score and fixed measurements** under the stated perturbations. Other inequalities could behave differently.

| Perturbation at equality of the noisy score | \(e=1/256,\ \eta=1/2\) | \(e=1/1024,\ \eta=499/1000\) |
|---|---:|---:|
| White fraction in the input state | \(1.92747407\times10^{-9}\) | \(3.08036475\times10^{-11}\) |
| Uniform random mark probability per erasure | \(1.01783897\times10^{-8}\) | \(1.73609463\times10^{-10}\) |
| Common phase error on Bob's lower F block | 0.492795° | 0.248483° |

* For state \((1-a)|\psi\rangle\langle\psi|+aI_{64}/64\), the white score is \(W=-1826542080\eta^2/64-320C\eta/8\). The cutoff \(B_Q/(B_Q-W)\) is exactly 2816/1460979446485 or 1433264/46529035259596039, respectively.
* If an erased party independently reports a random mark with probability \(\delta\), add \(u=(1-\eta)\delta/4\) per single and \(u\eta(p_X+p_Y)+u^2\) per marked pair. This is a model of false signals on erasure only. I bracketed the resulting quadratic's root by rational bisection.
* Replacing Bob's relative minus by \(-\exp(i\theta)\) adds FF probability \(\eta^2qh^2|1-\exp(i\theta)|^2G_{uv}\) per pair. The cutoff occurs when \(20h^2|1-\exp(i\theta)|^2=r+h-1/\eta\). Only rounding and the final angular conversion use floating point.

### A lower bound for any test using these data

For a target \(\eta>t\), multiply all non-default weights of the exact local model at t by \(\eta/t\), adjusting the remaining all-default mass. This gives a valid local null L since its required mass is
\(\eta t q(3262/933)+2\eta e/(1+e^2)<1\)
for the two examples. The null and quantum alternative Q have **identical singles**. Joint marked probabilities under L have \(\eta t\) in place of \(\eta^2\).

For one setting pair put \(a=4\eta p_X\), \(b=4\eta p_Y\), and \(v(j)=(j,a-j,b-j,1-a-b+j)\). The four categories are two marks, Alice only, Bob only and neither. Their conditional outcome distributions are identical under the two hypotheses. In particular both use \(G_{uv}/4\) when two marks occur, and the marked label is uniform in a single-mark category. Thus
\[
 D(Q_{XY}\Vert L_{XY})=D(v(4\eta^2 b_{XY})\Vert v(4\eta t b_{XY})).
\]
Let \(D_{\max}\) be the largest of these four type-specific values. For independent copies of the specified experiment and any fixed budget n, even if choosing settings adaptively, the log likelihood ratio adds over trials. The same conditional setting selection policy occurs under both hypotheses and cancels from the ratio. The expected log likelihood ratio under Q is at most \(nD_{\max}\). Grouping all transcripts by reject/accept can only decrease relative entropy by the log-sum inequality. A test with type-I error bounded by \(\alpha\) against every local null and power at least \(\beta>\alpha\) therefore needs
\[
 n\ \ge\ \left\lceil
 \frac{\beta\log(\beta/\alpha)+(1-\beta)\log[(1-\beta)/(1-\alpha)]}{D_{\max}}
 \right\rceil.
\]

At \(\alpha=10^{-6}\) and \(\beta=0.9\), PP maximizes the divergence in both examples for the chosen local null.

| Example | Maximum nats per trial | Necessary trials |
|---|---:|---:|
| 1/256, 1/2 | \(3.07774813\times10^{-12}\) | 3,934,329,950,228 |
| 1/1024, 499/1000 | \(1.24627983\times10^{-14}\) | 971,601,747,180,810 |

The bounds are necessary. Achieving this power may require more trials. The computation uses rational bounds for \(\log x\) obtained by extracting powers of 2 and summing the odd series for \(2\operatorname{atanh}((x-1)/(x+1))\) through exponent 79. The remaining tail for \(0\le z\le1/3\) is at most \(2z^{81}/[81(1-z^2)]\). Both ends of the resulting ratio interval give the displayed ceiling. These limits concern the specified merged observations only.

## Priority and scope through 24 December 2026

I searched the public web, arXiv abstracts and indexed full text for symmetric efficiency, detector inefficiency, erasure, qudits, dimension eight, Witting/Penrose, Pauli-240, graph constructions, parallel products and routed tests. I also screened the [Quantum citation list for Xu et al.](https://quantum-journal.org/papers/q-2023-02-16-922/) displayed as updated on 24 December. Citation databases and preprint indexing can be incomplete. I found no earlier explicit sub-half example in local dimension eight or smaller under the same two-party, one-pair, equal independent erasure model. These are the closest freely accessible primary sources I found.

* **The geometry and its use in entanglement are prior work.** [Waegell and Aravind](https://arxiv.org/abs/1701.06512) identify the Penrose and Witting rays. Apply \(\operatorname{diag}(1,1,-1,1)\) to [Vlasov, Eq. (2)](https://arxiv.org/pdf/2208.13644#page=3) to obtain precisely the proposal's ray set up to phases and ordering. [Vlasov's communication scheme, Eq. (2) and Table III](https://arxiv.org/pdf/2503.18431) gives the 40 bases and conjugate-basis entanglement. The proposed two-block extension and its score are the points to distinguish.
* **Comparable loss convention.** [Vértesi, Pironio and Brunner](https://arxiv.org/pdf/0909.3171#page=3) derive the symmetric four-dimensional limiting value \((\sqrt{5}-1)/2\). Their \(1/N\) family has one ideal detector. [Gonzales-Ureta, Predojević and Cabello, Eq. (19)](https://arxiv.org/pdf/2207.08850#page=5) report 0.8421 for the four-dimensional KS18 example.
* **Same local dimension.** [Márton, Bene and Vértesi, Tables II and III](https://arxiv.org/pdf/2103.10413#page=11) report 0.7399 for three qubit copies on one pair in the symmetric case. Their 0.5183 at three copies and conjectural 0.4584 at four refer to one ideal side. [Xu et al., §4.3](https://arxiv.org/pdf/2205.05098#page=12) report about 0.730 for Pauli-240 in dimension eight. Their product number 0.389 uses local dimension \(8^3\). [Miklin et al., v4, p. 4](https://arxiv.org/pdf/2204.11726#page=4) find no threshold improvement for two, three or four copies in their penalized CHSH example.
* **Genuine symmetric examples below half already exist.** [Xu et al., §§3.2.2–3.2.5](https://arxiv.org/pdf/2205.05098#page=8) give approximately 0.407 at dimension 28 and 0.326 at 32. Their dimension-16 value around 0.516 is proved and their proposed 0.415 depends on a conjectured independence number. Their [§6.2.5](https://arxiv.org/pdf/2205.05098#page=20) also provides precedent for matching a Bell witness to a symmetry-averaged local decomposition.
* **Different settings for low efficiencies.** [Sekatski et al.](https://arxiv.org/abs/2502.12241) and [Chaturvedi, Pawłowski and Farkas](https://arxiv.org/abs/2504.17621) use routing and distinguish a distant device from a near device. [Zhang, Wang and Chen](https://arxiv.org/abs/2612.26335) study joint measurements across many copies, including one-sided erasure. These resources and target statements differ from equal erasure of both entire systems on one pair. [Xinyu Xu et al., §4](https://arxiv.org/pdf/2609.12604#page=20) optimize fallback choices in several games. I found no matching sub-half example there.

The strongest defensible claim from this review is the explicit theorem for the stated correlations. Any claim of priority should retain the dimension, equal-loss convention, and “to our knowledge” qualification. No evidence here supports general dimension optimality or a practical loophole-free implementation.
