# A Bipartite Bell Test Below 50% Detection Efficiency in Local Dimension Eight

**Summary.** One eight-dimensional quantum system per party, 80 projective measurements per side, and five recorded outcomes per measurement suffice for a two-party Bell violation at equal independent detection efficiency $\eta = 0.499$, with no discarded trials. Over the one-parameter family ($\epsilon > 0$) of merged five-outcome correlations, the exact critical efficiency infimum is **$933/1871 \approx 0.4986638161$**, approached as $\epsilon \downarrow 0$. At the explicit rational point $\epsilon = 1/1024$, the critical efficiency is **$956325/1916842 \approx 0.4989065$**, giving a strict violation at $\eta = 499/1000$.

This is an extremal theoretical theorem rather than an experimental proposal. At $\epsilon = 1/1024$ and $\eta = 0.499$, the stated Bell score tolerates only $\approx 3.08 \times 10^{-11}$ white noise in the input state, and any fixed-budget test of the merged five-outcome data at false-positive probability $10^{-6}$ and $90\%$ power requires at least $971{,}601{,}747{,}180{,}810$ pairs.

## 1. State, measurements, and loss model

Let $\{v_0, \dots, v_{39}\} \subset \mathbb{C}^4$ be the 40 Witting rays (the four standard basis vectors together with the 36 normalized vectors obtained from $(0,1,1,1)$, $(1,0,1,-1)$, $(1,-1,0,1)$, $(1,1,-1,0)$ by multiplying the second and third nonzero coordinates by $\omega^a, \omega^b$ for $\omega = e^{2\pi i/3}$ and $(a,b) \in \{0,1,2\}^2$). These 40 rays form 40 orthonormal tetrads (bases) $\mathcal{B}$, each ray appearing in 4 bases and each basis disjoint from exactly 27 others. Every distinct non-orthogonal pair of rays satisfies $|\langle u, v \rangle|^2 = 1/3$.

On $\mathbb{C}^8 \otimes \mathbb{C}^8 \cong (\mathbb{C}^4 \otimes \mathbb{C}^2)^{\otimes 2}$, define the normalized state for $\epsilon > 0$:
$$|\psi_\epsilon\rangle = \frac{1}{2\sqrt{1+\epsilon^2}}\left(\epsilon \sum_{i=0}^{3} |i,0\rangle|i,0\rangle + \sum_{i=0}^{3} |i,1\rangle|i,1\rangle\right).$$
For each tetrad $A \in \mathcal{B}$, define two 5-outcome projective measurements per party, labelled $P_A$ and $F_A$ (80 settings per side):
- **Alice $P_A$:** four rank-1 projectors onto $(v, 0)$ for $v \in A$, completed by the rank-4 orthogonal complement (outcome 5).
- **Alice $F_A$:** four rank-1 projectors onto $(v, \sqrt{\epsilon}\,v)/\sqrt{1+\epsilon}$ for $v \in A$, completed by the rank-4 complement (outcome 5).
- **Bob $P_B, F_B$:** complex conjugates of Alice's vectors, with a relative minus sign on the lower block of $F_B$, i.e. $(\bar{v}, -\sqrt{\epsilon}\,\bar{v})/\sqrt{1+\epsilon}$ (using the vanishing-amplitude cancellation mechanism introduced in Vértesi, Pironio, and Brunner, 2010, Appendix A).

Each party independently suffers erasure of the entire local system with probability $1 - \eta$; erasures are merged into outcome 5 (the unmarked default) with no post-selection. Inputs are chosen freely, and no noncontextuality restriction is imposed on classical models: a deterministic local response may assign different outcomes to the same ray in different bases.

Write $h = 1/(1+\epsilon)$, $q = \epsilon^2/[4(1+\epsilon^2)]$, and $G_{uv} = |\langle u, v\rangle|^2$. Including all four detection cases ($\eta^2$, both $\eta(1-\eta)$ one-sided losses, and $(1-\eta)^2$ double losses), the marked single-outcome probabilities are $\eta q$ (for $P$) and $\eta q/\epsilon$ (for $F$), while marked joint probabilities are $\eta^2 q G_{uv}$ ($PP$), $\eta^2 q h G_{uv}$ ($PF$ and $FP$), and $0$ ($FF$, by exact cancellation $\epsilon - \sqrt{\epsilon}\sqrt{\epsilon} = 0$).

## 2. The Bell functional and quantum value

Set $C = 33588$. Define a linear Bell functional $B$ over the merged five-outcome probabilities (default outcome 5 always carries coefficient $0$):
- **Single-mark marginals:** $-C$ on every Alice $P$ mark and every Bob $P$ mark ($0$ on $F$ marginals).
- **Joint $P, P$:** $-2C = -67176$ if $u \perp v$; $-369$ if $u = v$; $+3732$ if $u \not\perp v$ ($u \neq v$) and the two bases are disjoint; $-3528$ if $u \not\perp v$ ($u \neq v$) and the two bases intersect.
- **Joint $P, F$ and $F, P$:** $-C = -33588$ if $u \perp v$; $+1244$ if $u \not\perp v$ and the bases are disjoint; $0$ if $u \not\perp v$ and the bases intersect.
- **Joint $F, F$:** $-C = -33588$ for all ray pairs.

Direct summation over all $80^2 \times 5^2 = 160{,}000$ entries (verified in exact rational arithmetic in [verifier-1/born.py](verifier-1/born.py) and [verifier-2/quantum.py](verifier-2/quantum.py)) yields
$$B_Q(\epsilon, \eta) = 320 \cdot 33588 \cdot q \cdot \eta \left[\eta\left(\frac{938}{933} + h\right) - 1\right].$$
Thus $B_Q > 0$ whenever $\eta > 1/(938/933 + h)$. At $\epsilon = 1/1024$ and $\eta = 499/1000$, $B_Q = 804598578/3358723203125 > 0$; at $\epsilon = 1/256$ and $\eta = 1/2$, $B_Q = 253440/16843009 > 0$. As $\epsilon \downarrow 0$, $h \uparrow 1$ and the threshold approaches $933/1871 \approx 0.4986638161$.

## 3. Classical bound via the closure lemma

**Lemma (Reduction to Galois-closed non-orthogonal pairs).** *Every deterministic local strategy $(a, b) \in \{1,\dots,5\}^{80} \times \{1,\dots,5\}^{80}$ has score $B(a,b)$ bounded above by the score of a strategy in which Alice outputs only $P$ marks with labels in $U$, Bob outputs $P$ and $F$ marks with labels in $V = N(U)$ (where $U = N(V)$ and $N(S)$ is the set of rays non-orthogonal to every ray in $S$), every pair across $U \times V$ is non-orthogonal, and Bob marks every $F$ basis meeting $V$.*

*Proof.* Because $B$ contains no same-side quadratic terms, removing any single mark changes the score purely by its own linear term plus its cross-terms with the opposite party. Each tetrad is disjoint from exactly 27 other tetrads.

1. **Eliminating two-sided $F$ marks.** Suppose both Alice and Bob output at least one $F$ mark. Any Alice $F$ mark receives $-33588$ from at least one Bob $F$ mark and at most $+1244$ from each of at most 27 disjoint Bob $P$ bases, for a net contribution at most $27 \cdot 1244 - 33588 = 0$. Deleting all Alice $F$ marks cannot decrease the score. By party symmetry, we may assume Alice outputs no $F$ marks.
2. **Eliminating orthogonal cross-pairs.** Suppose Bob outputs a $P$ mark orthogonal to at least one Alice $P$ mark. That Bob $P$ mark receives $-33588$ (single), $-67176$ (at least one orthogonal $P,P$ pair), and at most $+3732$ from each of at most 27 disjoint Alice $P$ bases, for a net contribution at most $-33588 - 67176 + 27 \cdot 3732 = 0$. Similarly, any Bob $F$ mark orthogonal to an Alice $P$ mark receives $-33588$ plus at most $27 \cdot 1244 = 33588$, net $\le 0$. Deleting all such Bob marks cannot decrease the score and introduces no new pairs.
3. **Galois closure.** Let $S$ be Alice's remaining $P$ label set, $V = N(S)$, and $U = N(V)$. Every surviving Alice label lies in $U$ and every surviving Bob label lies in $V$, with every $(u, v) \in U \times V$ non-orthogonal.
4. **Context-level coupling independence & greedy $F$ filling.** Consider any Alice $P$ context $A$ meeting $U$ and Bob $P$ context $B$ meeting $V$. If $A \cap B \neq \varnothing$, any shared ray $r \in A \cap B$ is orthogonal to all other rays in $A$ and $B$, so non-orthogonality across $U \times V$ forces $A \cap U = B \cap V = \{r\}$, fixing the $P,P$ coefficient to $-369$. If $A \cap B = \varnothing$, the chosen labels are distinct and non-orthogonal, fixing the $P,P$ coefficient to $+3732$. Likewise, every eligible Bob $F$ mark contributes only nonnegative $P,F$ terms ($+1244$ on disjoint Alice $P$ contexts, $0$ on intersecting ones), so marking every $F$ basis meeting $V$ maximizes the score. $\square$

The Galois closure lattice of the 40 Witting rays has exactly **858,300** pairs $(U, N(U))$, decomposing into **89** orbits under the 51,840-element incidence automorphism group (verified in [verifier-1/local.py](verifier-1/local.py) and [verifier-2/orbits.cpp](verifier-2/orbits.cpp)). Unpruned exact integer optimization over all 89 orbits (730,268,450 subsets in Gray order in `verifier-1`), as well as solving all **858,300** pairs individually without symmetry in [verifier-2/allpairs2.cpp](verifier-2/allpairs2.cpp), proves $\max_{(a,b)} B(a,b) = 0$ (attained by the all-default strategy).

*Sensitivity control:* Increasing the disjoint non-orthogonal $P,P$ coefficient from $+3732$ to $+3733$ produces classical maximum $+486$. (Note: for that perturbed functional the orthogonal-pair bound in step 2 relaxes by $+27$; [verifier-2/ctrl486.cpp](verifier-2/ctrl486.cpp) checks directly that strategies containing an orthogonal pair score at most $-228{,}951$, confirming $+486$ is the exact perturbed maximum.)

## 4. Exact local hidden-variable model and tightness

The exact tightness claim applies specifically to the merged five-outcome distributions of Section 1 (where missed detections are merged into outcome 5). Recording missed detections as a separate sixth outcome is left open.

Writing $\rho = 938/933$, $h_0 = 178/311$, $r_0 = \rho + h_0 = 1472/933$, and $t = 1/\epsilon = h/(1-h)$, the five symmetry-averaged deterministic seed strategies specified in [proposal/PROPOSAL.md](proposal/PROPOSAL.md) (with uniform one-sided filling and residual all-default mass) reproduce all 160,000 merged entries with nonnegative probabilities summing to at most 1 across three regions covering all $\epsilon > 0$:
1. **$h \ge h_0$ ($0 < \epsilon \le 133/178$):** Exact reproduction at $\eta = 1/(\rho + h)$ (with total probability mass bounded strictly below $1$ by $\lambda(3262/933 + 8rt) \le (3262/933)/(4r_0^2) + 1/r_0 < 1$).
2. **$1/2 \le h \le h_0$ ($133/178 \le \epsilon \le 1$):** Exact reproduction at $\eta = 1/2$ by independently thinning the $F$ responses by $h/h_0$, with total mass $\le 16 + 16t \le 16(1+t^2)$.
3. **$0 < h \le 1/2$ ($\epsilon \ge 1$):** Exact reproduction at $\eta = 1/2$ using seeds 1–3 and copying Bob's $P$ responses onto $F$ with probability $2h$; $(16(1+t^2) - \text{mass})(1+t) > 1 - 3t + 16t^3 = 1/2 + (4t-1)^2(t+1/2) > 0$.

Independent local erasure extends locality to all smaller $\eta$. Together with Section 2, this establishes $933/1871$ as the exact, unattained efficiency infimum for the entire merged five-outcome family.

## 5. Noise sensitivity and statistical lower bound

For this fixed inequality and measurements, the white-noise visibility cutoff $(1-a)|\psi_\epsilon\rangle\langle\psi_\epsilon| + a I_{64}/64$ is $a = 2816/1460979446485 \approx 1.93 \times 10^{-9}$ at $(\epsilon = 1/256, \eta = 1/2)$ and $a = 1433264/46529035259596039 \approx 3.08 \times 10^{-11}$ at $(\epsilon = 1/1024, \eta = 0.499)$.

By constructing an explicit nearby local null $L$ matching all single-party marginals and replacing $\eta^2$ by $\eta \eta_{\text{crit}}$ in joint marks, the chain rule for KL divergence and data processing yield a lower bound on the number of trials required by **any** (even adaptive) fixed-budget test of the merged correlations with type-I error $\le 10^{-6}$ and power $\ge 0.90$ ([verifier-1/evidence.py](verifier-1/evidence.py)):
- At $\epsilon = 1/256, \eta = 1/2$: at least **$3{,}934{,}329{,}950{,}228$** pairs.
- At $\epsilon = 1/1024, \eta = 499/1000$: at least **$971{,}601{,}747{,}180{,}810$** pairs.

## References

- T. Vértesi, S. Pironio, and N. Brunner, *Closing the detection loophole in Bell experiments using qudits*, Phys. Rev. Lett. **104**, 060401 (2010), [arXiv:0909.3171](https://arxiv.org/abs/0909.3171).
- I. Márton, E. Bene, and T. Vértesi, *Bounding the detection efficiency threshold in Bell tests using multiple copies of the two-qubit maximally entangled state*, Phys. Rev. A **104**, 052210 (2021), [arXiv:2103.10413](https://arxiv.org/abs/2103.10413).
- Z.-P. Xu, J. Steinberg, J. Singh, A. J. López-Tarrida, J. R. Portillo, and A. Cabello, *Graph-theoretic approach to Bell experiments with low detection efficiency*, Quantum **7**, 922 (2023), [arXiv:2205.05098](https://arxiv.org/abs/2205.05098).
- N. Miklin, A. Chaturvedi, M. Bourennane, M. Pawłowski, and A. Cabello, *Exponentially decreasing critical detection efficiency for any Bell inequality*, Phys. Rev. Lett. **129**, 230403 (2022), [arXiv:2204.11726](https://arxiv.org/abs/2204.11726).
- M. Waegell and P. K. Aravind, *The Penrose dodecahedron and the Witting polytope are identical in $\mathbb{CP}^3$*, Phys. Lett. A **381**, 1853 (2017), [arXiv:1701.06512](https://arxiv.org/abs/1701.06512).
- A. Yu. Vlasov, *Quantum communication using the Witting configuration* (2025), [arXiv:2503.18431](https://arxiv.org/abs/2503.18431).
