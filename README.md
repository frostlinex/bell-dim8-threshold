# Symmetric Bipartite Bell Violation Below 50% Detection Efficiency in Local Dimension 8

Exact, computer-checked construction of a two-party, single-pair Bell test in local Hilbert-space dimension $d = 8$ that violates a Bell inequality at **49.9% symmetric detection efficiency** ($\eta_A = \eta_B = 0.499$), with limiting critical efficiency **$933/1871 \approx 0.4986638$** over the one-parameter family.

- **Setup:** Two parties, one entangled pair in $\mathbb{C}^8 \otimes \mathbb{C}^8$, 80 projective measurements per side, 5 recorded outcomes per measurement (missed detections merged into the 5th outcome, zero post-selection), equal independent erasure probability $1 - \eta$ on both sides.
- **Result:** For $\epsilon = 1/1024$ and $\eta = 499/1000$, the exact rational quantum score is $804598578/3358723203125 > 0$, while the exact deterministic classical maximum over all $5^{80} \times 5^{80}$ local strategies is $0$.
- **Tightness scope:** For the specified states and measurements with missed detections merged into outcome 5, an explicit local hidden-variable model reproduces all $80^2 \times 5^2 = 160{,}000$ entries at $\eta = 1/(938/933 + 1/(1+\epsilon))$ (and at $\eta = 1/2$ for $\epsilon \ge 1$), establishing $933/1871$ as the exact unattained infimum for these merged correlations. Recording no-clicks as a separate 6th outcome, or using other measurements or states in $d \le 8$, remains open.
- **Comparison:** To our knowledge, the best previously published symmetric two-party equal-loss threshold for $d \le 8$ is $61.8\%$ in $d = 4$ (Vértesi, Pironio, and Brunner, 2010), and the smallest previously proved local dimension below $50\%$ is $d = 28$ (Xu et al., *Quantum*, 2023).
- **Limits:** This is an extremal theoretical construction, not an experimental proposal. At $\eta = 0.499$ ($\epsilon = 1/1024$), the inequality tolerates only $\approx 3.08 \times 10^{-11}$ white noise, and any fixed-budget hypothesis test of these merged correlations at $\alpha = 10^{-6}$ and $90\%$ power requires at least $971{,}601{,}747{,}180{,}810$ pairs.

## Repository contents

- [note.md](note.md) — full mathematical write-up, including the closure lemma proved in prose, exact quantum and local-model proofs, and sensitivity/sample-complexity bounds.
- [proposal/](proposal/) — specification ([PROPOSAL.md](proposal/PROPOSAL.md)) and original integer verifier (`verify.py`, `extension.py`, `classical.cpp`).
- [verifier-1/](verifier-1/) — independent Gray-code verifier checking all 89 symmetry orbits (730,268,450 subsets), exact 160,000-entry Born table, local model, and sample-complexity lower bounds (`verify.sh`).
- [verifier-2/](verifier-2/) — second independent verifier written directly from `PROPOSAL.md` (`run.sh`), solving all **858,300** closure pairs individually without symmetry, verifying the closure lemma on 11,861 brute-forced sub-instances, checking all 160,000 exact Born and LHV entries, and running raw local-strategy searches.

## Reproduce all checks locally

Requires Python 3.10+ (standard library only, run with assertions enabled) and a C++17 compiler named `c++`. No third-party packages or external solvers are required.

```sh
sh verify_all.sh
```

Typical runtime: ~90 seconds total on an 8-core machine (`proposal`: ~5 s; `verifier-1`: ~20 s; `verifier-2`: ~60 s).

Please open an issue if you find an error or an earlier matching construction.
