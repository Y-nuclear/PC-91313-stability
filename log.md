# PC-91313 continuation, 2026-12-29 UTC

## 15:00–15:03  Change in prior work

A new search of the public repository for PC-91313 found Zongzheng Zhang's full solution claim in issue 13556. At the check, it had an intake acknowledgement only. No accepted entry appeared in the results index. Pinned commit f02c92b8d5ee01749dd4028d9788650f3eb105d3 was used for the proof and scripts. Four local agent assignments cover the existing short and global drafts, the new analytic reduction, its center certificate and its exterior check. The main task changed to verification and quantitative improvement.

After inspecting the source files, ran python -I -B replay.py from the pinned materials, using Python 3.13.5 and Node 24.11.1. All six commands agreed with the author's saved transcripts. See zhang_replay.txt. The center has 197 accepted patches, depth 5, and the exterior tree has 75,655 nodes at depth up to 37.

## 15:04  Target

Retain a multiple of L(L-1)^2 before averaging in the cumulative gap variable. Since L_x=1-pL², its integral there is exactly the physical integral of (L-1)^2/L. Seek a quantitative global comparison, with a separate reproducible certificate and explicit credit for the prior method.

## 15:04–15:12  Search and sign verification

In exploratory SciPy calculations the original thirteen coefficients gave a small margin, around 0.0035 after normalization on one comparison family. Added the quartic terms of F and cubic terms of T, fitting 22 coefficients using linearized cube-root inequalities in successive linear programs. The first set of new coefficients failed the local test even after shrinking the center box. Added samples from minimizing the normalized gap over the center variables. The next fit passed the radial check after reducing the center radii by a factor 3/4. The candidate 1/75 left an unresolved exterior box near L=0.83203. No physical counterexample follows from that failure. Fixed the coefficient at 1/100. The fit is not used in the proof.

The independent rational construction checks a rounded four-decimal Gram inverse by a positive-semidefinite majorant, obtains X,Z directly in both coordinate systems, and verifies the chosen global stability coefficient. The exterior uses a single directed rounding per midpoint subdivision and a piecewise-linear upper bound for cubing. The center passed in 648 patches and the exterior in 89,415 nodes. The geometry functions from the exterior audit were adapted to the new calculation. Launched separate agent reviews of the new certificate.

## 15:12–15:14  Sharp near-minimizer consequences

The first two history projections and the periodic energy equation give an upper bound comparable to the same defect when L stays close to one. At fixed period the resulting near-optimality criterion is weak convergence of the gap measures. The filter solving u'+2u=p-1 gives a norm in the original input. Two short adjacent opposite pulses illustrate why a bound based on maximal cumulative discrepancy can be only cubic from below, while constant shifts give quadratic cost.

## 15:14–15:24  Derivation, audits and reproduction

The analytic reviewer obtained the local upper constant 11 by exploiting the cancellation between the first two projected moments. The raw derivative reconstruction and independent center audit matched all polynomial coefficients. The second arithmetic audit regenerated every exterior net with unbounded integers, checking all child entries, corners, exclusions and center transfers. The saved logs include two independently reconstructed center margins. Reproduced locally from this directory with Python 3.13.5, SymPy 1.13.3 and NumPy 2.2.6.

~~~text
python -B verify.py
python -I -B v3_audit.py
python -I -B v3_algebra.py
python -B v3_tree.py
python -I -B near_checks.py
pdflatex -no-shell-escape -halt-on-error stability.tex
~~~

The 89,415-node run contained 18,318 polynomial leaves, 26,319 geometric exclusions and 71 center transfers, with maximum depth 38. The direct arithmetic replay checked 144,852,300 integer entries. The reverse estimate, Fourier comparison and discrepancy bounds passed the scalar checks. The graph shows the two analytic examples of Section 10. Rendered and inspected all ten pages of the note.

The final public searches returned the proposal and issue 13556. The latter was open, with the intake acknowledgement, and there was no entry for PC-91313 in the accepted list. No publication was made. Local multi-agent checks are not expert acceptance or formal verification of every analytical step.
