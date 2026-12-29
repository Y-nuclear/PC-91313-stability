# Quantitative stability for a periodic domino wave

**YNuclear** · Independent Researcher

[Read the ten-page proof](stability.pdf) · [LaTeX source](stability.tex) · [Work log](log.md) · [Physics Commons PC-91313](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91313)

**Answer.** In the stated dense, hinged, perfectly plastic model, no periodic gap pattern beats the fastest uniform row. Equality occurs exactly for p = 1 almost everywhere.

**Prior work.** Zongzheng Zhang submitted the full yes/no comparison and its equality case in [issue 13556](https://github.com/OpenRSI-Foundation/physics-commons/issues/13556) before this extension. We reproduced all six checks in [the pinned supporting materials](https://github.com/ZZongzheng0918/OpenRSI-Physics/tree/f02c92b8d5ee01749dd4028d9788650f3eb105d3). The analytical audit and separate implementations of the center and exterior tests found no substantive flaw. At the last public lookup the issue had an automated intake acknowledgement and was absent from the accepted-solutions index. This package is an AI-assisted research draft for expert review.

## Added results

Put $h=L-1$ and $\mathcal A=P^{-1}\int_0^P h^2/L\,dx$, using the wake length L defined by the problem. We construct a higher-degree polynomial certificate proving

$$
 C[p]-1\ \ge\ \mathcal A/100
$$

for all admissible periods, layer counts, contrasts and means. A reverse estimate gives $C[p]-1\le11\mathcal A$ when $\|h\|_\infty\le0.01$. The coefficient 1/100 is sufficient. We have not determined the largest possible coefficient.

For fixed P, the optimal time is approached exactly when the cumulative spacing agrees asymptotically with the unit profile on all cyclic intervals, uniformly. Equivalently the measures p(x) dx converge weakly to dx. Write d for the largest absolute integral of p − 1 over such an interval. For sufficiently small d the time penalty lies between a positive multiple of d³ and a positive multiple of d², with constants depending only on P. Both exponents are necessary. Section 9 also gives a two-sided estimate using a linear filter of p − 1, and Section 10 illustrates the difference between a uniform bias and two short opposite pulses.

The input is the dense-limit model of [Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/12102). The claims do not extend to finite-thickness corrections, initial pushes, or other contact laws.

## Verify locally

Use Python 3.11 or later with NumPy and SymPy. The tested environment used Python 3.13.5, NumPy 2.2.6 and SymPy 1.13.3. Keep assertions enabled. The new certificate works offline and requires no files from the earlier submission.

Run these in the directory containing this README.

```text
python -B verify.py
python -I -B near_checks.py
python -I -B v3_audit.py
python -I -B v3_algebra.py
python -B v3_tree.py
```

| Check | Purpose | Output |
|---|---|---|
| [verify.py](verify.py) and [certificate.py](certificate.py) | Construct the revised polynomials and prove the signs. All 648 center patches and 89,415 exterior nodes pass. | [Main run](verify-output.txt) |
| [near_checks.py](near_checks.py) | Check the averaged energy identity and scalar estimates in Sections 8–10. | [Local upper bound](near_checks-output.txt) |
| [v3_audit.py](v3_audit.py) | Independently differentiate the original storage, check the projection, compare both coordinate systems and recompute the center patches directly. | [Algebra and center](v3_audit-output.txt) |
| [v3_algebra.py](v3_algebra.py) | Rebuild the derivative, root coefficients and center test without importing the main certificate. | [Second construction](v3_algebra-output.txt) |
| [v3_tree.py](v3_tree.py) | Use the main traversal as a witness. Independently verify its exact geometry and coverage, reconstruct all 144,852,300 integer entries and directly cube every accepted coefficient pair. | [Tree audit](v3_tree-output.txt) |

The last command is the longest check. It expects v3_algebra.py, verify.py and certificate.py beside it. The checks establish the finite arithmetic, not a machine formalization of the continuum analysis. An expert should also review the terminal differentiation, moving history, comparison signs and passage from pointwise estimates to averages.

Rebuild the PDF by running `pdflatex -no-shell-escape -halt-on-error stability.tex` twice with TeX Live and the packages in the preamble. The disabled EPS converter may issue a harmless warning. The figure is drawn directly in TikZ.

## Relationship to the prior proof

- [Original proposing note](https://github.com/DelicateNorman/domino-spacing-wave/blob/07f3b973be54220ad4c3fae64e2cb280067dd684/proof.md) for the model and front identities.
- [Zongzheng Zhang's main proof](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/f02c92b8d5ee01749dd4028d9788650f3eb105d3/profile11_full.md) for the stored past quantity, projection, single-crossing tests and polynomial reduction.
- [Zhang's center appendix](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/f02c92b8d5ee01749dd4028d9788650f3eb105d3/domino10_center.md) for the radial argument. The [local replay transcript](zhang_replay.txt) concerns that submission, whose own replay uses Python and Node. It is separate from the new certificate.

The new proof uses 22 decimal coefficients, a quartic F, cubic T, a new rational matrix H and the added term in Z needed to control the physical mean of h²/L. It uses rational and integer tests on the new polynomials. Exploratory fitting with NumPy and SciPy is unnecessary for verification. OpenAI Codex and four additional Codex agents assisted with research, calculations, independent checks and writing. No human credit details or consents are assumed.
