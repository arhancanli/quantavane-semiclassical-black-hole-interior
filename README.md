# Solutions of the semiclassical Einstein equation near the interior of a Schwarzschild black hole

**Arhan Canli** (Quantavane). Preprint, 24 December 2026, version 1.0: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed.

## The question
The semiclassical Einstein equation G_ab = 8πG⟨T_ab⟩ couples a classical metric to quantum fields in a state. Exact solutions are known mainly for static and for isotropic metrics. Are there solutions close to the interior of a Schwarzschild black hole, and does the condition of Penrose's singularity theorem hold in them?

## What was known before
- **K. Sanders** ([arXiv:2007.14311](https://arxiv.org/abs/2007.14311)), **J. Zschoche** ([arXiv:1303.4992](https://arxiv.org/abs/1303.4992)), **T.-P. Hack** ([arXiv:1306.3074](https://arxiv.org/abs/1306.3074)): the method of this paper, a given metric to which the state is fitted, for the static universe R × S³ and for isotropic metrics.
- **A. Strohmaier** ([arXiv:2508.00487](https://arxiv.org/abs/2508.00487), Section 4.3 and Theorem 40; see also [arXiv:2611.12488](https://arxiv.org/abs/2611.12488)): Hadamard states for smooth families of metrics. The larger part of our Lemma 3 is there. We add metrics that change on a non-compact set and the comparison with the truncated parametrix, which the stress tensor needs.
- **S. Jiang, J. Jiang** ([arXiv:2607.04386](https://arxiv.org/abs/2607.04386)): the stress tensor on the fixed Schwarzschild interior. Its leading part at r = 0 is the same in every Hadamard state and, for minimal coupling, positive in all null directions. **F. R. Villatoro** ([doi:10.5281/zenodo.22011858](https://doi.org/10.5281/zenodo.22011858)) obtained the same leading part independently for the Unruh and the Hartle–Hawking state.
- **W. A. Hiscock, S. L. Larson, P. R. Anderson** ([gr-qc/9701004](https://arxiv.org/abs/gr-qc/9701004)): back reaction in the Schwarzschild interior to first order, with approximate stress tensors.
- **J. Arrechea, S. Liberati, M. Spadafora** ([arXiv:2608.03538](https://arxiv.org/abs/2608.03538)): the stress tensor of the in-vacuum in trapped regions of black holes with an inner horizon, in two-dimensional collapse models on a given background.
- **B. A. Juárez-Aubry, S. K. Modak** ([arXiv:2110.01719](https://arxiv.org/abs/2110.01719)): solutions without homogeneity for the conformally coupled field on conformally static metrics.
- **C. Dappiaggi, V. Moretti, N. Pinamonti** ([arXiv:0907.1034](https://arxiv.org/abs/0907.1034)): the Unruh state on the exterior, the horizon and the interior, and its Hadamard property.

## What this paper proves
N free massless minimally coupled scalar fields, any fixed values of the renormalisation constants, Λ = 0.
1. **Theorem 1.** Let ω* be a Hadamard state on the fixed Schwarzschild interior that is invariant under rotations and under the translations and the reflection of the axis. For each slab r₁ < r < r₂ inside (0 < r₁ < r₂ < r_s) and all small GN/r_s² there is a solution of the full equation on the slab: a homogeneous metric that differs from the Schwarzschild metric by O(GN), and a Hadamard state whose stress tensor per field is that of ω* up to O(GN). One example of ω* is the Unruh state, averaged over the reflection.
2. **Theorem 2.** For each trapped sphere r = r_S in the slab there is an ω* for which the solutions have R(v,v) < 0 for all causal vectors v on this sphere and in a layer around it. So the condition of Penrose's theorem fails on the trapped sphere itself. If the slab is cut down to the layer, the condition holds at no point.
3. **Remarks for singularity theorems** that rest on quantum energy inequalities ([A. Canli, version 3.2](https://github.com/arhancanli/quantavane-semiclassical-singularities)): their hypotheses are consistent with a failure of Penrose's condition; the constant C₁ in its Theorem 1(a) is at least 2, and the number 5.6 in its Theorem 22 cannot be replaced by a number below 2; classical matter that satisfies the null energy condition can be added.

## What it does not prove
- No horizon, no star, no exterior region, no collapse and no evaporation. The spacetime is a slab of the homogeneous region inside, cut off by hand at r₁ and r₂. It is extendible, and its geodesics are incomplete because of the cut.
- Nothing about r₁ → 0 for fixed GN. Theorem 2 does not contradict the result of Jiang and Jiang: the sphere is fixed first and the state is chosen after it. Further inside, for small r₁ and then small GN, the same solution has R(k,k) > 0. The failure of Penrose's condition near r_S is no sign that the singularity is avoided.
- The violation is of the order GN: for one field and r_s = 3 km, R(k,k) r_s² is a number that we do not compute times 3·10⁻⁷⁷. On the slab itself no quantum inequality is needed.
- The metric is found first and the state is fitted to it. Nothing is said about an initial value problem, uniqueness or stability. The state of Theorem 2 is chosen to show the effect.
- None of the constants is computed.

## Program
Python 3.9 or newer with numpy and sympy. `programs/interior.py` ends with one line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1. It takes a few seconds. No step of a proof rests on it.

It checks with exact formulas the Einstein tensor, the conservation law and the Schwarzschild metric, and in floating point the transformation operator of Lemma 4, Lemma 4 from end to end with prescribed density and pressure, the behaviour of the modes at large frequency, the sums over the squeezed modes, the affine length 2/θ₀, and that the coefficients of Jiang and Jiang satisfy the conservation law. Six controls, that is wrong statements, have to be rejected.

## Search for earlier work
We read by title, in part after a filter by words, the papers that cite Sanders 2020, Juárez-Aubry and Modak 2021, Hiscock, Larson and Anderson 1997, Fewster and Kontou 2021 and Freivogel, Kontou and Krommydas 2020, the arXiv lists of November and December 2026 (gr-qc, math-ph, hep-th), titles in INSPIRE, DataCite and HAL, and names of GitHub repositories. We did not find Theorems 1 and 2 there. Not searched: MathOverflow, Semantic Scholar, the preprint servers Hexagon and Zenodo themselves, branches of repositories, the papers that cite Strohmaier 2025, Jiang and Jiang 2026 and Bolokhov, Bronnikov and Skvortsova 2018. No statement on priority is made.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
