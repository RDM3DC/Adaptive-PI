# adaptive-pi-geometry

![CI](https://github.com/RDM3DC/Adaptive-PI/actions/workflows/ci.yml/badge.svg)
![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)
![Python](https://img.shields.io/badge/python-3.10_|_3.11_|_3.12-blue)

A lightweight Python library + reference spec for **Adaptive \u03c0 (\u03c0\u2090)** geometry: a unifying framework that reduces to Euclidean geometry when curvature \u2192 0 and extends gracefully to curved/inhomogeneous settings using first\u2011order Gauss\u2013Bonnet corrections.

---

## Why this repo exists

* **Goal:** Provide clean, testable primitives for \u03c0\u2090 so others can *use* and *verify* the framework on classic Euclidean (IMO-style) problems, then turn the \u201ccurvature dial\u201d to see controlled deviations.
* **Philosophy:** Everything here must (1) recover standard Euclidean results when `K(x,y) = 0`, and (2) make curvature effects explicit and composable.

---

## Repository structure

```
adaptive-pi-geometry/
├─ README.md
├─ LICENSE
├─ pyproject.toml
├─ .gitignore
├─ docs/
│  ├─ SPEC.md
│  ├─ IMO-translation-guide.md
│  ├─ inversion.md             # curvature-aware power & inversion
│  └─ advanced-primitives.md   # Ceva/Menelaus, Miquel, nine-point, etc.
├─ src/
│  └─ pi_a/
│     ├─ __init__.py
│     ├─ core.py              # \u03c0\u2090 primitives: angle sum, cyclicity, flux integrals
│     ├─ geometry.py          # basic constructions & helpers
│     ├─ models.py            # curvature fields (K) + convenience wrappers
│     ├─ inversion.py         # power & tangent-sector flux
│     ├─ ceva.py              # trig Ceva with flux correction
│     ├─ menelaus.py          # trig Menelaus (vertex form) with flux correction
│     ├─ circumcurve.py       # balanced circumcurve center heuristic
│     ├─ miquel.py            # Miquel point refinement
│     ├─ ninepoint.py         # nine-point curve via balanced center
│     ├─ projective.py        # cross-ratio (first-order invariant)
│     ├─ cyclic.py            # cyclic quadrilateral opposite angles
│     └─ geodesics.py         # geodesic circle sampler (Euclidean proxy)
├─ examples/
│  ├─ example1_orthocenter_reflection_pi_a.py
│  └─ example2_ceva_trig_pia.py
└─ tests/
   ├─ test_flat_limit.py
   ├─ test_cyclicity_balance.py
   └─ test_ceva_trig_pia.py
```

---

## Installation and Running

1. **Clone and enter the repo**

   ```bash
   git clone <repo-url>
   cd adaptive-pi-geometry
   ```

2. **Create & activate a virtual environment**

   ```bash
   python -m venv .venv
   source .venv/bin/activate  # Windows: .venv\Scripts\activate
   ```

3. **Install and test**

   ```bash
   pip install -e .
   pytest -q
   ```

4. **Run an example**

   ```bash
   python examples/example1_orthocenter_reflection_pi_a.py
   ```

```python
# Minimal usage
from pi_a.core import triangle_angle_sum_pia, is_pia_cyclic
from pi_a.models import ConstantCurvature

A, B, C = (0.0, 0.0), (1.0, 0.0), (0.2, 0.8)
K = ConstantCurvature(0.0)   # Flat: \u03c0\u2090 \u2192 \u03c0
S = triangle_angle_sum_pia(A,B,C, K)
print(S)  # ~ math.pi

# Check \u03c0\u2090-cyclicity for quadruple (recovers Euclidean cyclic test when K=0)
D = (0.9, 0.2)
print(is_pia_cyclic(A,B,C,D, K))
```

---

## Design guarantees

* **Flat\u2011limit exactness:** With `K(x,y) \u2261 0`, all \u03c0\u2090 primitives reduce to classical Euclidean identities.
* **First\u2011order correctness:** For small/slowly\u2011varying curvature, results match Gauss\u2013Bonnet style corrections with integrated curvature flux through polygons/sectors.
* **Composability:** Angle sums, cyclicity, Ceva/Menelaus (trig form) expose the curvature terms explicitly so you can budget/trace deviations.

---

## Figures

Preview of solved or in-progress configurations (if asset images are present):

| Figure | Preview |
| --- | --- |
| Cross-ratio | <a href="cross_ratio.png"><img src="cross_ratio.png" width="160"/></a> |
| Ceva & Menelaus | <a href="ceva_menelaus.png"><img src="ceva_menelaus.png" width="160"/></a> |
| Cyclic quadrilateral | <a href="cyclic_quad.png"><img src="cyclic_quad.png" width="160"/></a> |
| Miquel point | <a href="miquel.png"><img src="miquel.png" width="160"/></a> |
| Nine-point circle | <a href="ninepoint.png"><img src="ninepoint.png" width="160"/></a> |

If not yet generated, these are placeholders for forthcoming visualization helpers.

---

## Solved Implementation Pack

Walkthrough (when added) will live in `docs/SOLVED_IMPLEMENTATION_PACK.md` (placeholder).

---

## Documentation

| Topic | Doc |
|-------|-----|
| Specification / axioms | `docs/SPEC.md` |
| IMO translation guide | `docs/IMO-translation-guide.md` |
| Inversion & power | `docs/inversion.md` |
| Advanced primitives (Ceva, Menelaus, Miquel, Nine-point, etc.) | `docs/advanced-primitives.md` |

---

## Phase results & large-scale reports

Small and medium-scale runs through Phase 14 with figures are included in this repository. Later phases are independent reports without shared artifacts and are marked as reported.

| Phase | n_primes | t_max | Δt | RMSE (band) | Unc. | Off-σ p | Zeros set | Status |
|------|---------|-------|----|-------------|------|---------|-----------|--------|
|15|1e9|22k|0.25|~0.08 (t>20k)|<0.05|4e-4|standard|reported|
|16|1e10|50k|0.20|9e-4 (t>50k)|<0.005|1e-8|Odlyzko|reported|
|17|1e11|101k|0.01|7e-5 (t>100k)|<0.001|1e-10|Odlyzko|reported|

---

## Accepted Proof Release Pack

The repo ships with a `paper_arxiv/` directory containing a camera-ready LaTeX skeleton and a `press_kit/` with a press release, FAQ, talking points, and slides outline. See `prize_checklist.md` for indicative prize-submission steps and `README_RELEASE.md` for integration notes.

---

## Roadmap

* **v0.2**: Explicit \u03c0\u2090 Ceva/Menelaus numerics (build sector/flux terms for split points).
* **v0.3**: Inversion and power\u2011of\u2011a\u2011point under \u03c0\u2090; adaptive circumcurves.
* **v0.4**: Geodesic circle model & better sector integration (adaptive radius profile).
* **v0.5**: Symbolic layer (SymPy) for first\u2011order expansions and human\u2011readable proofs.

---

Open Problems (IMO-flavored, Adaptive π)

We propose collecting geometry problems that are classically solved in Euclidean space but remain open or only partially understood under πₐ corrections:

Trig-Ceva ⇔ Trig-Menelaus DualityVerify whether the exponential flux correction factor preserves the equivalence between Ceva concurrency and Menelaus collinearity.

Miquel Point StabilityFor a quadrilateral, the Miquel point lies on all four circle intersections. Does a πₐ-perturbed version exist with bounded first-order drift?

Nine-Point Circle GeneralizationDefine an adaptive π nine-point curve. Where is its center located under curvature fields? Is it close to Euler line in first order?

Projective Cross-Ratio DriftQuantify how cross-ratios of four collinear points deform under πₐ corrections. Can we prove bounded distortion?

Cyclic Quadrilateral AnglesClassical: opposite angles sum to 180°. Adaptive π: do they sum to πₐ + O(K)? How uniform is the correction across fields?


## AMG relative-metric research notation (2026-12-11)

For two SPD metrics g,h, S_g=(g^{-1}h)^{1/2}, M_g=log S_g and Pi_a^rel=pi exp(M_g) define a qualified relative-metric branch, separate from historical scalar pi_a and optical Pi_a=pi J/r. This does not replace classical pi, alter existing circumference or phase definitions, or introduce an API.

[Canonical AMG symbol extension](https://github.com/RDM3DC/canonical-core/blob/a48d648a5f6387ae9512f027520c84869c34535f/docs/amg-symbol-registry-v1.md) · [AMG01–06 research record and corrected negative results](https://github.com/RDM3DC/Groks-Matrix-PI_a/blob/29c20648f56035a9bb7132895998fc9c1534b029/README.md). AMG05: 10/10 restricted smooth-near-repeat checks; AMG06 corrected: 6/9, zero successful recoveries in 192 probes, all three efficiency/generalization targets failed. These are synthetic scalar solver results, not new geometry or physics.
