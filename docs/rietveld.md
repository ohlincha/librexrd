# Rietveld refinement in LibreXRD

Code: `src/core/rietveld.h`, `src/core/rietveld.cpp`. Command line: `librexrd-cli --rietveld SCAN [--library] [--cif FILE]... [--grain UM] [--json]`.
Window: page Phases, **Refine ticked phases** (top right); tabs Refinement and Refinement details; after a refinement the
Summary shows the refined amounts and the peak-area ones move to Details. Help ▸ Instructions, Refinement (Rietveld).

## What it does

It fits the whole scan, point by point, with the patterns calculated from the crystal structures (CIFs) of the
phases found, and gives the amount of each phase (wt%, Hill & Howard), its cell and the quality of the fit.
No parameters are needed: it starts from the phases, the scan's wavelengths, slit and peak widths, refines
in a fixed order and stops by itself. Reference cards (lines only, no atoms) cannot be refined; such phases are named.

## Model

y_calc(2θ) = background(2θ) + Σ_phases S_p Σ_hkl I_hkl · LP(θ) · T_hkl · [Φ(2θ − 2θ₁) + R Φ(2θ − 2θ₂)]

- I_hkl = m |F|² / V²: multiplicity, structure factor from the sites of the CIF (all operators, occupancies,
  isotropic B: exp(−B s²), s = sin θ/λ), Waasmaier–Kirfel f₀ plus the dispersion f′, f″ of the tube where tabulated.
- LP = (1 + cos²2θ cos²2θ_M) / (sin²θ cos θ (1 + cos²2θ_M)); 2θ_M the monochromator angle when known (else 0).
- Reflections: every h k l that can reach the range (profile tails and the allowed cell change included), grouped by symmetry
  orbit (the phase's operators and Friedel mates; reflections that only happen to share d and |F|, such as 333 and 511 of an fcc
  metal, stay apart, so texture treats each family right). m|F|² is calculated again from f(s), f′, f″ and exp(−B s²) whenever
  the cell changes; the sums over the atoms are kept. After the refinement the list is checked against the refined cells and,
  if a reflection is missing, made again and the last step repeated. Profile tails are taken smoothly to 0 at their reach, and the
  cut profile is scaled back to unit area (a Lorentzian line keeps its whole intensity, as a Gaussian one does).
- Kα₁ and Kα₂ positions from the wavelengths, R = I(Kα₂)/I(Kα₁) from the file (0.5 by default).
- Peak positions: 2θ from the cell, plus zero error Z and sample displacement D·cos θ (degrees, as in the cell refinement).
- Φ: pseudo-Voigt of unit area, Thompson–Cox–Hastings widths: H_G² = U tan²θ + V tan θ + W, H_L = X tan θ + Y_p / cos θ
  (Y_p per phase: crystallite size), H and η from the TCH polynomial. Asymmetry: Rietveld's simple factor
  1 − P·sign(Δ)·Δ²/tan θ (bounded so that it stays positive).
- Background: Chebyshev polynomial over the range (6 terms by default).
- T_hkl: March–Dollase texture of one direction per phase, only when asked (step 4).
- Variable slit: the analysis already converts such counts to a fixed slit (÷ sin θ); the weights follow the
  converted variance (`Pattern::noise2`), so the refinement sees the counting statistics as measured.

## Least squares

Levenberg–Marquardt on χ² = Σ w (y − y_calc)², w = 1 / variance (1/y for counts). Scales and background terms have
analytic derivatives; the others are by central differences. Every parameter has bounds (cell ±3 %, zero ±0.5°,
widths ≥ 0, scale ≥ 0); a step that leaves them is cut back. A trial cell that is not a real one (metric not positive
definite) is rejected; derivatives are one-sided at that edge.

Converged: the undamped Gauss–Newton step from the end would lower χ² by at most t = max(0.05, 0.1 χ²/(N − P)) (weights
1/σ², so χ² rises by χ²/(N − P) for a parameter one scaled ESD off), i.e. every parameter is within about 0.3 of its scaled ESD
of the minimum (parameters at a bound, pushed out, and parameters the scan says nothing about left out); 0.05 is the floor for
a perfect fit. On real scans with thousands of points the fit often crawls along a long valley (correlated widths, cells of
minor phases): χ² falls by a hair each iteration while the undamped step, never accepted, predicts more. Such a step counts as
settled when the last three iterations together lowered χ² by less than t, or when no step lowers χ² and the predicted drop is
below 10 t. The relative tests apply only from the fourth iteration on. (Up to 0.3.1 the test was an absolute 0.05, which real scans almost never met.) An exact fit (χ² = 0) counts as converged; a step in which no parameter changes the pattern refines
nothing and is said so, not called converged. A step that ends without it is said so in its line (all iterations used, or no step lowered χ², and steps whose equations
could not be solved); the next step starts from there, and the result counts as settled only when the last step settled.

Singular normal matrix (parameters depending on each other, e.g. the same structure under two names): found by a rank-revealing
pass; no ESDs are given (n/a, null in the JSON), no amount is given with ±, the amounts of the phases concerned and of every
phase whose amount depends on their scales or cells (through the sum, all of them in a mixture) are not given, and a warning
names them (or says that the covariance could not be calculated when no dependence is found).
A parameter with no information at all (the cell of a phase whose scale went to 0) is left out of the covariance: its ESD is n/a,
and so is every quantity that depends on it (a derivative of exactly 0 does not count). The amounts' ESDs are propagated by
finite differences; a scale's step is taken relative to the scale that would give its phase the whole mixture, so a phase at
scale 0 and the phases beside it get proper ESDs.

Rwp = √(χ² / Σ w y²), Rexp = √((N − P) / Σ w y²), GOF = Rwp / Rexp.
ESD = √(C_jj · χ²/(N − P)), C the inverse of the normal matrix at the end. Successive residuals are correlated in
a powder pattern, so these ESDs are too small (Bérar & Lelann, J. Appl. Cryst. 24 (1991) 1–5): they are multiplied
by √((1 + ρ)/(1 − ρ)), ρ the lag-one correlation of the weighted residuals (a Durbin–Watson style correction).

## Order of refinement

1. scales and background (and the zero error when one phase is clear);
2. + cells, zero error and sample displacement;
3. + widths: W and Y_p first, then U, V, X and the asymmetry;
4. texture (only when asked, or when a phase's residuals call for it, later).
Atomic positions, occupancies and B stay fixed (experts, later).

## Amounts

Hill & Howard (J. Appl. Cryst. 20 (1987) 467–474): with S_p scaling m|F|²/V², the mass fraction is
w_p = S_p (ZM)_p / V_p / Σ S_i (ZM)_i / V_i  ((ZM) the mass of the cell content), divided by the Brindley factor (below). The
amounts are of the crystalline phases refined.

Uncertainty: the statistical ESD (the whole amount calculation, Brindley factors included, differentiated against every free scale
and cell value and propagated with the full covariance, times the correction for
correlated residuals above) is far smaller than the real error on weighed mixtures. The ± shown is √(ESD² + 0.5²) wt%: 0.5 wt% for
grain size, microabsorption, structure files and weighing, from the weighed round-robin mixtures. The statistical ESD alone is kept
in the JSON and in brackets in the text. Not covered: a phase not refined, strong texture, amorphous material.

## When the result is not reliable (it says so, with what to do)

Every warning has a stable id (JSON `id`) for programs: not-settled, singular, not-detected, uncertain-amount, few-own-lines,
texture, no-adp, no-dispersion, correlated, at-limit, misfit, not-refined.

- the last step did not converge: "the fit did not settle" (not-settled); parameters depend on each other (singular);
- a structure without B or U values: "B = 0.5 Å² was assumed" (the amount may be off by a few % of its value);
- a phase not ticked whose lines stand in the difference curve: "tick it in Phases found and refine again";
- detection: an amount not above 3 statistical σ: "not detected; take it as less than ..." (not-detected, with `limitWt` =
  amount + 2 × the ± shown); detected, but not above 2 × the ± shown: "detected; its amount is uncertain (x ± y wt%)", to be
  reported as detected with that amount and ±, not as "less than" (uncertain-amount);
- mol% in the window: from the formula or, without one, from the formula unit of the atom list (the cell content divided by the
  greatest common divisor of its atom counts); withheld for all phases when a phase with an amount has neither (one cell is
  never used as the unit beside formula units);
- a correlation above 0.9 between parameters of two phases (lines on top of each other): both amounts named;
- a phase with fewer than three lines of its own (not under another phase's lines);
- GOF above 2 with a stretch of the scan the fit misses: where (2θ) and what it may be (a phase not included,
  texture, an amorphous hump);
- a texture number below 0.7 or above 1.4: texture takes over, amount uncertain.

## Tested

- Calculated scans (`test_core testRietveld`; the same model makes and fits them, so these test the least squares, not the physics):
  one phase with a moved cell (cell, zero and widths recovered), two and three phases (amounts within 2 σ), sample displacement,
  variable slit, March–Dollase texture, a phase that is not there (named as not seen).
- The weighed mixtures 1a–1h of the IUCr CPD round robin (Madsen et al., J. Appl. Cryst. 34 (2001) 409–426; corundum, fluorite,
  zincite, 24 amounts), Brindley correction at 5 µm:

  | Method | mean error | rms | largest |
  |---|---|---|---|
  | Rietveld, built-in structures | 0.44 | 0.54 | 1.28 |
  | Rietveld, structures supplied with the round robin | 0.36 | 0.44 | 0.90 |
  | Peak-area amounts (this version) | 0.77 | 0.92 | 1.99 |
  | Peak-area amounts of LibreXRD 0.2.3 | | 1.09 | |

  (wt%.) The first version without the Brindley correction gave rms 0.71 (built-in structures). The participants of the round robin,
  who mostly refined the whole pattern, lay within 2.1 wt% of the weighed values on average.

## Microabsorption (Brindley)

A grain that absorbs more than the mixture around it gives weaker lines. Brindley (Philos. Mag. 36 (1945) 347; formula as used by
J. C. Taylor, Powder Diffr. 6 (1991) 2, eq. 2): tau_i = (1/V) ∫ exp(−(µ_i − µ̄) x) dV over the grain, µ̄ the linear absorption of the
solid mixture (from the volume fractions), x the path in the grain. LibreXRD takes a sphere and the path in and out at back reflection
(x = twice the depth along the beam), integrated numerically; for small contrast tau = 1 − 1.5 (µ_i − µ̄) R. Amounts are divided by
tau_i, µ̄ follows the corrected amounts. Grain diameter 5 µm by default (well-ground powder; Taylor found radii of about 5 µm for hand
grinding); `--grain UM` changes it, 0 switches it off. The factor of each phase is in the JSON (`brindleyTau`).

Weighed round-robin sample 1 (corundum, fluorite, zincite; Madsen et al. 2001), built-in structures, rms error of 24 amounts:
Rietveld 0.71 wt% without, 0.54 wt% with the correction (5 µm). The peak-area method does not apply it: there it raised the error;
its remaining error (rms 0.92 wt%) has another cause.

## Known limits

- Microabsorption in the amounts' ESDs: the absorption coefficient of each phase is taken at the starting cell, so how a
  change of cell volume changes it is left out of the ESD. This matters only for phases of very different absorption whose
  cells are poorly determined.
- Reflections near the end of the list: reflections that start beyond the reach of the wavelength and come into range only
  when the cell grows are added in the final pass, not during the first refinement; and a very broad Lorentzian line more than
  6° beyond the range is left out although its tail reaches in.
- Multiplicity at the edge of the list: a reflection whose 1/d lies within rounding of the limit of the list can have part of
  its symmetry-equivalent set left out, and so a slightly low multiplicity.
- Speed of the clear-line count: lines are compared within the widest line of all phases, so a mixture of one very broad phase
  and a phase with tens of thousands of lines is slow to count.
- Texture and amounts: amounts are withheld beside a foil recognised by its line positions, or when a March–Dollase parameter
  ends at its limit. A strongly textured phase whose parameter stays just inside the limit still gets an amount, although the
  phase search would withhold it (share changed more than threefold by the correction); a foil with one family far too strong
  is not passed on as a foil. Treat amounts with a texture warning as rough.
- Foil by line positions: a four-line foil whose lines lie on three or more levels of strength (for example 1, 15, 100, 100)
  is not recognised; it stays "possible".
- A built-in phase and your own file of the same structure are listed once only when their calculated lines agree line by
  line; two lines at the same d, or a weak line just above the cut in one and just below in the other, keep both listed.

## Structures

The built-in structures are COD entries (CC0) with isotropic or anisotropic thermal parameters where a suitable entry exists
(anisotropic ones are reduced to B_eq). Al, Fe, NaF, LiF, LiOH, Co₃O₄ and AlF₃ have none yet; the refinement then assumes
B = 0.5 Å² and says so. Sources and the reasons for each choice: `resources/phases/README.md`.

Cell range: lengths may move ± 1.5 % and angles ± 1.5° from the structure file (`cellRange`, `--cell-range`, at most 3 %). A
phase with a quarter or more of the weight whose cell is held at that limit after the cell step is allowed 3 % and the step is
done again; minor phases stay held (warning cell-limit). Zero and displacement: after the cell step, when their correlation is
above 0.95 (it nearly always is: cos θ changes little over a scan) and one of them is at its limit, or both exceed 0.3° with
opposite signs, the displacement is held at 0 and the step done again (warning zero-displacement).
