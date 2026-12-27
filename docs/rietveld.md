# Rietveld refinement in LibreXRD

Code: `src/core/rietveld.h`, `src/core/rietveld.cpp`. Command line: `librexrd-cli --rietveld SCAN [--json]`.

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
widths ≥ 0, scale ≥ 0); a step that leaves them is cut back.

Rwp = √(χ² / Σ w y²), Rexp = √((N − P) / Σ w y²), GOF = Rwp / Rexp.
ESD = √(C_jj · χ²/(N − P)), C the inverse of the normal matrix at the end. Successive residuals are correlated in
a powder pattern, so these ESDs are too small (Bérar & Lelann, J. Appl. Cryst. 24 (1991) 1–5): they are multiplied
by √((1 + ρ)/(1 − ρ)), ρ the lag-one correlation of the weighted residuals (a Durbin–Watson style correction).

## Order of refinement (each step only when the previous one converged)

1. scales and background (and the zero error when one phase is clear);
2. + cells, zero error and sample displacement;
3. + widths: W and Y_p first, then U, V, X and the asymmetry;
4. texture (only when asked, or when a phase's residuals call for it, later).
Atomic positions, occupancies and B stay fixed (experts, later).

## Amounts

Hill & Howard (J. Appl. Cryst. 20 (1987) 467–474): with S_p scaling m|F|²/V², the mass fraction is
w_p = S_p (ZM)_p / V_p / Σ S_i (ZM)_i / V_i  ((ZM) the mass of the cell content). ESDs from the covariance of the
scales and cell volumes (propagated), times the correction above. The amounts are of the crystalline phases refined.

## When the result is not reliable (it says so, with what to do)

- not converged, or a step stopped early: "the fit did not settle";
- a phase whose scale goes to 0 or whose amount is below 2 σ: "not seen by the refinement; less than ...";
- a correlation above 0.9 between parameters of two phases (lines on top of each other): both amounts named;
- a phase with fewer than three lines of its own (not under another phase's lines);
- GOF above 2 with a stretch of the scan the fit misses: where (2θ) and what it may be (a phase not included,
  texture, an amorphous hump);
- a texture number below 0.7 or above 1.4: texture takes over, amount uncertain.
