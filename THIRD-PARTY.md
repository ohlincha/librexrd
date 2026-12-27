# Third-party material in LibreXRD

| What | Where | Origin | Licence |
|---|---|---|---|
| Atomic scattering factors f₀ (five-Gaussian coefficients, 98 neutral atoms) | `src/core/scattering.cpp` | D. Waasmaier & A. Kirfel, Acta Cryst. A51 (1995) 416–431, as distributed in the DABAX file `f0_WaasKirf.dat` (ESRF; copy in github.com/oasys-kit/DabaxFiles) | DabaxFiles: MIT. Coefficients compared with that file on 2026-12-27: all 98 identical |
| Dispersion corrections f′, f″ (Chantler 1995), mass absorption (Elam, Ravel & Sieber 2002), atomic masses | `src/core/dispersion.cpp` | XrayDB (github.com/xraypy/XrayDB) | Public domain (CC0 1.0) |
| Crystal structures of the built-in phases | `resources/phases/*.cif` | Crystallography Open Database | Public domain (CC0) |
| Fonts Inter, JetBrains Mono | `resources/fonts/` | rsms/inter, JetBrains/JetBrainsMono | SIL Open Font License 1.1 (texts beside the fonts) |

Written for LibreXRD, not taken from elsewhere: the Rietveld engine and its Levenberg–Marquardt least squares
(`src/core/rietveld.*`). Small open alternatives were considered (cminpack, BSD-style Minpack licence;
Eigen's LevenbergMarquardt, MPL 2.0), but a dense Marquardt for a few dozen parameters is short and needs no dependency.
No code of GSAS-II, FullProf, CrysFML or cctbx is included.
