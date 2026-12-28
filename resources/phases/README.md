# Built-in reference phases

Crystal structures from the Crystallography Open Database (COD, https://www.crystallography.net), which places its
data in the public domain (CC0). The number in each file name is the COD entry; each file keeps the original
publication in its own `_journal_*` / `_publ_*` items: cite those authors when a result relies on the structure.
Entries were chosen near ambient conditions, with the expected space group and a cell within 0.2 % of the
usual value. `index.csv` gives the names shown in the program.

Add your own CIFs or ICDD PDF card exports in References; they are kept next to these.

Thermal parameters: the program takes B (or U) from `_atom_site_B_iso_or_equiv` / `_atom_site_U_iso_or_equiv`, else the
equivalent isotropic value of the anisotropic loop (Fischer & Tillmanns 1988); a site with neither gets 0.5 Å² and the
Rietveld result says so. ZnO (2300450, Schreyer et al. 2014), corundum (1000032, Lutterotti & Scardi 1990), brucite
(9006330, Catti et al. 1995) and zircon (9005518, Kolesov et al. 2001) were chosen for their thermal parameters and for
positions within the published uncertainty of the accepted values.

Entries replaced in 2026 because the earlier files had no thermal parameters (B values in Å², room temperature):

| Phase | Was | Now | Source of the new entry | B |
|---|---|---|---|---|
| Cu | 9008468 | 4105681 | Smura et al. 2011, J. Am. Chem. Soc. (Cu in a neutron refinement) | 0.36 |
| Ni | 9013024 | 4320486 | Leineweber et al. 2001, Inorg. Chem. (room-temperature neutron data) | 0.41 |
| CeO₂ | 9009008 | 4343161 | Artini et al. 2015, Inorg. Chem. (undoped ceria, synchrotron, 295 K) | Ce 0.49, O 0.87 |
| NaCl | 9003308 | 7132177 | Mettler et al. 2023, Chem. Commun. (single crystal, 295 K) | Na 1.82, Cl 1.61 |
| LaB₆ | 1000057 | 1000055 | Zavalij (powder refinement) | La 0.68, B 0.71 |
| TiO₂ anatase | 9009086 | 9008213 | Horn & Schwerdtfeger 1972, Z. Kristallogr. (25 °C) | Ti 0.39, O 0.61 |
| α-FeOOH goethite | 9003076 | 2211652 | Yang et al. 2006, Acta Cryst. E (single crystal, 273 K, H located) | Fe 0.46, O 0.57-0.58 |
| α-Fe₂O₃ hematite | 2101167 | 9015964 | Finger & Hazen 1980, J. Appl. Phys. (ambient pressure) | Fe 0.32, O 0.40 |
| α-quartz | 1011172 | 9012600 | Hazen et al. 1989, Solid State Commun. (ambient pressure) | Si 0.51, O 0.86 |

Each was checked against published room-temperature values: cell within 0.1 % (goethite 0.5 %, measured at 273 K),
positions within the published uncertainty, B within about 0.2 Å² of accepted values (Cu 0.36 against about 0.55 is
the lowest; it was the only Cu entry with thermal parameters and a correct cell).

Still without thermal parameters (no COD entry at room conditions with credible values; 0.5 Å² is assumed and the
result says so): Al (the one candidate came from a paper on another subject), Fe (negative or far too large B in all
candidates), NaF (Na 0.39 against about 0.9), LiF, LiOH, Co₃O₄ and AlF₃ (no candidates with thermal parameters).
Si keeps 4104917 (B 0.71 against about 0.46): the alternatives had a cell 0.07 % short, which matters for a 2θ
standard, or B 0.18.

β-Ni(OH)₂: 1548811 replaced by 9011314 (Ramesh, Kamath & Shivakumara 2006, Acta Cryst. B 62, 530; via AMCSD; a 3.12, c 4.61 Å,
O z 0.2257). The old entry was a COD copy of an entry from a licensed database, which a public program should not ship. The new
one has no thermal parameters (0.5 Å² is assumed and the result says so) and no H positions (H scatters little).
