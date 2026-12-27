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
