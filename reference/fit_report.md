# PMEFF26 fit report

Reference: wB97X-D/def2-TZVP (GAMESS).  Training molecules: 449; validation: 60; scans: 61.
Parameters: 265 bonds, 545 angles, 108 torsion classes, 9 impropers, 242 charge increments.

| set | molecules | covered | bond RMSD (A) | angle RMSD (deg) | frequency RMSD (cm-1) |
|---|---|---|---|---|---|
| train | 449 | 442 | 0.0125 | 2.28 | 60 |
| validate | 60 | 43 | 0.0092 | 1.74 | 39 |

Errors are force-field-optimized geometry and frequencies against DFT. The validation row is the honest accuracy figure: those molecules were not fitted.

DFT-referenced energy increments: training RMSE 30.73 kcal/mol.

van der Waals refit on 810 dimer points (45 pairs): interaction-energy RMSE 0.83 -> 0.32 kcal/mol (points with E_int < 5). Classes: H, C, N, hx, O, F, Si, P, S, Cl, Br, B, I.

Stretch-bend cross terms: 479 angle classes.

pi-electron term fitted on 159 molecules: unexplained gradient/Hessian residual 43.335 -> 32.297 (RMS; before = conventional terms only). delta = 3.196 1/A.

| pi bond class | beta (kcal/mol) | rref (A) |
|---|---|---|
| B~C | 11.2 | 1.540 |
| B~N | 22.1 | 1.419 |
| C~C | 33.3 | 1.383 |
| C~N | 28.1 | 1.343 |
| C~O | 38.6 | 1.217 |
| C~S | 15.4 | 1.685 |
| N~N | 25.4 | 1.309 |
| N~O | 30.7 | 1.213 |
| N~S | 10.1 | 1.636 |

On-site energies relative to carbon (kcal/mol): B0 -5.7, N1 -8.4, N2 -34.6, O1 -32.5, O2 -41.4, S1 -8.7, S2 -0.9.

IR intensities: charge-flux model fitted to the dipole derivatives of 442 training molecules; the energy does not use it.

## Torsion scan fit (RMSE, kcal/mol)

- `*|b2~c2|*`: 0.49
- `*|c2-c3|*`: 0.82
- `*|c2-oh|*`: 1.07
- `*|c2-os|*`: 1.18
- `*|c2-s2|*`: 0.48
- `*|c2~c2|*`: 0.54
- `*|c2~ca|*`: 0.24
- `*|c2~nam|*`: 0.97
- `*|c3-c3|*`: 0.96
- `*|c3-ca|*`: 0.01
- `*|c3-n3|*`: 0.39
- `*|c3-nam|*`: 0.07
- `*|c3-no|*`: 0.25
- `*|c3-oh|*`: 0.34
- `*|c3-os|*`: 0.61
- `*|c3-p3|*`: 0.04
- `*|c3-s2|*`: 0.43
- `*|c3-s3|*`: 0.10
- `*|c3-si|*`: 0.02
- `*|ca-oh|*`: 0.06
- `*|ca-os|*`: 0.10
- `*|ca-s2|*`: 0.04
- `*|ca~nh|*`: 0.38
- `*|ca~no|*`: 0.10
- `*|n3-n3|*`: 0.44
- `*|n3-oh|*`: 0.08
- `*|os-si|*`: 0.15
- `*|s2-s2|*`: 0.19
- `*|si-si|*`: 0.01

## Terms left out (not determined by the data)

- angle c1|n2|c3 (k=0.0)
- angle c1|n2|hx (k=0.0)
- angle c2r3|c3r3|c3r3@3 (k=11.3)
- angle c3r3|c2r3|c3r3@3 (k=0.0)
- angle c3r3|s2r3|c3r3@3 (k=157.9)
- angle h|c3|li1 (k=0.0)

## train: molecules not covered

- mt_001 `[Li]C`: angle h|c3|li1
- tr_126 `O=C1CC1`: angle c2r3|c3r3|c3r3@3, angle c3r3|c2r3|c3r3@3
- tr_188 `N=C=O`: angle c1|n2|hx
- tr_189 `CN=C=O`: angle c1|n2|c3
- tr_190 `N=C=N`: angle c1|n2|hx
- tr_307 `C1CS1`: angle c3r3|s2r3|c3r3@3
- tr_318 `CN=C=S`: angle c1|n2|c3

## validate: molecules not covered

- va_006 `CCc1ccccc1`: angle c3|c3|ca
- va_020 `O=Cc1ccco1`: angle c2|ca|oa
- va_030 `Nc1cc[nH]c(=O)n1`: angle na|ca|nh, angle na|ca|o
- va_032 `Nc1ncccn1`: angle na|ca|nh
- va_040 `N#Cc1ccncc1`: angle c1|ca|ca, angle ca|c1|n1, bond c1-ca
- va_044 `Brc1ccccn1`: angle br|ca|na
- va_048 `CC(=O)CBr`: angle br|c3|c2
- va_054 `FC(F)(F)c1ccccc1`: angle ca|c3|f
- va_059 `COS(C)(=O)=O`: angle c3|s4|os
- va_060 `O=Cc1cccs1`: angle c2|ca|sa
- va_061 `Nc1nccs1`: angle na|ca|nh, angle nh|ca|sa
- va_065 `CCS(=O)CC`: angle c3|c3|s3
- va_066 `COP(C)(=O)OC`: angle c3|p4|os
- va_069 `C[Si](C)(C)C#C`: angle c1|si|c3
- va_070 `C[Si](C)(C)O[Si](C)(C)C`: angle c3|si|os
- va_073 `COB(C)OC`: angle c3|b2|os
- va_075 `CCB(CC)CC`: angle b2|c3|c3

## Reference records not used

- mt_002 `[Li]Cl`: optimization did not converge
- mt_003 `[Li]F`: optimization did not converge
- mt_006 `[Na]Cl`: optimization did not converge
- mt_007 `[Na]F`: optimization did not converge
- mt_009 `[K]Cl`: optimization did not converge
- mt_010 `[K]F`: optimization did not converge
- mt_014 `C[Mg]C`: 1 imaginary frequency(ies)
- mt_023 `C[Al](C)C`: 2 imaginary frequency(ies)
- mt_025 `C[Al](C)Cl`: 1 imaginary frequency(ies)
- mt_046 `C[Zn]C`: 1 imaginary frequency(ies)
- mt_052 `C[Hg]C`: 1 imaginary frequency(ies)
- mt_054 `[Cu]Cl`: optimization did not converge
- sc_015 `OO`: too few converged points
- sc_063 `c1ccccc1-c1ccccc1`: too few converged points
- tr_064 `C#Cc1ccccc1`: optimization did not converge
- tr_065 `c1ccc2ccccc2c1`: optimization did not converge
- tr_085 `Cc1ccccn1`: 1 imaginary frequency(ies)
- tr_088 `c1ccc2sccc2c1`: optimization did not converge
- tr_116 `C=O`: connectivity changed during optimization
- tr_119 `CC(C)=O`: 1 imaginary frequency(ies)
- tr_120 `CCC(C)=O`: 1 imaginary frequency(ies)
- tr_131 `CC(=O)c1ccccc1`: optimization did not converge
- tr_186 `N#Cc1ccccc1`: optimization did not converge
- tr_321 `CSc1ccccc1`: optimization did not converge
- tr_332 `FS(F)(F)(F)(F)F`: connectivity changed during optimization
- tr_358 `Pc1ccccc1`: 1 imaginary frequency(ies)
- tr_405 `OB(O)c1ccccc1`: optimization did not converge
- va_007 `C(#Cc1ccccc1)C`: optimization did not converge
- va_008 `Cc1ccc(C)cc1`: 1 imaginary frequency(ies)
- va_016 `COC(=O)c1ccccc1`: optimization did not converge
- va_018 `C1OC1c1ccccc1`: optimization did not converge
- va_021 `CC(=O)Oc1ccccc1`: optimization did not converge
- va_026 `CC(=O)Nc1ccc(O)cc1`: optimization did not converge
- va_033 `c1ccc2[nH]cnc2c1`: optimization did not converge
- va_034 `c1ccc2ncccc2c1`: optimization did not converge
- va_039 `Cc1ccc(cc1)[N+](=O)[O-]`: optimization did not converge
- va_045 `Cc1cccc(I)c1`: optimization did not converge
- va_058 `NS(=O)(=O)c1ccccc1`: optimization did not converge
- va_062 `c1ccc2scnc2c1`: optimization did not converge
- va_068 `CP(=O)(c1ccccc1)C`: optimization did not converge
- va_071 `C[Si](C)(C)c1ccccc1`: optimization did not converge
- va_074 `CB1OCCO1`: 1 imaginary frequency(ies)
- mt_027 `C[O+](C)[Al-](C)(C)C`: PMEFF26 has no atom type for: O1. This molecule is outside the fitted parameter set.
