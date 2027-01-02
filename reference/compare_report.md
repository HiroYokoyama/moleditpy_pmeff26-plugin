# PMEFF26 compared with MMFF94 and UFF

Reference: wB97X-D/def2-TZVP. Parameter file version 0.1.0.

## Validation molecules (not used in the PMEFF26 fit)

43 of 60 molecules, those that all three force fields can describe. Root mean square errors over all bonds, angles and frequencies; in brackets the median of the values per molecule.

| force field | bond length (A) | angle (deg) | frequency (cm-1) | not converged | molecules off by > 500 cm-1 |
|---|---|---|---|---|---|
| PMEFF26 | 0.0092 (0.0080) | 1.74 (1.55) | 39 (34) | 0 | 0 |
| MMFF94 | 0.0093 (0.0086) | 1.22 (1.09) | 81 (80) | 0 | 0 |
| UFF | 0.0233 (0.0210) | 2.25 (1.80) | 154 (153) | 0 | 0 |

Molecules for which each force field has the smallest frequency error: PMEFF26 41, MMFF94 2, UFF 0.

Frequency error by region: root mean square (mean signed), cm-1.

| DFT frequency | modes | PMEFF26 | MMFF94 | UFF |
|---|---|---|---|---|
| 0-500 | 302 | 37 (+5) | 33 (+17) | 84 (+62) |
| 500-1000 | 315 | 51 (+2) | 48 (-15) | 111 (+92) |
| 1000-1500 | 552 | 40 (+5) | 43 (-14) | 158 (+139) |
| 1500-2000 | 131 | 28 (+8) | 48 (-32) | 257 (+238) |
| 2000-5000 | 353 | 31 (+1) | 156 (-153) | 174 (-166) |

The reference is unscaled harmonic DFT. MMFF94 and UFF were made to reproduce observed frequencies, which lie several percent lower for X-H stretches; much of their deviation above 2000 cm-1 is this difference and not an error of theirs.

Without parameters (of 60): PMEFF26 17, MMFF94 2, UFF 0.

## Torsion scans (PMEFF26 was fitted to these; not a test of it)

Relative energies at fixed DFT geometries, 58 scans, error per scan in kcal/mol.

| force field | median | largest |
|---|---|---|
| PMEFF26 | 0.26 | 1.54 |
| MMFF94 | 0.26 | 1.78 |
| UFF | 0.77 | 7.31 |

## Frequency error per molecule (cm-1)

| id | SMILES | PMEFF26 | MMFF94 | UFF |
|---|---|---|---|---|
| va_001 | `CCCCCC` | 34 | 79 | 123 |
| va_002 | `CC=C(C)C` | 38 | 83 | 126 |
| va_003 | `CC1CCCCC1` | 26 | 71 | 130 |
| va_004 | `C1CC2C=CC1C2` | 67 | 84 | 156 |
| va_005 | `C1C2CC3CC1CC(C2)C3` | 41 | 73 | 156 |
| va_009 | `C=CCC=C` | 86 | 77 | 129 |
| va_010 | `CC(C)C#C` | 27 | 100 | 172 |
| va_011 | `CCOCC` | 39 | 79 | 140 |
| va_012 | `COC(C)(C)C` | 33 | 91 | 154 |
| va_013 | `OC1CCCCC1` | 31 | 78 | 157 |
| va_014 | `C1COCO1` | 55 | 80 | 191 |
| va_015 | `CCOC(C)=O` | 28 | 91 | 136 |
| va_017 | `CC(C)(C)C(C)=O` | 26 | 92 | 140 |
| va_019 | `Cc1ccc(C)o1` | 58 | 92 | 154 |
| va_022 | `OCC(O)CO` | 35 | 78 | 189 |
| va_023 | `Oc1ccc(O)cc1` | 32 | 68 | 197 |
| va_024 | `CCC(=O)O` | 47 | 94 | 128 |
| va_025 | `CCN(CC)CC` | 32 | 79 | 164 |
| va_027 | `CN1CCCC1=O` | 23 | 80 | 151 |
| va_028 | `O=C1CCCCCN1` | 33 | 77 | 153 |
| va_029 | `NC(=O)c1cccnc1` | 25 | 68 | 180 |
| va_031 | `Cc1c[nH]c(=O)[nH]c1=O` | 33 | 74 | 220 |
| va_035 | `OC(=O)C1CCCN1` | 48 | 81 | 169 |
| va_036 | `NC(CO)C(=O)O` | 37 | 88 | 167 |
| va_037 | `CCOC(N)=O` | 45 | 93 | 136 |
| va_038 | `CN(C)c1ccccc1` | 28 | 70 | 174 |
| va_041 | `CC(C)=NN` | 56 | 87 | 146 |
| va_042 | `Nc1ccc(F)cc1` | 34 | 73 | 163 |
| va_043 | `Oc1ccc(Cl)cc1` | 31 | 69 | 181 |
| va_046 | `OCCCl` | 40 | 94 | 157 |
| va_047 | `OCCF` | 40 | 82 | 150 |
| va_049 | `CCCI` | 28 | 93 | 121 |
| va_050 | `CC(Cl)(Cl)Cl` | 32 | 94 | 140 |
| va_051 | `FC(F)(F)C(Cl)Br` | 29 | 63 | 125 |
| va_052 | `Fc1c(F)c(F)c(F)c(F)c1F` | 50 | 63 | 120 |
| va_053 | `ClC=C(Cl)Cl` | 80 | 68 | 125 |
| va_055 | `Clc1ccc(Cl)cc1` | 34 | 72 | 169 |
| va_056 | `C1CCSCC1` | 26 | 77 | 136 |
| va_057 | `CCSSCC` | 29 | 85 | 123 |
| va_063 | `NC(CS)C(=O)O` | 49 | 81 | 162 |
| va_064 | `Cc1ccc(S)cc1` | 26 | 73 | 158 |
| va_067 | `CCP(CC)CC` | 30 | 85 | 128 |
| va_072 | `CCO[SiH3]` | 40 | 119 | 132 |
