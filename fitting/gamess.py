"""GAMESS (US) input writer for the PMEFF26 reference calculations.

Level: wB97X-D / def2-TZVP (def2 ECP on iodine), spherical harmonics, RHF,
neutral singlets. The basis is written inline from ``def2_tzvp_gamess.json``
(Basis Set Exchange data) because GAMESS's built-in Karlsruhe sets stop at Ar.
"""

from __future__ import annotations

import json
from pathlib import Path

_BASIS = json.loads(
    (Path(__file__).with_name("def2_tzvp_gamess.json")).read_text(encoding="utf-8")
)["elements"]

LEVEL = "wB97X-D/def2-TZVP (GAMESS)"


def gamess_input(
    title: str,
    symbols: list[str],
    atomic_numbers: list[int],
    coords: list[tuple[float, float, float]],
    hessian: bool,
    frozen_dihedral: tuple[int, int, int, int] | None = None,
    frozen_value: float = 0.0,
    functional: str = "wB97X-D",
    d3bj: bool = False,
    single_point: bool = False,
    ghosts: frozenset = frozenset(),
    dispersion_off: bool = False,
    hess_calc: bool = False,
    scf_safe: bool = False,
) -> str:
    """Return a GAMESS optimization input (optionally + Hessian, or constrained).

    ``hess_calc`` is the mode for molecules whose ordinary optimization failed:
    Cartesian coordinates and an exact starting Hessian. Delocalized internal
    coordinates oscillate on (near-)linear fragments such as C#C-C#C or O-Mg-O,
    and a guessed Hessian leaves eclipsed methyl rotors on a saddle point.

    ``scf_safe`` is for jobs whose SCF never met NCONV: on aromatic molecules
    the energy converges to 1e-8 but the density change stalls near 1e-6, the
    noise of the incremental Fock build in direct SCF. FDIFF=.FALSE. rebuilds
    the full Fock matrix every iteration.

    A diatomic is optimized in its point group (C4v, or D4h when both atoms
    are the same element) with the bond on z: in C1 the Cartesian optimizer
    finds 5 instead of 6 translation/rotation modes and aborts at step 0.

    A constrained scan of a 4-atom molecule (H2O2) gets the 1-4 distance as an
    extra primitive (NONVDW): its automatic set holds exactly 3N-6 coordinates, so
    GAMESS has none to spare for the frozen dihedral.
    """
    if dispersion_off and functional.upper() == "WB97X-D":
        # GAMESS cannot switch the -D term of wB97X-D off (and its dispersion
        # code crashes on ghost atoms): use the dispersion-free wB97X instead.
        functional = "wB97X"
    use_ecp = any(_BASIS[s]["ecp"] and n not in ghosts for n, s in enumerate(symbols))
    n = len(symbols)
    contrl = [
        f" $CONTRL SCFTYP=RHF RUNTYP={'ENERGY' if single_point else 'OPTIMIZE'} DFTTYP={functional} ISPHER=1",
        "  MAXIT=200 ICHARG=0 MULT=1",
    ]
    # Delocalized internal coordinates for every optimization of 4+ atoms: the
    # Cartesian optimizer's Badger guess Hessian is singular for many ordinary
    # molecules and GAMESS aborts at step 0 ("NOT 5 OR 6 TRANS/ROT MODES").
    use_dlc = not single_point and (frozen_dihedral is not None or (n >= 4 and not hess_calc))
    if use_dlc:
        contrl.append(f"  NZVAR={3 * n - 6}")
    if use_ecp:
        contrl.append("  PP=READ")
    contrl[-1] += " $END"
    lines = contrl + [
        " $SYSTEM MWORDS=300 $END",
        " $SCF DIRSCF=.TRUE. NCONV=7"
        + (" FDIFF=.FALSE." if scf_safe else "")
        + " $END",
        " $DFT NRAD=99 NLEB=590"
        + ("" if dispersion_off else " DC=.TRUE. IDCVER=4" if d3bj else "")
        + " $END",
    ]
    if single_point:
        pass
    elif frozen_dihedral is not None:
        i, j, k, l = (x + 1 for x in frozen_dihedral)
        extra = f"  NONVDW(1)={i},{l}" if n == 4 else ""
        lines += [
            " $ZMAT DLC=.TRUE. AUTO=.TRUE." + extra,
            f"  IFZMAT(1)=3,{i},{j},{k},{l} FVALUE(1)={frozen_value:.4f} $END",
            " $STATPT OPTTOL=1.0E-4 NSTEP=300 $END",
        ]
    else:
        if use_dlc:
            lines.append(" $ZMAT DLC=.TRUE. AUTO=.TRUE. $END")
        if hessian and n > 1:
            lines += [
                " $STATPT OPTTOL=1.0E-5 NSTEP=300 HSSEND=.TRUE."
                + (" HESS=CALC" if hess_calc else "") + " $END",
                " $FORCE METHOD=SEMINUM NVIB=2 $END",
            ]
        else:
            lines.append(" $STATPT OPTTOL=1.0E-5 NSTEP=300 $END")
    atoms = list(enumerate(zip(symbols, atomic_numbers, coords)))
    if n == 2 and not single_point:
        r = sum((a - b) ** 2 for a, b in zip(coords[0], coords[1])) ** 0.5
        if symbols[0] == symbols[1]:
            lines += [" $DATA", title, "DNH 4", ""]
            atoms = [(0, (symbols[0], atomic_numbers[0], (0.0, 0.0, r / 2)))]
        else:
            lines += [" $DATA", title, "CNV 4", ""]
            atoms = [(0, (symbols[0], atomic_numbers[0], (0.0, 0.0, 0.0))),
                     (1, (symbols[1], atomic_numbers[1], (0.0, 0.0, r)))]
    else:
        lines += [" $DATA", title, "C1"]
    for n, (sym, z, (x, y, zc)) in atoms:
        # A ghost atom (counterpoise correction) keeps its basis functions but
        # has no nuclear charge and no electrons.
        charge = 0.0 if n in ghosts else float(z)
        lines.append(f"{sym:<2s} {charge:5.1f} {x:16.10f} {y:16.10f} {zc:16.10f}")
        lines.extend(_BASIS[sym]["basis"])
        lines.append("")
    lines.append(" $END")
    if use_ecp:
        lines.append(" $ECP")
        seen: set[str] = set()
        for n, sym in enumerate(symbols):
            ecp = _BASIS[sym]["ecp"]
            if not ecp or n in ghosts:
                lines.append(f"{sym}-ECP NONE")
            elif sym in seen:
                lines.append(f"{sym}-ECP")
            else:
                seen.add(sym)
                lines.extend(ecp)
        lines.append(" $END")
    return "\n".join(lines) + "\n"
