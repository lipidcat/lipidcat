# Copyright 2026 Lipid CAT Contributors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""MS/MS fragment explanation engine for Lipid CAT (Tier 1 Structure + Tier 2 Formula).

Tier 1 (monoisotopic M0 spectra with known adduct and SMILES):
  1. Pure-RDKit depth-2 connected non-aromatic bond cleavage on the parent graph
     with instrument-aware tight mass tolerances, restricted H-shifts ({-1,0,+1} Pos,
     {-1,0} Neg, {0} for non-covalent carriers), and strict chemical plausibility
     checks (RDBE, O/C, alkali heteroatom coordination, siloxane stoichiometry).
  2. Explicit adduct/cluster dissociation rules (-NaHCOO, -M, [TEA+H]+, [ACN+NH4]+,
     sodium-formate clusters), strict non-covalent +NH4+ / +Cl- carrier passes,
     canonical PDMS fragment series, and hybrid MIST-style subformula fallback with
     honest ambiguity abstention.
  3. Palette slots 0..7 assigned to the top 8 most intense structurally-explained peaks;
     atomsCovered computed strictly from displayed depth >= 1 fragment atom unions
     (excluding depth=0 intact precursor and symmetric ring-rotation inflation).

Tier 2 (monoisotopic M0 spectra with known adduct and molecular formula, no SMILES):
  1. Fast pure-NumPy heavy-atom subformula lattice (zero H enumeration; O(1) H solving
     per heavy composition + strict RDBE/O/C/siloxane/adduct-isolation filtering).
  2. Pre-matching M+1 (13C/29Si) and M+2 (30Si/34S/37Cl/13C2) isotope-satellite guard
     and honest abstention on ambiguous multi-candidate peaks.
  3. Non-monoisotopic precursors (iso_shift > 0) and unknown adducts ([M+?]+) return
     None cleanly rather than force-fitting monoisotopic subformulas.
"""
from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

# IUPAC monoisotopic atomic masses (Da), matching RDKit and NIST CODATA.
ELEM_MASS: dict[str, float] = {
    "C": 12.0,
    "H": 1.00782503223,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "P": 30.97376199842,
    "S": 31.9720711744,
    "Si": 27.97692653465,
    "Na": 22.9897692820,
    "K": 38.9637064864,
    "Cl": 34.968852682,
    "F": 18.99840316273,
    "Ca": 39.962590863,
    "Br": 78.9183376,
    "B": 11.00930536,
    "I": 126.9044719,
}
MASS_H: float = ELEM_MASS["H"]
MASS_NH4: float = ELEM_MASS["N"] + 4.0 * MASS_H
MASS_CL: float = ELEM_MASS["Cl"]
ELECTRON_MASS: float = 0.000548579909

# Canonical element order for internal keys (Hill order for non-C/H is alphabetical).
HEAVY_ORDER: tuple[str, ...] = (
    "C", "B", "Br", "Ca", "Cl", "F", "I", "K", "N", "Na", "O", "P", "S", "Si",
)

# Contribution to 2 * RDBE = 2 + sum(c_e * n_e):
#   C, Si: +2
#   N, P, B: +1
#   O, S, Ca: 0
#   H, F, Cl, Br, I, Na, K: -1
RDBE2_COEFF: dict[str, int] = {
    "C": 2, "Si": 2,
    "N": 1, "P": 1, "B": 1,
    "O": 0, "S": 0, "Ca": 0,
    "H": -1, "F": -1, "Cl": -1, "Br": -1, "I": -1, "Na": -1, "K": -1,
}

ADDUCT_ALIASES: dict[str, dict[str, int]] = {
    "FA": {"C": 1, "H": 2, "O": 2},
    "HCOO": {"C": 1, "H": 1, "O": 2},
    "NaHCOO": {"C": 1, "H": 1, "Na": 1, "O": 2},
    "ACN": {"C": 2, "H": 3, "N": 1},
    "TEA": {"C": 6, "H": 15, "N": 1},
    "CH3OH": {"C": 1, "H": 4, "O": 1},
    "MeOH": {"C": 1, "H": 4, "O": 1},
    "DMSO": {"C": 2, "H": 6, "O": 1, "S": 1},
}

REL_INT_MIN: float = 0.01  # 1.0% of base peak
MAX_PPM: float = 10.0
MAX_DA: float = 0.005
TIER2_MAX_ITEMS: int = 15
PALETTE_SLOTS: int = 8
AMBIGUITY_PPM_GAP: float = 2.0

POS_ONIUM_ELEMS: tuple[str, ...] = ("N", "O", "P", "S", "Na", "K", "Cl", "F", "Br", "I", "B")
NEG_ONIUM_ELEMS: tuple[str, ...] = ("Cl", "F", "Br", "I", "B", "Na", "K")
COORD_ELEMS: tuple[str, ...] = ("O", "N", "P", "S", "Si", "Cl", "F")
NH4_COORD_ELEMS: tuple[str, ...] = ("O", "Si", "N", "P", "S")

FormulaDict = dict[str, int]
HeavyKey = tuple[tuple[str, int], ...]


# ---------------------------------------------------------------------------
# Formula & Adduct utilities
# ---------------------------------------------------------------------------

def parse_formula(text: str) -> tuple[FormulaDict | None, int]:
    """Parse a Hill/molecular formula string into (element_counts, intrinsic_charge)."""
    s = str(text or "").strip()
    if not s:
        return None, 0
    intrinsic_charge = 0
    if s.endswith("+"):
        intrinsic_charge = 1
        s = s[:-1]
    elif s.endswith("-"):
        intrinsic_charge = -1
        s = s[:-1]
    out: FormulaDict = {}
    pos = 0
    for m in re.finditer(r"([A-Z][a-z]?)(\d*)", s):
        if m.start() != pos:
            return None, 0
        pos = m.end()
        el, cnt = m.group(1), m.group(2)
        if el not in ELEM_MASS:
            return None, 0
        out[el] = out.get(el, 0) + (int(cnt) if cnt else 1)
    if pos != len(s) or not out:
        return None, 0
    return out, intrinsic_charge


def format_hill(counts: FormulaDict) -> str:
    """Format element counts into canonical Hill notation (C, H, then alphabetical)."""
    if not counts:
        return ""
    parts: list[str] = []
    if "C" in counts and counts["C"] > 0:
        c = counts["C"]
        parts.append("C" if c == 1 else f"C{c}")
        if "H" in counts and counts["H"] > 0:
            h = counts["H"]
            parts.append("H" if h == 1 else f"H{h}")
        rest = sorted(k for k, v in counts.items() if k not in ("C", "H") and v > 0)
    else:
        rest = sorted(k for k, v in counts.items() if v > 0)
    for k in rest:
        v = counts[k]
        parts.append(k if v == 1 else f"{k}{v}")
    return "".join(parts)


def formula_mass(counts: FormulaDict) -> float:
    return sum(ELEM_MASS[k] * v for k, v in counts.items() if v)


def ion_mz(counts: FormulaDict, sign: int, charge: int = 1) -> float:
    return (formula_mass(counts) - sign * charge * ELECTRON_MASS) / charge


def rdbe2(counts: FormulaDict) -> int:
    """Return 2 * RDBE (integer). Even-electron z=1 ions have odd rdbe2 >= -1 (or -3 for +NH4+)."""
    return 2 + sum(RDBE2_COEFF[k] * v for k, v in counts.items() if v)


def add_formulas(a: FormulaDict, b: FormulaDict, mult: int = 1) -> FormulaDict:
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + v * mult
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def sub_formula(parent: FormulaDict, child: FormulaDict) -> FormulaDict | None:
    """Return parent - child if child is a valid subformula of parent, else None."""
    out: FormulaDict = {}
    for k, v in child.items():
        if v > parent.get(k, 0):
            return None
    for k, v in parent.items():
        diff = v - child.get(k, 0)
        if diff < 0:
            return None
        if diff > 0:
            out[k] = diff
    return out


def is_subformula(child: FormulaDict, parent: FormulaDict) -> bool:
    for k, v in child.items():
        if v > parent.get(k, 0):
            return False
    return True


def is_orbitrap(instrument: str) -> bool:
    low = instrument.lower()
    return ("exploris" in low) or ("qexactive" in low) or ("orbitrap" in low)


def is_agilent_qtof(instrument: str) -> bool:
    low = instrument.lower()
    return ("agilent" in low) or ("6546" in low) or ("qtof" in low)


def mass_tol(mz: float, instrument: str = "") -> float:
    """Instrument-aware tight mass tolerance (Da).

    - Orbitrap (Exploris 240 / Q Exactive HF):
        min(5.0 mDa, max(2.5 mDa, 10 ppm)) capped at 25 ppm at low m/z.
    - Bruker maXis II & default:
        min(5.0 mDa, max(2.5 mDa, 10 ppm)).
    - Agilent 6546 Q-TOF:
        min(6.0 mDa, max(3.5 mDa, 15 ppm)).
    """
    if is_agilent_qtof(instrument):
        return min(0.006, max(0.0035, mz * 15e-6))
    base = min(0.005, max(0.0025, mz * 10e-6))
    if is_orbitrap(instrument):
        return min(base, mz * 25e-6)
    return base


@dataclass(frozen=True)
class AdductSpec:
    adduct: str
    sign: int               # +1 Pos, -1 Neg
    charge: int             # >= 1
    n_m: int                # monomer multiplicity (1, 2, 3, ...)
    neutral: FormulaDict    # single monomer formula (or cluster ion formula if pre-charged)
    prec_formula: FormulaDict | None
    prec_mz: float | None   # monoisotopic precursor m/z
    iso_shift: int          # 0 for M0, 1 for M+1, 2 for M+2
    adduct_known: bool
    has_na: bool
    has_k: bool
    has_nh4: bool
    has_cl: bool
    has_acn: bool
    has_tea: bool
    has_fa: bool
    has_org_mod: bool       # TEA / ACN / FA / HCOO / CH3OH / MeOH / DMSO
    n_nahcoo: int


def parse_adduct(
    adduct: str,
    neutral: FormulaDict,
    intrinsic_charge: int,
    polarity: str,
    charge: int,
    isotope_tag: str = "M0",
) -> AdductSpec:
    """Parse any Lipid CAT adduct string into an AdductSpec."""
    sign = 1 if polarity == "Pos" else -1
    a = str(adduct or "").strip()
    z = max(1, int(charge or 1))
    iso_shift = 0
    if isotope_tag and isotope_tag != "M0":
        im = re.search(r"M\+(\d+)", isotope_tag)
        if im:
            iso_shift = int(im.group(1))

    if "?" in a or not a:
        return AdductSpec(
            adduct=a, sign=sign, charge=z, n_m=1, neutral=neutral,
            prec_formula=None, prec_mz=None, iso_shift=iso_shift,
            adduct_known=False,
            has_na=("Na" in neutral), has_k=("K" in neutral), has_nh4=False, has_cl=("Cl" in neutral),
            has_acn=False, has_tea=False, has_fa=False, has_org_mod=False, n_nahcoo=0,
        )

    # Pre-charged formula (e.g. C25H54N+, C6H6Na7O12+) or self-describing cluster adduct ([Na7(HCOO)6]+)
    if (intrinsic_charge != 0 and (a in ("[M]+", "[M]-") or not re.match(r"^\[(\d*)M", a))) or (
        a and not re.match(r"^\[(\d*)M", a)
    ):
        prec = dict(neutral)
        return AdductSpec(
            adduct=a, sign=sign, charge=z, n_m=1, neutral=neutral,
            prec_formula=prec, prec_mz=ion_mz(prec, sign, z), iso_shift=iso_shift,
            adduct_known=True,
            has_na=("Na" in prec), has_k=("K" in prec), has_nh4=False, has_cl=("Cl" in prec),
            has_acn=False, has_tea=False, has_fa=False, has_org_mod=False, n_nahcoo=0,
        )

    m = re.match(r"^\[(\d*)M([^\]]*)\](\d*)([+-])$", a)
    if not m:
        return AdductSpec(
            adduct=a, sign=sign, charge=z, n_m=1, neutral=neutral,
            prec_formula=None, prec_mz=None, iso_shift=iso_shift,
            adduct_known=False,
            has_na=False, has_k=False, has_nh4=False, has_cl=False,
            has_acn=False, has_tea=False, has_fa=False, has_org_mod=False, n_nahcoo=0,
        )

    n_m = int(m.group(1)) if m.group(1) else 1
    body = m.group(2)
    z = int(m.group(3)) if m.group(3) else z
    sign = 1 if m.group(4) == "+" else -1

    prec: FormulaDict = {k: v * n_m for k, v in neutral.items()}
    has_na = "Na" in neutral
    has_k = "K" in neutral
    has_nh4 = False
    has_cl = "Cl" in neutral
    has_acn = False
    has_tea = False
    has_fa = False
    has_org_mod = False
    n_nahcoo = 0

    for tm in re.finditer(r"([+-])(\d+)(?=[+-]|$)|([+-])(\d*)([A-Za-z][A-Za-z0-9]*)", body):
        if tm.group(1) is not None:
            # Bare integer token such as '+2' in '[M+2+NH4]+' -> isotope shift
            if tm.group(1) == "+":
                iso_shift = max(iso_shift, int(tm.group(2)))
            continue
        op = 1 if tm.group(3) == "+" else -1
        mult = int(tm.group(4)) if tm.group(4) else 1
        tok = tm.group(5)
        if op > 0:
            if tok == "Na":
                has_na = True
            elif tok == "K":
                has_k = True
            elif tok == "NH4":
                has_nh4 = True
            elif tok == "Cl":
                has_cl = True
            elif tok == "ACN":
                has_acn = True
                has_org_mod = True
            elif tok == "TEA":
                has_tea = True
                has_org_mod = True
            elif tok in ("FA", "HCOO"):
                has_fa = True
                has_org_mod = True
            elif tok in ("CH3OH", "MeOH", "DMSO"):
                has_org_mod = True
            elif tok == "NaHCOO":
                has_na = True
                n_nahcoo += mult
        if tok in ADDUCT_ALIASES:
            sub = ADDUCT_ALIASES[tok]
        else:
            sub, _ = parse_formula(tok)
            if sub is None:
                return AdductSpec(
                    adduct=a, sign=sign, charge=z, n_m=n_m, neutral=neutral,
                    prec_formula=None, prec_mz=None, iso_shift=iso_shift,
                    adduct_known=False,
                    has_na=has_na, has_k=has_k, has_nh4=has_nh4, has_cl=has_cl,
                    has_acn=has_acn, has_tea=has_tea, has_fa=has_fa,
                    has_org_mod=has_org_mod, n_nahcoo=n_nahcoo,
                )
        for el, cnt in sub.items():
            prec[el] = prec.get(el, 0) + op * mult * cnt

    prec = {k: v for k, v in prec.items() if v != 0}
    if not prec or any(v < 0 for v in prec.values()):
        return AdductSpec(
            adduct=a, sign=sign, charge=z, n_m=n_m, neutral=neutral,
            prec_formula=None, prec_mz=None, iso_shift=iso_shift,
            adduct_known=False,
            has_na=has_na, has_k=has_k, has_nh4=has_nh4, has_cl=has_cl,
            has_acn=has_acn, has_tea=has_tea, has_fa=has_fa,
            has_org_mod=has_org_mod, n_nahcoo=n_nahcoo,
        )

    return AdductSpec(
        adduct=a, sign=sign, charge=z, n_m=n_m, neutral=neutral,
        prec_formula=prec, prec_mz=ion_mz(prec, sign, z), iso_shift=iso_shift,
        adduct_known=True,
        has_na=has_na, has_k=has_k, has_nh4=has_nh4, has_cl=has_cl,
        has_acn=has_acn, has_tea=has_tea, has_fa=has_fa,
        has_org_mod=has_org_mod, n_nahcoo=n_nahcoo,
    )


# ---------------------------------------------------------------------------
# Parent Chemical Profile & Plausibility Filters
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ChemContext:
    neutral: FormulaDict
    parent_rdbe2: int
    max_rdbe2: int
    parent_oc: float
    parent_has_ps: bool
    parent_is_salt_cluster: bool
    siloxane_mode: bool
    methyl_siloxane: bool
    parent_si: int
    parent_o: int
    parent_c: int
    pdms_canon: frozenset[str]


def _build_canonical_pdms(spec: AdductSpec, methyl_siloxane: bool) -> frozenset[str]:
    """Build exact Hill formula strings of canonical cyclic/linear/Me-capped PDMS fragment ions."""
    if not methyl_siloxane or spec.sign <= 0:
        return frozenset()
    p_si = spec.neutral.get("Si", 0)
    p_o = spec.neutral.get("O", 0)
    p_c = spec.neutral.get("C", 0)
    prec = spec.prec_formula
    out: set[str] = set()

    def add_if_valid(f: FormulaDict) -> None:
        clean = {k: v for k, v in f.items() if v > 0}
        if not clean or any(v < 0 for v in f.values()):
            return
        if prec is not None and not is_subformula(clean, prec):
            return
        out.add(format_hill(clean))

    for n in range(1, p_si + 1):
        # [SiMe3]+ (n=1 -> 73.0468) and [SiMe3-(C2H6OSi)_{n-1}]+ (147, 221, 295, 369, ...)
        add_if_valid({"C": 2 * n + 1, "H": 6 * n + 3, "O": n - 1, "Si": n})
        # [SiMe3-(C2H6OSi)_{n-1} + H2O]+ (91, 165, 239, 313, ...)
        add_if_valid({"C": 2 * n + 1, "H": 6 * n + 5, "O": n, "Si": n})
        # [(C2H6OSi)_n + H]+ (149, 223, 297, ...)
        add_if_valid({"C": 2 * n, "H": 6 * n + 1, "O": n, "Si": n})
        # [(C2H6OSi)_n + H + H2O]+ / [L_n + H]+ (167, 241, 315, ...)
        add_if_valid({"C": 2 * n, "H": 6 * n + 3, "O": n + 1, "Si": n})
        if n >= 2:
            # [(C2H6OSi)_n - CH3]+ / [(C2H6OSi)_n - CH4 + H]+ (133, 207, 281, 355, 429, 503, 577, ...)
            add_if_valid({"C": 2 * n - 1, "H": 6 * n - 3, "O": n, "Si": n})
            # [(C2H6OSi)_n - CH3 + H2O]+ (151, 225, 299, 373, 447, ...)
            add_if_valid({"C": 2 * n - 1, "H": 6 * n - 1, "O": n + 1, "Si": n})
            # [(C2H6OSi)_n - 2CH3 + OH]+ (209, 283, ...) and +H2O (227, 301, ...)
            add_if_valid({"C": 2 * n - 2, "H": 6 * n - 5, "O": n + 1, "Si": n})
            add_if_valid({"C": 2 * n - 2, "H": 6 * n - 3, "O": n + 2, "Si": n})
        if n >= 3:
            # [(C2H6OSi)_n - CH3 - 2CH4 + H2O]+ (341, 415, 489, 563, ...)
            add_if_valid({"C": 2 * n - 3, "H": 6 * n - 9, "O": n + 1, "Si": n})
            # [(C2H6OSi)_n - CH3 - 2CH4 + 2H2O]+ (285, 359, 433, 507, ...)
            add_if_valid({"C": 2 * n - 3, "H": 6 * n - 7, "O": n + 2, "Si": n})
        if spec.has_nh4:
            # [(C2H6OSi)_n + NH4]+ (240, 314, 388, ...)
            add_if_valid({"C": 2 * n, "H": 6 * n + 4, "N": 1, "O": n, "Si": n})
            # [HO-(C2H6OSi)_n-H + NH4]+ (linear PDMS, RDBE = -1.5)
            if p_o >= p_si + 1:
                add_if_valid({"C": 2 * n, "H": 6 * n + 6, "N": 1, "O": n + 1, "Si": n})
            # [Me3SiO-(SiMe2O)_{n-2}-SiMe3 + NH4]+ (Me-capped PDMS, RDBE = -1.5)
            if n >= 2 and p_c >= 2 * p_si + 2:
                add_if_valid({"C": 2 * n + 2, "H": 6 * n + 10, "N": 1, "O": n - 1, "Si": n})
    return frozenset(out)


def build_chem_context(spec: AdductSpec) -> ChemContext:
    nf = spec.neutral
    p_r2 = rdbe2(nf)
    p_si = nf.get("Si", 0)
    p_o = nf.get("O", 0)
    p_c = nf.get("C", 0)
    p_na = nf.get("Na", 0)
    p_oc = p_o / max(1, p_c)
    p_has_ps = ("P" in nf) or ("S" in nf)
    # Inorganic sodium-formate clusters like C6H6Na7O12+ (O == 2*C, Na >= 2)
    p_is_salt = p_na >= 2 and p_o >= p_c
    siloxane_mode = p_si >= 2 and p_o >= p_si - 1
    methyl_siloxane = (
        siloxane_mode
        and (p_si - 1 <= p_o <= p_si + 1)
        and (2 * p_si - 2 <= p_c <= 2 * p_si + 2)
        and not any(el not in ("C", "H", "O", "Si") for el in nf)
    )
    pdms_canon = _build_canonical_pdms(spec, methyl_siloxane)
    return ChemContext(
        neutral=nf,
        parent_rdbe2=p_r2,
        max_rdbe2=p_r2 + 6,
        parent_oc=p_oc,
        parent_has_ps=p_has_ps,
        parent_is_salt_cluster=p_is_salt,
        siloxane_mode=siloxane_mode,
        methyl_siloxane=methyl_siloxane,
        parent_si=p_si,
        parent_o=p_o,
        parent_c=p_c,
        pdms_canon=pdms_canon,
    )


def _passes_stoich_rules(f: FormulaDict, ctx: ChemContext) -> bool:
    """Check siloxane stoichiometry, alkali metal coordination, and O/C polyperoxide rules."""
    c = f.get("C", 0)
    h = f.get("H", 0)
    o = f.get("O", 0)
    si = f.get("Si", 0)
    na = f.get("Na", 0)
    k = f.get("K", 0)
    p = f.get("P", 0)
    s = f.get("S", 0)
    n = f.get("N", 0)

    # 1. Siloxane / PDMS airtight stoichiometry
    if ctx.siloxane_mode:
        if si == 0:
            if o >= 2:
                return False
            if ctx.methyl_siloxane:
                # Pure methyl-siloxanes have no C-C or C-O backbone -> no >=50 Da 0-Si fragments
                return False
        else:
            if o < max(0, si - 1) or o > si + 2:
                return False
            if ctx.methyl_siloxane:
                if c < si or c > 2 * si + 2:
                    return False
                if h > 3 * c + o + 2:
                    return False
            else:
                if h > 3 * c + o + 3 * n + 4:
                    return False

    # 2. Alkali metal coordination: Na+/K+ must coordinate at least one heteroatom
    if na > 0 or k > 0:
        if not any(f.get(e, 0) > 0 for e in COORD_ELEMS):
            return False

    # 3. O/C plausibility & polyperoxide ban (for non-P/S/metal/Si organic ions)
    if p == 0 and s == 0 and na == 0 and k == 0 and si == 0:
        if not ctx.parent_is_salt_cluster and c <= 1 and o >= 3:
            return False
        if ctx.parent_oc <= 0.65 and not ctx.parent_has_ps and o > c + 2:
            return False

    return True


def _passes_pdms_neutral_sub(sub: FormulaDict, ctx: ChemContext) -> bool:
    """Strict neutral oligomer check for non-covalent [sub + NH4]+ on methyl-siloxanes."""
    si = sub.get("Si", 0)
    o = sub.get("O", 0)
    c = sub.get("C", 0)
    h = sub.get("H", 0)
    if si < 1:
        return False
    # Cyclic D_n: (C2H6OSi)_n
    if o == si and c == 2 * si and h == 6 * si:
        return True
    # Linear L_n: HO-(C2H6OSi)_n-H
    if ctx.parent_o >= ctx.parent_si + 1 and o == si + 1 and c == 2 * si and h == 6 * si + 2:
        return True
    # Methyl-capped MD_kM: Me3SiO-(SiMe2O)_{n-2}-SiMe3
    if ctx.parent_c >= 2 * ctx.parent_si + 2 and si >= 2 and o == si - 1 and c == 2 * si + 2 and h == 6 * si + 6:
        return True
    return False


def _passes_onium_rdbe_neg05(f: FormulaDict, sign: int) -> bool:
    """RDBE = -0.5 (rdbe2 == -1) requires an onium-capable heteroatom."""
    if sign > 0:
        return any(f.get(e, 0) > 0 for e in POS_ONIUM_ELEMS)
    return any(f.get(e, 0) > 0 for e in NEG_ONIUM_ELEMS)


# ---------------------------------------------------------------------------
# Fast Pure-NumPy Heavy-Atom Subformula Lattice (MIST-style, zero H enumeration)
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class FormulaCandidate:
    formula: FormulaDict
    fstr: str
    theo_mz: float
    ppm: float
    is_rad: int
    nl_pen: float
    weird_pen: float
    carrier_pen: float


class SubformulaLattice:
    """Sorted heavy-atom composition table enabling vectorized O(log N) subformula search."""

    def __init__(self, bounds: dict[str, int]) -> None:
        self.elems: tuple[str, ...] = tuple(
            e for e in HEAVY_ORDER if e != "H" and bounds.get(e, 0) > 0
        )
        self.max_counts: tuple[int, ...] = tuple(bounds[e] for e in self.elems)
        self.n_elems: int = len(self.elems)

        if self.n_elems == 0:
            self.counts = np.zeros((1, 0), dtype=np.uint8)
            self.masses = np.zeros(1, dtype=np.float64)
            self.h_ub = np.array([3], dtype=np.int16)
            self.rdbe2_base = np.array([2], dtype=np.int16)
            return

        grids = [np.arange(c + 1, dtype=np.uint8) for c in self.max_counts]
        mesh = np.meshgrid(*grids, indexing="ij")
        counts = np.stack([g.ravel() for g in mesh], axis=1)  # (N, E)

        elem_masses = np.array([ELEM_MASS[e] for e in self.elems], dtype=np.float64)
        masses = counts.astype(np.float64) @ elem_masses

        # 2 * RDBE = 2 + sum(coeff_e * n_e) - H
        # Even-electron bound RDBE >= -0.5 <=> 2*RDBE >= -1 <=> H <= rdbe2_base + 1
        rdbe2_coeffs = np.array([RDBE2_COEFF[e] for e in self.elems], dtype=np.int16)
        rdbe2_base = (2 + counts.astype(np.int16) @ rdbe2_coeffs).astype(np.int16)
        h_ub = (rdbe2_base + 1).astype(np.int16)

        order = np.argsort(masses, kind="mergesort")
        self.counts = counts[order]
        self.masses = masses[order]
        self.rdbe2_base = rdbe2_base[order]
        self.h_ub = h_ub[order]

    def find_candidates(
        self,
        obs_mz: float,
        tol: float,
        sign: int,
        h_max: int,
        ctx: ChemContext,
        prec_formula: FormulaDict | None,
        allow_cluster_rdbe: bool = False,
    ) -> list[FormulaCandidate]:
        """Return ALL chemically valid subformula candidates matching obs_mz at z=1."""
        target = obs_mz + sign * ELECTRON_MASS
        lo = int(np.searchsorted(self.masses, target - h_max * MASS_H - tol - 1e-6, side="left"))
        hi = int(np.searchsorted(self.masses, target + tol + 1e-6, side="right"))
        if hi <= lo:
            return []

        sub_m = self.masses[lo:hi]
        rem = target - sub_m
        h = np.rint(rem / MASS_H).astype(np.int32)
        err = rem - h * MASS_H

        h_cap = self.h_ub[lo:hi] + (2 if allow_cluster_rdbe else 0)
        ok = (h >= 0) & (h <= h_max) & (h <= h_cap) & (np.abs(err) <= tol)
        idxs = np.nonzero(ok)[0]
        if idxs.size == 0:
            return []

        out: list[FormulaCandidate] = []
        elems = self.elems
        max_r2 = ctx.max_rdbe2
        for rel_i in idxs:
            gi = lo + int(rel_i)
            hi_val = int(h[rel_i])
            r2 = int(self.rdbe2_base[gi]) - hi_val
            if r2 > max_r2:
                continue
            row = self.counts[gi]
            if row.sum() == 0:
                continue
            is_rad = 1 if (r2 & 1) == 0 else 0
            if is_rad and r2 < 0:
                continue

            f: FormulaDict = {}
            for k in range(self.n_elems):
                v = int(row[k])
                if v:
                    f[elems[k]] = v
            if hi_val > 0:
                f["H"] = hi_val

            if r2 == -1 and not _passes_onium_rdbe_neg05(f, sign):
                continue
            if not _passes_stoich_rules(f, ctx):
                continue

            nl_pen = 0.0
            if prec_formula is not None:
                nl = sub_formula(prec_formula, f)
                if nl is None:
                    continue
                if nl:
                    nl_r2 = rdbe2(nl)
                    if nl_r2 < -6:
                        continue
                    if nl_r2 < 0:
                        nl_pen = 0.5

            theo = (float(sub_m[rel_i]) + hi_val * MASS_H) - sign * ELECTRON_MASS
            ppm = (obs_mz - theo) / theo * 1e6
            weird_pen = 6.0 if (hi_val == 0 and f.get("C", 0) >= 3 and len(f) == 1) else 0.0
            out.append(FormulaCandidate(f, format_hill(f), theo, ppm, is_rad, nl_pen, weird_pen, 0.0))

        return out

    def find_noncovalent_carrier_candidates(
        self,
        obs_mz: float,
        tol: float,
        sign: int,
        carrier: FormulaDict,
        carrier_mass: float,
        h_max_sub: int,
        ctx: ChemContext,
        prec_formula: FormulaDict | None,
        is_nh4: bool = False,
    ) -> list[FormulaCandidate]:
        """Strict non-covalent carrier pass on neutral-monomer lattice: F = sub + carrier.

        Requires `sub` to be a valid neutral even-electron subformula of parent M:
          - 0 <= rdbe2(sub) <= parent_rdbe2 + 2 and rdbe2(sub) even
          - H(sub) >= 0 and sub has at least one coordinating heteroatom (O/Si/N/P/S)
          - Recovers valid [PEG/PPG/L-PDMS + NH4]+ ions whose ion formula has RDBE = -1.5!
        """
        target_sub = obs_mz + sign * ELECTRON_MASS - carrier_mass
        if target_sub < 10.0:
            return []
        lo = int(np.searchsorted(self.masses, target_sub - h_max_sub * MASS_H - tol - 1e-6, side="left"))
        hi = int(np.searchsorted(self.masses, target_sub + tol + 1e-6, side="right"))
        if hi <= lo:
            return []

        sub_m = self.masses[lo:hi]
        rem = target_sub - sub_m
        h_sub = np.rint(rem / MASS_H).astype(np.int32)
        err = rem - h_sub * MASS_H

        # Neutral closed-shell molecule has rdbe2(sub) >= 0 <=> h_sub <= rdbe2_base
        ok = (h_sub >= 0) & (h_sub <= h_max_sub) & (h_sub <= self.rdbe2_base[lo:hi]) & (np.abs(err) <= tol)
        idxs = np.nonzero(ok)[0]
        if idxs.size == 0:
            return []

        out: list[FormulaCandidate] = []
        elems = self.elems
        max_sub_r2 = ctx.parent_rdbe2 + 2
        for rel_i in idxs:
            gi = lo + int(rel_i)
            hs = int(h_sub[rel_i])
            r2_sub = int(self.rdbe2_base[gi]) - hs
            # Must be even-electron neutral molecule: 0 <= r2_sub <= parent_rdbe2 + 2, even!
            if r2_sub < 0 or r2_sub > max_sub_r2 or (r2_sub & 1) != 0:
                continue
            row = self.counts[gi]
            if row.sum() == 0:
                continue

            sub: FormulaDict = {}
            for k in range(self.n_elems):
                v = int(row[k])
                if v:
                    sub[elems[k]] = v
            if hs > 0:
                sub["H"] = hs

            # Coordinating heteroatom required to bind NH4+ or Cl- non-covalently
            if not any(sub.get(e, 0) > 0 for e in NH4_COORD_ELEMS):
                continue
            if not _passes_stoich_rules(sub, ctx):
                continue
            if is_nh4 and ctx.methyl_siloxane and not _passes_pdms_neutral_sub(sub, ctx):
                continue

            f = add_formulas(sub, carrier)
            nl_pen = 0.0
            if prec_formula is not None:
                nl = sub_formula(prec_formula, f)
                if nl is None:
                    continue
                if nl:
                    nl_r2 = rdbe2(nl)
                    if nl_r2 < -6:
                        continue
                    if nl_r2 < 0:
                        nl_pen = 0.5

            theo = (float(sub_m[rel_i]) + hs * MASS_H + carrier_mass) - sign * ELECTRON_MASS
            ppm = (obs_mz - theo) / theo * 1e6
            out.append(FormulaCandidate(f, format_hill(f), theo, ppm, 0, nl_pen, 0.0, 0.05))

        return out


# ---------------------------------------------------------------------------
# Tier 1: Pure-RDKit Depth-2 Connected Non-Aromatic Bond Cleavage Index
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class FragGroup:
    heavy_key: HeavyKey
    heavy_mass: float
    h_sat: int
    depth: int
    v_cut: int
    masks: tuple[int, ...]


def _mask_to_atoms(mask: int) -> tuple[int, ...]:
    out: list[int] = []
    m = mask
    while m:
        lsb = m & -m
        out.append(lsb.bit_length() - 1)
        m ^= lsb
    return tuple(out)


def _bitmask_bfs(start: int, adj: list[int]) -> int:
    visited = 1 << start
    frontier = visited
    while frontier:
        nxt = 0
        f = frontier
        while f:
            lsb = f & -f
            u = lsb.bit_length() - 1
            nxt |= adj[u]
            f ^= lsb
        frontier = nxt & ~visited
        visited |= frontier
    return visited


class StructureIndex:
    """Precomputed depth-0/1/2 connected non-aromatic cleavage fragments for one SMILES."""

    def __init__(self, smiles: str) -> None:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"RDKit cannot parse SMILES: {smiles!r}")
        self.smiles = smiles
        self.n_atoms = mol.GetNumAtoms()
        self.full_mask = (1 << self.n_atoms) - 1
        self.elems = [a.GetSymbol() for a in mol.GetAtoms()]
        self.h_orig = [int(a.GetTotalNumHs()) for a in mol.GetAtoms()]
        self.formal_charge = int(Chem.GetFormalCharge(mol))

        adj = [0] * self.n_atoms
        bridges: list[tuple[int, int, int, int, int]] = []
        ring_bonds: list[tuple[int, int, int]] = []

        for b in mol.GetBonds():
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            adj[u] |= 1 << v
            adj[v] |= 1 << u

        for b in mol.GetBonds():
            if b.GetIsAromatic():
                continue
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            order = max(1, int(round(b.GetBondTypeAsDouble())))
            if b.IsInRing():
                ring_bonds.append((u, v, order))
            else:
                adj[u] ^= 1 << v
                adj[v] ^= 1 << u
                side_a = _bitmask_bfs(u, adj)
                adj[u] |= 1 << v
                adj[v] |= 1 << u
                side_b = self.full_mask ^ side_a
                bridges.append((u, v, order, side_a, side_b))

        best_mask: dict[int, tuple[int, int]] = {self.full_mask: (0, 0)}

        def record(mask: int, depth: int, v_cut: int) -> None:
            if mask == 0 or mask == self.full_mask:
                return
            prev = best_mask.get(mask)
            if prev is None or (depth, v_cut) < prev:
                best_mask[mask] = (depth, v_cut)

        for _, _, order, side_a, side_b in bridges:
            record(side_a, 1, order)
            record(side_b, 1, order)

        nb = len(bridges)
        for i in range(nb):
            _, _, o1, a1, b1 = bridges[i]
            for j in range(i + 1, nb):
                _, _, o2, a2, b2 = bridges[j]
                o12 = o1 + o2
                for sub in (a1 & a2, a1 & b2, b1 & a2, b1 & b2):
                    if sub and sub != a1 and sub != b1 and sub != a2 and sub != b2:
                        record(sub, 2, o12)

        nr = len(ring_bonds)
        if nr >= 2:
            ring_adj = [0] * self.n_atoms
            for u, v, _ in ring_bonds:
                ring_adj[u] |= 1 << v
                ring_adj[v] |= 1 << u
            atom_comp = [-1] * self.n_atoms
            cid = 0
            for idx in range(self.n_atoms):
                if ring_adj[idx] and atom_comp[idx] < 0:
                    cm = _bitmask_bfs(idx, ring_adj)
                    for a in _mask_to_atoms(cm):
                        atom_comp[a] = cid
                    cid += 1
            by_comp: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
            for u, v, order in ring_bonds:
                by_comp[atom_comp[u]].append((u, v, order))

            for bonds_in_ring in by_comp.values():
                m_len = len(bonds_in_ring)
                for i in range(m_len):
                    u1, v1, o1 = bonds_in_ring[i]
                    adj[u1] ^= 1 << v1
                    adj[v1] ^= 1 << u1
                    for j in range(i + 1, m_len):
                        u2, v2, o2 = bonds_in_ring[j]
                        adj[u2] ^= 1 << v2
                        adj[v2] ^= 1 << u2
                        comp_a = _bitmask_bfs(u1, adj)
                        adj[u2] |= 1 << v2
                        adj[v2] |= 1 << u2
                        if comp_a != self.full_mask:
                            o12 = o1 + o2
                            record(comp_a, 2, o12)
                            record(self.full_mask ^ comp_a, 2, o12)
                    adj[u1] |= 1 << v1
                    adj[v1] |= 1 << u1

        grouped: dict[tuple[HeavyKey, int, int, int], list[int]] = defaultdict(list)
        for mask, (depth, v_cut) in best_mask.items():
            counts: FormulaDict = {}
            h_sum = 0
            m = mask
            while m:
                lsb = m & -m
                idx = lsb.bit_length() - 1
                el = self.elems[idx]
                counts[el] = counts.get(el, 0) + 1
                h_sum += self.h_orig[idx]
                m ^= lsb
            h_sat = h_sum + v_cut
            hk: HeavyKey = tuple(sorted(counts.items()))
            grouped[(hk, h_sat, depth, v_cut)].append(mask)

        groups: list[FragGroup] = []
        for (hk, h_sat, depth, v_cut), masks in grouped.items():
            hm = sum(ELEM_MASS[el] * cnt for el, cnt in hk)
            masks_sorted = tuple(sorted(masks, key=_mask_to_atoms))
            groups.append(FragGroup(hk, hm, h_sat, depth, v_cut, masks_sorted))

        groups.sort(key=lambda g: (g.heavy_mass, g.depth, g.h_sat, g.heavy_key))
        self.groups: list[FragGroup] = groups
        self.heavy_masses = np.array([g.heavy_mass for g in groups], dtype=np.float64)
        self.max_h_sat = max((g.h_sat for g in groups), default=0)


# ---------------------------------------------------------------------------
# Annotation Output Structures
# ---------------------------------------------------------------------------

@dataclass
class PeakAnnotation:
    peak: int
    kind: str                 # 'structure' or 'formula'
    formula: str              # Hill formula (no charge sign)
    theo_mz: float
    ppm: float
    nl_da: float
    nl_formula: str
    atoms: tuple[int, ...]    # empty for 'formula'
    alternatives: int         # 0 if unique or 'formula'
    color: int                # 0..7 or -1
    charge: int = 1           # ion charge (1 for almost all fragments)
    iso_prec: bool = False    # True if isotopic (M+1/M+2) precursor match


@dataclass
class SpectrumResult:
    tier: int                         # 1 or 2
    total_peaks: int                  # peaks with rel >= 1.0%
    explained_peaks: int              # explained peaks with rel >= 1.0%
    explained_intensity_pct: float    # 0..100
    atoms_covered: int                # 0 for Tier 2
    total_atoms: int                  # 0 for Tier 2
    prec_formula: str                 # Hill formula of precursor ion ('' if unknown)
    prec_charge: int                  # precursor charge z (>= 1)
    items: list[PeakAnnotation]       # sorted by peak index


# ---------------------------------------------------------------------------
# Pre-Matching Isotope Satellite Filter (M+1 and M+2 across all charges z)
# ---------------------------------------------------------------------------

def _is_isotope_satellite(
    obs_mz: float,
    inten: float,
    seen_mono: list[tuple[float, float, FormulaDict, int]],
) -> bool:
    """Return True if (obs_mz, inten) is an M+1 (13C/29Si/33S/15N) or M+2 (30Si/34S/37Cl/81Br/13C2)
    isotope satellite of any already-annotated lower-m/z monoisotopic peak.

    Runs BEFORE both Tier-1 structure and Tier-2 formula matching so neither can
    force-fit isotope peaks into bogus monoisotopic subformulas.
    """
    for pmz, pint, pf, pz in seen_mono:
        dm = obs_mz - pmz
        if dm <= 0.20:
            continue
        dm_z = dm * pz
        if dm_z > 2.012:
            continue

        n_c = pf.get("C", 0)
        n_si = pf.get("Si", 0)
        n_s = pf.get("S", 0)
        n_n = pf.get("N", 0)
        n_cl = pf.get("Cl", 0)
        n_br = pf.get("Br", 0)
        n_o = pf.get("O", 0)
        obs_ratio = inten / pint if pint > 0.0 else 999.0

        # --- M+1 check: 13C (+1.003355), 29Si (+0.999568), 33S (+0.999387), 15N (+0.997035) ---
        if 0.995 <= dm_z <= 1.007:
            exp_m1 = n_c * 0.0107 + n_si * 0.0468 + n_s * 0.0075 + n_n * 0.0037
            if exp_m1 >= 0.03 and obs_ratio <= max(0.06, 2.3 * exp_m1):
                dm_exp = (
                    n_c * 0.0107 * 1.003355
                    + n_si * 0.0468 * 0.999568
                    + n_s * 0.0075 * 0.999387
                    + n_n * 0.0037 * 0.997035
                ) / exp_m1
                # Note: +H• is +1.007825 Da (4.47 mDa above 13C); asymmetric non-Si window
                # [-4.5 mDa, +3.0 mDa] catches low-intensity 13C peaks without suppressing +H•.
                if n_si >= 1:
                    if abs(dm_z - dm_exp) <= 0.0045:
                        return True
                else:
                    if (dm_exp - 0.0045) <= dm_z <= (dm_exp + 0.0030):
                        return True

        # --- M+2 check: 30Si/34S/37Cl/81Br (+1.9958..1.9980), 13C2/18O/29Si+13C (+2.0029..2.0067) ---
        # Strictly <= 2.011 Da so genuine +H2 (+2.01565 Da) unsaturation pairs are NEVER suppressed,
        # and strictly >= 1.993 Da so PDMS (+H2O - CH4 = +1.97926 Da) pairs are NEVER suppressed!
        elif 1.993 <= dm_z <= 2.011:
            p_si30 = n_si * 0.0309
            p_s34 = n_s * 0.0425
            p_cl37 = n_cl * 0.3198
            p_br81 = n_br * 0.9728
            p_o18 = n_o * 0.0020
            p_c13_2 = 0.5 * (n_c * 0.0107) ** 2
            p_si29_c13 = (n_si * 0.0468) * (n_c * 0.0107)
            p_si29_2 = 0.5 * (n_si * 0.0468) ** 2
            exp_m2 = p_si30 + p_s34 + p_cl37 + p_br81 + p_o18 + p_c13_2 + p_si29_c13 + p_si29_2
            if exp_m2 >= 0.04 and obs_ratio <= 2.3 * exp_m2:
                dm2_exp = (
                    p_si30 * 1.99684
                    + p_s34 * 1.99580
                    + p_cl37 * 1.99705
                    + p_br81 * 1.99795
                    + p_o18 * 2.00425
                    + p_c13_2 * 2.00671
                    + p_si29_c13 * 2.00292
                    + p_si29_2 * 1.99914
                ) / exp_m2
                if abs(dm_z - dm2_exp) <= 0.0075:
                    return True

    return False


# ---------------------------------------------------------------------------
# Main Explainer Engine (with per-SMILES and per-formula caches)
# ---------------------------------------------------------------------------

class FragmentExplainer:
    """Cached Tier 1 + Tier 2 MS/MS fragment explanation engine."""

    def __init__(self) -> None:
        self._struct_cache: dict[str, StructureIndex] = {}
        self._lattice_cache: dict[tuple[tuple[str, int], ...], SubformulaLattice] = {}

    def _get_structure(self, smiles: str) -> StructureIndex:
        idx = self._struct_cache.get(smiles)
        if idx is None:
            idx = StructureIndex(smiles)
            self._struct_cache[smiles] = idx
        return idx

    def _get_lattice(self, bounds: FormulaDict) -> SubformulaLattice:
        key = tuple((e, bounds[e]) for e in HEAVY_ORDER if e != "H" and bounds.get(e, 0) > 0)
        lat = self._lattice_cache.get(key)
        if lat is None:
            lat = SubformulaLattice(bounds)
            self._lattice_cache[key] = lat
        return lat

    def _cluster_candidates(self, spec: AdductSpec) -> list[tuple[FormulaDict, int, bool]]:
        """Generate explicit formula-only adduct/cluster ion candidates: (formula, charge, is_intact_monomer)."""
        cands: list[tuple[FormulaDict, int, bool]] = []
        M = spec.neutral
        if spec.sign > 0:
            if spec.has_tea:
                cands.append(({"C": 6, "H": 16, "N": 1}, 1, False))  # [TEA+H]+ 102.1277
                cands.append(({"C": 4, "H": 12, "N": 1}, 1, False))  # [TEA+H-C2H4]+ 74.0964
                cands.append(({"C": 3, "H": 10, "N": 1}, 1, False))  # 60.0808
            if spec.has_acn:
                cands.append(({"C": 2, "H": 4, "N": 1}, 1, False))   # [ACN+H]+
                if spec.has_nh4:
                    cands.append(({"C": 2, "H": 7, "N": 2}, 1, False))  # [ACN+NH4]+
            if spec.n_m >= 2 and spec.prec_formula is not None:
                for m_cnt in range(2, spec.n_m + 1):
                    base_m = {k: v * m_cnt for k, v in M.items()}
                    for delta in (
                        {"H": 1},
                        {"Na": 1} if spec.has_na else {},
                        {"K": 1} if spec.has_k else {},
                        {"N": 1, "H": 4} if spec.has_nh4 else {},
                        {"C": 2, "H": 7, "N": 2} if (spec.has_acn and spec.has_nh4) else {},
                    ):
                        if delta:
                            cand = add_formulas(base_m, delta)
                            if is_subformula(cand, spec.prec_formula):
                                cands.append((cand, 1, False))
            if spec.charge >= 2 and spec.prec_formula is not None:
                cands.append((dict(spec.prec_formula), spec.charge, spec.n_m == 1))
                for loss in (
                    {"N": 1, "H": 3},
                    {"N": 2, "H": 6},
                    {"H": 2, "O": 1},
                    {"C": 2, "H": 3, "N": 1},
                ):
                    sub = sub_formula(spec.prec_formula, loss)
                    if sub:
                        cands.append((sub, spec.charge, False))
        else:
            if spec.prec_formula is not None and (spec.n_m >= 2 or spec.n_nahcoo >= 1 or spec.has_fa):
                if spec.n_m >= 2 or spec.n_nahcoo >= 1 or spec.has_fa:
                    cands.append((dict(spec.prec_formula), 1, spec.n_m == 1 and spec.n_nahcoo == 0))
                max_na_total = spec.prec_formula.get("Na", 0)
                for m_cnt in range(1, spec.n_m + 1):
                    base_mh = add_formulas({k: v * m_cnt for k, v in M.items()}, {"H": -1})
                    if all(v >= 0 for v in base_mh.values()) and is_subformula(base_mh, spec.prec_formula):
                        cands.append((base_mh, 1, m_cnt == 1))
                    if max_na_total > 0:
                        for k_f in range(0, spec.n_nahcoo + 1):
                            if m_cnt == 1 and k_f == 0:
                                continue
                            cand = {k: v * m_cnt for k, v in M.items()}
                            cand = add_formulas(cand, {"Na": m_cnt - 1, "H": -m_cnt})
                            if k_f:
                                cand = add_formulas(cand, {"C": k_f, "H": k_f, "Na": k_f, "O": 2 * k_f})
                            if all(v >= 0 for v in cand.values()) and is_subformula(cand, spec.prec_formula):
                                cands.append((cand, 1, False))
                if max_na_total > 0 or spec.has_fa:
                    for j in range(0, max_na_total + 1):
                        cand = {"C": j + 1, "H": j + 1, "O": 2 * (j + 1)}
                        if j > 0:
                            cand["Na"] = j
                        if is_subformula(cand, spec.prec_formula):
                            cands.append((cand, 1, False))
            if spec.charge >= 2 and spec.prec_formula is not None:
                cands.append((dict(spec.prec_formula), spec.charge, spec.n_m == 1))
        seen: set[tuple[str, int]] = set()
        out: list[tuple[FormulaDict, int, bool]] = []
        for f, z, is_mono in cands:
            key = (format_hill(f), z)
            if key not in seen:
                seen.add(key)
                out.append((f, z, is_mono))
        return out

    def _compute_nl(
        self,
        frag_f: FormulaDict,
        frag_z: int,
        spec: AdductSpec,
        iso_prec: bool = False,
    ) -> tuple[float, str]:
        """Compute (nl_da, nl_formula) relative to the precursor ion."""
        if iso_prec or not spec.adduct_known or spec.prec_formula is None:
            return 0.0, ""
        if frag_z != spec.charge:
            return 0.0, ""
        nl = sub_formula(spec.prec_formula, frag_f)
        if nl is None or not nl:
            return 0.0, ""
        return formula_mass(nl), format_hill(nl)

    def _match_tier1_structure(
        self,
        obs_mz: float,
        tol: float,
        sidx: StructureIndex,
        spec: AdductSpec,
        ctx: ChemContext,
    ) -> tuple[FormulaDict, float, float, int, int, tuple[int, ...], int, int, bool] | None:
        """Match a peak structurally against depth-0/1/2 connected RDKit subgraphs.

        Returns:
          (formula, theo_mz, ppm, depth, is_radical, canonical_atoms, alternatives, charge, iso_prec)
        """
        sign = spec.sign
        prec_f = spec.prec_formula
        target = obs_mz + sign * ELECTRON_MASS

        # 0. Intact precursor / intact monomer after adduct loss (depth 0, all heavy atoms)
        all_atoms = tuple(range(sidx.n_atoms))
        best_d0: tuple[float, FormulaDict, float, float, int] | None = None

        def try_d0(f: FormulaDict, z: int = 1) -> None:
            nonlocal best_d0
            if prec_f is not None and not is_subformula(f, prec_f):
                return
            tmz = ion_mz(f, sign, z)
            if abs(obs_mz - tmz) <= tol:
                ppm = (obs_mz - tmz) / tmz * 1e6
                sc = abs(ppm)
                if best_d0 is None or sc < best_d0[0]:
                    best_d0 = (sc, f, tmz, ppm, z)

        if spec.adduct_known and prec_f is not None:
            if spec.n_m == 1 and spec.n_nahcoo == 0 and not spec.has_tea:
                try_d0(prec_f, spec.charge)

            if sign > 0:
                if sidx.formal_charge == 1:
                    try_d0(spec.neutral, 1)
                else:
                    try_d0(add_formulas(spec.neutral, {"H": 1}), 1)
                    if spec.has_nh4:
                        try_d0(add_formulas(spec.neutral, {"N": 1, "H": 4}), 1)
                    if spec.has_na:
                        try_d0(add_formulas(spec.neutral, {"Na": 1}), 1)
                    if spec.has_k:
                        try_d0(add_formulas(spec.neutral, {"K": 1}), 1)
            else:
                if spec.neutral.get("H", 0) >= 1:
                    try_d0(add_formulas(spec.neutral, {"H": -1}), 1)

        if best_d0 is not None:
            _, f0, tmz0, ppm0, z0 = best_d0
            return f0, tmz0, ppm0, 0, 0, all_atoms, 0, z0, False

        # Guard multiply-charged near-precursor zone against z=1 matches
        if spec.charge >= 2 and spec.prec_mz is not None and abs(obs_mz - spec.prec_mz) <= 3.0:
            return None

        # 1. Depth 1/2 connected subgraph cleavage with strict dh & carrier rules
        # Tuple: (carrier_tag, carrier_heavy, carrier_heavy_mass, carrier_h, carrier_pen)
        carriers: list[tuple[str, FormulaDict, float, int, float]] = [("", {}, 0.0, 0, 0.0)]
        if sign > 0:
            if spec.has_na:
                carriers.append(("Na", {"Na": 1}, ELEM_MASS["Na"], 0, 0.2))
            if spec.has_k:
                carriers.append(("K", {"K": 1}, ELEM_MASS["K"], 0, 0.2))
            if spec.has_nh4:
                carriers.append(("NH4", {"N": 1, "H": 4}, ELEM_MASS["N"], 4, 0.4))
        else:
            if spec.has_cl:
                carriers.append(("Cl", {"Cl": 1}, ELEM_MASS["Cl"], 0, 0.3))

        # Candidates: (score, fstr, f, theo, ppm, depth, is_rad, c_tag, masks)
        candidates: list[tuple[float, str, FormulaDict, float, float, int, int, str, tuple[int, ...]]] = []

        for c_tag, c_heavy, c_hmass, c_h, c_pen in carriers:
            adj_target = target - c_hmass
            if c_tag:
                allowed_dh = (0,)
                dh_max_abs = 0
            elif sign > 0:
                allowed_dh = (-1, 0, 1)
                dh_max_abs = 1
            else:
                allowed_dh = (-1, 0)
                dh_max_abs = 1

            lo_m = adj_target - (sidx.max_h_sat + c_h + dh_max_abs) * MASS_H - tol - 1e-6
            hi_m = adj_target + tol + 1e-6
            lo = int(np.searchsorted(sidx.heavy_masses, lo_m, side="left"))
            hi = int(np.searchsorted(sidx.heavy_masses, hi_m, side="right"))
            if hi <= lo:
                continue

            sub_hm = sidx.heavy_masses[lo:hi]
            rem = adj_target - sub_hm
            h_req = np.rint(rem / MASS_H).astype(np.int32)
            err = rem - h_req * MASS_H
            ok = (h_req >= 0) & (np.abs(err) <= tol)
            idxs = np.nonzero(ok)[0]
            if idxs.size == 0:
                continue

            for rel_i in idxs:
                gi = lo + int(rel_i)
                grp = sidx.groups[gi]
                if grp.depth == 0:
                    continue
                hi_val = int(h_req[rel_i])
                dh = hi_val - (grp.h_sat + c_h)
                if dh not in allowed_dh:
                    continue

                sub_f: FormulaDict = {el: cnt for el, cnt in grp.heavy_key}
                if c_tag in ("NH4", "Cl"):
                    # Neutral subgraph before non-covalent carrier
                    if grp.h_sat > 0:
                        sub_f["H"] = grp.h_sat
                    if not any(sub_f.get(e, 0) > 0 for e in NH4_COORD_ELEMS):
                        continue
                    r2_sub = rdbe2(sub_f)
                    if r2_sub < 0 or r2_sub > ctx.parent_rdbe2 + 2 or (r2_sub & 1) != 0:
                        continue
                    if not _passes_stoich_rules(sub_f, ctx):
                        continue
                    if c_tag == "NH4" and ctx.methyl_siloxane and not _passes_pdms_neutral_sub(sub_f, ctx):
                        continue
                    f = add_formulas(sub_f, c_heavy)
                    is_rad = 0
                else:
                    f = dict(sub_f)
                    for el, cnt in c_heavy.items():
                        if el != "H":
                            f[el] = f.get(el, 0) + cnt
                    if hi_val > 0:
                        f["H"] = hi_val

                    r2 = rdbe2(f)
                    if r2 < -1 or r2 > ctx.max_rdbe2:
                        continue
                    is_rad = 1 if (r2 & 1) == 0 else 0
                    if is_rad and r2 < 0:
                        continue
                    if r2 == -1 and not _passes_onium_rdbe_neg05(f, sign):
                        continue
                    if not _passes_stoich_rules(f, ctx):
                        continue

                if prec_f is not None and not is_subformula(f, prec_f):
                    continue

                theo = (grp.heavy_mass + c_hmass + hi_val * MASS_H) - sign * ELECTRON_MASS
                ppm = (obs_mz - theo) / theo * 1e6
                abs_ppm = abs(ppm)
                score = abs_ppm + (5.0 if is_rad else 0.0) + grp.depth * 2.0 + c_pen
                fstr = format_hill(f)
                candidates.append((score, fstr, f, theo, ppm, grp.depth, is_rad, c_tag, grp.masks))

        if not candidates:
            return None

        candidates.sort(key=lambda x: (x[0], x[5], x[1]))
        best = candidates[0]
        win_fstr = best[1]
        win_depth = best[5]
        win_ctag = best[7]

        # Collect ALL distinct heavy-atom masks that produce this winning (formula, depth, carrier)
        all_masks: set[int] = set()
        for c in candidates:
            if c[1] == win_fstr and c[5] == win_depth and c[7] == win_ctag:
                all_masks.update(c[8])

        sorted_masks = sorted(all_masks, key=_mask_to_atoms)
        canonical_atoms = _mask_to_atoms(sorted_masks[0])
        alternatives = max(0, len(sorted_masks) - 1)
        return best[2], best[3], best[4], win_depth, best[6], canonical_atoms, alternatives, 1, False

    def _primary_lattice_bounds(self, spec: AdductSpec) -> tuple[FormulaDict, int, FormulaDict | None, bool]:
        """Build primary heavy-atom lattice bounds WITHOUT adduct N, Cl, or organic modifiers."""
        sign = spec.sign
        has_adduct_cl = (sign < 0) and spec.has_cl and ("Cl" not in spec.neutral)
        # Use prec_formula directly only when it is a clean single-monomer ion without non-covalent
        # modifiers (NH4, Cl, FA/HCOO, ACN, TEA, MeOH, DMSO, NaHCOO).
        if (
            spec.prec_formula is not None
            and spec.n_m == 1
            and spec.charge == 1
            and not spec.has_org_mod
            and not spec.has_nh4
            and not has_adduct_cl
            and spec.n_nahcoo == 0
        ):
            bounds = dict(spec.prec_formula)
            h_max = bounds.get("H", 0)
            return bounds, h_max, spec.prec_formula, False

        # Build strictly from single neutral monomer M (+ H in Pos, + Na/K if present in adduct)
        bounds = dict(spec.neutral)
        if sign > 0:
            bounds = add_formulas(bounds, {"H": 1})
            if spec.has_na:
                max_na = spec.neutral.get("Na", 0) + (2 if "2Na" in spec.adduct else 1)
                if spec.prec_formula is not None:
                    max_na = min(max_na, spec.prec_formula.get("Na", max_na))
                bounds["Na"] = max_na
            if spec.has_k:
                max_k = spec.neutral.get("K", 0) + 1
                if spec.prec_formula is not None:
                    max_k = min(max_k, spec.prec_formula.get("K", max_k))
                bounds["K"] = max_k
        else:
            if spec.has_na and "Na" not in spec.neutral:
                bounds["Na"] = 1

        # Clamp bounds to prec_formula for single-monomer z=1 adducts (e.g. [M-H2O+H]+, [M-H]-)
        if spec.n_m == 1 and spec.charge == 1 and spec.prec_formula is not None:
            for el in list(bounds.keys()):
                pv = spec.prec_formula.get(el, 0)
                if pv <= 0:
                    del bounds[el]
                elif bounds[el] > pv:
                    bounds[el] = pv

        h_max = bounds.get("H", 0)
        prec_check = spec.prec_formula if (spec.adduct_known and spec.charge == 1) else None
        return bounds, h_max, prec_check, False

    def _match_formula_fallback(
        self,
        obs_mz: float,
        tol: float,
        spec: AdductSpec,
        ctx: ChemContext,
        cluster_cands: list[tuple[FormulaDict, int, bool]],
    ) -> tuple[FormulaDict, float, float, int, int, bool] | None:
        """Match a peak via explicit cluster/adduct rules or strict MIST-style subformula lattice
        with separate non-covalent +NH4+ / +Cl- passes and honest ambiguity abstention.

        Returns (formula, theo_mz, ppm, is_radical, charge, iso_prec) or None.
        """
        sign = spec.sign

        # 1. Explicit cluster/adduct rules (including multiply-charged precursor/NL, [TEA+H]+, [ACN+NH4]+, NaHCOO)
        best_cl: tuple[float, FormulaDict, float, float, int] | None = None
        for f, z, _ in cluster_cands:
            tmz = ion_mz(f, sign, z)
            if abs(obs_mz - tmz) <= tol:
                ppm = (obs_mz - tmz) / tmz * 1e6
                sc = abs(ppm)
                if best_cl is None or sc < best_cl[0]:
                    best_cl = (sc, f, tmz, ppm, z)
        if best_cl is not None:
            _, f, tmz, ppm, z = best_cl
            r2 = rdbe2(f)
            is_rad = 0 if (spec.has_nh4 and r2 == -3) else (1 if (r2 & 1) == 0 else 0)
            return f, tmz, ppm, is_rad, z, False

        # 2. Intact monomer precursor (for Tier 2 z=1)
        if spec.adduct_known and spec.prec_formula is not None and spec.charge == 1:
            tmz = spec.prec_mz
            assert tmz is not None
            if abs(obs_mz - tmz) <= tol:
                ppm = (obs_mz - tmz) / tmz * 1e6
                r2 = rdbe2(spec.prec_formula)
                is_rad = 0 if (spec.has_nh4 and r2 == -3) else (1 if (r2 & 1) == 0 else 0)
                return dict(spec.prec_formula), tmz, ppm, is_rad, 1, False

        # 3. Guard multiply-charged precursors (z >= 2) against z=1 lattice matching near precursor
        if spec.charge >= 2 and spec.prec_mz is not None and abs(obs_mz - spec.prec_mz) <= 3.0:
            return None

        # 4. Primary neutral-parent lattice pass (NO adduct N, NO adduct Cl, NO organic modifiers)
        bounds, h_max, prec_check, allow_cl_rdbe = self._primary_lattice_bounds(spec)
        all_cands: list[FormulaCandidate] = []

        max_mass = formula_mass(bounds) - sign * ELECTRON_MASS
        if obs_mz <= max_mass + tol:
            lat = self._get_lattice(bounds)
            all_cands.extend(
                lat.find_candidates(
                    obs_mz=obs_mz,
                    tol=tol,
                    sign=sign,
                    h_max=h_max,
                    ctx=ctx,
                    prec_formula=prec_check,
                    allow_cluster_rdbe=allow_cl_rdbe,
                )
            )

        # 5. Strict non-covalent +NH4+ carrier pass (recovers RDBE = -1.5 [PEG/PPG/L-PDMS + NH4]+ ions)
        if sign > 0 and spec.has_nh4:
            max_nh4_mass = formula_mass(spec.neutral) + MASS_NH4 - ELECTRON_MASS
            if obs_mz <= max_nh4_mass + tol:
                lat_neutral = self._get_lattice(spec.neutral)
                all_cands.extend(
                    lat_neutral.find_noncovalent_carrier_candidates(
                        obs_mz=obs_mz,
                        tol=tol,
                        sign=sign,
                        carrier={"N": 1, "H": 4},
                        carrier_mass=MASS_NH4,
                        h_max_sub=spec.neutral.get("H", 0),
                        ctx=ctx,
                        prec_formula=prec_check,
                        is_nh4=True,
                    )
                )

        # 6. Strict non-covalent +Cl- carrier pass (for [M+Cl]- when Cl not in neutral)
        if sign < 0 and spec.has_cl and "Cl" not in spec.neutral:
            max_cl_mass = formula_mass(spec.neutral) + MASS_CL + ELECTRON_MASS
            if obs_mz <= max_cl_mass + tol:
                lat_neutral = self._get_lattice(spec.neutral)
                all_cands.extend(
                    lat_neutral.find_noncovalent_carrier_candidates(
                        obs_mz=obs_mz,
                        tol=tol,
                        sign=sign,
                        carrier={"Cl": 1},
                        carrier_mass=MASS_CL,
                        h_max_sub=spec.neutral.get("H", 0),
                        ctx=ctx,
                        prec_formula=prec_check,
                        is_nh4=False,
                    )
                )

        if not all_cands:
            return None

        # Deduplicate by Hill formula string (keeping lowest-penalty/best entry)
        dedup: dict[str, FormulaCandidate] = {}
        for c in all_cands:
            prev = dedup.get(c.fstr)
            if prev is None or (c.is_rad, abs(c.ppm), c.carrier_pen) < (prev.is_rad, abs(prev.ppm), prev.carrier_pen):
                dedup[c.fstr] = c

        ee_cands = [c for c in dedup.values() if c.is_rad == 0]
        rad_cands = [c for c in dedup.values() if c.is_rad == 1]

        if ee_cands:
            ee_cands.sort(key=lambda c: (abs(c.ppm) + c.nl_pen + c.weird_pen, abs(c.ppm), c.carrier_pen, c.fstr))
            if len(ee_cands) == 1:
                w = ee_cands[0]
                return w.formula, w.theo_mz, w.ppm, 0, 1, False

            # Check for a unique canonical PDMS template winner
            if ctx.pdms_canon:
                canon_hits = [c for c in ee_cands if c.fstr in ctx.pdms_canon]
                if len(canon_hits) == 1:
                    w = canon_hits[0]
                    return w.formula, w.theo_mz, w.ppm, 0, 1, False

            # Honest ambiguity abstention: abstain if top-2 even-electron formulas are within 2.0 ppm
            if abs(abs(ee_cands[1].ppm) - abs(ee_cands[0].ppm)) < AMBIGUITY_PPM_GAP:
                return None

            w = ee_cands[0]
            return w.formula, w.theo_mz, w.ppm, 0, 1, False

        # Only radical candidates survived
        rad_cands.sort(key=lambda c: (abs(c.ppm) + c.nl_pen + c.weird_pen, abs(c.ppm), c.fstr))
        if len(rad_cands) >= 2 and abs(abs(rad_cands[1].ppm) - abs(rad_cands[0].ppm)) < AMBIGUITY_PPM_GAP:
            return None
        w = rad_cands[0]
        # Require tighter accuracy on radical-only matches so random noise doesn't produce fake radicals
        if abs(w.ppm) > 8.0 and abs(obs_mz - w.theo_mz) > 0.0020:
            return None
        return w.formula, w.theo_mz, w.ppm, 1, 1, False

    def explain_spectrum(
        self,
        peaks: list[tuple[float, float]] | list[list[float]],
        polarity: str,
        adduct: str,
        charge: int,
        formula: str,
        smiles: str = "",
        isotope_tag: str = "M0",
        theo_prec_mz: float | None = None,
        instrument: str = "",
        chemical_class: str = "",
    ) -> SpectrumResult | None:
        """Explain one MS/MS spectrum (Tier 1 if smiles is non-empty, Tier 2 if formula-only).

        Returns None for non-monoisotopic precursors (iso_shift > 0), unknown adducts ([M+?]+),
        or siloxane/PDMS classes carrying a corrupted Si-free placeholder formula.
        """
        smi = str(smiles or "").strip()
        form_str = str(formula or "").strip()
        if not smi and not form_str:
            return None
        if not peaks:
            return None

        neutral: FormulaDict | None
        ic = 0
        sidx: StructureIndex | None = None
        if smi:
            sidx = self._get_structure(smi)
            if form_str:
                neutral, ic = parse_formula(form_str)
            else:
                neutral = None
            if neutral is None:
                neutral = {}
                h_tot = 0
                for el, hc in zip(sidx.elems, sidx.h_orig):
                    neutral[el] = neutral.get(el, 0) + 1
                    h_tot += hc
                if h_tot:
                    neutral["H"] = h_tot
                ic = sidx.formal_charge
        else:
            neutral, ic = parse_formula(form_str)
            if neutral is None:
                return None

        cls_low = str(chemical_class or "").lower()
        if ("siloxane" in cls_low or "pdms" in cls_low) and neutral.get("Si", 0) == 0:
            return None

        spec = parse_adduct(adduct, neutral, ic, polarity, charge, isotope_tag)

        # Gate 1: Refuse monoisotopic explanation on heavy-isotope precursors or unknown adducts
        if spec.iso_shift > 0 or not spec.adduct_known:
            return None

        ctx = build_chem_context(spec)
        tier = 1 if sidx is not None else 2

        bp = max(float(p[1]) for p in peaks)
        if bp <= 0.0:
            return None
        min_int = bp * REL_INT_MIN - 1e-12
        rel_peaks: list[tuple[int, float, float]] = [
            (i, float(p[0]), float(p[1])) for i, p in enumerate(peaks) if float(p[1]) >= min_int
        ]
        total_peaks = len(rel_peaks)
        total_int = sum(v for _, _, v in rel_peaks)
        if total_peaks == 0 or total_int <= 0.0:
            return None

        cluster_cands = self._cluster_candidates(spec)

        # Match peaks in ascending m/z order so monoisotopic parent peaks are registered
        # before potential M+1 / M+2 isotope satellites.
        rel_peaks_by_mz = sorted(rel_peaks, key=lambda x: x[1])
        seen_mono: list[tuple[float, float, FormulaDict, int]] = []
        raw_items: list[tuple[PeakAnnotation, float, int]] = []  # (ann, intensity, depth)

        for pk_idx, obs_mz, inten in rel_peaks_by_mz:
            tol = mass_tol(obs_mz, instrument)

            # Pre-matching M+1 / M+2 isotope-satellite filter (never suppress exact M0 precursor!)
            is_exact_prec = spec.prec_mz is not None and abs(obs_mz - spec.prec_mz) <= tol
            if not is_exact_prec and _is_isotope_satellite(obs_mz, inten, seen_mono):
                continue

            st = self._match_tier1_structure(obs_mz, tol, sidx, spec, ctx) if sidx is not None else None
            # Always evaluate formula fallback unless Tier-1 found an exact depth-0 precursor/monomer match
            fb = (
                None
                if (st is not None and st[3] == 0)
                else self._match_formula_fallback(obs_mz, tol, spec, ctx, cluster_cands)
            )

            use_struct = False
            if st is not None:
                st_f, st_tmz, st_ppm, st_depth, st_rad, st_atoms, st_alts, st_z, st_iso = st
                if fb is None or st_depth == 0:
                    use_struct = True
                else:
                    fb_f, fb_tmz, fb_ppm, fb_rad, fb_z, fb_iso = fb
                    if format_hill(st_f) == format_hill(fb_f):
                        use_struct = True
                    elif fb_rad == 0 and (
                        st_rad == 1
                        or (abs(fb_ppm) < 3.0 and abs(st_ppm) > max(5.0, abs(fb_ppm) + 3.5))
                    ):
                        # Never let a radical or far-off Tier-1 match beat a much closer even-electron formula match
                        use_struct = False
                    else:
                        use_struct = True

            ann: PeakAnnotation | None = None
            matched_f: FormulaDict | None = None
            matched_z = 1
            matched_depth = -1

            if use_struct and st is not None:
                f, tmz, ppm, depth, _, atoms, alts, z, iso_p = st
                matched_f = f
                matched_z = z
                matched_depth = depth
                nl_da, nl_f = self._compute_nl(f, z, spec, iso_p)
                ann = PeakAnnotation(
                    peak=pk_idx,
                    kind="structure",
                    formula=format_hill(f),
                    theo_mz=tmz,
                    ppm=ppm,
                    nl_da=nl_da,
                    nl_formula=nl_f,
                    atoms=atoms,
                    alternatives=alts,
                    color=-1,
                    charge=z,
                    iso_prec=iso_p,
                )
            elif fb is not None:
                f, tmz, ppm, _, z, iso_p = fb
                matched_f = f
                matched_z = z
                nl_da, nl_f = self._compute_nl(f, z, spec, iso_p)
                ann = PeakAnnotation(
                    peak=pk_idx,
                    kind="formula",
                    formula=format_hill(f),
                    theo_mz=tmz,
                    ppm=ppm,
                    nl_da=nl_da,
                    nl_formula=nl_f,
                    atoms=(),
                    alternatives=0,
                    color=-1,
                    charge=z,
                    iso_prec=iso_p,
                )

            if ann is None or matched_f is None:
                continue

            seen_mono.append((obs_mz, inten, matched_f, matched_z))
            raw_items.append((ann, inten, matched_depth))

        # Coverage KPIs across ALL explained rel >= 1% peaks (before Tier 2 top-15 storage cap)
        explained_peaks = len(raw_items)
        explained_int = sum(inten for _, inten, _ in raw_items)
        explained_pct = min(100.0, round(explained_int / total_int * 100.0, 1))

        if tier == 1 and sidx is not None:
            total_atoms = sidx.n_atoms
            # Honest atomsCovered KPI: union of displayed `atoms` of depth >= 1 structural fragments ONLY
            # (excludes depth=0 intact precursor and never inflates via symmetric ring rotations).
            covered: set[int] = set()
            for ann, _, depth in raw_items:
                if ann.kind == "structure" and depth >= 1 and len(ann.atoms) < total_atoms:
                    covered.update(ann.atoms)
            atoms_covered = len(covered)

            non_prec = [
                (inten, ann.peak, ann)
                for ann, inten, _ in raw_items
                if ann.kind == "structure" and len(ann.atoms) < total_atoms
            ]
            prec_st = [
                (inten, ann.peak, ann)
                for ann, inten, _ in raw_items
                if ann.kind == "structure" and len(ann.atoms) == total_atoms
            ]
            non_prec.sort(key=lambda x: (-x[0], x[1]))
            prec_st.sort(key=lambda x: (-x[0], x[1]))
            for slot, (_, _, ann) in enumerate((non_prec + prec_st)[:PALETTE_SLOTS]):
                ann.color = slot

            kept = [ann for ann, _, _ in raw_items]
        else:
            total_atoms = 0
            atoms_covered = 0
            if len(raw_items) > TIER2_MAX_ITEMS:
                raw_items.sort(key=lambda x: (-x[1], x[0].peak))
                kept = [ann for ann, _, _ in raw_items[:TIER2_MAX_ITEMS]]
            else:
                kept = [ann for ann, _, _ in raw_items]

        kept.sort(key=lambda a: a.peak)

        prec_f_str = format_hill(spec.prec_formula) if (spec.adduct_known and spec.prec_formula) else ""
        return SpectrumResult(
            tier=tier,
            total_peaks=total_peaks,
            explained_peaks=explained_peaks,
            explained_intensity_pct=explained_pct,
            atoms_covered=atoms_covered,
            total_atoms=total_atoms,
            prec_formula=prec_f_str,
            prec_charge=spec.charge,
            items=kept,
        )
