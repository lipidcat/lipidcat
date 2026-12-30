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
"""MS/MS fragment explanation engine for Lipid CAT (3-Layer Tier 1 + Tier 2).

Layer 1 (Tier 1 Structure + Chemistry Hardening):
  1. Pure-RDKit connected non-aromatic bond cleavage (depth 0/1/2 + O(m) repeated-
     pendant / tert-butyl leaf-pruning on d_core <= 2 + guarded d=3 and pairwise
     independent ring-component d2+d2=d4 with closed-shell neutral-component
     stoichiometry and constitutional-topology ambiguity cap).
  2. Terminal multiple-bond cleavage ban (C=O/P=O/S=O/N=O/C#N) paired with
     tautomerizable amide/urea C(=O)-NH/NH2 imidol dehydration (-H2O), terminal
     -OH/-NH2/-X naked-heteroatom dh=+1 ban, and polarity/adduct-symmetric
     beta-elimination (Neg dh=-3 at d=1; alkali Na+/K+ dh=-2 at d=1..2 with local
     pi-bond feasibility; Pos dh=-3 for heteroatom-anchored unique d=2 cuts or
     multi-OH k_OH >= 2 dehydrations).
  3. Instrument-aware mass tolerances (tight Orbitrap 1.0 mDa / 8.5-10 ppm floor,
     Bruker Q-TOF canonical PDMS tolerance), C2 <-> HNa (+2.406 mDa) trap guards,
     siloxane stoichiometry hardening (h <= 3*c+3, O=Si+3 cages, r2=+7 cages),
     parent-graph topological bounds (max_C(het), min_C_for_O), anomalous 13C
     M+1 chimera veto, Q-TOF post-peak detector ringing suppression, and Orbitrap
     C-trap +H2O hydration veto.
  4. Multi-criteria tie-breaking (C-heteroatom cuts > nested lower-depth masks >
     complementary coverage > atom index), honest atomsCovered excluding depth=0
     and N-1 single-leaf losses, canonical symmetry-orbit coverage, CnH2n+1+
     d=1..2 alternative aggregation, and monomer-relative neutral losses.

Layer 2 (In-Spectrum Cascades, Mechanism Tags & Non-Analyte Annotations):
  1. Explicit mechanism classification (FRAG_MECH 0..10): precursor, secondary_nl
     cascades, cyclization, rearrangement, unsat_series, h2o_adduct, n2_adduct,
     isotope satellites (M+1/M+2), odd-electron radicals, and Thermo Neg chromate
     instrument background (CrO3•-/HCrO3-/CrO4•-/HCrO4-).
  2. Spectrum-level quality flags (spec_flags: precursorOnly, lowPurityOrChimeric,
     qtofRingingFiltered).

Layer 3 (Chemically Verified 2D Rearrangement Product Hook):
  1. Delegates Tier-1 non-structural analyte items to
     ``rearrangement_products.propose_rearrangement_product`` when available,
     promoting validated hits to kind="product" with canonical product SMILES and
     concise human-readable ion labels.
"""
from __future__ import annotations

import heapq
import math
import re
from collections import defaultdict, deque
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

try:
    from rearrangement_products import (
        propose_rearrangement_product as _propose_rearrangement_product,
    )
except ImportError:
    try:
        from .rearrangement_products import (
            propose_rearrangement_product as _propose_rearrangement_product,
        )
    except ImportError:
        _propose_rearrangement_product = None  # type: ignore[assignment]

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
    "Cr": 51.94050623,
}
MASS_H: float = ELEM_MASS["H"]
MASS_NH4: float = ELEM_MASS["N"] + 4.0 * MASS_H
MASS_CL: float = ELEM_MASS["Cl"]
MASS_H2O: float = 2.0 * MASS_H + ELEM_MASS["O"]
MASS_N2: float = 2.0 * ELEM_MASS["N"]
MASS_C13_SHIFT: float = 1.003354835
ELECTRON_MASS: float = 0.000548579909

# Canonical element order for internal keys (Hill order for non-C/H is alphabetical).
HEAVY_ORDER: tuple[str, ...] = (
    "C", "B", "Br", "Ca", "Cl", "F", "I", "K", "N", "Na", "O", "P", "S", "Si",
)

# Contribution to 2 * RDBE = 2 + sum(c_e * n_e):
#   C, Si: +2
#   N, P, B: +1
#   O, S, Ca, Cr: 0
#   H, F, Cl, Br, I, Na, K: -1
RDBE2_COEFF: dict[str, int] = {
    "C": 2, "Si": 2,
    "N": 1, "P": 1, "B": 1,
    "O": 0, "S": 0, "Ca": 0, "Cr": 0,
    "H": -1, "F": -1, "Cl": -1, "Br": -1, "I": -1, "Na": -1, "K": -1,
}

# Exact Layer-2 mechanism codes (aligned with bundle.ts / types.ts)
MECH_NONE: int = 0
MECH_PRECURSOR: int = 1
MECH_SECONDARY_NL: int = 2
MECH_CYCLIZATION: int = 3
MECH_REARRANGEMENT: int = 4
MECH_UNSAT_SERIES: int = 5
MECH_H2O_ADDUCT: int = 6
MECH_N2_ADDUCT: int = 7
MECH_ISOTOPE: int = 8
MECH_RADICAL: int = 9
MECH_INST_BG: int = 10

FRAG_MECH: dict[str, int] = {
    "none": MECH_NONE,
    "precursor": MECH_PRECURSOR,
    "secondary_nl": MECH_SECONDARY_NL,
    "cyclization": MECH_CYCLIZATION,
    "rearrangement": MECH_REARRANGEMENT,
    "unsat_series": MECH_UNSAT_SERIES,
    "h2o_adduct": MECH_H2O_ADDUCT,
    "n2_adduct": MECH_N2_ADDUCT,
    "isotope": MECH_ISOTOPE,
    "radical": MECH_RADICAL,
    "inst_bg": MECH_INST_BG,
}

# Spectrum-level quality flags bitmask
SPEC_FLAG_PRECURSOR_ONLY: int = 1 << 0
SPEC_FLAG_LOW_PURITY_OR_CHIMERIC: int = 1 << 1
SPEC_FLAG_QTOF_RINGING_FILTERED: int = 1 << 2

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
HET_ANCHOR_ELEMS: frozenset[str] = frozenset(("N", "O", "S", "P"))
TERM_HET_ELEMS: frozenset[str] = frozenset(("O", "N", "S", "F", "Cl", "Br", "I"))

# Thermo Neg stainless-steel chromate background ions (matched within 5 ppm)
THERMO_NEG_CHROMATE_BG: tuple[tuple[str, float], ...] = (
    ("CrO3", 99.92580),
    ("HCrO3", 100.93362),
    ("CrO4", 115.92072),
    ("HCrO4", 116.92854),
)

# Canonical in-spectrum secondary neutral loss deltas
SECONDARY_NL_DELTAS: tuple[dict[str, int], ...] = (
    {"H": 2, "O": 1},              # H2O
    {"C": 1, "O": 1},              # CO
    {"N": 1, "H": 3},              # NH3
    {"C": 1, "O": 2},              # CO2
    {"H": 2},                      # H2
    {"C": 2, "H": 2, "O": 1},      # C2H2O (ketene)
    {"C": 3, "H": 6},              # C3H6 (propene)
    {"C": 1, "H": 4},              # CH4
)

# Precompiled RDKit SMARTS patterns
_SMARTS_TBU = Chem.MolFromSmarts("[CX4;H0;R0]([CH3])([CH3])[CH3]")
_SMARTS_AMIDE_IMIDOL = Chem.MolFromSmarts("[OX1]=[CX3]-[NX3;H1,H2]")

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


def is_thermo(instrument: str) -> bool:
    low = instrument.lower()
    return is_orbitrap(instrument) or ("thermo" in low)


def is_agilent_qtof(instrument: str) -> bool:
    low = instrument.lower()
    return ("agilent" in low) or ("6546" in low) or ("qtof" in low)


def is_bruker_qtof(instrument: str) -> bool:
    low = instrument.lower()
    return ("bruker" in low) or ("maxis" in low)


def is_qtof(instrument: str) -> bool:
    return is_agilent_qtof(instrument) or is_bruker_qtof(instrument)


def is_n2_collision_gas(instrument: str) -> bool:
    return is_orbitrap(instrument) or is_bruker_qtof(instrument)


def mass_tol(mz: float, instrument: str = "", is_fallback: bool = False) -> float:
    """Instrument-aware tight mass tolerance (Da).

    - Orbitrap (Exploris 240 / Q Exactive HF):
        structural:       min(4.0 mDa, max(1.0 mDa, 10.0 ppm))
        formula-fallback: min(4.0 mDa, max(1.0 mDa, 8.5 ppm)) (also capped at <= 9.0 ppm)
    - Bruker maXis II & default:
        min(5.0 mDa, max(2.5 mDa, 10.0 ppm))
    - Agilent 6546 Q-TOF:
        min(6.0 mDa, max(3.5 mDa, 15.0 ppm))
    """
    if is_agilent_qtof(instrument):
        return min(0.006, max(0.0035, mz * 15.0e-6))
    if is_orbitrap(instrument):
        if is_fallback:
            return min(0.004, max(0.001, mz * 8.5e-6))
        return min(0.004, max(0.001, mz * 10.0e-6))
    return min(0.005, max(0.0025, mz * 10.0e-6))


def mass_tol_bruker_pdms(mz: float) -> float:
    """Slightly widened low-m/z Bruker Q-TOF tolerance for canonical PDMS ions only."""
    return min(0.006, max(0.0048, mz * 17.0e-6))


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


def _monomer_ion_spec(spec: AdductSpec) -> tuple[FormulaDict | None, str]:
    """Return (prec_mono_formula_dict, adduct_loss_tag) for non-covalent adducts.

    For single-monomer z=1 non-covalent adducts ([M+NH4]+, [M+ACN+NH4]+, [M+FA-H]-,
    [M+HCOO]-, [M+Cl]-, [M+TEA+H]+), returns the canonical protonated/deprotonated
    monomer ion formula and the adduct loss label (e.g. 'NH3', 'ACN+NH3', 'FA').
    """
    if not spec.adduct_known or spec.prec_formula is None or spec.n_m != 1 or spec.charge != 1:
        return None, ""
    if spec.sign > 0:
        if spec.has_acn and spec.has_nh4:
            mono = add_formulas(spec.neutral, {"H": 1})
            if is_subformula(mono, spec.prec_formula):
                return mono, "ACN+NH3"
        elif spec.has_nh4 and not spec.has_org_mod:
            mono = add_formulas(spec.neutral, {"H": 1})
            if is_subformula(mono, spec.prec_formula):
                return mono, "NH3"
        elif spec.has_tea:
            mono = add_formulas(spec.neutral, {"H": 1})
            if is_subformula(mono, spec.prec_formula):
                return mono, "TEA"
    else:
        if spec.has_fa and spec.n_nahcoo == 0 and spec.neutral.get("H", 0) >= 1:
            mono = add_formulas(spec.neutral, {"H": -1})
            if is_subformula(mono, spec.prec_formula):
                return mono, "FA"
        elif spec.has_cl and "Cl" not in spec.neutral and spec.neutral.get("H", 0) >= 1:
            mono = add_formulas(spec.neutral, {"H": -1})
            if is_subformula(mono, spec.prec_formula):
                return mono, "HCl"
    return None, ""


# ---------------------------------------------------------------------------
# Parent Chemical Profile & Plausibility Filters
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ChemContext:
    neutral: FormulaDict
    parent_rdbe2: int
    prec_rdbe2: int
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
    max_c_by_het: tuple[int, ...] | None = None
    min_c_for_o: tuple[int, ...] | None = None
    has_arom: bool = False
    has_het_hub: bool = False
    n_arom_rings: int = 0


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
        if n >= 5:
            # Tricyclic / hydrated silsesquioxane cages O=Si+2 / O=Si+3 (327, 345, 401, 419, ...)
            add_if_valid({"C": 2 * n - 5, "H": 6 * n - 15, "O": n + 2, "Si": n})
            add_if_valid({"C": 2 * n - 5, "H": 6 * n - 13, "O": n + 3, "Si": n})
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


def build_chem_context(spec: AdductSpec, sidx: StructureIndex | None = None) -> ChemContext:
    nf = spec.neutral
    p_r2 = rdbe2(nf)
    prec_r2 = rdbe2(spec.prec_formula) if spec.prec_formula is not None else p_r2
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
    max_r2 = (p_r2 + 8) if siloxane_mode else max(p_r2 + 6, 10)
    return ChemContext(
        neutral=nf,
        parent_rdbe2=p_r2,
        prec_rdbe2=prec_r2,
        max_rdbe2=max_r2,
        parent_oc=p_oc,
        parent_has_ps=p_has_ps,
        parent_is_salt_cluster=p_is_salt,
        siloxane_mode=siloxane_mode,
        methyl_siloxane=methyl_siloxane,
        parent_si=p_si,
        parent_o=p_o,
        parent_c=p_c,
        pdms_canon=pdms_canon,
        max_c_by_het=sidx.max_c_by_het if sidx is not None else None,
        min_c_for_o=sidx.min_c_for_o if sidx is not None else None,
        has_arom=sidx.has_arom_ring if sidx is not None else False,
        has_het_hub=sidx.has_het_hub if sidx is not None else False,
        n_arom_rings=sidx.n_arom_rings if sidx is not None else 0,
    )


def _passes_stoich_rules(
    f: FormulaDict,
    ctx: ChemContext,
    apply_topo_bounds: bool = False,
) -> bool:
    """Check siloxane stoichiometry, alkali metal coordination, O/C, and topological rules."""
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
            if o < max(0, si - 1):
                return False
            if o > si + 2:
                # Allow O = Si + 3 silsesquioxane/hydrated cage ions (D9 419, D16 345/419)
                if not (o == si + 3 and si >= 5 and c <= 2 * si - 3 and rdbe2(f) >= 3):
                    return False
            if ctx.methyl_siloxane:
                if c < si or c > 2 * si + 2:
                    return False
                if n == 0:
                    if h > 3 * c + 3:
                        return False
                else:
                    if h > 3 * c + 3 * n + 4:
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

    # 4. Parent-graph topological bounds on Tier-1 non-siloxane formula fallback
    if apply_topo_bounds and not ctx.siloxane_mode:
        if ctx.min_c_for_o is not None and 0 < o < len(ctx.min_c_for_o):
            if c < ctx.min_c_for_o[o]:
                return False
        if ctx.max_c_by_het is not None and c > 0:
            het_cnt = sum(
                v for el, v in f.items() if el not in ("C", "H", "Na", "K")
            )
            if not ctx.has_arom and not ctx.has_het_hub:
                het_eff = het_cnt
            else:
                het_eff = het_cnt + (2 if ctx.n_arom_rings >= 3 else 1)
            if het_eff < len(ctx.max_c_by_het) and c > ctx.max_c_by_het[het_eff]:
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


def _nl_rdbe2_ok(
    f: FormulaDict,
    nl: FormulaDict,
    ctx: ChemContext,
    has_alkali_adduct: bool,
) -> tuple[bool, float]:
    """Validate neutral-loss RDBE and return (ok, nl_penalty)."""
    if not nl:
        return True, 0.0
    nl_r2 = rdbe2(nl)

    # Alkali [M+Na]+/[M+K]+ guard: reject Na/K-free fragment whose NL contains Na/K with RDBE < 0
    if has_alkali_adduct and f.get("Na", 0) == 0 and f.get("K", 0) == 0:
        if (nl.get("Na", 0) > 0 or nl.get("K", 0) > 0) and nl_r2 < 0:
            return False, 0.0

    if ctx.siloxane_mode:
        nl_floor = min(-10, ctx.prec_rdbe2 - 10)
        if nl_r2 < nl_floor:
            return False, 0.0
    else:
        n_on_nl = nl.get("O", 0) + nl.get("N", 0)
        if n_on_nl == 0:
            nl_floor = 0 if ctx.prec_rdbe2 >= 1 else -2
        else:
            nl_floor = max(-8, -2 * n_on_nl)
            # Also keep relative guard when parent has very low prec_rdbe2
            if ctx.prec_rdbe2 - 6 < nl_floor:
                nl_floor = max(-8, ctx.prec_rdbe2 - 6)
        if nl_r2 < nl_floor:
            return False, 0.0

    return True, (0.5 if nl_r2 < 0 else 0.0)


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
        apply_topo_bounds: bool = False,
        has_alkali_adduct: bool = False,
        ppm_cap: float | None = None,
        bruker_pdms_tol: float | None = None,
    ) -> list[FormulaCandidate]:
        """Return ALL chemically valid subformula candidates matching obs_mz at z=1."""
        search_tol = max(tol, bruker_pdms_tol) if bruker_pdms_tol is not None else tol
        target = obs_mz + sign * ELECTRON_MASS
        lo = int(np.searchsorted(self.masses, target - h_max * MASS_H - search_tol - 1e-6, side="left"))
        hi = int(np.searchsorted(self.masses, target + search_tol + 1e-6, side="right"))
        if hi <= lo:
            return []

        sub_m = self.masses[lo:hi]
        rem = target - sub_m
        h = np.rint(rem / MASS_H).astype(np.int32)
        err = rem - h * MASS_H

        h_cap = self.h_ub[lo:hi] + (2 if allow_cluster_rdbe else 0)
        ok = (h >= 0) & (h <= h_max) & (h <= h_cap) & (np.abs(err) <= search_tol)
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

            fstr = format_hill(f)
            abs_err = abs(float(err[rel_i]))
            if abs_err > tol:
                # Only canonical PDMS ions may use the widened Bruker PDMS low-m/z tolerance
                if bruker_pdms_tol is None or fstr not in ctx.pdms_canon:
                    continue

            if r2 == -1 and not _passes_onium_rdbe_neg05(f, sign):
                continue
            if not _passes_stoich_rules(f, ctx, apply_topo_bounds=apply_topo_bounds):
                continue

            nl_pen = 0.0
            if prec_formula is not None:
                nl = sub_formula(prec_formula, f)
                if nl is None:
                    continue
                ok_nl, nl_pen = _nl_rdbe2_ok(f, nl, ctx, has_alkali_adduct)
                if not ok_nl:
                    continue

            theo = (float(sub_m[rel_i]) + hi_val * MASS_H) - sign * ELECTRON_MASS
            ppm = (obs_mz - theo) / theo * 1e6
            if ppm_cap is not None and abs(ppm) > ppm_cap:
                continue
            weird_pen = 6.0 if (hi_val == 0 and f.get("C", 0) >= 3 and len(f) == 1) else 0.0
            out.append(FormulaCandidate(f, fstr, theo, ppm, is_rad, nl_pen, weird_pen, 0.0))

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
        apply_topo_bounds: bool = False,
        ppm_cap: float | None = None,
        bruker_pdms_tol: float | None = None,
    ) -> list[FormulaCandidate]:
        """Strict non-covalent carrier pass on neutral-monomer lattice: F = sub + carrier."""
        search_tol = max(tol, bruker_pdms_tol) if bruker_pdms_tol is not None else tol
        target_sub = obs_mz + sign * ELECTRON_MASS - carrier_mass
        if target_sub < 10.0:
            return []
        lo = int(np.searchsorted(self.masses, target_sub - h_max_sub * MASS_H - search_tol - 1e-6, side="left"))
        hi = int(np.searchsorted(self.masses, target_sub + search_tol + 1e-6, side="right"))
        if hi <= lo:
            return []

        sub_m = self.masses[lo:hi]
        rem = target_sub - sub_m
        h_sub = np.rint(rem / MASS_H).astype(np.int32)
        err = rem - h_sub * MASS_H

        # Neutral closed-shell molecule has rdbe2(sub) >= 0 <=> h_sub <= rdbe2_base
        ok = (h_sub >= 0) & (h_sub <= h_max_sub) & (h_sub <= self.rdbe2_base[lo:hi]) & (np.abs(err) <= search_tol)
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
            if not _passes_stoich_rules(sub, ctx, apply_topo_bounds=apply_topo_bounds):
                continue
            if is_nh4 and ctx.methyl_siloxane and not _passes_pdms_neutral_sub(sub, ctx):
                continue

            f = add_formulas(sub, carrier)
            fstr = format_hill(f)
            abs_err = abs(float(err[rel_i]))
            if abs_err > tol:
                if bruker_pdms_tol is None or fstr not in ctx.pdms_canon:
                    continue

            nl_pen = 0.0
            if prec_formula is not None:
                nl = sub_formula(prec_formula, f)
                if nl is None:
                    continue
                ok_nl, nl_pen = _nl_rdbe2_ok(f, nl, ctx, has_alkali_adduct=False)
                if not ok_nl:
                    continue

            theo = (float(sub_m[rel_i]) + hs * MASS_H + carrier_mass) - sign * ELECTRON_MASS
            ppm = (obs_mz - theo) / theo * 1e6
            if ppm_cap is not None and abs(ppm) > ppm_cap:
                continue
            out.append(FormulaCandidate(f, fstr, theo, ppm, 0, nl_pen, 0.0, 0.05))

        return out


# ---------------------------------------------------------------------------
# Tier 1: Pure-RDKit Connected Non-Aromatic Bond Cleavage Index
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class FragGroup:
    heavy_key: HeavyKey
    heavy_mass: float
    h_sat: int
    depth: int
    v_cut: int
    masks: tuple[int, ...]
    is_imidol: bool = False
    is_pendant: bool = False
    has_cut_term_het: bool = False
    k_oh: int = 0
    has_het_cut: bool = False
    has_ring_cut: bool = False
    pi_feasible: bool = False
    extra_alts: int = 0
    sym_only_pendant: bool = False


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


def _bitmask_bfs_restricted(start: int, adj: list[int], allowed: int) -> int:
    visited = 1 << start
    frontier = visited
    while frontier:
        nxt = 0
        f = frontier
        while f:
            lsb = f & -f
            u = lsb.bit_length() - 1
            nxt |= adj[u] & allowed
            f ^= lsb
        frontier = nxt & ~visited
        visited |= frontier
    return visited


def _is_connected_mask(mask: int, adj: list[int]) -> bool:
    if mask == 0:
        return False
    s0 = (mask & -mask).bit_length() - 1
    return _bitmask_bfs_restricted(s0, adj, mask) == mask


def _compute_topological_bounds(
    mol: Chem.Mol,
    elems: list[str],
    adj_lists: list[list[int]],
) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Compute sound O(N^2) RDKit-graph topological bounds (max_C(het), min_C_for_O).

    1. max_C(het): exact pure-C component sizes merged by at most het heteroatom bridges.
    2. min_C_for_O[k]: mathematically sound Voronoi lower bound on the minimum number of
       carbon atoms required in any connected subgraph containing k oxygen atoms.
    """
    n = len(elems)

    # 1. Pure-C connected components
    comp = [-1] * n
    c_sizes: list[int] = []
    for i in range(n):
        if elems[i] == "C" and comp[i] < 0:
            q = deque([i])
            comp[i] = len(c_sizes)
            sz = 0
            while q:
                u = q.popleft()
                sz += 1
                for v in adj_lists[u]:
                    if elems[v] == "C" and comp[v] < 0:
                        comp[v] = comp[i]
                        q.append(v)
            c_sizes.append(sz)
    cs = sorted(c_sizes, reverse=True)
    het_gains = sorted(
        (max(1, len(adj_lists[i]) - 1) for i in range(n) if elems[i] != "C"),
        reverse=True,
    )
    max_c_by_het = tuple(
        sum(cs[: 1 + sum(het_gains[:h])]) for h in range(len(het_gains) + 1)
    )

    # 2. Sound Voronoi lower bound min_C_for_O[k]
    o_atoms = [i for i in range(n) if elems[i] == "O"]
    no = len(o_atoms)
    min_c_for_o = [0] * (no + 1)
    if no >= 2:
        dist_o = [[999] * no for _ in range(no)]
        for idx_i, oi in enumerate(o_atoms):
            d = [999] * n
            d[oi] = 0
            pq: list[tuple[int, int]] = [(0, oi)]
            while pq:
                du, u = heapq.heappop(pq)
                if du > d[u]:
                    continue
                for v in adj_lists[u]:
                    nd = du + (1 if elems[v] == "C" else 0)
                    if nd < d[v]:
                        d[v] = nd
                        heapq.heappush(pq, (nd, v))
            for idx_j, oj in enumerate(o_atoms):
                dist_o[idx_i][idx_j] = d[oj]

        # Group O atoms with C-distance <= 1 (e.g., ester/carboxyl O=C-O pairs)
        g_id = [-1] * no
        groups: list[list[int]] = []
        for i in range(no):
            if g_id[i] < 0:
                q = deque([i])
                g_id[i] = len(groups)
                mem: list[int] = []
                while q:
                    u = q.popleft()
                    mem.append(u)
                    for v in range(no):
                        if g_id[v] < 0 and dist_o[u][v] <= 1:
                            g_id[v] = g_id[i]
                            q.append(v)
                groups.append(mem)

        g_info: list[tuple[int, int, int, int]] = []
        for gi, mem in enumerate(groups):
            sub_cnts: list[int] = []
            seen: set[int] = set()
            for u in mem:
                if u in seen:
                    continue
                q = deque([u])
                seen.add(u)
                sc = 0
                while q:
                    x = q.popleft()
                    sc += 1
                    for y in mem:
                        if y not in seen and dist_o[x][y] == 0:
                            seen.add(y)
                            q.append(y)
                sub_cnts.append(sc)
            c_int = 1 if len(sub_cnts) >= 2 else 0
            if len(groups) > 1:
                d_min = min(
                    dist_o[u][v]
                    for u in mem
                    for v in range(no)
                    if g_id[v] != gi
                )
                r_ext = (d_min // 2) if c_int == 0 else max(0, (d_min - 1) // 2)
            else:
                r_ext = 0
            g_info.append((len(mem), max(sub_cnts), c_int, r_ext))

        inf = 9999
        single = [inf] * (no + 1)
        for w, max_sub, c_int, _ in g_info:
            for k in range(1, w + 1):
                cost = 0 if k <= max_sub else c_int
                if cost < single[k]:
                    single[k] = cost

        dp = [inf] * (no + 1)
        dp[0] = 0
        for w, max_sub, c_int, r_ext in g_info:
            ndp = list(dp)
            for prev_k in range(no + 1):
                if dp[prev_k] >= inf:
                    continue
                for take in range(1, w + 1):
                    nk = prev_k + take
                    if nk > no:
                        break
                    cost = dp[prev_k] + r_ext + (0 if take <= max_sub else c_int)
                    if cost < ndp[nk]:
                        ndp[nk] = cost
            dp = ndp

        for k in range(1, no + 1):
            min_c_for_o[k] = min(single[k], dp[k])

    return max_c_by_het, tuple(min_c_for_o)


@dataclass(frozen=True)
class _PendantInfo:
    mask: int
    attach_outside: int
    orbit_sig: tuple[int, ...]


class StructureIndex:
    """Precomputed connected non-aromatic cleavage fragments & topological metadata for one SMILES."""

    def __init__(self, smiles: str) -> None:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"RDKit cannot parse SMILES: {smiles!r}")
        self.mol = mol
        self.smiles = smiles
        self.n_atoms = mol.GetNumAtoms()
        self.full_mask = (1 << self.n_atoms) - 1
        self.elems = [a.GetSymbol() for a in mol.GetAtoms()]
        self.h_orig = [int(a.GetTotalNumHs()) for a in mol.GetAtoms()]
        self.h_total = sum(self.h_orig)
        self.deg = [a.GetDegree() for a in mol.GetAtoms()]
        self.is_arom = [a.GetIsAromatic() for a in mol.GetAtoms()]
        self.is_in_ring = [a.IsInRing() for a in mol.GetAtoms()]
        self.formal_charge = int(Chem.GetFormalCharge(mol))

        # Symmetry orbits (CanonicalRankAtoms without tie-breaking)
        ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
        self.atom_orbits: tuple[int, ...] = tuple(int(r) for r in ranks)
        self.total_orbits: int = len(set(self.atom_orbits))

        self.has_oh: bool = any(
            self.elems[i] == "O" and self.deg[i] == 1 and self.h_orig[i] == 1
            for i in range(self.n_atoms)
        )
        self.has_arom_ring: bool = any(self.is_arom)
        ring_info = mol.GetRingInfo()
        self.is_cyclic: bool = ring_info.NumRings() > 0
        self.n_arom_rings: int = sum(
            1 for r in ring_info.AtomRings() if all(self.is_arom[a] for a in r)
        )

        adj = [0] * self.n_atoms
        adj_lists: list[list[int]] = [[] for _ in range(self.n_atoms)]
        all_bonds: list[tuple[int, int, int, bool]] = []
        for b in mol.GetBonds():
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            o = max(1, int(round(b.GetBondTypeAsDouble())))
            ir = b.IsInRing()
            adj[u] |= 1 << v
            adj[v] |= 1 << u
            adj_lists[u].append(v)
            adj_lists[v].append(u)
            all_bonds.append((u, v, o, ir))
        self.adj = adj
        self.all_bonds = all_bonds
        self.has_het_hub: bool = any(
            self.elems[i] != "C" and self.deg[i] >= 3 for i in range(self.n_atoms)
        )
        n_si = sum(1 for e in self.elems if e == "Si")
        self.is_siloxane_graph: bool = n_si >= 2 and sum(1 for e in self.elems if e == "O") >= n_si - 1

        # Parent-graph topological bounds for Tier-1 non-siloxane formula fallback
        if self.is_siloxane_graph:
            self.max_c_by_het, self.min_c_for_o = (), ()
        else:
            self.max_c_by_het, self.min_c_for_o = _compute_topological_bounds(
                mol, self.elems, adj_lists
            )

        # Identify tautomerizable amide/urea C(=O)-NH/NH2 carbonyl O atoms for imidol dehydration
        imidol_by_o: dict[int, tuple[int, int]] = {}
        if _SMARTS_AMIDE_IMIDOL is not None:
            for o_idx, c_idx, n_idx in mol.GetSubstructMatches(_SMARTS_AMIDE_IMIDOL):
                if self.elems[o_idx] == "O" and self.deg[o_idx] == 1:
                    prev = imidol_by_o.get(o_idx)
                    if prev is None:
                        imidol_by_o[o_idx] = (c_idx, 1 << n_idx)
                    else:
                        imidol_by_o[o_idx] = (c_idx, prev[1] | (1 << n_idx))
        self.imidol_by_o = imidol_by_o

        # Classify terminal single-bond heteroatoms, aromatic c-OH, & beta-eliminable C-OH bonds
        term_het_atoms = 0
        beta_oh_atoms = 0
        arom_oh_atoms = 0
        for i in range(self.n_atoms):
            if self.deg[i] == 1 and self.elems[i] in TERM_HET_ELEMS:
                nbr = adj_lists[i][0]
                b_obj = mol.GetBondBetweenAtoms(i, nbr)
                if b_obj is not None and max(1, int(round(b_obj.GetBondTypeAsDouble()))) == 1:
                    term_het_atoms |= 1 << i
                    if self.elems[i] == "O" and self.h_orig[i] == 1:
                        if self.is_arom[nbr]:
                            arom_oh_atoms |= 1 << i
                        elif self.elems[nbr] == "C":
                            if any(
                                v != i and self.elems[v] in ("C", "N") and self.h_orig[v] >= 1
                                for v in adj_lists[nbr]
                            ):
                                beta_oh_atoms |= 1 << i
        self.term_het_atoms = term_het_atoms
        self.beta_oh_atoms = beta_oh_atoms
        self.arom_oh_atoms = arom_oh_atoms

        # Precompute C-level bitmasks for O(1) popcount-based heavy-atom & H counting
        elem_masks: dict[str, int] = {}
        h_bit_masks: dict[int, int] = {}
        is_carbonyl_c = [False] * self.n_atoms
        is_alpha_or_benz = [False] * self.n_atoms
        for i in range(self.n_atoms):
            el = self.elems[i]
            elem_masks[el] = elem_masks.get(el, 0) | (1 << i)
            hv = self.h_orig[i]
            if hv > 0:
                h_bit_masks[hv] = h_bit_masks.get(hv, 0) | (1 << i)
            if el == "C":
                for nb_i in adj_lists[i]:
                    if self.elems[nb_i] in ("O", "S") and self.deg[nb_i] == 1:
                        is_carbonyl_c[i] = True
                        break
        for i in range(self.n_atoms):
            if self.elems[i] != "C" or self.is_arom[i] or is_carbonyl_c[i]:
                is_alpha_or_benz[i] = True
            elif any(
                self.elems[nb_i] != "C" or self.is_arom[nb_i] or is_carbonyl_c[nb_i]
                for nb_i in adj_lists[i]
            ):
                is_alpha_or_benz[i] = True
        elem_mask_items: tuple[tuple[str, int], ...] = tuple(sorted(elem_masks.items()))
        h_mask_items: tuple[tuple[int, int], ...] = tuple(h_bit_masks.items())

        # Enumerate cuttable non-aromatic bridges and ring bonds (BANNING terminal X=O/S/N/C#N)
        bridges: list[tuple[int, int, int, int, int, bool, bool]] = []
        # tuple: (u, v, order, side_a, side_b, is_ch3_leaf, is_d3_core_bond)
        ring_bonds: list[tuple[int, int, int]] = []

        for b in mol.GetBonds():
            if b.GetIsAromatic():
                continue
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            order = max(1, int(round(b.GetBondTypeAsDouble())))
            # P0.1: Ban terminal multiple-bond cleavage to degree-1 heteroatoms (C=O, P=O, S=O, N=O, C#N)
            if order >= 2 and (
                (self.deg[u] == 1 and self.elems[u] != "C")
                or (self.deg[v] == 1 and self.elems[v] != "C")
            ):
                continue
            if b.IsInRing():
                ring_bonds.append((u, v, order))
            else:
                adj[u] ^= 1 << v
                adj[v] ^= 1 << u
                side_a = _bitmask_bfs(u, adj)
                adj[u] |= 1 << v
                adj[v] |= 1 << u
                side_b = self.full_mask ^ side_a
                is_ch3_leaf = order == 1 and (
                    (self.deg[u] == 1 and self.elems[u] == "C" and self.h_orig[u] == 3)
                    or (self.deg[v] == 1 and self.elems[v] == "C" and self.h_orig[v] == 3)
                )
                is_d3_core = is_alpha_or_benz[u] and is_alpha_or_benz[v]
                bridges.append((u, v, order, side_a, side_b, is_ch3_leaf, is_d3_core))

        # Best direct cleavage masks: mask -> (depth, v_cut, cut_bonds_tuple)
        # cut_bonds_tuple stores (u, v, is_ring) for every cleaved bond so mask analysis is O(depth)!
        best_mask: dict[int, tuple[int, int, tuple[tuple[int, int, bool], ...]]] = {
            self.full_mask: (0, 0, ())
        }

        def record(
            mask: int,
            depth: int,
            v_cut: int,
            cuts: tuple[tuple[int, int, bool], ...],
        ) -> None:
            if mask == 0 or mask == self.full_mask:
                return
            prev = best_mask.get(mask)
            if prev is None or (depth, v_cut) < (prev[0], prev[1]):
                best_mask[mask] = (depth, v_cut, cuts)

        # Depth 1: single bridge cuts
        for u, v, order, side_a, side_b, _, _ in bridges:
            c1 = ((u, v, False),)
            record(side_a, 1, order, c1)
            record(side_b, 1, order, c1)

        # Depth 2: pairs of bridges
        nb = len(bridges)
        d2_non_ch3_bridges: list[tuple[int, int, int, tuple[tuple[int, int, bool], ...]]] = []
        for i in range(nb):
            u1, v1, o1, a1, b1, ch3_1, dh_1 = bridges[i]
            for j in range(i + 1, nb):
                u2, v2, o2, a2, b2, ch3_2, dh_2 = bridges[j]
                o12 = o1 + o2
                c12 = ((u1, v1, False), (u2, v2, False))
                for sub in (a1 & a2, a1 & b2, b1 & a2, b1 & b2):
                    if sub and sub != a1 and sub != b1 and sub != a2 and sub != b2:
                        record(sub, 2, o12, c12)
                        if not ch3_1 and not ch3_2:
                            d2_non_ch3_bridges.append((sub, o12, j, c12))

        # Depth 2: intra-ring-component bond pairs
        d2_by_ring_comp: dict[int, list[tuple[int, int, tuple[tuple[int, int, bool], ...]]]] = defaultdict(list)
        all_d2_ring_masks: list[tuple[int, int, tuple[tuple[int, int, bool], ...]]] = []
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

            for comp_cid, bonds_in_ring in by_comp.items():
                m_len = len(bonds_in_ring)
                seen_comp_d2: dict[int, tuple[int, tuple[tuple[int, int, bool], ...]]] = {}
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
                            c12 = ((u1, v1, True), (u2, v2, True))
                            comp_b = self.full_mask ^ comp_a
                            record(comp_a, 2, o12, c12)
                            record(comp_b, 2, o12, c12)
                            for cm_sub in (comp_a, comp_b):
                                prev_entry = seen_comp_d2.get(cm_sub)
                                if prev_entry is None or o12 < prev_entry[0]:
                                    seen_comp_d2[cm_sub] = (o12, c12)
                    adj[u1] |= 1 << v1
                    adj[v1] |= 1 << u1
                d2_list = [(m, o, c) for m, (o, c) in seen_comp_d2.items()]
                d2_by_ring_comp[comp_cid] = d2_list
                all_d2_ring_masks.extend(d2_list)

        # Snapshot d=0..2 masks BEFORE adding d=3..4 (used by O(m) pendant leaf-pruning & imidol)
        d012_masks = dict(best_mask)

        # P1.1: Guarded d=3 (non-CH3 cuts) + pairwise ring-component d2+d2=d4 (skip on siloxanes!)
        if not self.is_siloxane_graph:
            non_ch3_bridge_idxs = [i for i in range(nb) if not bridges[i][5]]
            if self.n_atoms > 42 or len(non_ch3_bridge_idxs) > 28:
                # For large polyesters/antioxidants/triglycerides (e.g. Irganox 1010, TG 54:0),
                # restrict d=3 bridge triples to direct C-heteroatom bridges (ester/ether/amide/OH).
                d3_bridge_set = {i for i in non_ch3_bridge_idxs if bridges[i][6]}
            else:
                d3_bridge_set = set(non_ch3_bridge_idxs)

            d3_budget = 3000
            d3_added = 0

            # 3a: 3 non-CH3 bridges (intersect d=2 non-CH3 masks with interior bridge k > j)
            if d3_bridge_set:
                for sub12, o12, j_idx, c12 in d2_non_ch3_bridges:
                    if d3_added >= d3_budget:
                        break
                    # When restricted on large molecules, also ensure both base bridges are core bridges
                    if self.n_atoms > 42:
                        u0, v0, _ = c12[0]
                        u1, v1, _ = c12[1]
                        if not (
                            is_alpha_or_benz[u0] and is_alpha_or_benz[v0]
                            and is_alpha_or_benz[u1] and is_alpha_or_benz[v1]
                        ):
                            continue
                    for k in range(j_idx + 1, nb):
                        if k not in d3_bridge_set:
                            continue
                        uk, vk, ok, ak, bk, _, _ = bridges[k]
                        if (sub12 & (1 << uk)) and (sub12 & (1 << vk)):
                            o123 = o12 + ok
                            c123 = c12 + ((uk, vk, False),)
                            s1 = sub12 & ak
                            s2 = sub12 & bk
                            if s1 and s1 not in best_mask:
                                record(s1, 3, o123, c123)
                                d3_added += 1
                            if s2 and s2 not in best_mask:
                                record(s2, 3, o123, c123)
                                d3_added += 1
                            if d3_added >= d3_budget:
                                break

            # 3b: 1 ring-component d=2 cut + 1 non-CH3 bridge cut (d=3)
            if all_d2_ring_masks and d3_bridge_set and d3_added < d3_budget:
                for rmask, ro, rc in all_d2_ring_masks:
                    if d3_added >= d3_budget:
                        break
                    for k in d3_bridge_set:
                        uk, vk, ok, ak, bk, _, _ = bridges[k]
                        if (rmask & (1 << uk)) and (rmask & (1 << vk)):
                            ro_k = ro + ok
                            rc_k = rc + ((uk, vk, False),)
                            for sub in (rmask & ak, rmask & bk):
                                if sub and sub != rmask and sub not in best_mask:
                                    record(sub, 3, ro_k, rc_k)
                                    d3_added += 1
                                    if d3_added >= d3_budget:
                                        break

            # 3c: Pairwise independent ring-component d2 + d2 = d4 (e.g. Galaxolidone)
            ring_comp_ids = sorted(d2_by_ring_comp.keys())
            if len(ring_comp_ids) >= 2:
                d4_budget = 2500
                d4_added = 0
                for ci_idx in range(len(ring_comp_ids)):
                    list1 = d2_by_ring_comp[ring_comp_ids[ci_idx]]
                    for cj_idx in range(ci_idx + 1, len(ring_comp_ids)):
                        list2 = d2_by_ring_comp[ring_comp_ids[cj_idx]]
                        for m1, o1, c1 in list1:
                            if d4_added >= d4_budget:
                                break
                            for m2, o2, c2 in list2:
                                sub = m1 & m2
                                if not sub or sub == m1 or sub == m2 or sub in best_mask:
                                    continue
                                if not _is_connected_mask(sub, adj):
                                    continue
                                # Check exact 4 cleaved bonds using the known candidate cut bonds c1 + c2
                                cand_cuts = c1 + c2
                                if all(bool(sub & (1 << bu)) != bool(sub & (1 << bv)) for bu, bv, _ in cand_cuts):
                                    # Verify no extra cut bond exists
                                    record(sub, 4, o1 + o2, cand_cuts)
                                    d4_added += 1
                                    if d4_added >= d4_budget:
                                        break

        # O(depth) mask cut analysis using known cut bonds tuple!
        def analyze_cuts(
            mask: int,
            cuts: tuple[tuple[int, int, bool], ...],
        ) -> tuple[bool, int, bool, bool, bool, int, bool]:
            """Return (has_cut_term_het, k_oh, has_het_cut, has_ring_cut, pi_feasible, het_cut_count, has_arom_oh)."""
            cut_term_het = False
            k_oh = 0
            has_het = False
            has_ring = False
            het_cnt = 0
            has_arom_oh = False
            cut_inside_mask = 0
            for bu, bv, is_ring in cuts:
                in_u = bool(mask & (1 << bu))
                inside = bu if in_u else bv
                outside = bv if in_u else bu
                cut_inside_mask |= 1 << inside
                if is_ring:
                    has_ring = True
                eu, ev = self.elems[bu], self.elems[bv]
                if (eu == "C" and ev in HET_ANCHOR_ELEMS) or (
                    ev == "C" and eu in HET_ANCHOR_ELEMS
                ):
                    has_het = True
                if eu != ev and (eu == "C" or ev == "C"):
                    het_cnt += 1
                out_bit = 1 << outside
                if self.term_het_atoms & out_bit:
                    cut_term_het = True
                if self.beta_oh_atoms & out_bit:
                    k_oh += 1
                if self.arom_oh_atoms & out_bit:
                    has_arom_oh = True
            pi_ok = False
            if mask & (mask - 1):
                cm = cut_inside_mask
                while cm:
                    lsb = cm & -cm
                    u = lsb.bit_length() - 1
                    nbrs_in = adj[u] & mask
                    if nbrs_in & (cut_inside_mask ^ lsb):
                        pi_ok = True
                        break
                    nm = nbrs_in
                    while nm:
                        nlsb = nm & -nm
                        v = nlsb.bit_length() - 1
                        if self.h_orig[v] >= 1:
                            pi_ok = True
                            break
                        nm ^= nlsb
                    if pi_ok:
                        break
                    cm ^= lsb
            return cut_term_het, k_oh, has_het, has_ring, pi_ok, het_cnt, has_arom_oh

        # Cache per-mask intrinsic tie-break scores:
        # mask -> (same_atom_bonus, het_cut_count, has_het_cut, pi_feasible, has_ring_cut)
        self._mask_meta: dict[int, tuple[int, int, bool, bool, bool]] = {}

        def mask_heavy_h(mask: int) -> tuple[HeavyKey, int]:
            hk_list: list[tuple[str, int]] = []
            for el, em in elem_mask_items:
                cnt = (mask & em).bit_count()
                if cnt:
                    hk_list.append((el, cnt))
            h_sum = 0
            for hv, hm in h_mask_items:
                h_sum += hv * (mask & hm).bit_count()
            return tuple(hk_list), h_sum

        # Group regular masks (d=0..4)
        # key: (hk, h_sat, depth, v_cut, is_imidol, is_pendant, has_cut_term_het, k_oh)
        grouped: dict[
            tuple[HeavyKey, int, int, int, bool, bool, bool, int],
            list[int],
        ] = defaultdict(list)

        # Track total d=2 mask count per (hk, h_sat) across groups for Pos dh=-3 uniqueness check
        d2_mask_sets: dict[tuple[HeavyKey, int], set[int]] = defaultdict(set)
        # Reuse d012 analysis directly for pendant leaf-pruning without re-running analyze_cuts
        base_groups_d012: dict[
            tuple[HeavyKey, int, int, int, bool, int, bool], list[int]
        ] = defaultdict(list)

        for mask, (depth, v_cut, cuts) in best_mask.items():
            hk, h_sum = mask_heavy_h(mask)
            h_sat = h_sum + v_cut
            if depth == 0:
                cut_term_het, k_oh, has_het, has_ring, pi_ok, het_cnt, has_arom_oh = (
                    False, 0, False, False, False, 0, False
                )
            else:
                cut_term_het, k_oh, has_het, has_ring, pi_ok, het_cnt, has_arom_oh = analyze_cuts(mask, cuts)
            self._mask_meta[mask] = (0, het_cnt, has_het, pi_ok, has_ring)
            grouped[(hk, h_sat, depth, v_cut, False, False, cut_term_het, k_oh)].append(mask)
            if depth <= 2:
                base_groups_d012[(hk, h_sat, depth, v_cut, cut_term_het, k_oh, has_arom_oh)].append(mask)
                if depth == 2 and v_cut == 2:
                    d2_mask_sets[(hk, h_sat)].add(mask)

        self._d2_total_masks: dict[tuple[HeavyKey, int], int] = {
            k: len(v) for k, v in d2_mask_sets.items()
        }

        # P0.1b: Amide / urea imidol dehydration (-H2O cut) on d=0..2 base masks
        if imidol_by_o:
            for base_mask, (base_d, base_vc, base_cuts) in d012_masks.items():
                base_hk, base_hsum = mask_heavy_h(base_mask)
                base_hsat = base_hsum + base_vc
                base_het_cnt = self._mask_meta[base_mask][1] if base_d >= 1 else 0
                for o_idx, (c_idx, n_mask) in imidol_by_o.items():
                    if not (base_mask & (1 << o_idx)):
                        continue
                    if not (base_mask & (1 << c_idx)):
                        continue
                    if not (base_mask & n_mask):
                        continue
                    im_mask = base_mask ^ (1 << o_idx)
                    if im_mask == 0:
                        continue
                    im_hsat = base_hsat - 2
                    if im_hsat < 0:
                        continue
                    same_atom = 1 if (base_d >= 1 and (adj[c_idx] & ~base_mask) != 0) else 0
                    het_cnt = base_het_cnt + 1
                    prev_meta = self._mask_meta.get(im_mask)
                    if prev_meta is None or (same_atom, het_cnt) > (prev_meta[0], prev_meta[1]):
                        self._mask_meta[im_mask] = (same_atom, het_cnt, True, False, False)
                    im_counts = dict(base_hk)
                    if im_counts.get("O", 0) <= 1:
                        im_counts.pop("O", None)
                    else:
                        im_counts["O"] -= 1
                    im_hk: HeavyKey = tuple(sorted(im_counts.items()))
                    grouped[(im_hk, im_hsat, base_d + 1, base_vc, True, False, False, 0)].append(im_mask)

        # P0.2: O(m) Repeated-pendant / terminal tert-butyl leaf-pruning on d_core <= 2
        pendant_families = self._find_pendant_families(bridges)
        pendant_groups_acc: dict[
            tuple[HeavyKey, int, int, int, bool, int],
            tuple[list[int], int, bool],
        ] = {}
        if pendant_families:
            for (bhk, bhsat, bd, bvc, cth, koh, haoh), bmasks in base_groups_d012.items():
                for fam in pendant_families:
                    # Skip base masks that ALREADY pruned a pendant of THIS family (prevents comb double-counting!)
                    clean_bmasks = [
                        bm for bm in bmasks
                        if not any((bm & p.mask) == 0 and (bm & (1 << p.attach_outside)) for p in fam)
                    ]
                    if not clean_bmasks:
                        continue
                    # For large molecules (>20 heavy atoms), strictly bar pendant pruning on aromatic c-OH cuts
                    # (keeps BHT-CHO n=17 77.04 phenyl ring while blocking Irganox 1010 711.28 d=9 Ar-OH loss)
                    if haoh and self.n_atoms > 20:
                        continue

                    seen_base_orb: set[tuple[int, ...]] = set()
                    rep_bmasks: list[int] = []
                    for bm in clean_bmasks:
                        osig = tuple(sorted(self.atom_orbits[a] for a in _mask_to_atoms(bm)))
                        if osig not in seen_base_orb:
                            seen_base_orb.add(osig)
                            rep_bmasks.append(bm)
                    n_base_copies = len(clean_bmasks)
                    base_sym_only = len(seen_base_orb) == 1

                    for bm in rep_bmasks:
                        intact = [
                            p for p in fam
                            if (bm & p.mask) == p.mask and (bm & (1 << p.attach_outside))
                        ]
                        m_cnt = len(intact)
                        if m_cnt == 0:
                            continue
                        p0_hk, p0_hsum = mask_heavy_h(intact[0].mask)
                        p0_counts = dict(p0_hk)
                        pend_sym_only = len({p.orbit_sig for p in intact}) == 1
                        cur_mask = bm
                        cur_counts = dict(bhk)
                        bm_meta = self._mask_meta.get(bm, (0, 0, False, False, False))
                        for k in range(1, min(8, m_cnt) + 1):
                            p_rm = intact[k - 1]
                            cur_mask ^= p_rm.mask
                            if cur_mask == 0:
                                break
                            for el, cnt in p0_counts.items():
                                nv = cur_counts.get(el, 0) - cnt
                                if nv <= 0:
                                    cur_counts.pop(el, None)
                                else:
                                    cur_counts[el] = nv
                            new_d = bd + k
                            if new_d <= 2 and cur_mask in d012_masks:
                                continue
                            new_vc = bvc + k
                            new_hsat = bhsat - k * p0_hsum + k
                            new_hk: HeavyKey = tuple(sorted(cur_counts.items()))
                            comb_cnt = math.comb(m_cnt, k) * (
                                n_base_copies // max(1, len(rep_bmasks))
                            )
                            is_sym = base_sym_only and (pend_sym_only or k == m_cnt)
                            if cur_mask not in self._mask_meta:
                                self._mask_meta[cur_mask] = (
                                    0,
                                    bm_meta[1],
                                    bm_meta[2],
                                    bm_meta[3],
                                    bm_meta[4],
                                )
                            pkey = (new_hk, new_hsat, new_d, new_vc, cth, koh)
                            prev_p = pendant_groups_acc.get(pkey)
                            if prev_p is None:
                                pendant_groups_acc[pkey] = ([cur_mask], max(0, comb_cnt - 1), is_sym)
                            else:
                                mlist, prev_extra, prev_sym = prev_p
                                if cur_mask not in mlist:
                                    mlist.append(cur_mask)
                                new_extra = max(prev_extra, max(0, comb_cnt - 1))
                                pendant_groups_acc[pkey] = (mlist, new_extra, prev_sym and is_sym)

        groups: list[FragGroup] = []
        for (hk, h_sat, depth, v_cut, is_im, is_pend, cth, koh), masks in grouped.items():
            hm = sum(ELEM_MASS[el] * cnt for el, cnt in hk)
            uniq_masks = tuple(sorted(set(masks), key=_mask_to_atoms))
            has_het = any(self._mask_meta[m][2] for m in uniq_masks)
            pi_ok = any(self._mask_meta[m][3] for m in uniq_masks)
            has_ring = all(self._mask_meta[m][4] for m in uniq_masks)
            groups.append(
                FragGroup(
                    heavy_key=hk,
                    heavy_mass=hm,
                    h_sat=h_sat,
                    depth=depth,
                    v_cut=v_cut,
                    masks=uniq_masks,
                    is_imidol=is_im,
                    is_pendant=is_pend,
                    has_cut_term_het=cth,
                    k_oh=koh,
                    has_het_cut=has_het,
                    has_ring_cut=has_ring,
                    pi_feasible=pi_ok,
                )
            )

        for (hk, h_sat, depth, v_cut, cth, koh), (mlist, extra_alts, sym_p) in pendant_groups_acc.items():
            hm = sum(ELEM_MASS[el] * cnt for el, cnt in hk)
            uniq_masks = tuple(sorted(set(mlist), key=_mask_to_atoms))
            has_het = any(self._mask_meta[m][2] for m in uniq_masks)
            pi_ok = any(self._mask_meta[m][3] for m in uniq_masks)
            has_ring = all(self._mask_meta[m][4] for m in uniq_masks)
            groups.append(
                FragGroup(
                    heavy_key=hk,
                    heavy_mass=hm,
                    h_sat=h_sat,
                    depth=depth,
                    v_cut=v_cut,
                    masks=uniq_masks,
                    is_imidol=False,
                    is_pendant=True,
                    has_cut_term_het=cth,
                    k_oh=koh,
                    has_het_cut=has_het,
                    has_ring_cut=has_ring,
                    pi_feasible=pi_ok,
                    extra_alts=extra_alts,
                    sym_only_pendant=sym_p,
                )
            )

        groups.sort(key=lambda g: (g.heavy_mass, g.depth, g.h_sat, g.heavy_key))
        self.groups: list[FragGroup] = groups
        self.heavy_masses = np.array([g.heavy_mass for g in groups], dtype=np.float64)
        self.max_h_sat = max((g.h_sat for g in groups), default=0)
        self.direct_heavy_keys: frozenset[HeavyKey] = frozenset(g.heavy_key for g in groups)

    def _find_pendant_families(
        self,
        bridges: list[tuple[int, int, int, int, int, bool, bool]],
    ) -> list[list[_PendantInfo]]:
        """Identify disjoint terminal single-bond pendants: tert-butyl and repeated 3..14-atom
        non-ring pendants (>= 2 disjoint copies), strictly barring C(sp3)-CH3 and aromatic c-OH."""
        families: list[list[_PendantInfo]] = []
        used_atoms = 0

        # 1. tert-butyl pendants: [CX4;H0;R0]([CH3])([CH3])[CH3]
        if _SMARTS_TBU is not None:
            tbu_list: list[_PendantInfo] = []
            seen_tbu: set[int] = set()
            for match in self.mol.GetSubstructMatches(_SMARTS_TBU):
                pmask = 0
                for a in match:
                    pmask |= 1 << a
                if pmask in seen_tbu or (pmask & used_atoms):
                    continue
                # Find single outside attachment atom
                c_root = match[0]
                out_mask = self.adj[c_root] & ~pmask
                if out_mask == 0 or (out_mask & (out_mask - 1)) != 0:
                    continue
                out_idx = out_mask.bit_length() - 1
                osig = tuple(sorted(self.atom_orbits[a] for a in match))
                tbu_list.append(_PendantInfo(pmask, out_idx, osig))
                seen_tbu.add(pmask)
                used_atoms |= pmask
            if tbu_list:
                tbu_list.sort(key=lambda p: p.mask)
                families.append(tbu_list)

        # 2. General repeated 3..14-atom non-ring pendants (>= 2 disjoint copies)
        candidates_by_sig: dict[
            tuple[HeavyKey, int, str, int, tuple[tuple[str, int, int], ...]],
            list[_PendantInfo],
        ] = defaultdict(list)

        for u, v, order, side_a, side_b, is_ch3_leaf, _ in bridges:
            if order != 1 or is_ch3_leaf:
                continue
            for side, root, outside in ((side_a, u, v), (side_b, v, u)):
                if side & used_atoms:
                    continue
                ats = _mask_to_atoms(side)
                sz = len(ats)
                if sz < 3 or sz > 14:
                    continue
                # Must be strictly non-ring
                if any(self.is_in_ring[a] for a in ats):
                    continue
                # Build canonical structural signature independent of atom numbering
                cnts: FormulaDict = {}
                h_sum = 0
                node_sig: list[tuple[str, int, int]] = []
                for a in ats:
                    el = self.elems[a]
                    cnts[el] = cnts.get(el, 0) + 1
                    h_sum += self.h_orig[a]
                    node_sig.append((el, self.deg[a], self.h_orig[a]))
                hk: HeavyKey = tuple(sorted(cnts.items()))
                sig = (hk, h_sum, self.elems[root], self.deg[root], tuple(sorted(node_sig)))
                osig = tuple(sorted(self.atom_orbits[a] for a in ats))
                candidates_by_sig[sig].append(_PendantInfo(side, outside, osig))

        # Prefer larger non-overlapping repeated families first
        sorted_sigs = sorted(
            candidates_by_sig.items(),
            key=lambda kv: (-sum(c for _, c in kv[0][0]), -len(kv[1])),
        )
        for _, plist in sorted_sigs:
            if len(plist) < 2:
                continue
            disjoint: list[_PendantInfo] = []
            fam_mask = 0
            for p in sorted(plist, key=lambda x: x.mask):
                if (p.mask & used_atoms) == 0 and (p.mask & fam_mask) == 0:
                    disjoint.append(p)
                    fam_mask |= p.mask
            if len(disjoint) >= 2:
                families.append(disjoint)
                used_atoms |= fam_mask

        return families

    def mask_orbit_signature(self, mask: int) -> tuple[int, ...]:
        return tuple(sorted(self.atom_orbits[a] for a in _mask_to_atoms(mask)))

    def mask_topology_signature(self, mask: int) -> tuple[tuple[int, ...], tuple[tuple[int, int], ...]]:
        orbs = self.atom_orbits
        a_sig = tuple(sorted(orbs[a] for a in _mask_to_atoms(mask)))
        e_sig_list: list[tuple[int, int]] = []
        for u, v, _, _ in self.all_bonds:
            if (mask & (1 << u)) and (mask & (1 << v)):
                ou, ov = orbs[u], orbs[v]
                e_sig_list.append((ou, ov) if ou <= ov else (ov, ou))
        e_sig_list.sort()
        return a_sig, tuple(e_sig_list)

    def closed_shell_nl_ok(
        self,
        mask: int,
        h_ion: int,
        sign: int,
        c_tag: str,
        c_h: int,
    ) -> bool:
        """Verify detached neutral components can satisfy closed-shell H stoichiometry.

        Blocks impossible single-atom excisions such as :CH2 carbene on ketene losses
        or naked O/NH/halogen excisions.
        """
        if mask == self.full_mask:
            return True
        if c_tag == "":
            # Pos [M+H]+ -> F+ + NL: h_nl = H_M + 1 - H(F)
            # Neg [M-H]- -> F- + NL: h_nl = H_M - 1 - H(F)
            h_nl = self.h_total + sign - h_ion
        else:
            # Non-proton carriers (Na+, K+, NH4+, Cl-): H_M - (H(F) - c_h)
            h_nl = self.h_total - (h_ion - c_h)
        if h_nl < 0:
            return False

        rem = self.full_mask ^ mask
        h_min_tot = 0
        h_sat_tot = 0
        while rem:
            s0 = (rem & -rem).bit_length() - 1
            comp = _bitmask_bfs_restricted(s0, self.adj, rem)
            rem ^= comp
            ats = _mask_to_atoms(comp)
            n_a = len(ats)
            h0 = sum(self.h_orig[a] for a in ats)
            vc = 0
            for bu, bv, bo, _ in self.all_bonds:
                if (comp & (1 << bu)) and (mask & (1 << bv)):
                    vc += bo
                elif (comp & (1 << bv)) and (mask & (1 << bu)):
                    vc += bo
            h_sat_i = h0 + vc
            h_sat_tot += h_sat_i
            if n_a == 1:
                # Single heavy atom MUST leave as saturated hydride (CH4, H2O, NH3, H2S, HX)
                h_min_i = h_sat_i
            elif n_a == 2:
                pair = sorted((self.elems[ats[0]], self.elems[ats[1]]))
                if pair == ["C", "C"]:
                    h_min_i = 2
                elif pair == ["C", "N"]:
                    h_min_i = 1
                elif pair in (["C", "O"], ["N", "N"], ["O", "O"]):
                    h_min_i = 0
                else:
                    h_min_i = max(0, h_sat_i - 2 * vc)
            else:
                h_min_i = 0
            h_min_tot += h_min_i

        return h_min_tot <= h_nl <= h_sat_tot


# ---------------------------------------------------------------------------
# Annotation Output Structures
# ---------------------------------------------------------------------------

@dataclass
class PeakAnnotation:
    peak: int
    kind: str                 # 'structure' | 'product' | 'formula' | 'isotope' | 'artifact'
    formula: str              # Hill formula (no charge sign)
    theo_mz: float
    ppm: float
    nl_da: float
    nl_formula: str
    atoms: tuple[int, ...]    # empty unless kind == 'structure'
    alternatives: int         # 0 if unique or non-structure
    color: int                # 0..7 for top-8 structures, else -1
    charge: int = 1           # ion charge (1 for almost all fragments)
    iso_prec: bool = False    # True if isotopic (M+1/M+2) precursor match
    mech: int = 0             # FRAG_MECH code 0..10
    symmetry_only: bool = False
    parent_peak: int = -1     # 0-based parent peak index in same spectrum, or -1
    product_smiles: str = ""  # Layer-3 validated canonical SMILES
    product_label: str = ""   # Layer-3 human-readable product ion name
    adduct_loss: str = ""     # Non-covalent adduct stripped for monomer-relative NL


@dataclass
class SpectrumResult:
    tier: int                         # 1 or 2
    total_peaks: int                  # peaks with rel >= 1.0%
    explained_peaks: int              # explained analyte peaks with rel >= 1.0%
    explained_intensity_pct: float    # 0..100 (analyte peaks only; excludes isotope/artifact)
    atoms_covered: int                # 0 for Tier 2
    total_atoms: int                  # 0 for Tier 2
    prec_formula: str                 # Hill formula of precursor ion ('' if unknown)
    prec_charge: int                  # precursor charge z (>= 1)
    items: list[PeakAnnotation]       # sorted by peak index
    orbits_covered: int = 0           # canonical symmetry orbits covered (Tier 1)
    total_orbits: int = 0             # total canonical symmetry orbits (Tier 1)
    spec_flags: int = 0               # bit0=precursorOnly, bit1=lowPurityOrChimeric, bit2=qtofRingingFiltered
    prec_mono_formula: str = ""       # Hill formula of monomer ion ([M+H]+/[M-H]-) for non-covalent adducts


# Aliases matching cross-module contract naming
FragmentItem = PeakAnnotation
SpectrumExplanation = SpectrumResult


# ---------------------------------------------------------------------------
# Pre-Matching Isotope Satellite Detector (M+1 and M+2 across all charges z)
# ---------------------------------------------------------------------------

def _find_isotope_parent(
    obs_mz: float,
    inten: float,
    seen_mono: list[tuple[int, float, float, FormulaDict, int]],
    is_qtof_inst: bool = False,
) -> tuple[int, int, float, FormulaDict, int] | None:
    """Return (parent_pk_idx, iso_offset, theo_iso_mz, parent_formula, parent_z) if (obs_mz, inten)
    is an M+1 or M+2 isotope satellite of any already-annotated lower-m/z monoisotopic peak."""
    m1_hi_tol = 0.0045 if is_qtof_inst else 0.0030
    m1_max_dm = 1.0085 if is_qtof_inst else 1.0070

    for ppk, pmz, pint, pf, pz in seen_mono:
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
        if 0.995 <= dm_z <= m1_max_dm:
            exp_m1 = n_c * 0.0107 + n_si * 0.0468 + n_s * 0.0075 + n_n * 0.0037
            if exp_m1 >= 0.03 and obs_ratio <= max(0.06, 2.3 * exp_m1):
                dm_exp = (
                    n_c * 0.0107 * 1.003355
                    + n_si * 0.0468 * 0.999568
                    + n_s * 0.0075 * 0.999387
                    + n_n * 0.0037 * 0.997035
                ) / exp_m1
                if n_si >= 1:
                    if abs(dm_z - dm_exp) <= 0.0045:
                        return ppk, 1, pmz + dm_exp / pz, pf, pz
                else:
                    if (dm_exp - 0.0045) <= dm_z <= (dm_exp + m1_hi_tol):
                        return ppk, 1, pmz + dm_exp / pz, pf, pz

        # --- M+2 check: 30Si/34S/37Cl/81Br (+1.9958..1.9980), 13C2/18O/29Si+13C (+2.0029..2.0067) ---
        # Strictly <= 2.011 Da so genuine +H2 (+2.01565 Da) unsaturation pairs are NEVER suppressed,
        # and strictly >= 1.985 (Si-rich Q-TOF) / 1.993 Da so PDMS (+H2O - CH4 = +1.97926 Da) pairs are NEVER suppressed!
        m2_min_dm = 1.985 if (is_qtof_inst and n_si >= 2) else 1.993
        if m2_min_dm <= dm_z <= 2.011:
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
                lo_tol = 0.014 if (is_qtof_inst and n_si >= 2) else 0.0075
                if (dm2_exp - lo_tol) <= dm_z <= (dm2_exp + 0.0075):
                    return ppk, 2, pmz + dm2_exp / pz, pf, pz

    return None


def _is_isotope_satellite(
    obs_mz: float,
    inten: float,
    seen_mono: list[tuple[float, float, FormulaDict, int]] | list[tuple[int, float, float, FormulaDict, int]],
    is_qtof_inst: bool = False,
) -> bool:
    """Backward-compatible boolean wrapper over _find_isotope_parent."""
    if not seen_mono:
        return False
    if len(seen_mono[0]) == 4:
        norm = [(-1, pmz, pint, pf, pz) for pmz, pint, pf, pz in seen_mono]  # type: ignore[misc]
    else:
        norm = seen_mono  # type: ignore[assignment]
    return _find_isotope_parent(obs_mz, inten, norm, is_qtof_inst=is_qtof_inst) is not None


# ---------------------------------------------------------------------------
# Q-TOF Detector Ringing Helper
# ---------------------------------------------------------------------------

def _classify_qtof_ringing(
    rel_peaks_by_mz: list[tuple[int, float, float]],
    bp: float,
    instrument: str,
) -> tuple[set[int], set[int]]:
    """Return (hard_suppress_pks, soft_ringing_pks) for Bruker/Agilent Q-TOF detector ringing.

    - Bruker Q-TOF: post-peak side-lobes +15..+60 mDa at < 15% of a >= 35% BP peak -> hard suppress.
    - Agilent Q-TOF:
        +15..+75 mDa at <= 30% of a >= 12% BP peak -> hard suppress (detector ringing shoulder).
        +75..+450 mDa at <= 30% of a >= 15% BP peak -> soft ringing (suppress high-depth / implausible / formula fits).
    """
    hard_sup: set[int] = set()
    soft_ring: set[int] = set()
    is_br = is_bruker_qtof(instrument)
    is_ag = is_agilent_qtof(instrument)
    if not (is_br or is_ag):
        return hard_sup, soft_ring

    n = len(rel_peaks_by_mz)
    for i in range(n):
        pk_i, mz_i, int_i = rel_peaks_by_mz[i]
        for j in range(i - 1, -1, -1):
            _, mz_j, int_j = rel_peaks_by_mz[j]
            dm = mz_i - mz_j
            if dm > 0.450:
                break
            if dm < 0.015:
                continue
            if is_br:
                if int_j >= 0.35 * bp and dm <= 0.060 and int_i < 0.15 * int_j:
                    hard_sup.add(pk_i)
                    break
            elif is_ag:
                if int_j >= 0.12 * bp and dm <= 0.075 and int_i <= 0.30 * int_j:
                    hard_sup.add(pk_i)
                    break
                if int_j >= 0.15 * bp and dm <= 0.450 and int_i <= 0.30 * int_j:
                    soft_ring.add(pk_i)
                    break
    return hard_sup, soft_ring


# ---------------------------------------------------------------------------
# Main Explainer Engine (with per-SMILES and per-formula caches)
# ---------------------------------------------------------------------------

@dataclass
class _StructMatch:
    formula: FormulaDict
    theo_mz: float
    ppm: float
    depth: int
    is_rad: int
    masks: tuple[int, ...]
    alternatives: int
    symmetry_only: bool
    charge: int
    iso_prec: bool
    c_tag: str
    c_h: int
    is_pendant: bool


class FragmentExplainer:
    """Cached 3-Layer Tier 1 + Tier 2 MS/MS fragment explanation engine."""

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
        prec_mono_f: FormulaDict | None = None,
        mono_adduct_loss: str = "",
    ) -> tuple[float, str, str]:
        """Compute (nl_da, nl_formula, adduct_loss) relative to monomer or precursor ion."""
        if iso_prec or not spec.adduct_known or spec.prec_formula is None:
            return 0.0, "", ""
        if frag_z != spec.charge:
            return 0.0, "", ""
        if prec_mono_f is not None and mono_adduct_loss and is_subformula(frag_f, prec_mono_f):
            nl_m = sub_formula(prec_mono_f, frag_f)
            if nl_m is None or not nl_m:
                return 0.0, "", mono_adduct_loss
            return formula_mass(nl_m), format_hill(nl_m), mono_adduct_loss
        nl = sub_formula(spec.prec_formula, frag_f)
        if nl is None or not nl:
            return 0.0, "", ""
        return formula_mass(nl), format_hill(nl), ""

    def _match_tier1_structure(
        self,
        obs_mz: float,
        tol: float,
        sidx: StructureIndex,
        spec: AdductSpec,
        ctx: ChemContext,
    ) -> _StructMatch | None:
        """Match a peak structurally against connected RDKit subgraphs (Layer 1 P0+P1)."""
        sign = spec.sign
        prec_f = spec.prec_formula
        target = obs_mz + sign * ELECTRON_MASS
        prec_is_ee = (
            prec_f is None
            or spec.charge >= 2
            or (rdbe2(prec_f) & 1) == 1
        )
        has_alkali_adduct = spec.has_na or spec.has_k

        # 0. Intact precursor / intact monomer after adduct loss (depth 0, all heavy atoms)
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
            return _StructMatch(
                formula=f0,
                theo_mz=tmz0,
                ppm=ppm0,
                depth=0,
                is_rad=0,
                masks=(sidx.full_mask,),
                alternatives=0,
                symmetry_only=False,
                charge=z0,
                iso_prec=False,
                c_tag="",
                c_h=0,
                is_pendant=False,
            )

        # Guard multiply-charged near-precursor zone against z=1 matches
        if spec.charge >= 2 and spec.prec_mz is not None and abs(obs_mz - spec.prec_mz) <= 3.0:
            return None

        # 1. Connected subgraph cleavage with polarity/adduct-symmetric dh rules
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

        # Candidates:
        # (score, fstr, f, theo, ppm, depth, is_rad, c_tag, c_h, masks, is_pend, extra_alts, sym_pend)
        candidates: list[
            tuple[
                float, str, FormulaDict, float, float, int, int, str, int,
                tuple[int, ...], bool, int, bool
            ]
        ] = []

        for c_tag, c_heavy, c_hmass, c_h, c_pen in carriers:
            adj_target = target - c_hmass
            if c_tag in ("NH4", "Cl"):
                dh_hi = 0
                dh_lo = 0
            elif c_tag in ("Na", "K"):
                dh_hi = 0
                dh_lo = -2
            elif sign > 0:
                dh_hi = 1
                dh_lo = -5  # supports k_OH >= 2 multi-OH dehydrations (-3, -5) and d=2 het-anchored (-3)
            else:
                dh_hi = 0
                dh_lo = -3  # supports Neg beta-elimination dh = -3 at d=1

            lo_m = adj_target - (sidx.max_h_sat + c_h + dh_hi) * MASS_H - tol - 1e-6
            hi_m = adj_target - max(0, dh_lo) * MASS_H + tol + 1e-6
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
                if dh < dh_lo or dh > dh_hi:
                    continue

                dh_pen = 0.0
                cand_masks = grp.masks

                # --- Strict per-mechanism dh gating ---
                if grp.is_imidol:
                    # Amide/urea imidol dehydration (-H2O): exact neutral dehydration stoichiometry ONLY
                    if c_tag in ("NH4", "Cl"):
                        continue
                    if c_tag in ("Na", "K"):
                        if dh != 0:
                            continue
                    elif sign > 0:
                        if dh != 1:
                            continue
                    else:
                        if dh != -1:
                            continue
                    dh_pen = 0.3
                elif c_tag in ("NH4", "Cl"):
                    if dh != 0:
                        continue
                elif c_tag in ("Na", "K"):
                    if dh == 0:
                        pass
                    elif dh == -2:
                        # P0.3b: Alkali beta-elimination dh=-2 at d=1..2 guarded by local pi-bond feasibility
                        if grp.depth > 2 or not grp.pi_feasible:
                            continue
                        cand_masks = tuple(m for m in grp.masks if sidx._mask_meta[m][3])
                        if not cand_masks:
                            continue
                        dh_pen = 1.5
                    else:
                        continue
                elif sign > 0:
                    # Pos protonated ion
                    if dh in (-1, 0, 1):
                        # Ban impossible naked-heteroatom dh=+1 loss when cleaving terminal -OH/-NH2/-SH/-X
                        if dh == 1 and grp.has_cut_term_het:
                            continue
                    elif dh == -3:
                        # P0.3c: Pos dh=-3 ONLY for:
                        # (a) d=2, v_cut=2 acyclic heteroatom-anchored unique cuts (<=2 total d=2 masks,
                        #     retains het, parent_rdbe2 >= 2, rdbe2 <= parent+3, not single-atom excision)
                        # (b) k_OH >= 2 cleaved terminal beta-eliminable C-OH bonds
                        allow_a = (
                            grp.depth == 2
                            and grp.v_cut == 2
                            and not grp.is_pendant
                            and not grp.has_ring_cut
                            and grp.has_het_cut
                            and ctx.parent_rdbe2 >= 2
                            and any(el in HET_ANCHOR_ELEMS for el, _ in grp.heavy_key)
                            and sidx._d2_total_masks.get((grp.heavy_key, grp.h_sat), 99) <= 2
                            and sum(cnt for _, cnt in grp.heavy_key) < sidx.n_atoms - 1
                        )
                        allow_b = grp.k_oh >= 2
                        if not (allow_a or allow_b):
                            continue
                        if allow_a and not allow_b:
                            het_masks = tuple(
                                m for m in grp.masks
                                if sidx._mask_meta[m][2] and not sidx._mask_meta[m][4]
                            )
                            if not het_masks or len(het_masks) > 2:
                                continue
                            cand_masks = het_masks
                        dh_pen = 1.5 if not allow_b else 0.5
                    elif dh <= -5 and (dh & 1) != 0:
                        # P0.3c(b): multi-OH dehydration dh in {+1 - 2*j} for j = 1..k_OH (e.g. k_OH=3 -> dh=-5)
                        j_oh = (1 - dh) // 2
                        if grp.k_oh < 2 or j_oh > grp.k_oh:
                            continue
                        dh_pen = 0.5 * (j_oh - 1)
                    else:
                        continue
                else:
                    # Neg deprotonated ion
                    if dh in (-1, 0):
                        pass
                    elif dh == -3:
                        # P0.3a: Neg beta-elimination dh=-3 at d=1 (slight penalty vs dh=-1)
                        if grp.depth != 1 or grp.is_pendant:
                            continue
                        dh_pen = 1.5
                    else:
                        continue

                sub_f: FormulaDict = {el: cnt for el, cnt in grp.heavy_key}
                if c_tag in ("NH4", "Cl"):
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
                    # Additional RDBE cap for Pos d=2 heteroatom-anchored dh=-3
                    if sign > 0 and c_tag == "" and dh == -3 and grp.k_oh < 2:
                        if r2 > ctx.parent_rdbe2 + 3:
                            continue
                    is_rad = 1 if (r2 & 1) == 0 else 0
                    # P1.2: Block odd-electron radical Tier-1 structural hits on even-electron precursors
                    if is_rad and prec_is_ee:
                        continue
                    if is_rad and r2 < 0:
                        continue
                    if r2 == -1 and not _passes_onium_rdbe_neg05(f, sign):
                        continue
                    if not _passes_stoich_rules(f, ctx):
                        continue

                if prec_f is not None:
                    nl = sub_formula(prec_f, f)
                    if nl is None:
                        continue
                    # Reject Na/K-free structural hit with impossible Na/K-bearing NL_RDBE < 0
                    if has_alkali_adduct and f.get("Na", 0) == 0 and f.get("K", 0) == 0:
                        if (nl.get("Na", 0) > 0 or nl.get("K", 0) > 0) and rdbe2(nl) < 0:
                            continue

                # P1.1(a): Closed-shell neutral-component H stoichiometry check on d >= 3 or terminal het cuts
                if grp.depth >= 3 or grp.has_cut_term_het:
                    valid_masks = tuple(
                        m for m in cand_masks
                        if sidx.closed_shell_nl_ok(m, hi_val, sign, c_tag, c_h)
                    )
                    if not valid_masks:
                        continue
                    cand_masks = valid_masks

                # P1.1(b): Constitutional-topology ambiguity cap (<= 4 distinct topologies) for non-pendant d >= 3
                if grp.depth >= 3 and not grp.is_pendant:
                    topos = {sidx.mask_topology_signature(m) for m in cand_masks}
                    if len(topos) > 4:
                        continue

                theo = (grp.heavy_mass + c_hmass + hi_val * MASS_H) - sign * ELECTRON_MASS
                ppm = (obs_mz - theo) / theo * 1e6
                abs_ppm = abs(ppm)
                # Prefer C-heteroatom cuts slightly on alkali dh=-2 / tied scores
                het_bonus = -0.3 if (c_tag in ("Na", "K") and dh == -2 and grp.has_het_cut) else 0.0
                # Pendant-pruned hits keep compact depth penalty so d_core<=2 + k*tBu isn't penalized vs formula-fb
                eff_depth = min(grp.depth, 3) if grp.is_pendant else grp.depth
                score = abs_ppm + (5.0 if is_rad else 0.0) + eff_depth * 2.0 + c_pen + dh_pen + het_bonus
                fstr = format_hill(f)
                candidates.append(
                    (
                        score, fstr, f, theo, ppm, grp.depth, is_rad, c_tag, c_h,
                        cand_masks, grp.is_pendant, grp.extra_alts, grp.sym_only_pendant,
                    )
                )

        if not candidates:
            return None

        candidates.sort(key=lambda x: (x[0], x[5], x[1]))
        best = candidates[0]
        win_fstr = best[1]
        win_f = best[2]
        win_depth = best[5]
        win_ctag = best[7]
        win_is_pend = best[10]

        # P1.4: Aggregate equivalent masks across d=1..2 for heteroatom-free CnH2n+1+ alkyl cations
        is_alkyl_cation = (
            sign > 0
            and win_ctag == ""
            and win_depth == 1
            and len(win_f) == 2
            and "C" in win_f
            and "H" in win_f
            and win_f["H"] == 2 * win_f["C"] + 1
        )

        all_masks: set[int] = set()
        extra_alts = 0
        all_sym_pend = True
        any_pend = False
        for c in candidates:
            if c[1] == win_fstr and c[7] == win_ctag:
                if c[5] == win_depth or (is_alkyl_cation and c[5] in (1, 2)):
                    all_masks.update(c[9])
                    if c[10]:
                        any_pend = True
                        extra_alts = max(extra_alts, c[11])
                        all_sym_pend = all_sym_pend and c[12]

        # Re-check non-pendant d >= 3 ambiguity cap across combined masks of winning formula
        if win_depth >= 3 and not win_is_pend and not any_pend:
            topos = {sidx.mask_topology_signature(m) for m in all_masks}
            if len(topos) > 4:
                return None

        sorted_masks = tuple(sorted(all_masks, key=_mask_to_atoms))
        if any_pend and extra_alts > 0:
            alternatives = max(len(sorted_masks) - 1, extra_alts)
            orbs = {sidx.mask_orbit_signature(m) for m in sorted_masks}
            sym_only = (alternatives > 0) and all_sym_pend and (len(orbs) == 1)
        else:
            alternatives = max(0, len(sorted_masks) - 1)
            if alternatives > 0:
                orbs = {sidx.mask_orbit_signature(m) for m in sorted_masks}
                sym_only = len(orbs) == 1
            else:
                sym_only = False

        return _StructMatch(
            formula=win_f,
            theo_mz=best[3],
            ppm=best[4],
            depth=win_depth,
            is_rad=best[6],
            masks=sorted_masks,
            alternatives=alternatives,
            symmetry_only=sym_only,
            charge=1,
            iso_prec=False,
            c_tag=win_ctag,
            c_h=best[8],
            is_pendant=win_is_pend or any_pend,
        )

    def _primary_lattice_bounds(self, spec: AdductSpec) -> tuple[FormulaDict, int, FormulaDict | None, bool]:
        """Build primary heavy-atom lattice bounds WITHOUT adduct N, Cl, or organic modifiers."""
        sign = spec.sign
        has_adduct_cl = (sign < 0) and spec.has_cl and ("Cl" not in spec.neutral)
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

    def _is_hna_c2_trap(self, obs_mz: float, cand: FormulaCandidate, sign: int) -> bool:
        """Return True if a >5 ppm +1.8..+2.8 mDa Na-bearing formula swaps HNa -> C2
        into a <2 ppm valid even-electron CHO/CHN formula."""
        if sign <= 0 or cand.formula.get("Na", 0) <= 0:
            return False
        if abs(cand.ppm) <= 5.0:
            return False
        dm = obs_mz - cand.theo_mz
        if not (0.0018 <= dm <= 0.0028):
            return False
        h_cnt = cand.formula.get("H", 0)
        if h_cnt < 1:
            return False
        sw = dict(cand.formula)
        sw["C"] = sw.get("C", 0) + 2
        if h_cnt == 1:
            sw.pop("H", None)
        else:
            sw["H"] = h_cnt - 1
        na_cnt = sw["Na"]
        if na_cnt == 1:
            sw.pop("Na", None)
        else:
            sw["Na"] = na_cnt - 1
        if not all(el in ("C", "H", "O", "N") for el in sw):
            return False
        r2 = rdbe2(sw)
        if r2 < -1 or (r2 & 1) == 0:
            return False
        sw_mz = ion_mz(sw, sign, 1)
        sw_ppm = (obs_mz - sw_mz) / sw_mz * 1e6
        return abs(sw_ppm) < 2.0

    def _match_formula_fallback(
        self,
        obs_mz: float,
        tol: float,
        spec: AdductSpec,
        ctx: ChemContext,
        cluster_cands: list[tuple[FormulaDict, int, bool]],
        apply_topo_bounds: bool = False,
        ppm_cap: float | None = None,
        bruker_pdms_tol: float | None = None,
    ) -> tuple[FormulaDict, float, float, int, int, bool, bool] | None:
        """Match a peak via explicit cluster/adduct rules or strict MIST-style subformula lattice.

        Returns (formula, theo_mz, ppm, is_radical, charge, iso_prec, is_cluster) or None.
        """
        sign = spec.sign
        has_alkali_adduct = spec.has_na or spec.has_k

        # 1. Explicit cluster/adduct rules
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
            return f, tmz, ppm, is_rad, z, False, True

        # 2. Intact monomer precursor (for Tier 2 z=1)
        if spec.adduct_known and spec.prec_formula is not None and spec.charge == 1:
            tmz = spec.prec_mz
            assert tmz is not None
            if abs(obs_mz - tmz) <= tol:
                ppm = (obs_mz - tmz) / tmz * 1e6
                r2 = rdbe2(spec.prec_formula)
                is_rad = 0 if (spec.has_nh4 and r2 == -3) else (1 if (r2 & 1) == 0 else 0)
                return dict(spec.prec_formula), tmz, ppm, is_rad, 1, False, True

        # 3. Guard multiply-charged precursors (z >= 2) against z=1 lattice matching near precursor
        if spec.charge >= 2 and spec.prec_mz is not None and abs(obs_mz - spec.prec_mz) <= 3.0:
            return None

        # 4. Primary neutral-parent lattice pass
        bounds, h_max, prec_check, allow_cl_rdbe = self._primary_lattice_bounds(spec)
        all_cands: list[FormulaCandidate] = []
        search_tol = max(tol, bruker_pdms_tol) if bruker_pdms_tol is not None else tol

        max_mass = formula_mass(bounds) - sign * ELECTRON_MASS
        if obs_mz <= max_mass + search_tol:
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
                    apply_topo_bounds=apply_topo_bounds,
                    has_alkali_adduct=has_alkali_adduct,
                    ppm_cap=ppm_cap,
                    bruker_pdms_tol=bruker_pdms_tol,
                )
            )

        # 5. Strict non-covalent +NH4+ carrier pass
        if sign > 0 and spec.has_nh4:
            max_nh4_mass = formula_mass(spec.neutral) + MASS_NH4 - ELECTRON_MASS
            if obs_mz <= max_nh4_mass + search_tol:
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
                        apply_topo_bounds=apply_topo_bounds,
                        ppm_cap=ppm_cap,
                        bruker_pdms_tol=bruker_pdms_tol,
                    )
                )

        # 6. Strict non-covalent +Cl- carrier pass
        if sign < 0 and spec.has_cl and "Cl" not in spec.neutral:
            max_cl_mass = formula_mass(spec.neutral) + MASS_CL + ELECTRON_MASS
            if obs_mz <= max_cl_mass + search_tol:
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
                        apply_topo_bounds=apply_topo_bounds,
                        ppm_cap=ppm_cap,
                        bruker_pdms_tol=bruker_pdms_tol,
                    )
                )

        if not all_cands:
            return None

        # Deduplicate by Hill formula string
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
            else:
                # Check for a unique canonical PDMS template winner
                w = None
                if ctx.pdms_canon:
                    canon_hits = [c for c in ee_cands if c.fstr in ctx.pdms_canon]
                    if len(canon_hits) == 1:
                        w = canon_hits[0]
                if w is None:
                    # Honest ambiguity abstention: top-2 even-electron formulas within 2.0 ppm
                    if abs(abs(ee_cands[1].ppm) - abs(ee_cands[0].ppm)) < AMBIGUITY_PPM_GAP:
                        return None
                    w = ee_cands[0]
            if self._is_hna_c2_trap(obs_mz, w, sign):
                return None
            return w.formula, w.theo_mz, w.ppm, 0, 1, False, False

        # Only radical candidates survived
        rad_cands.sort(key=lambda c: (abs(c.ppm) + c.nl_pen + c.weird_pen, abs(c.ppm), c.fstr))
        if len(rad_cands) >= 2 and abs(abs(rad_cands[1].ppm) - abs(rad_cands[0].ppm)) < AMBIGUITY_PPM_GAP:
            return None
        w = rad_cands[0]
        if abs(w.ppm) > 5.0 and abs(obs_mz - w.theo_mz) > 0.0015:
            return None
        if self._is_hna_c2_trap(obs_mz, w, sign):
            return None
        return w.formula, w.theo_mz, w.ppm, 1, 1, False, False

    def _has_anomalous_c13_partner(
        self,
        obs_mz: float,
        inten: float,
        f: FormulaDict,
        all_mzs: np.ndarray,
        all_ints: np.ndarray,
    ) -> bool:
        """Anomalous 13C M+1 partner veto on M0 spectra for chimeric small-C formula fits."""
        if inten <= 0.0:
            return False
        if f.get("Si", 0) > 0 or f.get("Cl", 0) > 0 or f.get("Br", 0) > 0 or f.get("S", 0) > 0:
            return False
        n_c = f.get("C", 0)
        if n_c <= 0:
            return False
        target = obs_mz + MASS_C13_SHIFT
        lo = int(np.searchsorted(all_mzs, target - 0.0025, side="left"))
        hi = int(np.searchsorted(all_mzs, target + 0.0025, side="right"))
        if hi <= lo:
            return False
        thresh = max(0.12, 3.0 * n_c * 0.0107)
        for idx in range(lo, hi):
            if float(all_ints[idx]) / inten >= thresh:
                return True
        return False

    def _match_n2_adduct(
        self,
        obs_mz: float,
        seen_mono: list[tuple[int, float, float, FormulaDict, int]],
        spec: AdductSpec,
        ctx: ChemContext,
        sidx: StructureIndex | None,
    ) -> tuple[FormulaDict, float, float, int] | None:
        """Match Orbitrap/Bruker Pos HCD +N2 collision-gas aryl diazonium adducts (<= 1.2 mDa)."""
        # 1. Observed high-RDBE aryl cation in seen_mono + N2
        best: tuple[float, FormulaDict, float, float, int] | None = None
        for ppk, pmz, _, pf, pz in seen_mono:
            if pz != 1 or pf.get("N", 0) > 0 or pf.get("Si", 0) > 0:
                continue
            if abs((obs_mz - pmz) - MASS_N2) > 0.0012:
                continue
            if rdbe2(pf) < 9:  # RDBE >= 4.5
                continue
            if not all(el in ("C", "H", "O") for el in pf):
                continue
            f_n2 = add_formulas(pf, {"N": 2})
            tmz = ion_mz(f_n2, 1, 1)
            err = abs(obs_mz - tmz)
            if err <= 0.0012:
                ppm = (obs_mz - tmz) / tmz * 1e6
                if best is None or err < best[0]:
                    best = (err, f_n2, tmz, ppm, ppk)
        if best is not None:
            return best[1], best[2], best[3], best[4]

        # 2. Canonical aryl diazonium ions even when bare aryl cation is < 1% BP
        has_arom_potential = (
            (sidx is not None and sidx.has_arom_ring)
            or ctx.parent_rdbe2 >= 8
        )
        if not has_arom_potential:
            return None
        p_c = spec.neutral.get("C", 0)
        p_h = spec.neutral.get("H", 0)
        for cand_f, min_r2 in (
            ({"C": 6, "H": 5, "N": 2}, 8),
            ({"C": 10, "H": 7, "N": 2}, 8),
            ({"C": 12, "H": 7, "N": 2}, 14),
        ):
            if p_c >= cand_f["C"] and p_h >= cand_f["H"] and ctx.parent_rdbe2 >= min_r2:
                tmz = ion_mz(cand_f, 1, 1)
                if abs(obs_mz - tmz) <= 0.0012:
                    ppm = (obs_mz - tmz) / tmz * 1e6
                    return cand_f, tmz, ppm, -1
        return None

    def _match_thermo_neg_bg(self, obs_mz: float) -> tuple[str, float, float] | None:
        """Match Thermo Neg stainless-steel chromate background ions within 5.0 ppm."""
        for fstr, theo in THERMO_NEG_CHROMATE_BG:
            ppm = (obs_mz - theo) / theo * 1e6
            if abs(ppm) <= 5.0:
                return fstr, theo, ppm
        return None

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
        precursor_purity: float | None = None,
        ms2_snr: float | None = None,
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

        ctx = build_chem_context(spec, sidx=sidx)
        tier = 1 if sidx is not None else 2
        prec_mono_f, mono_adduct_loss = _monomer_ion_spec(spec)
        prec_mono_str = format_hill(prec_mono_f) if prec_mono_f is not None else ""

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

        # Full spectrum arrays sorted by m/z for anomalous 13C M+1 partner checks (includes <1% peaks)
        all_sorted = sorted((float(p[0]), float(p[1])) for p in peaks)
        all_mzs = np.array([p[0] for p in all_sorted], dtype=np.float64)
        all_ints = np.array([p[1] for p in all_sorted], dtype=np.float64)

        cluster_cands = self._cluster_candidates(spec)
        is_orb = is_orbitrap(instrument)
        is_qt = is_qtof(instrument)
        is_br = is_bruker_qtof(instrument)
        allow_n2 = spec.sign > 0 and is_n2_collision_gas(instrument)
        allow_cr_bg = spec.sign < 0 and is_thermo(instrument)
        orb_fb_ppm_cap = 9.0 if is_orb else None

        rel_peaks_by_mz = sorted(rel_peaks, key=lambda x: x[1])
        hard_ringing, soft_ringing = _classify_qtof_ringing(rel_peaks_by_mz, bp, instrument)
        qtof_ringing_filtered = bool(hard_ringing or soft_ringing)
        chimeric_veto_fired = False

        seen_mono: list[tuple[int, float, float, FormulaDict, int]] = []
        # Analyte & non-analyte records:
        # (ann, inten, depth, matched_f, is_rad, is_cluster, st_match_or_None, obs_mz)
        records: list[
            tuple[PeakAnnotation, float, int, FormulaDict, int, bool, _StructMatch | None, float]
        ] = []

        prec_pk_idx: int = -1
        for pk_idx, obs_mz, inten in rel_peaks_by_mz:
            tol_st = mass_tol(obs_mz, instrument, is_fallback=False)
            tol_fb = mass_tol(obs_mz, instrument, is_fallback=True)
            br_pdms_tol = mass_tol_bruker_pdms(obs_mz) if (is_br and ctx.siloxane_mode) else None
            is_exact_prec = spec.prec_mz is not None and abs(obs_mz - spec.prec_mz) <= tol_st

            # Q-TOF hard post-peak detector ringing suppression (never suppress exact precursor)
            if not is_exact_prec and pk_idx in hard_ringing:
                continue

            # Pre-matching M+1 / M+2 isotope-satellite detection (never suppress exact M0 precursor!)
            if not is_exact_prec:
                iso_hit = _find_isotope_parent(obs_mz, inten, seen_mono, is_qtof_inst=is_qt)
                if iso_hit is not None:
                    ppk, _, theo_iso, pf, pz = iso_hit
                    iso_ppm = (obs_mz - theo_iso) / theo_iso * 1e6
                    iso_ann = PeakAnnotation(
                        peak=pk_idx,
                        kind="isotope",
                        formula=format_hill(pf),
                        theo_mz=theo_iso,
                        ppm=iso_ppm,
                        nl_da=0.0,
                        nl_formula="",
                        atoms=(),
                        alternatives=0,
                        color=-1,
                        charge=pz,
                        iso_prec=(ppk == prec_pk_idx and prec_pk_idx >= 0),
                        mech=MECH_ISOTOPE,
                        parent_peak=ppk,
                    )
                    records.append((iso_ann, inten, -1, pf, 0, False, None, obs_mz))
                    continue

            st = (
                self._match_tier1_structure(obs_mz, tol_st, sidx, spec, ctx)
                if sidx is not None
                else None
            )
            fb = (
                None
                if (st is not None and st.depth == 0)
                else self._match_formula_fallback(
                    obs_mz=obs_mz,
                    tol=tol_fb,
                    spec=spec,
                    ctx=ctx,
                    cluster_cands=cluster_cands,
                    apply_topo_bounds=(tier == 1),
                    ppm_cap=orb_fb_ppm_cap,
                    bruker_pdms_tol=br_pdms_tol,
                )
            )

            # Agilent soft ringing suppression (+75..+450 mDa): block formula-only or d>=3 fits
            if pk_idx in soft_ringing:
                if st is not None and st.depth >= 3:
                    st = None
                if fb is not None and not fb[6]:
                    fb = None

            # Anomalous 13C M+1 partner chimera veto on formula-only non-cluster fallback
            if fb is not None and not fb[6]:
                if self._has_anomalous_c13_partner(obs_mz, inten, fb[0], all_mzs, all_ints):
                    fb = None
                    chimeric_veto_fired = True

            use_struct = False
            if st is not None:
                if fb is None or st.depth == 0:
                    use_struct = True
                else:
                    fb_f, _, fb_ppm, fb_rad, _, _, _ = fb
                    st_has_alk = (st.formula.get("Na", 0) > 0 or st.formula.get("K", 0) > 0)
                    fb_has_alk = (fb_f.get("Na", 0) > 0 or fb_f.get("K", 0) > 0)
                    if format_hill(st.formula) == format_hill(fb_f):
                        use_struct = True
                    elif st_has_alk and not fb_has_alk:
                        # P0.4: NEVER let a Na/K-free fallback override a valid Na/K-retaining Tier-1 structure
                        use_struct = True
                    elif fb_rad == 0 and (
                        st.is_rad == 1
                        or (abs(fb_ppm) < 3.0 and abs(st.ppm) > max(5.0, abs(fb_ppm) + 3.5))
                    ):
                        use_struct = False
                    else:
                        use_struct = True

            # P1.1(c): Orbitrap +H2O trap-hydration veto on cyclic OH-free non-aromatic/siloxane parents
            demoted_h2o_parent = -1
            if (
                use_struct
                and st is not None
                and sidx is not None
                and is_orb
                and st.depth >= 1
                and not st.is_pendant
                and (not sidx.has_oh)
                and (
                    (ctx.siloxane_mode and sidx.is_cyclic)
                    or (sidx.is_cyclic and not sidx.has_arom_ring and sidx._mask_meta[st.masks[0]][4])
                )
                and st.formula.get("O", 0) >= 1
            ):
                rep_atoms = _mask_to_atoms(st.masks[0])
                h_orig_sum = sum(sidx.h_orig[a] for a in rep_atoms)
                dh_orig = (st.formula.get("H", 0) - st.c_h) - h_orig_sum
                if dh_orig >= 2:
                    dehyd = sub_formula(st.formula, {"H": 2, "O": 1})
                    if dehyd is not None:
                        dehyd_str = format_hill(dehyd)
                        for ppk, pmz, _, pf, pz in seen_mono:
                            if pz == 1 and abs((obs_mz - pmz) - MASS_H2O) <= max(tol_st, 0.0020):
                                if format_hill(pf) == dehyd_str:
                                    use_struct = False
                                    demoted_h2o_parent = ppk
                                    break

            ann: PeakAnnotation | None = None
            matched_f: FormulaDict | None = None
            matched_z = 1
            matched_depth = -1
            matched_rad = 0
            matched_is_cluster = False
            matched_st: _StructMatch | None = None

            if use_struct and st is not None:
                matched_f = st.formula
                matched_z = st.charge
                matched_depth = st.depth
                matched_rad = st.is_rad
                matched_st = st
                nl_da, nl_f, ad_loss = self._compute_nl(
                    st.formula, st.charge, spec, st.iso_prec, prec_mono_f, mono_adduct_loss
                )
                rep_atoms = _mask_to_atoms(st.masks[0])
                ann = PeakAnnotation(
                    peak=pk_idx,
                    kind="structure",
                    formula=format_hill(st.formula),
                    theo_mz=st.theo_mz,
                    ppm=st.ppm,
                    nl_da=nl_da,
                    nl_formula=nl_f,
                    atoms=rep_atoms,
                    alternatives=st.alternatives,
                    color=-1,
                    charge=st.charge,
                    iso_prec=st.iso_prec,
                    mech=MECH_PRECURSOR if st.depth == 0 else MECH_NONE,
                    symmetry_only=st.symmetry_only,
                    adduct_loss=ad_loss,
                )
            elif demoted_h2o_parent >= 0 and st is not None:
                matched_f = st.formula
                matched_z = st.charge
                matched_rad = st.is_rad
                nl_da, nl_f, ad_loss = self._compute_nl(
                    st.formula, st.charge, spec, st.iso_prec, prec_mono_f, mono_adduct_loss
                )
                ann = PeakAnnotation(
                    peak=pk_idx,
                    kind="formula",
                    formula=format_hill(st.formula),
                    theo_mz=st.theo_mz,
                    ppm=st.ppm,
                    nl_da=nl_da,
                    nl_formula=nl_f,
                    atoms=(),
                    alternatives=0,
                    color=-1,
                    charge=st.charge,
                    iso_prec=st.iso_prec,
                    mech=MECH_H2O_ADDUCT,
                    parent_peak=demoted_h2o_parent,
                    adduct_loss=ad_loss,
                )
            elif fb is not None:
                f, tmz, ppm, is_rad, z, iso_p, is_cl = fb
                matched_f = f
                matched_z = z
                matched_rad = is_rad
                matched_is_cluster = is_cl
                nl_da, nl_f, ad_loss = self._compute_nl(
                    f, z, spec, iso_p, prec_mono_f, mono_adduct_loss
                )
                is_prec_fb = is_exact_prec or (
                    prec_mono_f is not None and format_hill(f) == prec_mono_str and z == spec.charge
                )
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
                    mech=MECH_PRECURSOR if is_prec_fb else MECH_NONE,
                    adduct_loss=ad_loss,
                )
            else:
                # Layer 2: HCD +N2 collision-gas adduct (counted as explained analyte adduct)
                if allow_n2:
                    n2_hit = self._match_n2_adduct(obs_mz, seen_mono, spec, ctx, sidx)
                    if n2_hit is not None:
                        f_n2, tmz_n2, ppm_n2, ppk_n2 = n2_hit
                        matched_f = f_n2
                        matched_z = 1
                        ann = PeakAnnotation(
                            peak=pk_idx,
                            kind="formula",
                            formula=format_hill(f_n2),
                            theo_mz=tmz_n2,
                            ppm=ppm_n2,
                            nl_da=0.0,
                            nl_formula="",
                            atoms=(),
                            alternatives=0,
                            color=-1,
                            charge=1,
                            iso_prec=False,
                            mech=MECH_N2_ADDUCT,
                            parent_peak=ppk_n2,
                        )
                # Layer 2: Thermo Neg stainless-steel chromate instrument background (NOT counted as explained)
                if ann is None and allow_cr_bg:
                    bg_hit = self._match_thermo_neg_bg(obs_mz)
                    if bg_hit is not None:
                        bg_fstr, bg_tmz, bg_ppm = bg_hit
                        bg_ann = PeakAnnotation(
                            peak=pk_idx,
                            kind="artifact",
                            formula=bg_fstr,
                            theo_mz=bg_tmz,
                            ppm=bg_ppm,
                            nl_da=0.0,
                            nl_formula="",
                            atoms=(),
                            alternatives=0,
                            color=-1,
                            charge=1,
                            iso_prec=False,
                            mech=MECH_INST_BG,
                            parent_peak=-1,
                        )
                        records.append((bg_ann, inten, -1, {}, 0, False, None, obs_mz))
                        continue

            if ann is None or matched_f is None:
                continue

            if is_exact_prec and prec_pk_idx < 0:
                prec_pk_idx = pk_idx
            seen_mono.append((pk_idx, obs_mz, inten, matched_f, matched_z))
            records.append(
                (ann, inten, matched_depth, matched_f, matched_rad, matched_is_cluster, matched_st, obs_mz)
            )

        # -------------------------------------------------------------------
        # P1.4: Spectrum-level structural mask tie-breaking
        # C-heteroatom cut preference > nested lower-depth mask > complementary coverage > atom index
        # -------------------------------------------------------------------
        if tier == 1 and sidx is not None:
            struct_recs = [
                (depth, -inten, idx, ann, st_m)
                for idx, (ann, inten, depth, _, _, _, st_m, _) in enumerate(records)
                if ann.kind == "structure" and st_m is not None
            ]
            struct_recs.sort(key=lambda x: (x[0], x[1], x[2]))
            observed_lower_masks: list[tuple[int, int]] = []
            covered_mask = 0
            for depth, _, _, ann, st_m in struct_recs:
                masks = st_m.masks
                if len(masks) > 1 and depth >= 1:
                    def _rank_mask(m: int) -> tuple[int, int, int, int, tuple[int, ...]]:
                        sa_bonus, het_cnt, _, _, _ = sidx._mask_meta.get(m, (0, 0, False, False, False))
                        nested = 1 if any((m & lm) == m for ld, lm in observed_lower_masks if 0 < ld < depth) else 0
                        new_cov = (m & ~covered_mask).bit_count()
                        return (-sa_bonus, -het_cnt, -nested, -new_cov, _mask_to_atoms(m))

                    chosen = min(masks, key=_rank_mask)
                    ann.atoms = _mask_to_atoms(chosen)
                else:
                    chosen = masks[0]
                    ann.atoms = _mask_to_atoms(chosen)
                if depth >= 1 and len(ann.atoms) < sidx.n_atoms - 1:
                    observed_lower_masks.append((depth, chosen))
                    covered_mask |= chosen

        # -------------------------------------------------------------------
        # Layer 2 + Layer 3: Classify Tier-1 formula-only mechanisms & attach 2D products
        # -------------------------------------------------------------------
        analyte_records = [r for r in records if r[0].kind not in ("isotope", "artifact")]

        if tier == 1 and sidx is not None:
            # Index analyte records by formula string for O(1) cascade & hydration lookup
            by_fstr: dict[str, list[tuple[PeakAnnotation, float, float, FormulaDict]]] = defaultdict(list)
            for ann, inten, _, mf, _, _, _, omz in analyte_records:
                if ann.charge == 1 and mf:
                    by_fstr[ann.formula].append((ann, inten, omz, mf))

            is_aliphatic_class = (
                not sidx.has_arom_ring
                or any(k in cls_low for k in ("fatty", "glyceride", "amide", "lipid", "alkyl", "alkane"))
            )

            # Pass 2a: Classify H2O_ADDUCT (6) FIRST so exogenous +H2O adducts never act as
            # SECONDARY_NL parents of their own anhydrous origin ions (prevents 355 <-> 373 cycles!).
            for ann, obs_int, _, mf, _, is_cl, _, omz in analyte_records:
                if ann.kind != "formula" or ann.mech != MECH_NONE or is_cl or not mf:
                    continue
                allow_h2o_tag = (
                    ctx.siloxane_mode
                    or (is_orb and not sidx.has_oh and mf.get("N", 0) == 0)
                )
                if allow_h2o_tag and mf.get("O", 0) >= 1:
                    dehyd = sub_formula(mf, {"H": 2, "O": 1})
                    if dehyd is not None:
                        hits = by_fstr.get(format_hill(dehyd))
                        if hits:
                            best_h = max(
                                (
                                    h for h in hits
                                    if h[0].peak != ann.peak
                                    and h[0].mech not in (MECH_H2O_ADDUCT, MECH_N2_ADDUCT)
                                    and abs((omz - h[2]) - MASS_H2O) <= 0.01
                                    and (ctx.siloxane_mode or h[1] >= 0.4 * obs_int)
                                ),
                                key=lambda h: h[1],
                                default=None,
                            )
                            if best_h is not None:
                                ann.mech = MECH_H2O_ADDUCT
                                ann.parent_peak = best_h[0].peak

            # Pass 2b: Classify SECONDARY_NL, RADICAL, UNSAT_SERIES, CYCLIZATION, REARRANGEMENT + Layer 3
            for ann, _, _, mf, is_rad, is_cl, _, omz in analyte_records:
                if ann.kind != "formula":
                    continue
                if ann.mech == MECH_NONE and not is_cl and mf:
                    # 2. SECONDARY_NL (2): frag + delta matches higher-mass explained peak in spectrum
                    # Exclude exogenous +H2O / +N2 trap adducts as parents (strict DAG, zero cycles!)
                    if ann.charge == 1:
                        best_sec: tuple[int, int, float, int] | None = None
                        for d_idx, delta in enumerate(SECONDARY_NL_DELTAS):
                            cand_pf = add_formulas(mf, delta)
                            hits = by_fstr.get(format_hill(cand_pf))
                            if not hits:
                                continue
                            for p_ann, p_int, p_mz, _ in hits:
                                if p_ann.peak == ann.peak or p_mz <= omz + 0.5:
                                    continue
                                if p_ann.mech in (MECH_H2O_ADDUCT, MECH_N2_ADDUCT):
                                    continue
                                is_st_parent = 0 if p_ann.kind == "structure" else 1
                                key = (is_st_parent, d_idx, -p_int, p_ann.peak)
                                if best_sec is None or key < best_sec:
                                    best_sec = key
                        if best_sec is not None:
                            ann.mech = MECH_SECONDARY_NL
                            ann.parent_peak = best_sec[3]

                    # 3. RADICAL (9)
                    if ann.mech == MECH_NONE and is_rad:
                        ann.mech = MECH_RADICAL

                    # 4. UNSAT_SERIES (5): heteroatom-free CxHy+ with RDBE >= 1.5 on aliphatic/fatty parents
                    if (
                        ann.mech == MECH_NONE
                        and spec.sign > 0
                        and set(mf.keys()) == {"C", "H"}
                        and rdbe2(mf) >= 3
                        and is_aliphatic_class
                    ):
                        ann.mech = MECH_UNSAT_SERIES

                    # 5 & 6. CYCLIZATION (3) vs REARRANGEMENT (4)
                    if ann.mech == MECH_NONE:
                        if ctx.siloxane_mode:
                            if mf.get("C", 0) > 2 * mf.get("Si", 0):
                                ann.mech = MECH_REARRANGEMENT
                            elif rdbe2(mf) >= 3:
                                ann.mech = MECH_CYCLIZATION
                            else:
                                ann.mech = MECH_REARRANGEMENT
                        else:
                            hk_strip: HeavyKey = tuple(
                                sorted(
                                    (el, cnt)
                                    for el, cnt in mf.items()
                                    if el not in ("H", "Na", "K")
                                )
                            )
                            if hk_strip in sidx.direct_heavy_keys:
                                ann.mech = MECH_CYCLIZATION
                            elif rdbe2(mf) > ctx.parent_rdbe2 + 1:
                                ann.mech = MECH_CYCLIZATION
                            else:
                                ann.mech = MECH_REARRANGEMENT

                # Layer 3 hook: attach chemically verified 2D rearrangement product if available
                if (
                    _propose_rearrangement_product is not None
                    and ann.kind == "formula"
                    and ann.mech in (
                        MECH_SECONDARY_NL,
                        MECH_CYCLIZATION,
                        MECH_REARRANGEMENT,
                        MECH_UNSAT_SERIES,
                        MECH_H2O_ADDUCT,
                        MECH_N2_ADDUCT,
                        MECH_RADICAL,
                    )
                ):
                    prod = _propose_rearrangement_product(
                        parent_mol=sidx.mol,
                        parent_smiles=sidx.smiles,
                        chemical_class=chemical_class,
                        polarity=polarity,
                        frag_formula=ann.formula,
                        frag_counts=mf,
                        charge=ann.charge,
                        mech_hint=ann.mech,
                        siloxane_mode=ctx.siloxane_mode,
                    )
                    if prod is not None:
                        ann.kind = "product"
                        ann.product_smiles = prod.smiles
                        ann.product_label = prod.label
                        if ann.mech == MECH_NONE:
                            ann.mech = prod.mech

        # -------------------------------------------------------------------
        # Coverage KPIs (analyte items ONLY — excludes isotope & artifact!)
        # -------------------------------------------------------------------
        explained_peaks = len(analyte_records)
        explained_int = sum(r[1] for r in analyte_records)
        explained_pct = min(100.0, round(explained_int / total_int * 100.0, 1))

        if tier == 1 and sidx is not None:
            total_atoms = sidx.n_atoms
            total_orbits = sidx.total_orbits
            # Honest atomsCovered: union of displayed atoms of depth >= 1 fragments
            # strictly excluding depth=0 precursor AND N-1 single-leaf losses (-H2O/-NH3).
            covered: set[int] = set()
            for ann, _, depth, _, _, _, _, _ in analyte_records:
                if ann.kind == "structure" and depth >= 1 and len(ann.atoms) < total_atoms - 1:
                    covered.update(ann.atoms)
            atoms_covered = len(covered)
            orbits_covered = len({sidx.atom_orbits[a] for a in covered})

            diag_st = [
                (inten, ann.peak, ann)
                for ann, inten, depth, _, _, _, _, _ in analyte_records
                if ann.kind == "structure" and depth >= 1 and len(ann.atoms) < total_atoms - 1
            ]
            other_st = [
                (inten, ann.peak, ann)
                for ann, inten, depth, _, _, _, _, _ in analyte_records
                if ann.kind == "structure" and not (depth >= 1 and len(ann.atoms) < total_atoms - 1)
            ]
            diag_st.sort(key=lambda x: (-x[0], x[1]))
            other_st.sort(key=lambda x: (-x[0], x[1]))
            for slot, (_, _, ann) in enumerate((diag_st + other_st)[:PALETTE_SLOTS]):
                ann.color = slot

            kept = [r[0] for r in records]
        else:
            total_atoms = 0
            atoms_covered = 0
            total_orbits = 0
            orbits_covered = 0
            if len(analyte_records) > TIER2_MAX_ITEMS:
                analyte_sorted = sorted(analyte_records, key=lambda x: (-x[1], x[0].peak))
                kept_analyte = [r[0] for r in analyte_sorted[:TIER2_MAX_ITEMS]]
            else:
                kept_analyte = [r[0] for r in analyte_records]
            kept_analyte_pks = {a.peak for a in kept_analyte}
            for a in kept_analyte:
                if a.parent_peak >= 0 and a.parent_peak not in kept_analyte_pks:
                    a.parent_peak = -1
            kept_non_analyte = [
                r[0] for r in records
                if r[0].kind == "artifact"
                or (r[0].kind == "isotope" and r[0].parent_peak in kept_analyte_pks)
            ]
            kept = kept_analyte + kept_non_analyte

        kept.sort(key=lambda a: a.peak)

        # -------------------------------------------------------------------
        # Spectrum-level quality flags (spec_flags)
        # -------------------------------------------------------------------
        spec_flags = 0
        if explained_peaks >= 1:
            if tier == 1:
                if atoms_covered == 0 and all(
                    (r[0].mech == MECH_PRECURSOR or r[2] == 0) for r in analyte_records
                ):
                    spec_flags |= SPEC_FLAG_PRECURSOR_ONLY
            else:
                if all(r[0].mech == MECH_PRECURSOR for r in analyte_records):
                    spec_flags |= SPEC_FLAG_PRECURSOR_ONLY

        low_purity = False
        if precursor_purity is not None and precursor_purity < 0.85:
            low_purity = True
        near_prec_chimera = False
        if spec.prec_mz is not None:
            explained_or_iso_pks = {r[0].peak for r in records}
            for pk_idx, obs_mz, _ in rel_peaks_by_mz:
                if pk_idx in explained_or_iso_pks or pk_idx in hard_ringing or pk_idx in soft_ringing:
                    continue
                if 0.02 <= abs(obs_mz - spec.prec_mz) <= 0.85:
                    near_prec_chimera = True
                    break
        if low_purity or chimeric_veto_fired or near_prec_chimera:
            spec_flags |= SPEC_FLAG_LOW_PURITY_OR_CHIMERIC

        if qtof_ringing_filtered:
            spec_flags |= SPEC_FLAG_QTOF_RINGING_FILTERED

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
            orbits_covered=orbits_covered,
            total_orbits=total_orbits,
            spec_flags=spec_flags,
            prec_mono_formula=prec_mono_str,
        )
