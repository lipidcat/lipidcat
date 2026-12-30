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

Tier 1 (spectra with SMILES):
  1. Pure-RDKit depth-2 connected non-aromatic bond cleavage on the parent graph
     (<= 10 ppm or <= 0.01 Da, H-shift -2..+2 around valence-closed fragment H count,
     tracking parent heavy-atom indices directly and counting symmetry alternatives).
  2. Explicit adduct/cluster dissociation rules (-NaHCOO, -M, [TEA+H]+, [ACN+NH4]+,
     sodium-formate clusters) and hybrid MIST-style subformula fallback for depth >= 3
     rearrangements (marked as formula-only with atoms=[], never fake atom highlights).
  3. Palette slots 0..7 assigned to the top 8 most intense structurally-explained peaks
     (preferring non-precursor fragments first, then precursor if fewer than 8).

Tier 2 (spectra with molecular formula but no SMILES):
  1. Fast pure-NumPy heavy-atom subformula lattice (zero H enumeration; O(1) H solving
     per heavy composition + RDBE/even-electron filtering, <= 10 ppm or <= 0.01 Da).
  2. Clean handling of all positive/negative monomer, multimer, salt-cluster, and
     multiply-charged ESI adducts in Lipid CAT.
  3. True coverage KPIs computed across all peaks >= 1.0% relative intensity; stored
     annotations capped to top 15 most intense explained peaks per spectrum for lean size.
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
ELECTRON_MASS: float = 0.000548579909

# Canonical element order for internal keys (Hill order for non-C/H is alphabetical).
HEAVY_ORDER: tuple[str, ...] = (
    "C", "B", "Br", "Ca", "Cl", "F", "I", "K", "N", "Na", "O", "P", "S", "Si",
)

# Contribution to 2 * RDBE = 2 + sum(c_e * n_e):
#   C, Si, B(+1? B is trivalent -> -1, rarely used): C=+2, Si=+2
#   N, P: +1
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
MAX_DA: float = 0.01
TIER2_MAX_ITEMS: int = 15
PALETTE_SLOTS: int = 8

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
    """Return 2 * RDBE (integer). Even-electron z=1 ions have odd rdbe2 >= -1."""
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


def mass_tol(mz: float) -> float:
    return max(MAX_DA, mz * MAX_PPM * 1e-6)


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
            has_acn=False, has_tea=False, has_fa=False, n_nahcoo=0,
        )

    if "?" in a or not a:
        return AdductSpec(
            adduct=a, sign=sign, charge=z, n_m=1, neutral=neutral,
            prec_formula=None, prec_mz=None, iso_shift=iso_shift,
            adduct_known=False,
            has_na=("Na" in neutral), has_k=("K" in neutral), has_nh4=False, has_cl=("Cl" in neutral),
            has_acn=False, has_tea=False, has_fa=False, n_nahcoo=0,
        )

    m = re.match(r"^\[(\d*)M([^\]]*)\](\d*)([+-])$", a)
    if not m:
        return AdductSpec(
            adduct=a, sign=sign, charge=z, n_m=1, neutral=neutral,
            prec_formula=None, prec_mz=None, iso_shift=iso_shift,
            adduct_known=False,
            has_na=False, has_k=False, has_nh4=False, has_cl=False,
            has_acn=False, has_tea=False, has_fa=False, n_nahcoo=0,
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
            elif tok == "TEA":
                has_tea = True
            elif tok in ("FA", "HCOO"):
                has_fa = True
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
                    has_acn=has_acn, has_tea=has_tea, has_fa=has_fa, n_nahcoo=n_nahcoo,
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
            has_acn=has_acn, has_tea=has_tea, has_fa=has_fa, n_nahcoo=n_nahcoo,
        )

    return AdductSpec(
        adduct=a, sign=sign, charge=z, n_m=n_m, neutral=neutral,
        prec_formula=prec, prec_mz=ion_mz(prec, sign, z), iso_shift=iso_shift,
        adduct_known=True,
        has_na=has_na, has_k=has_k, has_nh4=has_nh4, has_cl=has_cl,
        has_acn=has_acn, has_tea=has_tea, has_fa=has_fa, n_nahcoo=n_nahcoo,
    )


# ---------------------------------------------------------------------------
# Fast Pure-NumPy Heavy-Atom Subformula Lattice (MIST-style, zero H enumeration)
# ---------------------------------------------------------------------------

class SubformulaLattice:
    """Sorted heavy-atom composition table enabling vectorized O(log N) subformula search."""

    def __init__(self, bounds: dict[str, int]) -> None:
        # Only heavy elements with bound > 0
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

        # Build Cartesian product of heavy counts via NumPy meshgrid
        grids = [np.arange(c + 1, dtype=np.uint8) for c in self.max_counts]
        mesh = np.meshgrid(*grids, indexing="ij")
        counts = np.stack([g.ravel() for g in mesh], axis=1)  # (N, E)

        elem_masses = np.array([ELEM_MASS[e] for e in self.elems], dtype=np.float64)
        masses = counts.astype(np.float64) @ elem_masses

        # 2 * RDBE = 2 + sum(coeff_e * n_e) - H
        # Even-electron bound RDBE >= -0.5  <=>  2*RDBE >= -1  <=>  H <= rdbe2_base + 1
        rdbe2_coeffs = np.array([RDBE2_COEFF[e] for e in self.elems], dtype=np.int16)
        rdbe2_base = (2 + counts.astype(np.int16) @ rdbe2_coeffs).astype(np.int16)
        h_ub = (rdbe2_base + 1).astype(np.int16)

        order = np.argsort(masses, kind="mergesort")
        self.counts = counts[order]
        self.masses = masses[order]
        self.rdbe2_base = rdbe2_base[order]
        self.h_ub = h_ub[order]

    def match_peak(
        self,
        obs_mz: float,
        sign: int,
        h_max: int,
        max_rdbe2: int,
        prec_formula: FormulaDict | None,
        siloxane_mode: bool = False,
        allow_cluster_rdbe: bool = False,
    ) -> tuple[FormulaDict, float, float, int] | None:
        """Find best subformula matching obs_mz at z=1.

        Returns (formula_dict, theo_mz, ppm, is_radical) or None.
        """
        tol = mass_tol(obs_mz)
        target = obs_mz + sign * ELECTRON_MASS
        # M_heavy must be in [target - h_max * MASS_H - tol, target + tol]
        lo = int(np.searchsorted(self.masses, target - h_max * MASS_H - tol - 1e-6, side="left"))
        hi = int(np.searchsorted(self.masses, target + tol + 1e-6, side="right"))
        if hi <= lo:
            return None

        sub_m = self.masses[lo:hi]
        rem = target - sub_m
        h = np.rint(rem / MASS_H).astype(np.int32)
        err = rem - h * MASS_H

        # Chemical validity: 0 <= h <= min(h_max, h_ub) and |err| <= tol
        # Allow rdbe2 >= -3 only for explicit multi-molecule clusters, else >= -1 (RDBE >= -0.5)
        h_cap = self.h_ub[lo:hi] + (2 if allow_cluster_rdbe else 0)
        ok = (h >= 0) & (h <= h_max) & (h <= h_cap) & (np.abs(err) <= tol)
        idxs = np.nonzero(ok)[0]
        if idxs.size == 0:
            return None

        best: tuple[float, FormulaDict, float, float, int] | None = None
        elems = self.elems
        for rel_i in idxs:
            gi = lo + int(rel_i)
            hi_val = int(h[rel_i])
            r2 = int(self.rdbe2_base[gi]) - hi_val
            if r2 > max_rdbe2:
                continue
            # Reject all-zero formula or pure H+
            row = self.counts[gi]
            if row.sum() == 0:
                continue
            # Parity: odd r2 => even-electron z=1 ion; even r2 => radical ion (must have r2 >= 0)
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

            # Siloxane valence sanity: PDMS/siloxane fragments have Si-O-Si backbones
            # (no Si-Si or Si-H bonds), so O >= Si - 1 and H <= 3*C + O + 3*N + 4.
            if siloxane_mode:
                si_cnt = f.get("Si", 0)
                if si_cnt >= 1:
                    o_cnt = f.get("O", 0)
                    c_cnt = f.get("C", 0)
                    n_cnt = f.get("N", 0)
                    if o_cnt < si_cnt - 1:
                        continue
                    if hi_val > 3 * c_cnt + o_cnt + 3 * n_cnt + 4:
                        continue

            # Check neutral loss plausibility if prec_formula is known
            nl_pen = 0.0
            if prec_formula is not None:
                nl = sub_formula(prec_formula, f)
                if nl is None:
                    continue
                if nl:
                    # Multi-molecule neutral loss (e.g. -NH3-H2O) can have rdbe2 = -2..-4; reject absurd < -6
                    nl_r2 = rdbe2(nl)
                    if nl_r2 < -6:
                        continue
                    if nl_r2 < 0:
                        nl_pen = 0.5

            theo = (float(sub_m[rel_i]) + hi_val * MASS_H) - sign * ELECTRON_MASS
            ppm = (obs_mz - theo) / theo * 1e6
            abs_ppm = abs(ppm)

            # Slight penalty for radical ions (ESI-MS/MS overwhelmingly forms even-electron ions)
            # and for ultra-high unsaturation (C>=3 with H==0 and no O/N/S/P/Si/F/Cl)
            weird_pen = 0.0
            if hi_val == 0 and f.get("C", 0) >= 3 and len(f) == 1:
                weird_pen = 6.0

            score = abs_ppm + (4.5 if is_rad else 0.0) + nl_pen + weird_pen
            if best is None or score < best[0] or (
                abs(score - best[0]) < 1e-9 and format_hill(f) < format_hill(best[1])
            ):
                best = (score, f, theo, ppm, is_rad)

        if best is None:
            return None
        return best[1], best[2], best[3], best[4]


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
    # Canonical sorted list of distinct heavy-atom bitmasks in this equivalence group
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

        # Adjacency bitmasks
        adj = [0] * self.n_atoms
        bridges: list[tuple[int, int, int, int, int]] = []  # (u, v, order, side_a, side_b)
        ring_bonds: list[tuple[int, int, int]] = []          # (u, v, order)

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
                # Bridge: removing (u, v) disconnects the molecule into 2 components
                adj[u] ^= 1 << v
                adj[v] ^= 1 << u
                side_a = _bitmask_bfs(u, adj)
                adj[u] |= 1 << v
                adj[v] |= 1 << u
                side_b = self.full_mask ^ side_a
                bridges.append((u, v, order, side_a, side_b))

        # Map connected atom bitmask -> best (depth, v_cut)
        best_mask: dict[int, tuple[int, int]] = {self.full_mask: (0, 0)}

        def record(mask: int, depth: int, v_cut: int) -> None:
            if mask == 0 or mask == self.full_mask:
                return
            prev = best_mask.get(mask)
            if prev is None or (depth, v_cut) < prev:
                best_mask[mask] = (depth, v_cut)

        # Depth 1: cut 1 bridge
        for _, _, order, side_a, side_b in bridges:
            record(side_a, 1, order)
            record(side_b, 1, order)

        # Depth 2a: cut 2 bridges -> O(1) bitwise intersections!
        nb = len(bridges)
        for i in range(nb):
            _, _, o1, a1, b1 = bridges[i]
            for j in range(i + 1, nb):
                _, _, o2, a2, b2 = bridges[j]
                o12 = o1 + o2
                for sub in (a1 & a2, a1 & b2, b1 & a2, b1 & b2):
                    if sub and sub != a1 and sub != b1 and sub != a2 and sub != b2:
                        record(sub, 2, o12)

        # Depth 2b: cut 2 non-aromatic ring bonds in the same ring connected component
        nr = len(ring_bonds)
        if nr >= 2:
            # Partition ring bonds by ring-system connected component to avoid useless cross-ring pairs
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

        # Aggregate masks into FragGroups indexed by (heavy_key, h_sat, depth, v_cut)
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

        # Build sorted arrays for fast mass lookup
        groups: list[FragGroup] = []
        for (hk, h_sat, depth, v_cut), masks in grouped.items():
            hm = sum(ELEM_MASS[el] * cnt for el, cnt in hk)
            # Sort masks deterministically by sorted atom-index tuple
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
        """Generate explicit formula-only adduct/cluster ion candidates: (formula, charge, is_intact_monomer).

        Returns candidates with is_intact_monomer=True only when the ion represents the intact
        monomer M (e.g. [M-H]-, [M+H]+, [M+Na]+, [M+NH4]+), and False for multi-monomer/salt
        clusters or adduct-only ions (e.g. [TEA+H]+, -NaHCOO intermediate clusters, [2M-H]-).
        """
        cands: list[tuple[FormulaDict, int, bool]] = []
        M = spec.neutral
        if spec.sign > 0:
            # Explicit adduct ions
            if spec.has_tea:
                cands.append(({"C": 6, "H": 16, "N": 1}, 1, False))  # [TEA+H]+ 102.1277
                cands.append(({"C": 4, "H": 12, "N": 1}, 1, False))  # [TEA+H-C2H4]+ 74.0964
                cands.append(({"C": 3, "H": 10, "N": 1}, 1, False))  # 60.0808
            if spec.has_acn:
                cands.append(({"C": 2, "H": 4, "N": 1}, 1, False))   # [ACN+H]+
                if spec.has_nh4:
                    cands.append(({"C": 2, "H": 7, "N": 2}, 1, False))  # [ACN+NH4]+
            # Multimer sub-clusters [mM + X]+ (m >= 2 are clusters -> formula-only)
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
            # Multiply-charged precursor neutral losses (-NH3, -2NH3, -H2O, -ACN) at charge z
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
            # Negative mode salt & multimer clusters: [mM + (m-1)Na + k*NaHCOO - mH]-
            if spec.prec_formula is not None and (spec.n_m >= 2 or spec.n_nahcoo >= 1 or spec.has_fa):
                # Intact precursor itself if it's a cluster (n_m >= 2 or n_nahcoo >= 1)
                if spec.n_m >= 2 or spec.n_nahcoo >= 1:
                    cands.append((dict(spec.prec_formula), 1, False))
                max_na_total = spec.prec_formula.get("Na", 0)
                for m_cnt in range(1, spec.n_m + 1):
                    # [mM - H]-
                    base_mh = add_formulas({k: v * m_cnt for k, v in M.items()}, {"H": -1})
                    if all(v >= 0 for v in base_mh.values()) and is_subformula(base_mh, spec.prec_formula):
                        cands.append((base_mh, 1, m_cnt == 1))
                    # [mM + (m-1)Na + k*NaHCOO - mH]-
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
                # Pure sodium formate cluster anions [Na_j(HCOO)_{j+1}]- (j >= 0)
                if max_na_total > 0 or spec.has_fa:
                    for j in range(0, max_na_total + 1):
                        cand = {"C": j + 1, "H": j + 1, "O": 2 * (j + 1)}
                        if j > 0:
                            cand["Na"] = j
                        if is_subformula(cand, spec.prec_formula):
                            cands.append((cand, 1, False))
        # Deduplicate while preserving order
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
        # Multiply-charged precursor giving lower-charge fragment -> complementary piece is charged
        if frag_z != spec.charge:
            return 0.0, ""
        nl = sub_formula(spec.prec_formula, frag_f)
        if nl is None or not nl:
            return 0.0, ""
        return formula_mass(nl), format_hill(nl)

    def _match_tier1_structure(
        self,
        obs_mz: float,
        sidx: StructureIndex,
        spec: AdductSpec,
        theo_prec_override: float | None,
    ) -> tuple[FormulaDict, float, float, int, int, tuple[int, ...], int, int, bool] | None:
        """Match a peak structurally against depth-0/1/2 connected RDKit subgraphs.

        Returns:
          (formula, theo_mz, ppm, depth, is_radical, canonical_atoms, alternatives, charge, iso_prec)
        """
        tol = mass_tol(obs_mz)
        sign = spec.sign
        prec_f = spec.prec_formula
        target = obs_mz + sign * ELECTRON_MASS

        # 0. Check intact precursor / intact monomer adduct losses (depth 0, all heavy atoms)
        # Only for single-monomer intact ions (never multi-monomer/salt clusters)
        all_atoms = tuple(range(sidx.n_atoms))
        best_d0: tuple[float, FormulaDict, float, float, int, bool] | None = None

        def try_d0(f: FormulaDict, z: int = 1, iso_p: bool = False, mz_override: float | None = None) -> None:
            nonlocal best_d0
            if prec_f is not None and not iso_p and not is_subformula(f, prec_f):
                return
            tmz = mz_override if mz_override is not None else ion_mz(f, sign, z)
            if abs(obs_mz - tmz) <= tol:
                ppm = (obs_mz - tmz) / tmz * 1e6
                sc = abs(ppm) + (0.2 if iso_p else 0.0)
                if best_d0 is None or sc < best_d0[0]:
                    best_d0 = (sc, f, tmz, ppm, z, iso_p)

        if spec.adduct_known and prec_f is not None:
            if spec.n_m == 1 and spec.n_nahcoo == 0 and not spec.has_tea:
                # Intact single-molecule precursor (e.g. [M+H]+, [M+NH4]+, [M+Na]+, [M+K]+,
                # [M+ACN+NH4]+, [M-H]-, [M+Cl]-, [M+FA-H]-, [M+2Na-H]+, [M+2H]2+, [M]+)
                if spec.iso_shift == 0:
                    try_d0(prec_f, spec.charge, False)
                elif theo_prec_override is not None and abs(obs_mz - theo_prec_override) <= tol:
                    # Isotopic M+1/M+2 precursor peak (e.g. PDMS standards)
                    try_d0(prec_f, spec.charge, True, theo_prec_override)

            # Intact monomer after adduct loss (e.g. [M+NH4]+ -> [M+H]+, [M+ACN+NH4]+ -> [M+NH4]+/[M+H]+,
            # [M+NaHCOO-H]- -> [M-H]-, [2M+Na-2H]- -> [M-H]-, [2M+Na]+ -> [M+Na]+, [M+TEA+H]+ -> [M+H]+)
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
            _, f0, tmz0, ppm0, z0, iso0 = best_d0
            return f0, tmz0, ppm0, 0, 0, all_atoms, 0, z0, iso0

        # 1. Depth 0/1/2 connected subgraph cleavage with charge carriers
        # Carriers: always pure H-shift {}; plus adduct metal/ammonium/chloride if present in precursor.
        carriers: list[tuple[FormulaDict, float, int, float]] = [({}, 0.0, 0, 0.0)]
        if sign > 0:
            if spec.has_na:
                # For [M+Na]+ / [2M+Na]+, sodiated fragments are primary
                carriers.append(({"Na": 1}, ELEM_MASS["Na"], 0, 0.2))
            if spec.has_k:
                carriers.append(({"K": 1}, ELEM_MASS["K"], 0, 0.2))
            if spec.has_nh4:
                carriers.append(({"N": 1, "H": 4}, ELEM_MASS["N"], 4, 0.4))
        else:
            if spec.has_cl:
                carriers.append(({"Cl": 1}, ELEM_MASS["Cl"], 0, 0.3))

        # Collect candidate hits keyed by (formula_str, depth) -> list of (score, formula, theo, ppm, is_rad, masks)
        # Note: a single formula at a given depth can arise from multiple FragGroups (e.g. different v_cut or h_sat)
        # so we first pick the winning (formula_str, depth, best_score) and gather ALL matching masks for that winner.
        candidates: list[tuple[float, str, FormulaDict, float, float, int, int, int, tuple[int, ...]]] = []

        for c_heavy, c_hmass, c_h, c_pen in carriers:
            adj_target = target - c_hmass
            # heavy_mass + (h_sat + c_h + dh) * MASS_H = adj_target, dh in [-2..+2]
            # Bound heavy_mass loosely by [adj_target - (max_h_sat + c_h + 2)*MASS_H - tol, adj_target + tol]
            lo_m = adj_target - (sidx.max_h_sat + c_h + 2) * MASS_H - tol - 1e-6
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
                # Skip depth=0 with carrier if it would duplicate cluster/precursor already handled
                if grp.depth == 0 and c_heavy:
                    continue
                hi_val = int(h_req[rel_i])
                dh = hi_val - (grp.h_sat + c_h)
                if dh < -2 or dh > 2:
                    continue

                f: FormulaDict = {el: cnt for el, cnt in grp.heavy_key}
                for el, cnt in c_heavy.items():
                    if el != "H":
                        f[el] = f.get(el, 0) + cnt
                if hi_val > 0:
                    f["H"] = hi_val

                # Must be valid subformula of precursor (for z=1 with known adduct)
                if prec_f is not None and spec.charge == 1:
                    if not is_subformula(f, prec_f):
                        continue
                elif prec_f is not None and spec.charge >= 2:
                    # Singly-charged fragment of multiply-charged ion must fit in monomer + carrier
                    if not is_subformula(f, prec_f):
                        continue

                # Check RDBE validity
                r2 = rdbe2(f)
                if r2 < -1:
                    continue
                is_rad = 1 if (r2 & 1) == 0 else 0
                if is_rad and r2 < 0:
                    continue

                theo = (grp.heavy_mass + c_hmass + hi_val * MASS_H) - sign * ELECTRON_MASS
                ppm = (obs_mz - theo) / theo * 1e6
                abs_ppm = abs(ppm)
                dh_pen = 0.5 if abs(dh) == 2 else 0.0
                score = abs_ppm + (5.0 if is_rad else 0.0) + grp.depth * 2.5 + dh_pen + c_pen
                fstr = format_hill(f)
                candidates.append((score, fstr, f, theo, ppm, grp.depth, is_rad, abs(dh), grp.masks))

        if not candidates:
            return None

        # Pick winning (formula, depth) by best score (tie-break deterministically by formula string)
        candidates.sort(key=lambda x: (x[0], x[5], x[1]))
        best = candidates[0]
        win_fstr = best[1]
        win_depth = best[5]

        # Collect ALL distinct heavy-atom masks that produce this winning formula at win_depth
        all_masks: set[int] = set()
        for c in candidates:
            if c[1] == win_fstr and c[5] == win_depth:
                all_masks.update(c[8])

        sorted_masks = sorted(all_masks, key=_mask_to_atoms)
        canonical_atoms = _mask_to_atoms(sorted_masks[0])
        alternatives = max(0, len(sorted_masks) - 1)
        return best[2], best[3], best[4], win_depth, best[6], canonical_atoms, alternatives, 1, False

    def _match_formula_fallback(
        self,
        obs_mz: float,
        spec: AdductSpec,
        cluster_cands: list[tuple[FormulaDict, int, bool]],
        theo_prec_override: float | None,
    ) -> tuple[FormulaDict, float, float, int, int, bool] | None:
        """Match a peak via explicit cluster/adduct rules or MIST-style NumPy subformula lattice.

        Returns (formula, theo_mz, ppm, is_radical, charge, iso_prec) or None.
        """
        tol = mass_tol(obs_mz)
        sign = spec.sign

        # 0. Check isotopic precursor peak if applicable
        if spec.iso_shift > 0 and spec.prec_formula is not None and theo_prec_override is not None:
            if abs(obs_mz - theo_prec_override) <= tol:
                ppm = (obs_mz - theo_prec_override) / theo_prec_override * 1e6
                return dict(spec.prec_formula), theo_prec_override, ppm, 0, spec.charge, True

        # 1. Check explicit cluster/adduct rules (including multiply-charged precursor/NL and [TEA+H]+)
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
            return f, tmz, ppm, (1 if (r2 & 1) == 0 else 0), z, False

        # 2. Check intact monomer precursor (for Tier 2 z=1)
        if spec.adduct_known and spec.prec_formula is not None and spec.charge == 1 and spec.iso_shift == 0:
            tmz = spec.prec_mz
            assert tmz is not None
            if abs(obs_mz - tmz) <= tol:
                ppm = (obs_mz - tmz) / tmz * 1e6
                r2 = rdbe2(spec.prec_formula)
                return dict(spec.prec_formula), tmz, ppm, (1 if (r2 & 1) == 0 else 0), 1, False

        # 3. Subformula lattice search (monomer-level heavy-atom bounds)
        # For multimers (n_m >= 2) or non-covalent solvent/modifier adducts (TEA, ACN, CH3OH),
        # build bounds from 1*M + inorganic/NH4 charge carriers so fragments cannot spuriously
        # combine atoms of non-covalent modifiers (e.g. TEA + M) into chimeric subformulas.
        has_org_modifier = spec.has_tea or spec.has_acn or ("CH3OH" in spec.adduct)
        if spec.prec_formula is not None and spec.n_m == 1 and spec.charge == 1 and not has_org_modifier:
            bounds = dict(spec.prec_formula)
            h_max = bounds.get("H", 0)
            prec_check: FormulaDict | None = spec.prec_formula
            allow_cl_rdbe = spec.n_nahcoo > 0
        else:
            # Build monomer + adduct carrier bounds
            bounds = dict(spec.neutral)
            if sign > 0:
                if spec.has_nh4:
                    bounds = add_formulas(bounds, {"N": 1, "H": 4})
                else:
                    bounds = add_formulas(bounds, {"H": 1})
                if spec.has_na:
                    bounds["Na"] = bounds.get("Na", 0) + 1
                if spec.has_k:
                    bounds["K"] = bounds.get("K", 0) + 1
            else:
                if spec.has_cl:
                    bounds["Cl"] = bounds.get("Cl", 0) + 1
                if spec.has_fa or spec.n_nahcoo > 0:
                    bounds = add_formulas(bounds, {"C": 1, "H": 1, "O": 2})
                if spec.has_na:
                    bounds["Na"] = bounds.get("Na", 0) + 1
            h_max = bounds.get("H", 0)
            prec_check = spec.prec_formula if (spec.adduct_known and spec.charge == 1) else None
            allow_cl_rdbe = False

        # Do not search lattice above max possible ion mass
        max_mass = formula_mass(bounds) - sign * ELECTRON_MASS
        if obs_mz > max_mass + tol:
            return None

        lat = self._get_lattice(bounds)
        max_rdbe2 = max(rdbe2(bounds) + 10, 20)
        siloxane_mode = spec.neutral.get("Si", 0) >= 2 and spec.neutral.get("O", 0) >= spec.neutral.get("Si", 0) - 1
        hit = lat.match_peak(
            obs_mz=obs_mz,
            sign=sign,
            h_max=h_max,
            max_rdbe2=max_rdbe2,
            prec_formula=prec_check,
            siloxane_mode=siloxane_mode,
            allow_cluster_rdbe=allow_cl_rdbe,
        )
        if hit is None:
            return None
        f, tmz, ppm, is_rad = hit
        return f, tmz, ppm, is_rad, 1, False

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
    ) -> SpectrumResult | None:
        """Explain one MS/MS spectrum (Tier 1 if smiles is non-empty, Tier 2 if formula-only)."""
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
            # Derive neutral formula directly from RDKit if formula string is absent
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

        spec = parse_adduct(adduct, neutral, ic, polarity, charge, isotope_tag)
        tier = 1 if sidx is not None else 2

        # Filter to peaks with relative intensity >= 1.0% of base peak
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

        # Match peaks in ascending m/z order so monoisotopic parent peaks are annotated
        # before potential M+1 (13C / 29Si) isotope satellites.
        rel_peaks_by_mz = sorted(rel_peaks, key=lambda x: x[1])
        # Track annotated peaks for isotope-satellite guard: list of (obs_mz, intensity, formula_dict)
        seen_mono: list[tuple[float, float, FormulaDict]] = []

        raw_items: list[tuple[PeakAnnotation, float, set[int]]] = []  # (ann, intensity, sym_atoms)

        for pk_idx, obs_mz, inten in rel_peaks_by_mz:
            ann: PeakAnnotation | None = None
            sym_atoms: set[int] = set()
            matched_f: FormulaDict | None = None
            is_rad = 0

            if sidx is not None:
                st = self._match_tier1_structure(obs_mz, sidx, spec, theo_prec_mz)
                if st is not None:
                    f, tmz, ppm, depth, is_rad, atoms, alts, z, iso_p = st
                    matched_f = f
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
                    # Record atom coverage across all equivalent positions for honest KPIs
                    if depth == 0:
                        sym_atoms.update(atoms)
                    else:
                        # Include canonical atoms (and symmetric alternatives if any)
                        sym_atoms.update(atoms)
                        if alts > 0:
                            # Gather atoms from symmetric masks of same formula/depth
                            for grp in sidx.groups:
                                if grp.depth == depth:
                                    # Fast check: mask size equals len(atoms)
                                    if grp.masks and grp.masks[0].bit_count() == len(atoms):
                                        # Verify heavy_key matches f's heavy atoms
                                        f_heavy = tuple(sorted((k, v) for k, v in f.items() if k != "H"))
                                        if grp.heavy_key == f_heavy:
                                            for mk in grp.masks:
                                                sym_atoms.update(_mask_to_atoms(mk))

            if ann is None:
                fb = self._match_formula_fallback(obs_mz, spec, cluster_cands, theo_prec_mz)
                if fb is not None:
                    f, tmz, ppm, is_rad, z, iso_p = fb
                    matched_f = f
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

            # Guard against mis-annotating M+1 (13C / 29Si) isotope satellites as fake
            # radical [P + H] ions or loose (> 2.5 mDa) coincidental subformula matches.
            if not ann.iso_prec and abs(obs_mz - ann.theo_mz) > 0.0025:
                is_iso_fake = False
                for pmz, pint, pf in seen_mono:
                    dm = obs_mz - pmz
                    if dm < 0.997 or dm > 1.0065:
                        continue
                    has_si = pf.get("Si", 0) >= 1
                    has_c = pf.get("C", 0) >= 1
                    if pint <= inten * 1.05 or not (has_c or has_si):
                        continue
                    # Expected M+1 shift: 13C (+1.003355 Da), or 29Si/13C mix (+0.99957..+1.00335 Da)
                    if has_si:
                        near_iso = 0.9985 <= dm <= 1.0050
                    else:
                        near_iso = abs(dm - 1.003355) <= 0.0020
                    if not near_iso:
                        continue
                    # Reject fake radical [pf + H] OR any loose formula-only match (> 3.0 mDa) on M+1 peak
                    is_plus_h = (
                        matched_f.get("H", 0) == pf.get("H", 0) + 1
                        and all(
                            matched_f.get(k, 0) == pf.get(k, 0)
                            for k in set(matched_f) | set(pf)
                            if k != "H"
                        )
                    )
                    if (is_rad and is_plus_h) or (ann.kind == "formula" and abs(obs_mz - ann.theo_mz) > 0.0030):
                        is_iso_fake = True
                        break
                if is_iso_fake:
                    continue

            seen_mono.append((obs_mz, inten, matched_f))
            raw_items.append((ann, inten, sym_atoms))

        # Coverage KPIs across ALL explained rel >= 1% peaks (before Tier 2 top-15 storage cap)
        explained_peaks = len(raw_items)
        explained_int = sum(inten for _, inten, _ in raw_items)
        explained_pct = min(100.0, round(explained_int / total_int * 100.0, 1))

        if tier == 1 and sidx is not None:
            total_atoms = sidx.n_atoms
            covered: set[int] = set()
            for _, _, sat in raw_items:
                covered.update(sat)
            atoms_covered = len(covered)

            # Assign palette slots 0..7 to top 8 most intense structural peaks
            # (prefer non-precursor depth >= 1 fragments first, then precursor if < 8)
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
            # Tier 2: cap stored annotations to top 15 most intense explained peaks
            if len(raw_items) > TIER2_MAX_ITEMS:
                raw_items.sort(key=lambda x: (-x[1], x[0].peak))
                kept = [ann for ann, _, _ in raw_items[:TIER2_MAX_ITEMS]]
            else:
                kept = [ann for ann, _, _ in raw_items]

        # Always return annotations sorted by peak index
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
