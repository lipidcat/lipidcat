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
"""Layer 3 — Chemically Verified SMARTS / Mechanistic 2D Rearrangement Product Generator.

Generates RDKit-validated, motif-gated 2D gas-phase rearrangement product structures
for Tier-1 MS/MS fragment ions that cannot be represented as connected subgraphs of
the parent molecular graph (e.g., PDMS ring contraction / Me-shift / cages / C-trap
hydration, aryl-organophosphate biphenylene & dibenzofuran coupling, Orbitrap HCD
aryl +N2 diazonium adducts, tropylium / phenoxenium / benzenium / indenyl ions,
triamide clarifier Smiles/Chapman -RCN O-migration, PEG 1,4-dioxene, alkanolamine
N-heterocycles, fatty-acyl cyclization cascades, and sodiated citrate cyclic
anhydrides).

Every proposed product is strictly motif-gated on ``parent_mol`` and passes
ironclad RDKit sanitization, exact heavy+H atom-count equality, formal charge
verification, canonical SMILES round-trip consistency, and finite non-degenerate
2D coordinate depiction before being returned.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations

from rdkit import Chem
from rdkit.Chem import rdDepictor

# Mechanism codes aligned with fragment_explainer.FRAG_MECH
MECH_CYCLIZATION: int = 3
MECH_REARRANGEMENT: int = 4
MECH_H2O_ADDUCT: int = 6
MECH_N2_ADDUCT: int = 7
MECH_RADICAL: int = 9

FormulaKey = tuple[tuple[str, int], ...]


@dataclass(frozen=True)
class RearrangementProduct:
    """Chemically verified 2D rearrangement product ion for Layer-3 rendering."""

    smiles: str   # RDKit-validated canonical SMILES matching exact frag_counts & charge
    label: str    # Concise human-readable ion name, e.g. "Cyclic [D5−CH₃]⁺", "Biphenylene•⁺"
    mech: int     # FRAG_MECH code: 3=cyclization, 4=rearrangement, 6=h2o_adduct, 7=n2_adduct, 9=radical


# ---------------------------------------------------------------------------
# Precompiled SMARTS motif gates
# ---------------------------------------------------------------------------

def _smarts(expr: str) -> Chem.Mol:
    mol = Chem.MolFromSmarts(expr)
    if mol is None:
        raise RuntimeError(f"Invalid SMARTS pattern: {expr!r}")
    return mol


_PAT_METHYL_SILOXANE = _smarts("[Si]([CH3])-O-[Si]")
_PAT_METHYL_SI = _smarts("[Si]([CH3])")
_PAT_ARYL_P2 = _smarts("[#15](~[#8]~[c])~[#8]~[c]")
_PAT_ARYL_P3 = _smarts("[#15](~[#8]~[c])(~[#8]~[c])~[#8]~[c]")
_PAT_AROMATIC_RING = _smarts("[a;R]")
_PAT_PHENYL = _smarts("c1ccccc1")
_PAT_ALKYL_PHENYL = _smarts("[c;r6]-[CX4]")
_PAT_TBU_PHENYL = _smarts("[c;r6]-[CX4]([CH3])([CH3])[CH3]")
_PAT_PHENOL_OH = _smarts("[c;r6]-[OX2H1]")
_PAT_ARYL_O = _smarts("[c;r6]-[#8]")
_PAT_ARYL_ESTER = _smarts("[c;r6]-[CX3](=O)-[#8]")
_PAT_TRIAMIDE = _smarts("[c:1]-[NH1:2]-[CX3:3](=[OX1:4])-[C;X4:5]")
_PAT_PEG = _smarts("[OX2;H0,H1][CX4;H2][CX4;H2][OX2][CX4;H2][CX4;H2]")
_PAT_NITROGEN = _smarts("[#7]")
_PAT_ALIPH_OH = _smarts("[CX4]-[OX2H1]")
_PAT_FATTY_ACYL = _smarts("[CX3](=O)[OX2,NX3]")
_PAT_FATTY_CHAIN = _smarts("[CX4;H2][CX4;H2][CX4;H2][CX4;H2]")
_PAT_PUFA_CHAIN = _smarts("[CX3;H1]=[CX3;H1][CX4;H2][CX3;H1]=[CX3;H1]")
_PAT_CARBOX_ACID = _smarts("[CX3](=O)[OX2H1]")
_PAT_CITRATE = _smarts(
    "[CX4](-[#8])(-[CX3](=O)-[#8])(-[CX4;H2]-[CX3](=O)-[#8])-[CX4;H2]-[CX3](=O)-[#8]"
)
_PAT_ANILINE_NH2 = _smarts("[c]-[NX3;H2]")
_PAT_AMIDE_O = _smarts("[c]-[NH1]-[CX3]=[OX1]")


@dataclass(frozen=True)
class _ParentProfile:
    """Cached motif flags and precomputed graph-edit products for one parent SMILES."""

    n_c: int
    has_methyl_siloxane: bool
    has_methyl_si: bool
    has_aryl_p2: bool
    has_aryl_p3: bool
    has_aromatic: bool
    has_phenyl: bool
    has_alkyl_phenyl: bool
    has_tbu_phenyl: bool
    has_phenol_alkyl: bool
    has_aryl_o_or_ester: bool
    has_peg: bool
    has_alkanolamine: bool
    has_fatty_acyl_chain: bool
    has_carboxylic_acid: bool
    has_citrate: bool
    smiles_omigration: tuple[tuple[FormulaKey, str], ...]


# ---------------------------------------------------------------------------
# Ironclad RDKit validation (cached per unique candidate)
# ---------------------------------------------------------------------------

def _normalize_counts(frag_counts: dict[str, int] | None) -> FormulaKey | None:
    if not frag_counts:
        return None
    cleaned: list[tuple[str, int]] = []
    for elem, cnt in frag_counts.items():
        iv = int(cnt)
        if iv < 0:
            return None
        if iv > 0:
            cleaned.append((str(elem), iv))
    if not cleaned:
        return None
    cleaned.sort()
    return tuple(cleaned)


def _mol_atom_counts(mol: Chem.Mol) -> FormulaKey:
    mol_h = Chem.AddHs(mol)
    counts: dict[str, int] = {}
    for atom in mol_h.GetAtoms():
        sym = atom.GetSymbol()
        counts[sym] = counts.get(sym, 0) + 1
    return tuple(sorted(counts.items()))


@lru_cache(maxsize=4096)
def _validate_product(
    smiles: str,
    label: str,
    mech: int,
    target_key: FormulaKey,
    polarity: str,
    charge: int,
) -> RearrangementProduct | None:
    """Enforce all 4 ironclad validation invariants before returning any product."""
    if not smiles or not label or polarity not in ("Pos", "Neg"):
        return None
    z = abs(int(charge))
    if z <= 0:
        return None
    expected_charge = z if polarity == "Pos" else -z

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    if Chem.GetFormalCharge(mol) != expected_charge:
        return None
    if _mol_atom_counts(mol) != target_key:
        return None
    if mol.GetNumBonds() < 1:
        return None

    # Canonicalize and verify round-trip stability (critical for radical/aromatic cations)
    canon = Chem.MolToSmiles(mol, canonical=True)
    mol_rt = Chem.MolFromSmiles(canon)
    if mol_rt is None:
        return None
    if Chem.GetFormalCharge(mol_rt) != expected_charge:
        return None
    if _mol_atom_counts(mol_rt) != target_key:
        return None

    # Verify finite, non-degenerate 2D depiction coordinates
    mol_2d = Chem.Mol(mol_rt)
    try:
        rdDepictor.SetPreferCoordGen(True)
        cid = rdDepictor.Compute2DCoords(mol_2d)
    except Exception:
        return None
    if cid < 0 or mol_2d.GetNumConformers() < 1:
        return None
    conf = mol_2d.GetConformer(cid)
    n_atoms = mol_2d.GetNumAtoms()
    xs: list[float] = []
    ys: list[float] = []
    for i in range(n_atoms):
        pt = conf.GetAtomPosition(i)
        if not (math.isfinite(pt.x) and math.isfinite(pt.y)):
            return None
        xs.append(pt.x)
        ys.append(pt.y)
    if n_atoms >= 2 and (max(xs) - min(xs) < 1e-3 and max(ys) - min(ys) < 1e-3):
        return None

    return RearrangementProduct(smiles=canon, label=label, mech=mech)


# ---------------------------------------------------------------------------
# Archetype 5: Programmatic Smiles/Chapman -RCN O-migration generator
# ---------------------------------------------------------------------------

def _collect_subgraph(mol: Chem.Mol, start: int, blocked: int) -> set[int] | None:
    """Return all atom indices reachable from ``start`` without crossing ``blocked``.

    Returns ``None`` if ``blocked`` is reachable via an alternate path (ring linker).
    """
    visited: set[int] = set()
    stack = [start]
    while stack:
        u = stack.pop()
        if u in visited:
            continue
        visited.add(u)
        for nb in mol.GetAtomWithIdx(u).GetNeighbors():
            v = nb.GetIdx()
            if u == start and v == blocked:
                continue
            if v == blocked:
                return None
            if v not in visited:
                stack.append(v)
    return visited


def _generate_smiles_omigration_table(parent_mol: Chem.Mol) -> tuple[tuple[FormulaKey, str], ...]:
    """Programmatically transform 1..2 aromatic amide arms via Smiles/Chapman -RCN O-migration.

    For parents matching ``c[NH]C(=O)[C;X4]``:
      - Replace ``k = 1..2`` ``-NH-C(=O)-R`` arms with ``-OH`` (net ``-RCN`` nitrile loss).
      - Optionally replace ``j = 0..2`` other amide arms with ``-NH2`` (net ketene loss).
      - Protonate the most basic site (``-NH2`` -> ``-[NH3+]``, else amide ``C=O`` ->
        ``C=[OH+]``, else phenolic ``-OH`` -> ``-[OH2+]``).
    """
    matches = parent_mol.GetSubstructMatches(_PAT_TRIAMIDE)
    if not matches:
        return ()

    arms: list[tuple[int, int, set[int], set[int]]] = []
    used_atoms: set[int] = set()
    for c_idx, n_idx, co_idx, _o_idx, _r_idx in matches:
        arm_atoms = _collect_subgraph(parent_mol, n_idx, c_idx)
        if arm_atoms is None or (arm_atoms & used_atoms):
            continue
        acyl_atoms = _collect_subgraph(parent_mol, co_idx, n_idx)
        if acyl_atoms is None:
            continue
        arms.append((c_idx, n_idx, arm_atoms, acyl_atoms))
        used_atoms |= arm_atoms

    n_arms = len(arms)
    if n_arms == 0:
        return ()

    products: dict[FormulaKey, str] = {}
    for k in range(1, min(2, n_arms) + 1):
        for oh_idxs in combinations(range(n_arms), k):
            rem = [i for i in range(n_arms) if i not in oh_idxs]
            for j in range(0, min(2, len(rem)) + 1):
                for nh2_idxs in combinations(rem, j):
                    rw = Chem.RWMol(parent_mol)
                    for atom in rw.GetAtoms():
                        if atom.HasProp("_lcat_oh"):
                            atom.ClearProp("_lcat_oh")
                    for i in oh_idxs:
                        rw.GetAtomWithIdx(arms[i][0]).SetProp("_lcat_oh", "1")
                    to_del: set[int] = set()
                    for i in oh_idxs:
                        to_del |= arms[i][2]
                    for i in nh2_idxs:
                        to_del |= arms[i][3]
                    for idx in sorted(to_del, reverse=True):
                        rw.RemoveAtom(idx)
                    anchor_idxs = [
                        a.GetIdx() for a in rw.GetAtoms() if a.HasProp("_lcat_oh")
                    ]
                    for a_idx in anchor_idxs:
                        new_o = rw.AddAtom(Chem.Atom(8))
                        rw.AddBond(a_idx, new_o, Chem.BondType.SINGLE)
                    try:
                        mol_neut = rw.GetMol()
                        Chem.SanitizeMol(mol_neut)
                    except Exception:
                        continue

                    # Protonate most basic site to form [M'+H]+
                    rw2 = Chem.RWMol(mol_neut)
                    prot_idx = -1
                    m_nh2 = rw2.GetSubstructMatch(_PAT_ANILINE_NH2)
                    if m_nh2:
                        prot_idx = m_nh2[1]
                    else:
                        m_amo = rw2.GetSubstructMatch(_PAT_AMIDE_O)
                        if m_amo:
                            prot_idx = m_amo[3]
                        else:
                            m_oh = rw2.GetSubstructMatch(_PAT_PHENOL_OH)
                            if m_oh:
                                prot_idx = m_oh[1]
                    if prot_idx < 0:
                        continue
                    rw2.GetAtomWithIdx(prot_idx).SetFormalCharge(1)
                    try:
                        mol_ion = rw2.GetMol()
                        Chem.SanitizeMol(mol_ion)
                    except Exception:
                        continue

                    key = _mol_atom_counts(mol_ion)
                    if key not in products:
                        products[key] = Chem.MolToSmiles(mol_ion, canonical=True)

    return tuple(sorted(products.items()))


# ---------------------------------------------------------------------------
# Parent motif extraction (cached per unique parent SMILES)
# ---------------------------------------------------------------------------

def _profile_from_mol(mol: Chem.Mol) -> _ParentProfile:
    n_c = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 6)
    has_phenyl = mol.HasSubstructMatch(_PAT_PHENYL)
    has_alkyl_phenyl = has_phenyl and mol.HasSubstructMatch(_PAT_ALKYL_PHENYL)
    has_phenol_oh = has_phenyl and mol.HasSubstructMatch(_PAT_PHENOL_OH)
    has_triamide = mol.HasSubstructMatch(_PAT_TRIAMIDE)
    smiles_omig = _generate_smiles_omigration_table(mol) if has_triamide else ()

    return _ParentProfile(
        n_c=n_c,
        has_methyl_siloxane=mol.HasSubstructMatch(_PAT_METHYL_SILOXANE),
        has_methyl_si=mol.HasSubstructMatch(_PAT_METHYL_SI),
        has_aryl_p2=mol.HasSubstructMatch(_PAT_ARYL_P2),
        has_aryl_p3=mol.HasSubstructMatch(_PAT_ARYL_P3),
        has_aromatic=mol.HasSubstructMatch(_PAT_AROMATIC_RING),
        has_phenyl=has_phenyl,
        has_alkyl_phenyl=has_alkyl_phenyl,
        has_tbu_phenyl=has_phenyl and mol.HasSubstructMatch(_PAT_TBU_PHENYL),
        has_phenol_alkyl=has_phenol_oh and has_alkyl_phenyl,
        has_aryl_o_or_ester=has_phenyl and (
            mol.HasSubstructMatch(_PAT_ARYL_O) or mol.HasSubstructMatch(_PAT_ARYL_ESTER)
        ),
        has_peg=mol.HasSubstructMatch(_PAT_PEG),
        has_alkanolamine=(
            mol.HasSubstructMatch(_PAT_NITROGEN) and mol.HasSubstructMatch(_PAT_ALIPH_OH)
        ),
        has_fatty_acyl_chain=(
            mol.HasSubstructMatch(_PAT_FATTY_ACYL)
            and (
                mol.HasSubstructMatch(_PAT_FATTY_CHAIN)
                or mol.HasSubstructMatch(_PAT_PUFA_CHAIN)
            )
        ),
        has_carboxylic_acid=mol.HasSubstructMatch(_PAT_CARBOX_ACID),
        has_citrate=mol.HasSubstructMatch(_PAT_CITRATE),
        smiles_omigration=smiles_omig,
    )


@lru_cache(maxsize=2048)
def _profile_from_smiles(parent_smiles: str) -> _ParentProfile | None:
    if not parent_smiles:
        return None
    mol = Chem.MolFromSmiles(parent_smiles)
    if mol is None:
        return None
    return _profile_from_mol(mol)


# ---------------------------------------------------------------------------
# Archetype 1: Siloxane programmatic builders
# ---------------------------------------------------------------------------

def _propose_siloxane(counts: dict[str, int]) -> tuple[str, str, int] | None:
    """Return (smiles, label, mech) for canonical Pos methyl-siloxane rearrangements."""
    if not set(counts).issubset({"C", "H", "O", "Si"}):
        return None
    n = counts.get("Si", 0)
    if n < 1:
        return None
    c = counts.get("C", 0)
    h = counts.get("H", 0)
    o = counts.get("O", 0)

    # 1. Cyclic ring-contraction [D_n - CH3]+ (n=3..12): C=2n-1, H=6n-3, O=n
    if 3 <= n <= 12 and c == 2 * n - 1 and h == 6 * n - 3 and o == n:
        smi = "C[Si+]1" + "O[Si](C)(C)" * (n - 1) + "O1"
        return smi, f"Cyclic [D{n}−CH₃]⁺", MECH_CYCLIZATION

    # 2. Hydrated cyclic [D_n - CH3 + H2O]+ (n=2..8): C=2n-1, H=6n-1, O=n+1
    if 2 <= n <= 8 and c == 2 * n - 1 and h == 6 * n - 1 and o == n + 1:
        smi = "C[Si]1([OH2+])" + "O[Si](C)(C)" * (n - 1) + "O1"
        return smi, f"Hydrated [D{n}−CH₃+H₂O]⁺", MECH_H2O_ADDUCT

    # 3. Methyl-migration linear [Me3Si-(OSiMe2)_{n-1}]+ (n=1..7): C=2n+1, H=6n+3, O=n-1
    if 1 <= n <= 7 and c == 2 * n + 1 and h == 6 * n + 3 and o == n - 1:
        if n == 1:
            return "C[Si+](C)C", "Trimethylsilyl⁺", MECH_REARRANGEMENT
        smi = "C[Si](C)(C)" + "O[Si](C)(C)" * (n - 2) + "O[Si+](C)C"
        return smi, f"Me-shift [Me₃Si·D{n - 1}]⁺", MECH_REARRANGEMENT

    # 4. Hydrated Me-migration [Me3Si-(OSiMe2)_{n-1}+H2O]+ (n=1..6): C=2n+1, H=6n+5, O=n
    if 1 <= n <= 6 and c == 2 * n + 1 and h == 6 * n + 5 and o == n:
        if n == 1:
            smi = "C[Si](C)(C)[OH2+]"
        else:
            smi = "C[Si](C)(C)" + "O[Si](C)(C)" * (n - 1) + "[OH2+]"
        return smi, "Hydrated Me-shift [+H₂O]⁺", MECH_H2O_ADDUCT

    # 5. Bicyclic silsesquioxane cage [D_n - 3CH3 + O]+ (n=4..8): C=2n-3, H=6n-9, O=n+1
    if 4 <= n <= 8 and c == 2 * n - 3 and h == 6 * n - 9 and o == n + 1:
        return _build_bicyclic_siloxane_cage(n, hydrated=False), "Bicyclic siloxane cage⁺", MECH_CYCLIZATION

    # 6. Hydrated bicyclic cage (n=4..7): C=2n-3, H=6n-7, O=n+2
    if 4 <= n <= 7 and c == 2 * n - 3 and h == 6 * n - 7 and o == n + 2:
        return _build_bicyclic_siloxane_cage(n, hydrated=True), "Hydrated siloxane cage⁺", MECH_H2O_ADDUCT

    # 7. Tricyclic silsesquioxane cage [D_n - 5CH3 + 2O]+ (n=5..8): C=2n-5, H=6n-15, O=n+2
    if 5 <= n <= 8 and c == 2 * n - 5 and h == 6 * n - 15 and o == n + 2:
        return _build_tricyclic_siloxane_cage(n, hydrated=False), "Tricyclic siloxane cage⁺", MECH_CYCLIZATION

    # 8. Hydrated tricyclic silsesquioxane cage (n=5..7): C=2n-5, H=6n-13, O=n+3
    if 5 <= n <= 7 and c == 2 * n - 5 and h == 6 * n - 13 and o == n + 3:
        return _build_tricyclic_siloxane_cage(n, hydrated=True), "Hydrated tricyclic cage⁺", MECH_H2O_ADDUCT

    # 9. Cyclic oxonium [D_n + H]+ (n=3..10): C=2n, H=6n+1, O=n
    if 3 <= n <= 10 and c == 2 * n and h == 6 * n + 1 and o == n:
        smi = "C[Si]1(C)[OH+][Si](C)(C)" + "O[Si](C)(C)" * (n - 2) + "O1"
        return smi, f"Protonated cyclic D{n}⁺", MECH_CYCLIZATION

    return None


def _build_bicyclic_siloxane_cage(n: int, hydrated: bool) -> str:
    """Bridged bicyclic siloxane ring: 2 T-unit bridgeheads, 1 Si+(Me)/Si(Me)(OH2+), rest D."""
    mid = n // 2
    parts = ["C[Si]12"]
    for i in range(1, n):
        if i == 1:
            parts.append("O[Si](C)([OH2+])" if hydrated else "O[Si+](C)")
        elif i == mid:
            parts.append("O[Si](C)(O2)")
        else:
            parts.append("O[Si](C)(C)")
    parts.append("O1")
    return "".join(parts)


def _build_tricyclic_siloxane_cage(n: int, hydrated: bool) -> str:
    """Double-bridged tricyclic silsesquioxane cage: 4 T-units, 1 Si+(Me)/Si(Me)(OH2+), rest D."""
    parts = ["C[Si]12"]
    for i in range(1, n):
        if i == 1:
            parts.append("O[Si]3(C)")
        elif i == 2:
            parts.append("O[Si](C)(O2)")
        elif i == 3:
            parts.append("O[Si](C)(O3)")
        elif i == 4:
            parts.append("O[Si](C)([OH2+])" if hydrated else "O[Si+](C)")
        else:
            parts.append("O[Si](C)(C)")
    parts.append("O1")
    return "".join(parts)


# ---------------------------------------------------------------------------
# Static chemically verified ion templates (FormulaKey -> (smiles, label, mech))
# ---------------------------------------------------------------------------

def _fk(**kwargs: int) -> FormulaKey:
    return tuple(sorted(kwargs.items()))


# Archetype 2: Aryl organophosphates (Pos)
_ARYL_P2_IONS: dict[FormulaKey, tuple[str, str, int]] = {
    _fk(C=12, H=8): ("c1ccc2c(c1)-c1c-2C=C[CH][CH+]1", "Biphenylene•⁺", MECH_REARRANGEMENT),
    _fk(C=12, H=9): ("c1ccc(-c2cc[c+]cc2)cc1", "Biphenylyl⁺", MECH_REARRANGEMENT),
    _fk(C=12, H=8, O=1): ("c1ccc2c(c1)[O+]c1ccccc1-2", "Dibenzofuran•⁺", MECH_REARRANGEMENT),
    _fk(C=12, H=9, O=1): ("c1ccc2c(c1)[OH+]c1ccccc12", "[Dibenzofuran+H]⁺", MECH_REARRANGEMENT),
    _fk(C=12, H=8, O=2, P=1): ("O=[P+]1c2ccccc2Oc2ccccc21", "Phenoxaphosphine oxide⁺", MECH_CYCLIZATION),
    _fk(C=11, H=8, O=1, P=1): ("O=[P+]1c2ccccc2C2=CCC=C21", "Cyclized −CO ion⁺", MECH_CYCLIZATION),
}
_ARYL_P3_IONS: dict[FormulaKey, tuple[str, str, int]] = {
    _fk(C=18, H=12): (
        "c1ccc2c(c1)c1ccccc1c1c2C=C[CH][CH+]1",
        "Triphenylene•⁺",
        MECH_REARRANGEMENT,
    ),
}

# Archetype 3: Aryl HCD +N2 gas-capture adducts (Pos, mech_hint == 7)
_ARYL_N2_IONS: dict[FormulaKey, tuple[str, str, int]] = {
    _fk(C=6, H=5, N=2): ("c1ccc([N+]#N)cc1", "Benzenediazonium [Ph+N₂]⁺", MECH_N2_ADDUCT),
    _fk(C=10, H=7, N=2): ("c1ccc2cc([N+]#N)ccc2c1", "Naphthalenediazonium [+N₂]⁺", MECH_N2_ADDUCT),
    _fk(C=12, H=7, N=2): (
        "c1ccc2c(c1)-c1ccc([N+]#N)cc1-2",
        "Biphenylyldiazonium [+N₂]⁺",
        MECH_N2_ADDUCT,
    ),
    _fk(C=12, H=9, N=2): (
        "c1ccc(-c2ccc([N+]#N)cc2)cc1",
        "Biphenylyldiazonium [+N₂]⁺",
        MECH_N2_ADDUCT,
    ),
}

# Archetype 4: Aromatic / hindered phenolic / phthalate ions (Pos)
_FK_C5H5 = _fk(C=5, H=5)
_FK_C6H7 = _fk(C=6, H=7)
_FK_C7H7 = _fk(C=7, H=7)
_FK_C8H9 = _fk(C=8, H=9)
_FK_C9H7 = _fk(C=9, H=7)
_FK_C10H8 = _fk(C=10, H=8)
_FK_C11H15 = _fk(C=11, H=15)
_FK_C7H7O = _fk(C=7, H=7, O=1)
_FK_C6H5O = _fk(C=6, H=5, O=1)
_FK_C6H7O2 = _fk(C=6, H=7, O=2)

# Archetype 6: Polyethers, alkanolamines, fatty acids/amides/glycerides, citrates
_FK_C4H7O2 = _fk(C=4, H=7, O=2)
_FK_C4H6N = _fk(C=4, H=6, N=1)
_FK_C5H6N = _fk(C=5, H=6, N=1)
_FK_C4H8N = _fk(C=4, H=8, N=1)
_FK_C5H5O = _fk(C=5, H=5, O=1)
_FK_C5H4O = _fk(C=5, H=4, O=1)
_FK_C12H16NaO7 = _fk(C=12, H=16, Na=1, O=7)

_SM_CYCLOPENTADIENYL = ("C1=CC=C[CH+]1", "Cyclopentadienyl⁺", MECH_CYCLIZATION)
_SM_BENZENIUM = ("C1C=C[CH+]C=C1", "Benzenium⁺", MECH_CYCLIZATION)
_SM_TROPYLIUM = ("[cH+]1cccccc1", "Tropylium⁺", MECH_CYCLIZATION)
_SM_METHYLTROPYLIUM = ("Cc1ccc[cH+]cc1", "Methyltropylium⁺", MECH_CYCLIZATION)
_SM_TBU_TROPYLIUM = ("CC(C)(C)c1ccc[cH+]cc1", "tert-Butyltropylium⁺", MECH_REARRANGEMENT)
_SM_HYDROXYBENZYL = ("Oc1ccc([CH2+])cc1", "Hydroxybenzyl / tropylium⁺", MECH_REARRANGEMENT)
_SM_PHENOXENIUM = ("O=C1C=C[CH+]C=C1", "Phenoxenium⁺", MECH_REARRANGEMENT)
_SM_CATECHOL_H = ("Oc1ccccc1[OH2+]", "[C₆H₅O+H₂O]⁺", MECH_H2O_ADDUCT)
_SM_INDENYL = ("c1ccc2c(c1)C=C[CH+]2", "Indenyl⁺", MECH_CYCLIZATION)
_SM_NAPHTHALENE_RAD = ("c1ccc2c(c1)C=C[CH][CH+]2", "Naphthalene•⁺", MECH_CYCLIZATION)
_SM_DIOXENE_H = ("C1=COCC[OH+]1", "Protonated 1,4-dioxene⁺", MECH_CYCLIZATION)
_SM_PYRROLE_H = ("C1=CC=C[NH2+]1", "Protonated pyrrole⁺", MECH_CYCLIZATION)
_SM_PYRIDINIUM = ("c1cc[nH+]cc1", "Pyridinium⁺", MECH_CYCLIZATION)
_SM_PYRROLINIUM = ("C1CC=[NH+]C1", "1-Pyrrolinium⁺", MECH_CYCLIZATION)
_SM_CYCLOPENTENONE_ENOLATE = ("[O-]C1=CC=CC1", "Cyclopentenone enolate⁻", MECH_CYCLIZATION)
_SM_CYCLOPENTADIENONE_RAD = ("[O-][C]1C=CC=C1", "Cyclopentadienone•⁻", MECH_RADICAL)
_SM_ATBC_ANHYDRIDE_NA = (
    "[Na+].CCCCOC(=O)CC1(OC(C)=O)CC(=O)OC1=O",
    "Cyclic anhydride [M′+Na]⁺",
    MECH_CYCLIZATION,
)


# ---------------------------------------------------------------------------
# Core dispatcher (memoized across all 11,500+ spectra)
# ---------------------------------------------------------------------------

def _dispatch_candidate(
    profile: _ParentProfile | None,
    polarity: str,
    target_key: FormulaKey,
    counts: dict[str, int],
    mech_hint: int,
    siloxane_mode: bool,
) -> tuple[str, str, int] | None:
    # 1. Siloxanes (Pos, Si-containing)
    if polarity == "Pos" and counts.get("Si", 0) > 0:
        allow_siloxane = (
            (profile.has_methyl_siloxane or (siloxane_mode and profile.has_methyl_si))
            if profile is not None
            else bool(siloxane_mode)
        )
        if allow_siloxane:
            return _propose_siloxane(counts)
        return None

    # All remaining archetypes strictly require a valid parent structure for motif gating
    if profile is None:
        return None

    frag_c = counts.get("C", 0)

    # 3. Aryl HCD +N2 Gas-Capture Adducts (Pos, mech_hint == 7, aromatic ring)
    if polarity == "Pos" and mech_hint == MECH_N2_ADDUCT and profile.has_aromatic:
        hit = _ARYL_N2_IONS.get(target_key)
        if hit is not None and profile.n_c >= frag_c:
            return hit

    if polarity == "Pos":
        # 2. Aryl Organophosphates (P bonded to >=2 -O-c aryl rings)
        if profile.has_aryl_p2:
            if profile.n_c >= frag_c:
                hit = _ARYL_P2_IONS.get(target_key)
                if hit is not None:
                    return hit
                if profile.has_aryl_p3:
                    hit3 = _ARYL_P3_IONS.get(target_key)
                    if hit3 is not None:
                        return hit3

        # 5. Triamide Clarifiers — Generic Smiles/Chapman -RCN O-migration
        if profile.smiles_omigration:
            for key, smi in profile.smiles_omigration:
                if key == target_key:
                    return smi, "Smiles O-migration (−RCN)⁺", MECH_REARRANGEMENT

        # 4. Aromatic / Hindered Phenolic Antioxidants & Phthalates
        if profile.has_phenyl and profile.n_c >= frag_c:
            if target_key == _FK_C7H7:
                return _SM_TROPYLIUM
            if target_key == _FK_C8H9 and profile.has_alkyl_phenyl:
                return _SM_METHYLTROPYLIUM
            if target_key == _FK_C11H15 and profile.has_tbu_phenyl:
                return _SM_TBU_TROPYLIUM
            if target_key == _FK_C7H7O and profile.has_phenol_alkyl:
                return _SM_HYDROXYBENZYL
            if target_key == _FK_C6H5O and profile.has_aryl_o_or_ester:
                return _SM_PHENOXENIUM
            if target_key == _FK_C6H7O2 and profile.has_aryl_o_or_ester:
                return _SM_CATECHOL_H
            if target_key == _FK_C6H7:
                return _SM_BENZENIUM
            if target_key == _FK_C5H5:
                return _SM_CYCLOPENTADIENYL
        if profile.has_aromatic and profile.n_c >= frag_c:
            if target_key == _FK_C9H7 and profile.n_c >= 9:
                return _SM_INDENYL
            if target_key == _FK_C10H8 and profile.n_c >= 10:
                return _SM_NAPHTHALENE_RAD

        # 6a. Polyethers (PEG OCCOCC motif)
        if profile.has_peg and target_key == _FK_C4H7O2 and profile.n_c >= 4:
            return _SM_DIOXENE_H

        # 6b. Alkylamines / Alkanolamines (N + C-OH motif)
        if profile.has_alkanolamine and profile.n_c >= frag_c:
            if target_key == _FK_C4H6N:
                return _SM_PYRROLE_H
            if target_key == _FK_C5H6N:
                return _SM_PYRIDINIUM
            if target_key == _FK_C4H8N:
                return _SM_PYRROLINIUM
            if target_key == _FK_C6H7:
                return _SM_BENZENIUM

        # 6c. Fatty acids / amides / glycerides (high-CE Pos cyclization cascade)
        if profile.has_fatty_acyl_chain and profile.n_c >= frag_c:
            if target_key == _FK_C5H5:
                return _SM_CYCLOPENTADIENYL
            if target_key == _FK_C6H7:
                return _SM_BENZENIUM
            if target_key == _FK_C7H7:
                return _SM_TROPYLIUM

        # 6d. Citrate esters [M+Na]+ (ATBC cyclic acetylcitric anhydride)
        if profile.has_citrate and target_key == _FK_C12H16NaO7 and profile.n_c >= 12:
            return _SM_ATBC_ANHYDRIDE_NA

    elif polarity == "Neg":
        # 6c (Neg): Fatty acid high-CE cyclopentenone / cyclopentadienone cascade
        if profile.has_carboxylic_acid and profile.n_c >= frag_c:
            if target_key == _FK_C5H5O:
                return _SM_CYCLOPENTENONE_ENOLATE
            if target_key == _FK_C5H4O:
                return _SM_CYCLOPENTADIENONE_RAD

    return None


@lru_cache(maxsize=16384)
def _propose_cached(
    parent_smiles: str,
    polarity: str,
    target_key: FormulaKey,
    charge: int,
    mech_hint: int,
    siloxane_mode: bool,
) -> RearrangementProduct | None:
    profile = _profile_from_smiles(parent_smiles) if parent_smiles else None
    counts = dict(target_key)
    cand = _dispatch_candidate(profile, polarity, target_key, counts, mech_hint, siloxane_mode)
    if cand is None:
        return None
    smi, label, mech = cand
    return _validate_product(smi, label, mech, target_key, polarity, charge)


def propose_rearrangement_product(
    parent_mol: Chem.Mol | None,
    parent_smiles: str,
    chemical_class: str,
    polarity: str,                 # "Pos" or "Neg"
    frag_formula: str,
    frag_counts: dict[str, int],   # e.g. {"C": 9, "H": 27, "O": 5, "Si": 5}
    charge: int = 1,
    mech_hint: int = 0,
    siloxane_mode: bool = False,
) -> RearrangementProduct | None:
    """Propose a chemically verified 2D rearrangement product ion, or ``None``.

    Strictly motif-gated on ``parent_mol`` / ``parent_smiles`` and validated
    against exact heavy+H atom counts, formal charge, RDKit sanitization, and
    finite non-degenerate 2D depiction coordinates.
    """
    del chemical_class, frag_formula  # Pure structural motif-gating & exact counts
    if polarity not in ("Pos", "Neg"):
        return None
    z = abs(int(charge))
    if z != 1:
        return None
    target_key = _normalize_counts(frag_counts)
    if target_key is None:
        return None

    smi_key = (parent_smiles or "").strip()
    if smi_key and _profile_from_smiles(smi_key) is not None:
        return _propose_cached(
            smi_key,
            polarity,
            target_key,
            z,
            int(mech_hint or 0),
            bool(siloxane_mode),
        )

    if parent_mol is not None:
        try:
            derived = Chem.MolToSmiles(parent_mol, canonical=True)
        except Exception:
            derived = ""
        if derived:
            return _propose_cached(
                derived,
                polarity,
                target_key,
                z,
                int(mech_hint or 0),
                bool(siloxane_mode),
            )
        profile = _profile_from_mol(parent_mol)
        cand = _dispatch_candidate(
            profile, polarity, target_key, dict(target_key), int(mech_hint or 0), bool(siloxane_mode)
        )
        if cand is None:
            return None
        smi, label, mech = cand
        return _validate_product(smi, label, mech, target_key, polarity, z)

    if siloxane_mode:
        return _propose_cached(
            "",
            polarity,
            target_key,
            z,
            int(mech_hint or 0),
            True,
        )

    return None
