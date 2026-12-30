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
"""Unit tests for Layer 3 mechanistic 2D rearrangement product generator.

Compatible with both ``python -m unittest`` and ``pytest``.
"""
from __future__ import annotations

import math
import re
import sys
import time
import unittest
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pipeline" / "build_db"))

from rearrangement_products import (  # noqa: E402
    MECH_CYCLIZATION,
    MECH_H2O_ADDUCT,
    MECH_N2_ADDUCT,
    MECH_RADICAL,
    MECH_REARRANGEMENT,
    RearrangementProduct,
    _validate_product,
    propose_rearrangement_product,
)

# Representative real corpus SMILES
SMI_PDMS_D16 = "C[Si]1(C)" + "O[Si](C)(C)" * 15 + "O1"
SMI_PDMS_L11 = "C[Si](C)(O)" + "O[Si](C)(C)" * 10 + "O"
SMI_PDMS_MD6M = "C[Si](C)(C)" + "O[Si](C)(C)" * 6 + "O[Si](C)(C)C"
SMI_TPP = "O=P(Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1"
SMI_DPP = "O=P(O)(Oc1ccccc1)Oc1ccccc1"
SMI_EHDPP = "CCCCC(CC)COP(=O)(Oc1ccccc1)Oc1ccccc1"
SMI_TBEP = "CCCCOCCOP(=O)(OCCOCCCC)OCCOCCCC"
SMI_IRGAFOS168 = (
    "CC(C)(C)c1ccc(OP(Oc2ccc(C(C)(C)C)cc2C(C)(C)C)"
    "Oc2ccc(C(C)(C)C)cc2C(C)(C)C)c(C(C)(C)C)c1"
)
SMI_OX_IRGAFOS168 = (
    "CC(C)(C)c1ccc(OP(=O)(Oc2ccc(C(C)(C)C)cc2C(C)(C)C)"
    "Oc2ccc(C(C)(C)C)cc2C(C)(C)C)c(C(C)(C)C)c1"
)
SMI_BHT_CHO = "CC(C)(C)c1cc(C=O)cc(C(C)(C)C)c1O"
SMI_DBP = "CCCCOC(=O)c1ccccc1C(=O)OCCCC"
SMI_DEHA = "CCCCC(CC)COC(=O)CCCCC(=O)OCC(CC)CCCC"
SMI_IRGACLEAR = "CC(C)(C)C(=O)Nc1cc(NC(=O)C(C)(C)C)cc(NC(=O)C(C)(C)C)c1"
SMI_DESPIV_IRGACLEAR = "CC(C)(C)C(=O)Nc1cc(N)cc(NC(=O)C(C)(C)C)c1"
SMI_PEG6 = "OCCOCCOCCOCCOCCOCCO"
SMI_TRITON_X100 = "CC(C)(C)CC(C)(C)c1ccc(OCCOCCOCCOCCOCCO)cc1"
SMI_TIPA = "CC(O)CN(CC(C)O)CC(C)O"
SMI_TRIBUTYLAMINE = "CCCCN(CCCC)CCCC"
SMI_ATBC = "CCCCOC(=O)CC(CC(=O)OCCCC)(OC(C)=O)C(=O)OCCCC"
SMI_FA18_0 = "CCCCCCCCCCCCCCCCCC(=O)O"
SMI_FA18_1 = r"CCCCCCCC/C=C\CCCCCCCC(=O)O"
SMI_FA22_6 = r"CC/C=C\C/C=C\C/C=C\C/C=C\C/C=C\C/C=C\CCC(=O)O"
SMI_ERUCAMIDE = r"CCCCCCCC/C=C\CCCCCCCCCCCC(N)=O"
SMI_TG54_0 = (
    "CCCCCCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCCCCCCCCCCCC)"
    "OC(=O)CCCCCCCCCCCCCCCCC"
)


def _assert_valid_product(
    tc: unittest.TestCase,
    prod: RearrangementProduct | None,
    expected_counts: dict[str, int],
    polarity: str,
    charge: int = 1,
    expected_mech: int | None = None,
    expected_label: str | None = None,
    expected_radicals: int | None = None,
) -> RearrangementProduct:
    """Verify every ironclad invariant + 240x180 SVG bundle drawing compatibility."""
    tc.assertIsNotNone(prod, f"Expected RearrangementProduct for {expected_counts}, got None")
    assert prod is not None
    tc.assertIsInstance(prod, RearrangementProduct)
    tc.assertTrue(prod.smiles)
    tc.assertTrue(prod.label)

    if expected_mech is not None:
        tc.assertEqual(prod.mech, expected_mech)
    if expected_label is not None:
        tc.assertEqual(prod.label, expected_label)

    mol = Chem.MolFromSmiles(prod.smiles)
    tc.assertIsNotNone(mol, f"Invalid SMILES: {prod.smiles}")
    assert mol is not None
    tc.assertEqual(Chem.MolToSmiles(mol, canonical=True), prod.smiles)

    expected_q = charge if polarity == "Pos" else -charge
    tc.assertEqual(Chem.GetFormalCharge(mol), expected_q)

    mol_h = Chem.AddHs(mol)
    actual_counts: dict[str, int] = {}
    for atom in mol_h.GetAtoms():
        sym = atom.GetSymbol()
        actual_counts[sym] = actual_counts.get(sym, 0) + 1
    clean_expected = {k: v for k, v in expected_counts.items() if v > 0}
    tc.assertEqual(actual_counts, clean_expected, f"Formula mismatch for {prod.smiles}")

    if expected_radicals is not None:
        n_rad = sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
        tc.assertEqual(n_rad, expected_radicals, f"Radical count mismatch for {prod.smiles}")

    # Verify finite non-degenerate 2D depiction AND exact bundle SVG canvas bounds (240x180)
    mol_2d = Chem.Mol(mol)
    rdDepictor.SetPreferCoordGen(True)
    cid = rdDepictor.Compute2DCoords(mol_2d)
    tc.assertGreaterEqual(cid, 0)
    conf = mol_2d.GetConformer(cid)
    xs = [conf.GetAtomPosition(i).x for i in range(mol_2d.GetNumAtoms())]
    ys = [conf.GetAtomPosition(i).y for i in range(mol_2d.GetNumAtoms())]
    tc.assertTrue(all(math.isfinite(x) and math.isfinite(y) for x, y in zip(xs, ys)))
    if mol_2d.GetNumAtoms() >= 2:
        tc.assertTrue((max(xs) - min(xs) > 1e-3) or (max(ys) - min(ys) > 1e-3))

    canvas = (240, 180)
    drawer = rdMolDraw2D.MolDraw2DSVG(*canvas)
    opts = drawer.drawOptions()
    opts.useBWAtomPalette()
    opts.clearBackground = False
    opts.padding = 0.04
    opts.bondLineWidth = 1.4
    opts.maxFontSize = 15
    opts.minFontSize = 7
    opts.fixedBondLength = 26
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol_2d)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    lines = [t for t in re.findall(r"<path\b[^>]*>", svg, flags=re.S) if "fill:none" in t]
    tc.assertTrue(lines, f"Empty bond lines in SVG for {prod.smiles}")
    for i in range(mol_2d.GetNumAtoms()):
        pt = drawer.GetDrawCoords(i)
        tc.assertTrue(0 <= round(pt.x * 10) <= canvas[0] * 10)
        tc.assertTrue(0 <= round(pt.y * 10) <= canvas[1] * 10)

    return prod


# ---------------------------------------------------------------------------
# Archetype 1: Siloxanes
# ---------------------------------------------------------------------------

class TestSiloxanes(unittest.TestCase):
    def test_cyclic_d_minus_methyl(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_D16)
        for n in range(3, 13):
            with self.subTest(n=n):
                counts = {"C": 2 * n - 1, "H": 6 * n - 3, "O": n, "Si": n}
                prod = propose_rearrangement_product(
                    mol, SMI_PDMS_D16, "polymer_PDMS_cyclic", "Pos", "", counts, siloxane_mode=True
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_CYCLIZATION,
                    expected_label=f"Cyclic [D{n}−CH₃]⁺", expected_radicals=0,
                )

    def test_hydrated_cyclic_d_minus_methyl(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_D16)
        for n in range(2, 9):
            with self.subTest(n=n):
                counts = {"C": 2 * n - 1, "H": 6 * n - 1, "O": n + 1, "Si": n}
                prod = propose_rearrangement_product(
                    mol, SMI_PDMS_D16, "polymer_PDMS_cyclic", "Pos", "", counts, siloxane_mode=False
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_H2O_ADDUCT,
                    expected_label=f"Hydrated [D{n}−CH₃+H₂O]⁺", expected_radicals=0,
                )

    def test_linear_methyl_migration(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_L11)
        for n in range(1, 8):
            with self.subTest(n=n):
                counts = {"C": 2 * n + 1, "H": 6 * n + 3, "Si": n}
                if n > 1:
                    counts["O"] = n - 1
                prod = propose_rearrangement_product(
                    mol, SMI_PDMS_L11, "polymer_PDMS_linear", "Pos", "", counts, siloxane_mode=True
                )
                exp_label = "Trimethylsilyl⁺" if n == 1 else f"Me-shift [Me₃Si·D{n - 1}]⁺"
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_REARRANGEMENT,
                    expected_label=exp_label, expected_radicals=0,
                )

    def test_hydrated_methyl_migration(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_MD6M)
        for n in range(1, 7):
            with self.subTest(n=n):
                counts = {"C": 2 * n + 1, "H": 6 * n + 5, "O": n, "Si": n}
                prod = propose_rearrangement_product(
                    mol, SMI_PDMS_MD6M, "polymer_PDMS_mecapped", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_H2O_ADDUCT,
                    expected_label="Hydrated Me-shift [+H₂O]⁺", expected_radicals=0,
                )

    def test_bicyclic_silsesquioxane_cage(self) -> None:
        for n in range(4, 9):
            with self.subTest(n=n):
                counts = {"C": 2 * n - 3, "H": 6 * n - 9, "O": n + 1, "Si": n}
                prod = propose_rearrangement_product(
                    None, "", "polymer_PDMS_cyclic", "Pos", "", counts, siloxane_mode=True
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_CYCLIZATION,
                    expected_label="Bicyclic siloxane cage⁺", expected_radicals=0,
                )

    def test_hydrated_bicyclic_cage(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_D16)
        for n in range(4, 8):
            with self.subTest(n=n):
                counts = {"C": 2 * n - 3, "H": 6 * n - 7, "O": n + 2, "Si": n}
                prod = propose_rearrangement_product(
                    mol, SMI_PDMS_D16, "polymer_PDMS_cyclic", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_H2O_ADDUCT,
                    expected_label="Hydrated siloxane cage⁺", expected_radicals=0,
                )

    def test_tricyclic_silsesquioxane_cage(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_D16)
        for n in range(5, 9):
            with self.subTest(n=n):
                counts = {"C": 2 * n - 5, "H": 6 * n - 15, "O": n + 2, "Si": n}
                prod = propose_rearrangement_product(
                    mol, SMI_PDMS_D16, "polymer_PDMS_cyclic", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_CYCLIZATION,
                    expected_label="Tricyclic siloxane cage⁺", expected_radicals=0,
                )

    def test_hydrated_tricyclic_cage(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_D16)
        for n in range(5, 8):
            with self.subTest(n=n):
                counts = {"C": 2 * n - 5, "H": 6 * n - 13, "O": n + 3, "Si": n}
                prod = propose_rearrangement_product(
                    mol, SMI_PDMS_D16, "polymer_PDMS_cyclic", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_H2O_ADDUCT,
                    expected_label="Hydrated tricyclic cage⁺", expected_radicals=0,
                )

    def test_protonated_cyclic_oxonium(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_D16)
        for n in range(3, 11):
            with self.subTest(n=n):
                counts = {"C": 2 * n, "H": 6 * n + 1, "O": n, "Si": n}
                prod = propose_rearrangement_product(
                    mol, SMI_PDMS_D16, "polymer_PDMS_cyclic", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_CYCLIZATION,
                    expected_label=f"Protonated cyclic D{n}⁺", expected_radicals=0,
                )

    def test_siloxane_out_of_range_and_neg_rejected(self) -> None:
        mol = Chem.MolFromSmiles(SMI_PDMS_D16)
        self.assertIsNone(
            propose_rearrangement_product(
                mol, SMI_PDMS_D16, "polymer_PDMS_cyclic", "Pos", "",
                {"C": 25, "H": 75, "O": 13, "Si": 13}, siloxane_mode=True,
            )
        )
        self.assertIsNone(
            propose_rearrangement_product(
                mol, SMI_PDMS_D16, "polymer_PDMS_cyclic", "Neg", "",
                {"C": 9, "H": 27, "O": 5, "Si": 5}, siloxane_mode=True,
            )
        )


# ---------------------------------------------------------------------------
# Archetype 2: Aryl Organophosphates
# ---------------------------------------------------------------------------

class TestArylOrganophosphates(unittest.TestCase):
    def test_tpp_all_seven_ions(self) -> None:
        mol = Chem.MolFromSmiles(SMI_TPP)
        cases = [
            ({"C": 12, "H": 8}, "Biphenylene•⁺", MECH_REARRANGEMENT, 1),
            ({"C": 12, "H": 9}, "Biphenylyl⁺", MECH_REARRANGEMENT, 0),
            ({"C": 12, "H": 8, "O": 1}, "Dibenzofuran•⁺", MECH_REARRANGEMENT, 1),
            ({"C": 12, "H": 9, "O": 1}, "[Dibenzofuran+H]⁺", MECH_REARRANGEMENT, 0),
            ({"C": 18, "H": 12}, "Triphenylene•⁺", MECH_REARRANGEMENT, 1),
            ({"C": 12, "H": 8, "O": 2, "P": 1}, "Phenoxaphosphine oxide⁺", MECH_CYCLIZATION, 0),
            ({"C": 11, "H": 8, "O": 1, "P": 1}, "Cyclized −CO ion⁺", MECH_CYCLIZATION, 0),
        ]
        for counts, label, mech, rad in cases:
            with self.subTest(label=label):
                prod = propose_rearrangement_product(
                    mol, SMI_TPP, "plastic_organophosphate", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=mech,
                    expected_label=label, expected_radicals=rad,
                )

    def test_two_aryl_phosphates_block_triphenylene(self) -> None:
        for smi in (SMI_DPP, SMI_EHDPP):
            mol = Chem.MolFromSmiles(smi)
            prod_bip = propose_rearrangement_product(
                mol, smi, "plastic_organophosphate", "Pos", "C12H8", {"C": 12, "H": 8}
            )
            _assert_valid_product(
                self, prod_bip, {"C": 12, "H": 8}, "Pos", expected_label="Biphenylene•⁺"
            )
            self.assertIsNone(
                propose_rearrangement_product(
                    mol, smi, "plastic_organophosphate", "Pos", "C18H12", {"C": 18, "H": 12}
                )
            )

    def test_aliphatic_phosphate_tbep_rejected(self) -> None:
        mol = Chem.MolFromSmiles(SMI_TBEP)
        for counts in (
            {"C": 12, "H": 8},
            {"C": 12, "H": 9},
            {"C": 12, "H": 8, "O": 2, "P": 1},
            {"C": 11, "H": 8, "O": 1, "P": 1},
        ):
            self.assertIsNone(
                propose_rearrangement_product(
                    mol, SMI_TBEP, "plastic_organophosphate", "Pos", "", counts
                )
            )


# ---------------------------------------------------------------------------
# Archetype 3: Aryl HCD +N2 Gas-Capture Adducts
# ---------------------------------------------------------------------------

class TestArylN2Adducts(unittest.TestCase):
    def test_diazonium_products_with_mech_hint_7(self) -> None:
        mol = Chem.MolFromSmiles(SMI_TPP)
        cases = [
            ({"C": 6, "H": 5, "N": 2}, "Benzenediazonium [Ph+N₂]⁺"),
            ({"C": 10, "H": 7, "N": 2}, "Naphthalenediazonium [+N₂]⁺"),
            ({"C": 12, "H": 7, "N": 2}, "Biphenylyldiazonium [+N₂]⁺"),
            ({"C": 12, "H": 9, "N": 2}, "Biphenylyldiazonium [+N₂]⁺"),
        ]
        for counts, label in cases:
            with self.subTest(label=label, counts=counts):
                prod = propose_rearrangement_product(
                    mol, SMI_TPP, "plastic_organophosphate", "Pos", "", counts,
                    mech_hint=MECH_N2_ADDUCT,
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_N2_ADDUCT,
                    expected_label=label, expected_radicals=0,
                )

    def test_requires_mech_hint_7_and_aromatic_parent(self) -> None:
        tpp = Chem.MolFromSmiles(SMI_TPP)
        self.assertIsNone(
            propose_rearrangement_product(
                tpp, SMI_TPP, "plastic_organophosphate", "Pos", "C6H5N2",
                {"C": 6, "H": 5, "N": 2}, mech_hint=0,
            )
        )
        for smi in (SMI_PEG6, SMI_FA18_0, SMI_PDMS_D16, SMI_TIPA):
            m = Chem.MolFromSmiles(smi)
            self.assertIsNone(
                propose_rearrangement_product(
                    m, smi, "", "Pos", "C6H5N2",
                    {"C": 6, "H": 5, "N": 2}, mech_hint=MECH_N2_ADDUCT,
                )
            )
        benz = Chem.MolFromSmiles("c1ccccc1")
        _assert_valid_product(
            self,
            propose_rearrangement_product(
                benz, "c1ccccc1", "", "Pos", "C6H5N2",
                {"C": 6, "H": 5, "N": 2}, mech_hint=MECH_N2_ADDUCT,
            ),
            {"C": 6, "H": 5, "N": 2}, "Pos", expected_mech=MECH_N2_ADDUCT,
        )
        self.assertIsNone(
            propose_rearrangement_product(
                benz, "c1ccccc1", "", "Pos", "C10H7N2",
                {"C": 10, "H": 7, "N": 2}, mech_hint=MECH_N2_ADDUCT,
            )
        )


# ---------------------------------------------------------------------------
# Archetype 4: Aromatic / Hindered Phenolic Antioxidants & Phthalates
# ---------------------------------------------------------------------------

class TestAromaticAntioxidantsAndPhthalates(unittest.TestCase):
    def test_aromatic_ions(self) -> None:
        cases = [
            (SMI_BHT_CHO, {"C": 7, "H": 7}, "Tropylium⁺", MECH_CYCLIZATION, 0),
            (SMI_BHT_CHO, {"C": 8, "H": 9}, "Methyltropylium⁺", MECH_CYCLIZATION, 0),
            (SMI_BHT_CHO, {"C": 11, "H": 15}, "tert-Butyltropylium⁺", MECH_REARRANGEMENT, 0),
            (SMI_IRGAFOS168, {"C": 11, "H": 15}, "tert-Butyltropylium⁺", MECH_REARRANGEMENT, 0),
            (SMI_OX_IRGAFOS168, {"C": 11, "H": 15}, "tert-Butyltropylium⁺", MECH_REARRANGEMENT, 0),
            (SMI_BHT_CHO, {"C": 7, "H": 7, "O": 1}, "Hydroxybenzyl / tropylium⁺", MECH_REARRANGEMENT, 0),
            (SMI_DBP, {"C": 6, "H": 5, "O": 1}, "Phenoxenium⁺", MECH_REARRANGEMENT, 0),
            (SMI_DBP, {"C": 6, "H": 7, "O": 2}, "[C₆H₅O+H₂O]⁺", MECH_H2O_ADDUCT, 0),
            (SMI_DBP, {"C": 6, "H": 7}, "Benzenium⁺", MECH_CYCLIZATION, 0),
            (SMI_DBP, {"C": 5, "H": 5}, "Cyclopentadienyl⁺", MECH_CYCLIZATION, 0),
            (SMI_BHT_CHO, {"C": 9, "H": 7}, "Indenyl⁺", MECH_CYCLIZATION, 0),
            (SMI_BHT_CHO, {"C": 10, "H": 8}, "Naphthalene•⁺", MECH_CYCLIZATION, 1),
        ]
        for parent_smi, counts, label, mech, rad in cases:
            with self.subTest(label=label, parent=parent_smi[:24]):
                mol = Chem.MolFromSmiles(parent_smi)
                prod = propose_rearrangement_product(mol, parent_smi, "", "Pos", "", counts)
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=mech,
                    expected_label=label, expected_radicals=rad,
                )

    def test_aromatic_sub_motif_gating(self) -> None:
        dbp = Chem.MolFromSmiles(SMI_DBP)
        self.assertIsNone(propose_rearrangement_product(dbp, SMI_DBP, "", "Pos", "", {"C": 11, "H": 15}))
        self.assertIsNone(propose_rearrangement_product(dbp, SMI_DBP, "", "Pos", "", {"C": 8, "H": 9}))
        self.assertIsNone(propose_rearrangement_product(dbp, SMI_DBP, "", "Pos", "", {"C": 7, "H": 7, "O": 1}))

        tol = Chem.MolFromSmiles("Cc1ccccc1")
        self.assertIsNone(propose_rearrangement_product(tol, "Cc1ccccc1", "", "Pos", "", {"C": 6, "H": 5, "O": 1}))
        self.assertIsNone(propose_rearrangement_product(tol, "Cc1ccccc1", "", "Pos", "", {"C": 6, "H": 7, "O": 2}))
        self.assertIsNone(propose_rearrangement_product(tol, "Cc1ccccc1", "", "Pos", "", {"C": 9, "H": 7}))
        self.assertIsNone(propose_rearrangement_product(tol, "Cc1ccccc1", "", "Pos", "", {"C": 10, "H": 8}))

        deha = Chem.MolFromSmiles(SMI_DEHA)
        self.assertIsNone(propose_rearrangement_product(deha, SMI_DEHA, "", "Pos", "", {"C": 6, "H": 7, "O": 2}))


# ---------------------------------------------------------------------------
# Archetype 5: Triamide Clarifiers — Programmatic Smiles/Chapman O-Migration
# ---------------------------------------------------------------------------

class TestTriamideSmilesOMigration(unittest.TestCase):
    def test_irgaclear_xt386_all_five_smiles_ions(self) -> None:
        mol = Chem.MolFromSmiles(SMI_IRGACLEAR)
        cases = [
            {"C": 16, "H": 25, "N": 2, "O": 3},  # 293.19
            {"C": 11, "H": 17, "N": 2, "O": 2},  # 209.13
            {"C": 11, "H": 16, "N": 1, "O": 3},  # 210.11
            {"C": 6, "H": 8, "N": 1, "O": 2},    # 126.06
            {"C": 6, "H": 9, "N": 2, "O": 1},    # 125.07
        ]
        for counts in cases:
            with self.subTest(counts=counts):
                prod = propose_rearrangement_product(
                    mol, SMI_IRGACLEAR, "plastic_clarifier_trisamide", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_REARRANGEMENT,
                    expected_label="Smiles O-migration (−RCN)⁺", expected_radicals=0,
                )

    def test_despivaloyl_irgaclear_tp(self) -> None:
        mol = Chem.MolFromSmiles(SMI_DESPIV_IRGACLEAR)
        for counts in (
            {"C": 11, "H": 17, "N": 2, "O": 2},
            {"C": 6, "H": 8, "N": 1, "O": 2},
            {"C": 6, "H": 9, "N": 2, "O": 1},
        ):
            with self.subTest(counts=counts):
                prod = propose_rearrangement_product(
                    mol, SMI_DESPIV_IRGACLEAR, "plastic_clarifier_trisamide_tp", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_REARRANGEMENT,
                    expected_label="Smiles O-migration (−RCN)⁺", expected_radicals=0,
                )

    def test_generic_synthetic_triamide_programmatic(self) -> None:
        smi = "CC(=O)Nc1cc(NC(=O)C)cc(NC(=O)C)c1"
        mol = Chem.MolFromSmiles(smi)
        for counts in (
            {"C": 10, "H": 13, "N": 2, "O": 3},
            {"C": 8, "H": 10, "N": 1, "O": 3},
        ):
            with self.subTest(counts=counts):
                prod = propose_rearrangement_product(mol, smi, "", "Pos", "", counts)
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_REARRANGEMENT,
                    expected_label="Smiles O-migration (−RCN)⁺", expected_radicals=0,
                )


# ---------------------------------------------------------------------------
# Archetype 6: Polyethers, Alkanolamines, Citrate Esters, & Fatty/Amide/Glyceride
# ---------------------------------------------------------------------------

class TestPolyethersAminesFattyAndCitrate(unittest.TestCase):
    def test_peg_protonated_14_dioxene(self) -> None:
        counts = {"C": 4, "H": 7, "O": 2}
        for parent_smi in (SMI_PEG6, SMI_TRITON_X100):
            with self.subTest(parent=parent_smi[:20]):
                mol = Chem.MolFromSmiles(parent_smi)
                prod = propose_rearrangement_product(
                    mol, parent_smi, "polymer_PEG", "Pos", "C4H7O2", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_CYCLIZATION,
                    expected_label="Protonated 1,4-dioxene⁺", expected_radicals=0,
                )

    def test_triisopropanolamine_n_heterocycles(self) -> None:
        mol = Chem.MolFromSmiles(SMI_TIPA)
        cases = [
            ({"C": 4, "H": 6, "N": 1}, "Protonated pyrrole⁺"),
            ({"C": 5, "H": 6, "N": 1}, "Pyridinium⁺"),
            ({"C": 4, "H": 8, "N": 1}, "1-Pyrrolinium⁺"),
            ({"C": 6, "H": 7}, "Benzenium⁺"),
        ]
        for counts, label in cases:
            with self.subTest(label=label):
                prod = propose_rearrangement_product(
                    mol, SMI_TIPA, "plastic_alkanolamine", "Pos", "", counts
                )
                _assert_valid_product(
                    self, prod, counts, "Pos", expected_mech=MECH_CYCLIZATION,
                    expected_label=label, expected_radicals=0,
                )

    def test_fatty_amide_glyceride_pos_cyclization(self) -> None:
        ions = [
            ({"C": 5, "H": 5}, "Cyclopentadienyl⁺"),
            ({"C": 6, "H": 7}, "Benzenium⁺"),
            ({"C": 7, "H": 7}, "Tropylium⁺"),
        ]
        for parent_smi in (SMI_FA18_0, SMI_FA18_1, SMI_FA22_6, SMI_ERUCAMIDE, SMI_TG54_0):
            mol = Chem.MolFromSmiles(parent_smi)
            for counts, label in ions:
                with self.subTest(parent=parent_smi[:20], label=label):
                    prod = propose_rearrangement_product(mol, parent_smi, "", "Pos", "", counts)
                    _assert_valid_product(
                        self, prod, counts, "Pos", expected_mech=MECH_CYCLIZATION,
                        expected_label=label, expected_radicals=0,
                    )

    def test_fatty_acid_neg_cyclopentenone_and_radical(self) -> None:
        mol = Chem.MolFromSmiles(SMI_FA18_0)
        p1 = propose_rearrangement_product(
            mol, SMI_FA18_0, "fatty_acid_FA", "Neg", "C5H5O", {"C": 5, "H": 5, "O": 1}
        )
        _assert_valid_product(
            self, p1, {"C": 5, "H": 5, "O": 1}, "Neg",
            expected_mech=MECH_CYCLIZATION, expected_label="Cyclopentenone enolate⁻",
            expected_radicals=0,
        )
        p2 = propose_rearrangement_product(
            mol, SMI_FA18_0, "fatty_acid_FA", "Neg", "C5H4O", {"C": 5, "H": 4, "O": 1}
        )
        _assert_valid_product(
            self, p2, {"C": 5, "H": 4, "O": 1}, "Neg",
            expected_mech=MECH_RADICAL, expected_label="Cyclopentadienone•⁻",
            expected_radicals=1,
        )

    def test_atbc_sodiated_cyclic_anhydride(self) -> None:
        mol = Chem.MolFromSmiles(SMI_ATBC)
        counts = {"C": 12, "H": 16, "Na": 1, "O": 7}
        prod = propose_rearrangement_product(
            mol, SMI_ATBC, "plasticizer_citrate", "Pos", "C12H16NaO7", counts
        )
        p = _assert_valid_product(
            self, prod, counts, "Pos", expected_mech=MECH_CYCLIZATION,
            expected_label="Cyclic anhydride [M′+Na]⁺", expected_radicals=0,
        )
        self.assertIn("[Na+]", p.smiles)


# ---------------------------------------------------------------------------
# Negative Motif-Gating, Edge Cases, Validation Invariants & Speed
# ---------------------------------------------------------------------------

class TestNegativeMotifGatingAndInvariants(unittest.TestCase):
    def test_peg_never_gets_foreign_archetypes(self) -> None:
        peg = Chem.MolFromSmiles(SMI_PEG6)
        foreign_cases = [
            ({"C": 9, "H": 27, "O": 5, "Si": 5}, "Pos", 0, False),
            ({"C": 9, "H": 27, "O": 5, "Si": 5}, "Pos", 0, True),
            ({"C": 3, "H": 9, "Si": 1}, "Pos", 0, True),
            ({"C": 12, "H": 8}, "Pos", 0, False),
            ({"C": 12, "H": 8, "O": 2, "P": 1}, "Pos", 0, False),
            ({"C": 6, "H": 5, "N": 2}, "Pos", MECH_N2_ADDUCT, False),
            ({"C": 7, "H": 7}, "Pos", 0, False),
            ({"C": 6, "H": 7}, "Pos", 0, False),
            ({"C": 5, "H": 5}, "Pos", 0, False),
            ({"C": 6, "H": 5, "O": 1}, "Pos", 0, False),
            ({"C": 4, "H": 6, "N": 1}, "Pos", 0, False),
            ({"C": 5, "H": 6, "N": 1}, "Pos", 0, False),
            ({"C": 12, "H": 16, "Na": 1, "O": 7}, "Pos", 0, False),
            ({"C": 5, "H": 5, "O": 1}, "Neg", 0, False),
            ({"C": 5, "H": 4, "O": 1}, "Neg", 0, False),
            ({"C": 16, "H": 25, "N": 2, "O": 3}, "Pos", 0, False),
        ]
        for counts, pol, mhint, smode in foreign_cases:
            with self.subTest(counts=counts, pol=pol, mhint=mhint, smode=smode):
                self.assertIsNone(
                    propose_rearrangement_product(
                        peg, SMI_PEG6, "polymer_PEG", pol, "", counts,
                        mech_hint=mhint, siloxane_mode=smode,
                    )
                )

    def test_cross_class_isolation(self) -> None:
        d16 = Chem.MolFromSmiles(SMI_PDMS_D16)
        for counts in ({"C": 12, "H": 8}, {"C": 7, "H": 7}, {"C": 4, "H": 7, "O": 2}):
            self.assertIsNone(propose_rearrangement_product(d16, SMI_PDMS_D16, "", "Pos", "", counts))

        tba = Chem.MolFromSmiles(SMI_TRIBUTYLAMINE)
        for counts in ({"C": 4, "H": 6, "N": 1}, {"C": 5, "H": 6, "N": 1}, {"C": 4, "H": 8, "N": 1}):
            self.assertIsNone(propose_rearrangement_product(tba, SMI_TRIBUTYLAMINE, "", "Pos", "", counts))

        eruc = Chem.MolFromSmiles(SMI_ERUCAMIDE)
        self.assertIsNone(propose_rearrangement_product(eruc, SMI_ERUCAMIDE, "", "Neg", "", {"C": 5, "H": 5, "O": 1}))
        self.assertIsNone(propose_rearrangement_product(eruc, SMI_ERUCAMIDE, "", "Neg", "", {"C": 5, "H": 4, "O": 1}))

        for smi in (SMI_TG54_0, SMI_DBP):
            m = Chem.MolFromSmiles(smi)
            self.assertIsNone(
                propose_rearrangement_product(
                    m, smi, "", "Pos", "", {"C": 12, "H": 16, "Na": 1, "O": 7}
                )
            )

    def test_edge_cases_and_defensive_inputs(self) -> None:
        tpp = Chem.MolFromSmiles(SMI_TPP)
        p = propose_rearrangement_product(tpp, "", "", "Pos", "C12H8", {"C": 12, "H": 8})
        _assert_valid_product(self, p, {"C": 12, "H": 8}, "Pos", expected_label="Biphenylene•⁺")

        p2 = propose_rearrangement_product(
            tpp, "NOT_VALID_SMILES(((", "", "Pos", "C12H8", {"C": 12, "H": 8}
        )
        _assert_valid_product(self, p2, {"C": 12, "H": 8}, "Pos", expected_label="Biphenylene•⁺")

        p3 = propose_rearrangement_product(
            tpp, SMI_TPP, "", "Pos", "C12H9", {"C": 12, "H": 9, "O": 0, "P": 0}
        )
        _assert_valid_product(self, p3, {"C": 12, "H": 9}, "Pos", expected_label="Biphenylyl⁺")

        self.assertIsNone(propose_rearrangement_product(None, "", "", "Pos", "C12H8", {"C": 12, "H": 8}))
        self.assertIsNone(propose_rearrangement_product(tpp, SMI_TPP, "", "Pos", "", {}))
        self.assertIsNone(propose_rearrangement_product(tpp, SMI_TPP, "", "Pos", "", {"C": 12, "H": -1}))
        self.assertIsNone(
            propose_rearrangement_product(tpp, SMI_TPP, "", "Pos", "C12H8", {"C": 12, "H": 8}, charge=2)
        )
        self.assertIsNone(
            propose_rearrangement_product(tpp, SMI_TPP, "", "Unknown", "C12H8", {"C": 12, "H": 8})
        )

    def test_validate_product_rejects_bad_candidates(self) -> None:
        self.assertIsNone(
            _validate_product(
                "O=C1C=CC(=[CH2+])C=C1", "bad", MECH_REARRANGEMENT,
                (("C", 7), ("H", 7), ("O", 1)), "Pos", 1,
            )
        )
        self.assertIsNone(
            _validate_product(
                "[cH+]1cccccc1", "bad", MECH_CYCLIZATION,
                (("C", 7), ("H", 7)), "Neg", 1,
            )
        )
        self.assertIsNone(
            _validate_product(
                "C1(((invalid", "bad", MECH_CYCLIZATION,
                (("C", 7), ("H", 7)), "Pos", 1,
            )
        )
        self.assertIsNone(
            _validate_product(
                "[Na+]", "bad", MECH_CYCLIZATION,
                (("Na", 1),), "Pos", 1,
            )
        )

    def test_memoized_throughput_under_200ms_for_11500_calls(self) -> None:
        workload = [
            (Chem.MolFromSmiles(SMI_PDMS_D16), SMI_PDMS_D16, "Pos", {"C": 9, "H": 27, "O": 5, "Si": 5}, 0, True),
            (Chem.MolFromSmiles(SMI_TPP), SMI_TPP, "Pos", {"C": 12, "H": 8}, 0, False),
            (Chem.MolFromSmiles(SMI_TPP), SMI_TPP, "Pos", {"C": 6, "H": 5, "N": 2}, MECH_N2_ADDUCT, False),
            (Chem.MolFromSmiles(SMI_IRGACLEAR), SMI_IRGACLEAR, "Pos", {"C": 16, "H": 25, "N": 2, "O": 3}, 0, False),
            (Chem.MolFromSmiles(SMI_BHT_CHO), SMI_BHT_CHO, "Pos", {"C": 7, "H": 7}, 0, False),
            (Chem.MolFromSmiles(SMI_PEG6), SMI_PEG6, "Pos", {"C": 4, "H": 7, "O": 2}, 0, False),
            (Chem.MolFromSmiles(SMI_FA18_0), SMI_FA18_0, "Neg", {"C": 5, "H": 5, "O": 1}, 0, False),
            (Chem.MolFromSmiles(SMI_ATBC), SMI_ATBC, "Pos", {"C": 12, "H": 16, "Na": 1, "O": 7}, 0, False),
            (Chem.MolFromSmiles(SMI_PEG6), SMI_PEG6, "Pos", {"C": 8, "H": 17, "O": 4}, 0, False),
            (Chem.MolFromSmiles(SMI_TIPA), SMI_TIPA, "Pos", {"C": 5, "H": 6, "N": 1}, 0, False),
        ]
        for mol, smi, pol, cnt, mh, sm in workload:
            propose_rearrangement_product(mol, smi, "", pol, "", cnt, mech_hint=mh, siloxane_mode=sm)
        t0 = time.perf_counter()
        for i in range(11500):
            mol, smi, pol, cnt, mh, sm = workload[i % len(workload)]
            propose_rearrangement_product(mol, smi, "", pol, "", cnt, mech_hint=mh, siloxane_mode=sm)
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        self.assertLess(elapsed_ms, 200.0, f"11,500 memoized calls took {elapsed_ms:.1f} ms (>= 200 ms)")


if __name__ == "__main__":
    unittest.main()
