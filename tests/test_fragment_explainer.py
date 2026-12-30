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
"""Unit tests for the 3-Layer MS/MS fragment explanation engine (fragment_explainer.py)."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline" / "build_db"))

from fragment_explainer import (  # noqa: E402
    FRAG_MECH,
    MECH_CYCLIZATION,
    MECH_H2O_ADDUCT,
    MECH_INST_BG,
    MECH_ISOTOPE,
    MECH_N2_ADDUCT,
    MECH_NONE,
    MECH_PRECURSOR,
    MECH_RADICAL,
    MECH_REARRANGEMENT,
    MECH_SECONDARY_NL,
    MECH_UNSAT_SERIES,
    SPEC_FLAG_LOW_PURITY_OR_CHIMERIC,
    SPEC_FLAG_PRECURSOR_ONLY,
    SPEC_FLAG_QTOF_RINGING_FILTERED,
    FragmentExplainer,
    FragmentItem,
    PeakAnnotation,
    SpectrumExplanation,
    SpectrumResult,
    StructureIndex,
    ion_mz,
    mass_tol,
)


class TestContractAndBasics(unittest.TestCase):
    def setUp(self) -> None:
        self.exp = FragmentExplainer()

    def test_mech_constants_and_aliases(self) -> None:
        expected = {
            "none": 0,
            "precursor": 1,
            "secondary_nl": 2,
            "cyclization": 3,
            "rearrangement": 4,
            "unsat_series": 5,
            "h2o_adduct": 6,
            "n2_adduct": 7,
            "isotope": 8,
            "radical": 9,
            "inst_bg": 10,
        }
        self.assertEqual(FRAG_MECH, expected)
        self.assertIs(FragmentItem, PeakAnnotation)
        self.assertIs(SpectrumExplanation, SpectrumResult)

    def test_orbitrap_and_qtof_tolerances(self) -> None:
        # Orbitrap structural: min(4 mDa, max(1 mDa, 10 ppm))
        self.assertAlmostEqual(mass_tol(100.0, "Thermo_Exploris240"), 0.0010, places=6)
        self.assertAlmostEqual(mass_tol(200.0, "Thermo_Exploris240"), 0.0020, places=6)
        self.assertAlmostEqual(mass_tol(500.0, "Thermo_Exploris240"), 0.0040, places=6)
        # Orbitrap formula-fallback: min(4 mDa, max(1 mDa, 8.5 ppm))
        self.assertAlmostEqual(mass_tol(200.0, "Thermo_QExactive_HF", is_fallback=True), 0.0017, places=6)
        # Agilent Q-TOF
        self.assertAlmostEqual(mass_tol(200.0, "Agilent_6546_QTOF"), 0.0035, places=6)

    def test_refuses_isotope_precursor_and_unknown_adduct(self) -> None:
        peaks = [(100.0, 1000.0)]
        self.assertIsNone(
            self.exp.explain_spectrum(
                peaks, "Pos", "[M+H]+", 1, "C16H22O4", "CCCCOC(=O)c1ccccc1C(=O)OCCCC", isotope_tag="M+1"
            )
        )
        self.assertIsNone(
            self.exp.explain_spectrum(
                peaks, "Pos", "[M+?]+", 1, "C16H22O4", "CCCCOC(=O)c1ccccc1C(=O)OCCCC"
            )
        )


class TestLayer1Chemistry(unittest.TestCase):
    def setUp(self) -> None:
        self.exp = FragmentExplainer()

    def test_terminal_double_bond_ban_and_erucamide_acylium(self) -> None:
        smi = r"CCCCCCCC/C=C\CCCCCCCCCCCC(N)=O"
        peaks = [
            (72.0808, 100.0),   # C4H10N+ bogus C=O -> CH2 cut MUST NOT be structure
            (97.0648, 200.0),   # C6H9O+ d=2 heteroatom-anchored dh=-3 acylium MUST be structure
            (100.0757, 150.0),  # C5H10NO+ valid d=1 amide fragment
            (320.3312, 300.0),  # C22H42N+ [M+H-H2O]+ amide imidol dehydration
            (338.3417, 500.0),  # C22H44NO+ [M+H]+
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+H]+", 1, "C22H43NO", smi, instrument="Thermo_QExactive_HF"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        # 72.0808 MUST NOT be a structural C=O -> CH2 cut
        self.assertNotEqual(by_pk[0].kind, "structure")
        # 97.0648 MUST be recovered structurally via Pos d=2 het-anchored dh=-3
        self.assertEqual(by_pk[1].kind, "structure")
        self.assertEqual(by_pk[1].formula, "C6H9O")
        # 320.3312 [M+H-H2O]+ recovered via imidol dehydration
        self.assertEqual(by_pk[3].kind, "structure")
        self.assertEqual(by_pk[3].formula, "C22H42N")
        self.assertEqual(len(by_pk[3].atoms), res.total_atoms - 1)
        # Single-leaf N-1 dehydration (320.33) MUST NOT inflate atoms_covered to 23/24
        self.assertLess(res.atoms_covered, res.total_atoms - 1)

    def test_irgaclear_imidol_dehydration_and_smiles_products(self) -> None:
        smi = "CC(C)(C)C(=O)Nc1cc(NC(=O)C(C)(C)C)cc(NC(=O)C(C)(C)C)c1"
        peaks = [
            (57.0699, 1000.0),  # t-Bu+
            (209.1285, 450.0),  # C11H17N2O2+ Smiles O-migration -> Layer 3 product
            (218.1288, 220.0),  # C12H16N3O+ d=3 imidol + pivaloyl + tBu
            (274.1914, 50.0),   # C16H24N3O+ d=2 imidol + pivaloyl
            (292.2020, 400.0),  # C16H26N3O2+ d=1 -C5H8O
            (293.1860, 270.0),  # C16H25N2O3+ Smiles O-migration -> Layer 3 product
            (302.1863, 700.0),  # C17H24N3O2+ d=2 imidol + tBu (same-arm tie-break)
            (358.2489, 80.0),   # C21H32N3O2+ d=1 imidol -H2O
            (376.2595, 840.0),  # C21H34N3O3+ [M+H]+
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+NH4]+", 1, "C21H33N3O3", smi, instrument="Thermo_QExactive_HF"
        )
        assert res is not None
        self.assertEqual(res.prec_mono_formula, "C21H34N3O3")
        by_pk = {it.peak: it for it in res.items}
        for idx in (0, 2, 3, 4, 6, 7, 8):
            self.assertEqual(by_pk[idx].kind, "structure", f"peak {idx} should be structure")
            self.assertEqual(by_pk[idx].adduct_loss, "NH3")
        # 376.26 [M+H]+ has monomer-relative NL="" and adduct_loss="NH3"
        self.assertEqual(by_pk[8].nl_formula, "")
        self.assertEqual(by_pk[8].mech, MECH_PRECURSOR)
        # 358.25 has monomer-relative NL="H2O" and adduct_loss="NH3"
        self.assertEqual(by_pk[7].nl_formula, "H2O")
        # 209.13 & 293.19 stay non-structural rearrangement and receive Layer-3 Smiles products
        self.assertEqual(by_pk[1].kind, "product")
        self.assertEqual(by_pk[5].kind, "product")
        self.assertEqual(by_pk[5].mech, MECH_REARRANGEMENT)
        self.assertIn("Smiles", by_pk[5].product_label)

    def test_repeated_tbu_leaf_pruning_irganox_and_irgafos(self) -> None:
        irganox = (
            "CC(C)(C)c1cc(CCC(=O)OCC(COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)"
            "(COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)cc(C(C)(C)C)c1O"
        )
        peaks_irg = [
            (563.2276, 1000.0),  # C32H35O9+ d_core=1 + 6 t-Bu
            (729.2906, 760.0),   # C41H45O12+ d_core=0 + all 8 t-Bu -> UNIQUE alt=0
            (785.3532, 430.0),   # C45H53O12+ d_core=0 + 7 t-Bu -> 8 symmetric sites (alt=7, symmetry_only)
            (1194.8179, 90.0),   # [M+NH4]+
        ]
        res = self.exp.explain_spectrum(
            peaks_irg, "Pos", "[M+NH4]+", 1, "C73H108O12", irganox, instrument="Thermo_QExactive_HF"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertEqual(by_pk[0].kind, "structure")
        self.assertEqual(by_pk[0].formula, "C32H35O9")
        self.assertEqual(by_pk[1].kind, "structure")
        self.assertEqual(by_pk[1].alternatives, 0)
        self.assertEqual(by_pk[2].kind, "structure")
        self.assertEqual(by_pk[2].alternatives, 7)
        self.assertTrue(by_pk[2].symmetry_only)

        # Irgafos 168: t-Bu pruning recovers 291/347/235 while barring C-CH3 cuts on 147/91
        irgafos = "CC(C)(C)c1ccc(OP(Oc2ccc(C(C)(C)C)cc2C(C)(C)C)Oc2ccc(C(C)(C)C)cc2C(C)(C)C)c(C(C)(C)C)c1"
        peaks_if = [
            (91.0542, 100.0),   # C7H7+ Tropylium -> product, NOT structure
            (147.1168, 980.0),  # C11H15+ tBu-tropylium -> product, NOT structure
            (235.0519, 630.0),  # C12H12O3P+ d_core=1 + 4 t-Bu -> structure
            (291.1145, 940.0),  # C16H20O3P+ d_core=1 + 3 t-Bu -> structure
            (347.1771, 830.0),  # C20H28O3P+ d_core=1 + 2 t-Bu -> structure
        ]
        res_if = self.exp.explain_spectrum(
            peaks_if, "Pos", "[M+H]+", 1, "C42H63O3P", irgafos, instrument="Thermo_QExactive_HF"
        )
        assert res_if is not None
        by_if = {it.peak: it for it in res_if.items}
        self.assertEqual(by_if[0].kind, "product")
        self.assertEqual(by_if[1].kind, "product")
        self.assertIn("Tropylium", by_if[0].product_label)
        self.assertIn("tropylium", by_if[1].product_label.lower())
        for idx in (2, 3, 4):
            self.assertEqual(by_if[idx].kind, "structure")

    def test_neg_beta_elimination_and_thermo_chromate_bg(self) -> None:
        smi = "CCCCCCCCCCCCCCCCCC(=O)O"
        peaks = [
            (71.0139, 180.0),   # C3H3O2- d=1 dh=-3 acrylate
            (80.0268, 215.0),   # C5H4O•- radical -> Layer-3 product
            (99.9258, 140.0),   # CrO3•- Thermo Neg steel BG -> artifact, NOT counted in explained
            (100.9336, 110.0),  # HCrO3- Thermo Neg steel BG -> artifact, NOT counted in explained
            (265.2537, 485.0),  # C18H33O- d=1 dh=-3 -H2O (N-1 atoms, excluded from atoms_covered)
            (283.2643, 1000.0), # C18H35O2- [M-H]-
        ]
        res = self.exp.explain_spectrum(
            peaks, "Neg", "[M-H]-", 1, "C18H36O2", smi, instrument="Thermo_Exploris240"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertEqual(by_pk[0].kind, "structure")
        self.assertEqual(by_pk[0].formula, "C3H3O2")
        self.assertEqual(by_pk[1].kind, "product")
        self.assertEqual(by_pk[1].mech, MECH_RADICAL)
        self.assertEqual(by_pk[2].kind, "artifact")
        self.assertEqual(by_pk[2].mech, MECH_INST_BG)
        self.assertEqual(by_pk[3].kind, "artifact")
        self.assertEqual(by_pk[3].mech, MECH_INST_BG)
        self.assertEqual(by_pk[4].kind, "structure")
        self.assertEqual(by_pk[5].kind, "structure")
        # Explained peaks MUST exclude the 2 CrO3/HCrO3 artifacts (4 analyte peaks of 6 total)
        self.assertEqual(res.explained_peaks, 4)
        self.assertEqual(res.atoms_covered, 5)  # strictly C3H3O2 (5 heavy atoms), excluding N-1 -H2O

    def test_alkali_beta_elimination_and_hna_c2_guards(self) -> None:
        # ATBC [M+Na]+ on Bruker Q-TOF
        atbc = "CCCCOC(=O)CC(CC(=O)OCCCC)(OC(C)=O)C(=O)OCCCC"
        peaks = [
            (281.1375, 294.0),  # C13H22NaO5+ (+5.4 ppm, d=2 dh=-2); MUST beat bogus Na-free C15H21O5 (NL_RDBE<0)
            (309.1315, 145.0),  # C14H22NaO6+ d=2 dh=-2
            (327.1443, 103.0),  # C14H24NaO7+ d=2 dh=0; MUST beat bogus Na-free C16H23O7 (NL_RDBE<0)
            (365.1940, 1000.0), # C18H30NaO6+ d=1 dh=-2
            (365.2278, 69.0),   # Bruker +33.8 mDa ringing side-lobe -> MUST be suppressed
            (366.1967, 168.0),  # 13C M+1 of 365.1940 -> isotope
            (425.2152, 665.0),  # [M+Na]+
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+Na]+", 1, "C20H34O8", atbc, instrument="Bruker_maXisII"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertEqual(by_pk[0].kind, "structure")
        self.assertEqual(by_pk[0].formula, "C13H22NaO5")
        self.assertEqual(by_pk[1].kind, "structure")
        self.assertEqual(by_pk[1].formula, "C14H22NaO6")
        self.assertEqual(by_pk[2].kind, "structure")
        self.assertEqual(by_pk[2].formula, "C14H24NaO7")
        self.assertEqual(by_pk[3].kind, "structure")
        self.assertEqual(by_pk[3].formula, "C18H30NaO6")
        self.assertNotIn(4, by_pk)  # ringing suppressed
        self.assertEqual(by_pk[5].kind, "isotope")
        self.assertEqual(by_pk[5].parent_peak, 3)
        self.assertTrue(bool(res.spec_flags & SPEC_FLAG_QTOF_RINGING_FILTERED))

        # PEG 6 [M+Na]+ C2 <-> HNa (+2.406 mDa) trap abstention (even on Bruker tolerance)
        peg6 = "OCCOCCOCCOCCOCCOCCO"
        peaks_peg = [
            (109.0284, 1000.0),  # +2.40 mDa above C4H6NaO2+ (exact C6H5O2+) -> MUST abstain!
            (83.0491, 528.0),    # C5H7O+ exceeds PEG6 max_C(1)=4 -> MUST be rejected!
            (67.0543, 166.0),    # C5H7+ exceeds PEG6 max_C(0)=2 -> MUST be rejected!
        ]
        res_orb = self.exp.explain_spectrum(
            peaks_peg, "Pos", "[M+Na]+", 1, "C12H26O7", peg6, instrument="Thermo_Exploris240"
        )
        assert res_orb is not None
        self.assertEqual(res_orb.explained_peaks, 0)
        # Also verify HNa -> C2 swap abstention fires on non-Orbitrap tolerance
        res_br = self.exp.explain_spectrum(
            [(109.0284, 1000.0)], "Pos", "[M+Na]+", 1, "C12H26O7", peg6, instrument="Bruker_maXisII"
        )
        assert res_br is not None
        self.assertEqual(res_br.explained_peaks, 0)

    def test_triisopropanolamine_multi_oh_and_max_rdbe2(self) -> None:
        smi = "CC(O)CN(CC(C)O)CC(C)O"
        peaks = [
            (58.0651, 220.0),   # C3H8N+ d=3
            (59.0492, 1000.0),  # C3H7O+ d=1
            (72.0808, 30.0),    # C4H10N+ d=3 (6 symmetric masks = 1 topology -> passes <=4 cap!)
            (79.0542, 128.0),   # C6H7+ r2=7 (rescued by max_rdbe2 >= 10) -> Layer-3 Benzenium
            (80.0495, 72.0),    # C5H6N+ r2=7 -> Layer-3 Pyridinium
            (98.0964, 360.0),   # C6H12N+ d=3 k_OH=2 dh=-3 -> structure!
            (138.1277, 40.0),   # C9H16N+ d=3 k_OH=3 dh=-5 -> structure!
            (156.1383, 50.0),   # C9H18NO+ d=2 k_OH=2 dh=-3 -> structure!
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+H]+", 1, "C9H21NO3", smi, instrument="Thermo_Exploris240"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        for idx in (0, 1, 2, 5, 6, 7):
            self.assertEqual(by_pk[idx].kind, "structure", f"peak {idx} should be structure")
        self.assertEqual(by_pk[3].kind, "product")
        self.assertEqual(by_pk[4].kind, "product")

    def test_galaxolidone_d2_plus_d2_and_closed_shell_nl_guard(self) -> None:
        smi = "CC1COC(=O)c2cc3c(cc21)C(C)(C)C(C)C3(C)C"
        peaks = [
            (107.0491, 97.0),   # C7H7O+ d2+d2=d4
            (135.0804, 127.0),  # C9H11O+ d2+d2=d4
            (147.0804, 65.0),   # C10H11O+ d2+d2=d4
            (149.0597, 103.0),  # C9H9O2+ d2+d2=d4
            (175.1117, 115.0),  # C12H15O+ d2+d2=d4
            (189.1274, 47.0),   # C13H17O+ d2+d2=d4
            (231.1743, 45.0),   # C16H23O+ (-C2H2O ketene): blocked from d4 by closed-shell NL check!
            (255.1743, 1000.0), # C18H23O+ (-H2O): MUST NOT match via ring-O excision!
            (273.1849, 976.0),  # [M+H]+
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+H]+", 1, "C18H24O2", smi, instrument="Thermo_QExactive_HF"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        for idx in (0, 1, 2, 3, 4, 5, 8):
            self.assertEqual(by_pk[idx].kind, "structure", f"peak {idx} should be structure")
        self.assertNotEqual(by_pk[6].kind, "structure")
        self.assertEqual(by_pk[6].mech, MECH_SECONDARY_NL)
        self.assertEqual(by_pk[6].parent_peak, 8)
        self.assertNotEqual(by_pk[7].kind, "structure")
        self.assertEqual(by_pk[7].mech, MECH_SECONDARY_NL)
        self.assertEqual(by_pk[7].parent_peak, 8)
        self.assertEqual(res.atoms_covered, 20)

    def test_bht_cho_d3_d4_and_ar_oh_dh_plus1_ban_and_n2_adduct(self) -> None:
        smi = "CC(C)(C)c1cc(C=O)cc(C(C)(C)C)c1O"
        peaks = [
            (77.0386, 314.0),   # C6H5+ d=4 valid (dh=-1)
            (79.0542, 217.0),   # C6H7+ dh=+1 Ar-OH naked-O trap -> MUST NOT be structure
            (91.0542, 432.0),   # C7H7+ C=O trap -> Layer-3 Tropylium product
            (95.0491, 1000.0),  # C6H7O+ d=3 [PhOH+H]+ -> MUST be structure (has_oh=True protects from H2O veto!)
            (105.0447, 628.0),  # C6H5N2+ HCD +N2 -> Layer-3 Benzenediazonium product
            (107.0491, 872.0),  # C7H7O+ dh=+1 Ar-OH naked-O trap -> Layer-3 Hydroxybenzyl product
            (155.0604, 25.0),   # C10H7N2+ HCD +N2 -> Layer-3 Naphthalenediazonium product
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+H]+", 1, "C15H22O2", smi, instrument="Thermo_Exploris240"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertEqual(by_pk[0].kind, "structure")
        self.assertEqual(by_pk[3].kind, "structure")
        self.assertNotEqual(by_pk[1].kind, "structure")
        self.assertEqual(by_pk[2].kind, "product")
        self.assertEqual(by_pk[5].kind, "product")
        self.assertEqual(by_pk[4].kind, "product")
        self.assertEqual(by_pk[4].mech, MECH_N2_ADDUCT)
        self.assertEqual(by_pk[4].parent_peak, 0)
        self.assertEqual(by_pk[6].kind, "product")
        self.assertEqual(by_pk[6].mech, MECH_N2_ADDUCT)


class TestSiloxanesLayer2AndHygiene(unittest.TestCase):
    def setUp(self) -> None:
        self.exp = FragmentExplainer()

    def test_cyclic_pdms_d16_hydration_veto_and_o_si_plus3_and_layer3(self) -> None:
        d16 = "C[Si]1(C)O" + "O".join(["[Si](C)(C)"] * 15) + "O1"
        d16 = "C[Si]1(C)" + "O[Si](C)(C)" * 15 + "O1"
        peaks = [
            (73.0468, 82.0),    # C3H9Si+ Me-shift -> product
            (149.0445, 202.0),  # C4H13O2Si2+ d=2 structure
            (167.0551, 131.0),  # C4H15O3Si2+ = 149 + H2O -> Orbitrap hydration veto!
            (207.0324, 50.0),   # C5H15O3Si3+ cyclic [D3-CH3]+ -> product
            (225.0429, 272.0),  # C5H17O4Si3+ = 207 + H2O -> Orbitrap hydration veto -> product!
            (281.0511, 263.0),  # C7H21O4Si4+ cyclic [D4-CH3]+ -> product
            (299.0617, 670.0),  # C7H23O5Si4+ = 281 + H2O -> Orbitrap hydration veto -> product!
            (344.9764, 42.0),   # C5H17O8Si5+ O=Si+3 cage -> recovered!
            (355.0699, 1000.0), # C9H27O5Si5+ cyclic [D5-CH3]+ -> product (mech=CYCLIZATION, NOT secondary_nl!)
            (373.0805, 50.0),   # C9H29O6Si5+ = 355 + H2O -> Orbitrap hydration veto -> H2O_ADDUCT!
            (418.9952, 36.0),   # C7H23O9Si6+ O=Si+3 cage -> recovered!
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+NH4]+", 1, "C32H96O16Si16", d16,
            instrument="Thermo_Exploris240", chemical_class="Cyclic siloxane"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertEqual(by_pk[1].kind, "structure")
        # 167, 225, 299, 373 MUST be demoted from structure and tagged H2O_ADDUCT
        for idx, p_idx in ((2, 1), (4, 3), (6, 5), (9, 8)):
            self.assertNotEqual(by_pk[idx].kind, "structure")
            self.assertEqual(by_pk[idx].mech, MECH_H2O_ADDUCT)
            self.assertEqual(by_pk[idx].parent_peak, p_idx)
        # 345 & 419 (O = Si + 3) MUST be recovered
        self.assertEqual(by_pk[7].formula, "C5H17O8Si5")
        self.assertEqual(by_pk[10].formula, "C7H23O9Si6")
        # 355.07 MUST get Layer-3 cyclic [D5-CH3]+ with mech=CYCLIZATION and parent_peak=-1 (no cycle with 373.08!)
        self.assertEqual(by_pk[8].kind, "product")
        self.assertEqual(by_pk[8].mech, MECH_CYCLIZATION)
        self.assertEqual(by_pk[8].parent_peak, -1)
        self.assertIn("D5", by_pk[8].product_label)

    def test_linear_pdms_l11_bruker_pdms_tol_cage_hydride_and_m2_isotope(self) -> None:
        l11 = "C[Si](C)(O)" + "O[Si](C)(C)" * 10 + "O"
        peaks = [
            (281.0558, 204.0),  # Bruker +4.66 mDa (+16.6 ppm) canonical PDMS [D4-CH3]+ -> recovered!
            (326.9684, 52.0),   # C5H15O7Si5+ r2=+7, nl_r2=-8 cage -> recovered!
            (355.0699, 1000.0), # [D5-CH3]+
            (355.1060, 40.0),   # Bruker +36.1 mDa ringing FP -> suppressed!
            (356.0740, 228.0),  # 29Si/13C M+1 -> isotope
            (850.2520, 671.0),  # [L11+NH4]+
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+NH4]+", 1, "C22H68O12Si11", l11,
            instrument="Bruker_maXisII", chemical_class="Linear siloxane"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertEqual(by_pk[0].formula, "C7H21O4Si4")
        self.assertEqual(by_pk[1].formula, "C5H15O7Si5")
        self.assertNotIn(3, by_pk)  # ringing suppressed
        self.assertEqual(by_pk[4].kind, "isotope")
        self.assertEqual(by_pk[4].parent_peak, 2)
        self.assertTrue(bool(res.spec_flags & SPEC_FLAG_QTOF_RINGING_FILTERED))

        # L11 [M+ACN+NH4]+ precursor-only + Si-rich M+2 isotope at +1.988 Da + hydride FP blocked
        peaks_acn = [
            (417.0750, 20.0),   # Hydride noise FP blocked by h <= 3*c + 3
            (891.2796, 1000.0), # [L11+ACN+NH4]+
            (892.2773, 465.0),  # M+1
            (893.2676, 133.0),  # M+2 (+1.988 Da, Si-rich Q-TOF)
        ]
        res_acn = self.exp.explain_spectrum(
            peaks_acn, "Pos", "[M+ACN+NH4]+", 1, "C22H68O12Si11", l11,
            instrument="Bruker_maXisII", chemical_class="Linear siloxane", precursor_purity=0.835
        )
        assert res_acn is not None
        by_acn = {it.peak: it for it in res_acn.items}
        self.assertEqual(res_acn.explained_peaks, 1)
        self.assertEqual(by_acn[2].kind, "isotope")
        self.assertTrue(by_acn[2].iso_prec)
        self.assertEqual(by_acn[3].kind, "isotope")
        self.assertTrue(by_acn[3].iso_prec)
        self.assertTrue(bool(res_acn.spec_flags & SPEC_FLAG_PRECURSOR_ONLY))
        self.assertTrue(bool(res_acn.spec_flags & SPEC_FLAG_LOW_PURITY_OR_CHIMERIC))

    def test_tpp_n2_adducts_and_aryl_coupling_products(self) -> None:
        tpp = "O=P(Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1"
        peaks = [
            (77.0386, 359.0),   # C6H5+ structure
            (95.0491, 630.0),   # C6H7O+ structure (NOT false H2O veto!)
            (105.0447, 629.0),  # [C6H5+N2]+ HCD +N2 (NOT -16 ppm C4H10OP+!)
            (152.0620, 1000.0), # C12H8+• Biphenylene -> product
            (168.0569, 303.0),  # C12H8O+• Dibenzofuran -> product
            (215.0256, 65.0),   # C12H8O2P+ = 233 - H2O -> secondary_nl + Phenoxaphosphine oxide product
            (233.0361, 159.0),  # C12H10O3P+ structure
            (251.0467, 85.0),   # C12H12O4P+ structure (NOT false H2O veto!)
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+H]+", 1, "C18H15O4P", tpp, instrument="Thermo_Exploris240"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        for idx in (0, 1, 6, 7):
            self.assertEqual(by_pk[idx].kind, "structure")
        self.assertEqual(by_pk[2].formula, "C6H5N2")
        self.assertEqual(by_pk[2].mech, MECH_N2_ADDUCT)
        self.assertEqual(by_pk[2].parent_peak, 0)
        self.assertEqual(by_pk[2].kind, "product")
        self.assertEqual(by_pk[3].kind, "product")
        self.assertEqual(by_pk[4].kind, "product")
        self.assertEqual(by_pk[5].kind, "product")
        self.assertEqual(by_pk[5].mech, MECH_SECONDARY_NL)
        self.assertEqual(by_pk[5].parent_peak, 6)

    def test_peg6_nh4_anomalous_c13_veto_and_dioxene_product(self) -> None:
        peg6 = "OCCOCCOCCOCCOCCOCCO"
        peaks = [
            (69.0337, 41.0),    # C4H5O+ chimeric -> vetoed by anomalous 13C partner at 70.0370 (33%!)
            (70.0370, 13.6),    # anomalous 13C partner
            (83.0494, 27.0),    # C5H7O+ -> killed by max_C(1)=4 AND 84.0527
            (84.0527, 5.6),     # < 1% rel peak still checked by full-spectrum 13C veto
            (87.0443, 18.6),    # C4H7O2+ -> Layer-3 Protonated 1,4-dioxene+ product
            (89.0599, 1000.0),  # C4H9O2+ structure
            (133.0862, 432.0),  # C6H13O3+ structure
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+NH4]+", 1, "C12H26O7", peg6, instrument="Thermo_QExactive_HF"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertNotIn(0, by_pk)
        self.assertNotIn(2, by_pk)
        self.assertEqual(by_pk[4].kind, "product")
        self.assertIn("dioxene", by_pk[4].product_label.lower())
        self.assertEqual(by_pk[5].kind, "structure")
        self.assertTrue(bool(res.spec_flags & SPEC_FLAG_LOW_PURITY_OR_CHIMERIC))

    def test_tie_breaking_orbits_and_alkyl_d12_aggregation(self) -> None:
        # Ox-DLTDP 73.0285 prefers C-O/C-S cut CCC(=O)O (atoms 12..16) over C-C cut CCOC=O (10..14)
        dltdp = "CCCCCCCCCCCCOC(=O)CCS(=O)CCC(=O)OCCCCCCCCCCCC"
        peaks = [
            (73.0284, 200.0),   # C3H5O2+
            (105.0005, 1000.0), # C3H5O2S+
            (106.0446, 53.0),   # C4H10OS•+ radical FP -> MUST NOT be Tier-1 structure!
        ]
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+H]+", 1, "C30H58O5S", dltdp, instrument="Thermo_QExactive_HF"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertEqual(by_pk[0].kind, "structure")
        # Verify chosen mask has C-O/C-S cuts (contains O12, C13, O14, C15, C16 or symmetric mirror)
        sidx = StructureIndex(dltdp)
        chosen_elems = sorted(sidx.elems[a] for a in by_pk[0].atoms)
        self.assertEqual(chosen_elems, ["C", "C", "C", "O", "O"])
        # Check at least one cut bond of chosen mask is a C-S bond (heteroatom-cut tie-break!)
        aset = set(by_pk[0].atoms)
        has_cs_cut = any(
            (u in aset) != (v in aset)
            and {sidx.elems[u], sidx.elems[v]} == {"C", "S"}
            for u, v, _, _ in sidx.all_bonds
        )
        self.assertTrue(has_cs_cut)
        # Odd-e radical 106.0446 MUST be blocked from Tier-1 structure (may stay radical formula)
        if 2 in by_pk:
            self.assertNotEqual(by_pk[2].kind, "structure")
            self.assertEqual(by_pk[2].mech, MECH_RADICAL)
            self.assertEqual(by_pk[2].atoms, ())

        # DBP symmetry orbits (10/10) and C4H9+ symmetry_only=True
        dbp = "CCCCOC(=O)c1ccccc1C(=O)OCCCC"
        res_dbp = self.exp.explain_spectrum(
            [(57.0699, 100.0), (149.0233, 1000.0)],
            "Pos", "[M+H]+", 1, "C16H22O4", dbp, instrument="Thermo_QExactive_HF"
        )
        assert res_dbp is not None
        self.assertEqual(res_dbp.orbits_covered, 10)
        self.assertEqual(res_dbp.total_orbits, 10)
        by_dbp = {it.peak: it for it in res_dbp.items}
        self.assertEqual(by_dbp[0].alternatives, 1)
        self.assertTrue(by_dbp[0].symmetry_only)

        # TG 54:0 C4H9+ aggregates d=1..2 masks (alt > 2, symmetry_only=False)
        tg = "CCCCCCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCCCCCCCCCCCC)OC(=O)CCCCCCCCCCCCCCCCC"
        res_tg = self.exp.explain_spectrum(
            [(57.0699, 500.0), (69.0699, 300.0)],
            "Pos", "[M+NH4]+", 1, "C57H110O6", tg, instrument="Thermo_Exploris240",
            chemical_class="Triglyceride"
        )
        assert res_tg is not None
        by_tg = {it.peak: it for it in res_tg.items}
        self.assertEqual(by_tg[0].kind, "structure")
        self.assertGreater(by_tg[0].alternatives, 10)
        self.assertFalse(by_tg[0].symmetry_only)
        # 69.0699 (C5H9+) is UNSAT_SERIES on saturated TG 54:0
        self.assertEqual(by_tg[1].mech, MECH_UNSAT_SERIES)

    def test_irganox_neg_agilent_ringing_topological_and_m1_qtof(self) -> None:
        irganox = (
            "CC(C)(C)c1cc(CCC(=O)OCC(COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)"
            "(COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)COC(=O)CCc2cc(C(C)(C)C)c(O)c(C(C)(C)C)c2)cc(C(C)(C)C)c1O"
        )
        peaks = [
            (313.0806, 22.0),   # Chimeric [D4+OH]- -> C10H17O11- killed by min_C_for_O!
            (314.0814, 16.0),   # Chimeric radical +5.9 ppm -> killed!
            (521.2775, 23.0),   # C28H41O9- d=3 -> structure!
            (957.6125, 155.0),  # C58H85O11- d=1 -> structure
            (957.6416, 24.0),   # Agilent +29 mDa ringing -> suppressed!
            (957.6703, 19.0),   # Agilent +58 mDa ringing -> suppressed!
            (969.6151, 70.0),   # C59H85O11- d=1 Neg dh=-3 -> structure!
            (1175.7785, 1000.0),# [M-H]-
            (1176.7855, 265.0), # Saturated 13C M+1 (+3.65 mDa) -> Q-TOF isotope!
        ]
        res = self.exp.explain_spectrum(
            peaks, "Neg", "[M+FA-H]-", 1, "C73H108O12", irganox, instrument="Agilent_6546_QTOF"
        )
        assert res is not None
        by_pk = {it.peak: it for it in res.items}
        self.assertNotIn(0, by_pk)
        self.assertNotIn(1, by_pk)
        self.assertNotIn(4, by_pk)
        self.assertNotIn(5, by_pk)
        self.assertEqual(by_pk[2].kind, "structure")
        self.assertEqual(by_pk[3].kind, "structure")
        self.assertEqual(by_pk[6].kind, "structure")
        self.assertEqual(by_pk[6].adduct_loss, "FA")
        self.assertEqual(by_pk[8].kind, "isotope")
        self.assertEqual(by_pk[8].parent_peak, 7)
        self.assertTrue(bool(res.spec_flags & SPEC_FLAG_QTOF_RINGING_FILTERED))

    def test_tier2_parent_peak_integrity(self) -> None:
        # Generate > 15 formula peaks plus isotopes on Tier 2 and verify no dangling parent_peak
        peaks: list[tuple[float, float]] = []
        for n in range(4, 22):
            f = {"C": n, "H": 2 * n + 1}
            mz = ion_mz(f, 1)
            inten = 1000.0 - n * 30.0
            peaks.append((mz, inten))
            peaks.append((mz + 1.003355, inten * (n * 0.011)))
        res = self.exp.explain_spectrum(
            peaks, "Pos", "[M+H]+", 1, "C24H50O2", smiles="", instrument="Thermo_Exploris240"
        )
        assert res is not None
        self.assertEqual(res.tier, 2)
        pks_in_res = {it.peak for it in res.items}
        for it in res.items:
            if it.parent_peak >= 0:
                self.assertIn(it.parent_peak, pks_in_res)


if __name__ == "__main__":
    unittest.main()
