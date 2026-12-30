"""Build the static data bundle used by the Lipid CAT web app.

Input : ref_db/tables/*.parquet, ref_db/libraries/*_Core_AHigh.msp, two RT maps
Output: ref_db/web_bundle_<version>.json.gz

The bundle is one columnar JSON file. Numbers are stored as integers so nothing is
rounded: m/z x 1e5, RT x 1e3, intensity x 1e3 (same precision as the DB tables).
Peaks of all spectra are concatenated into two base64 little-endian Uint32 arrays.
The file is byte-for-byte reproducible (sorted input, fixed gzip header).

Usage: python pipeline/build_db/build_web_bundle.py
"""
from __future__ import annotations

import base64
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_public_files import check, fingerprint, public_text  # noqa: E402
from fragment_explainer import FragmentExplainer, parse_adduct, parse_formula  # noqa: E402
from web_labels import CATEGORIES, category_of, short_name  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "ref_db"
TABLES = REF / "tables"
(SUMMARY,) = REF.glob("build_summary_v*.json")  # ref_db holds exactly one release
VERSION = SUMMARY.stem.removeprefix("build_summary_")
OUT = REF / f"web_bundle_{VERSION}.json.gz"

RT_MAP_EXPLORIS = (ROOT / "processed_data/exploration/04_v020_multicontainer/"
                   "exploris_fisher_axygen/exploris_2026_rt_mapping.csv")
RT_MAP_AGILENT = (ROOT / "processed_data/exploration/02_multi_inst_eppendorf/"
                  "agilent/step2_ms1/rt_mapping_agilent_vs_bruker.json")

CONTAINERS = ["Eppendorf", "Fisher", "Axygen", "Corning"]
INSTRUMENTS = ["Bruker_maXisII", "Thermo_QExactive_HF", "Agilent_6546_QTOF", "Thermo_Exploris240"]
ACTIONS = ["EXCLUDE_CONFIRMED_EXOGENOUS", "EXCLUDE_UNANNOTATED_LEACHABLE",
           "EXCLUDE_SOLVENT_BACKGROUND", "WARN_QUANT_INTERFERENCE"]
LEVELS = ["Level_1", "Level_2a", "Level_2b", "Level_3", "Level_4", "Level_5",
          "Unannotated_Paper_Discrepancy"]
GRADES = ["A", "B", "C", "D"]
TIERS = ["A_High", "B1_Chimeric", "B2_LowFrag", "B3_UnverifiedPurity_2023CSV", "B4_OffRT",
         "B5_SinglePlat_Gt1000Da", "C_LowSignal"]
ELUTION = ["chromatographic_peak", "continuous_bleed"]
RT_SOURCES = ["", "observed", "lowess_predicted", "out_of_domain"]
CANVAS = (360, 200)  # structure drawing size, px

# Internal standards (SPLASH LIPIDOMIX) with their RT on the reference method.
# Used by the screener to map a user's RT scale onto the reference RT scale.
STANDARDS_CSV = ROOT / "processed_data/lipid_cat_eppendorf_v1/inputs/splash_standards_all_adducts.csv"


class Vocab:
    """String table: stores each distinct string once and returns its index."""

    def __init__(self, seed: list[str] | None = None) -> None:
        self.items: list[str] = list(seed or [])
        self._ix = {v: i for i, v in enumerate(self.items)}

    def add(self, value: object) -> int:
        text = clean(value)
        if text not in self._ix:
            self._ix[text] = len(self.items)
            self.items.append(text)
        return self._ix[text]


def clean(value: object) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    return public_text(str(value).strip())  # no names of internal files


def scaled(series: pd.Series, factor: float) -> list[int | None]:
    return [None if pd.isna(v) else int(round(float(v) * factor)) for v in series]


def mask(value: object, vocab: list[str]) -> int:
    out = 0
    for part in clean(value).split(";"):
        if part:
            out |= 1 << vocab.index(part)
    return out


def b64_u32(values: list[int]) -> str:
    return base64.b64encode(np.asarray(values, dtype="<u4").tobytes()).decode("ascii")


def b64_arr(values: np.ndarray | list[int], dtype: str) -> str:
    return base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode("ascii")


def draw_structure(smiles: str) -> tuple[str, str, list[int], list[int]]:
    """2D structure as SVG path strings + heavy-atom/bond geometry on a 360 x 200 canvas.

    Returns (stroked_bonds_path, filled_shapes_path, atoms_tenths, bonds_pairs).
    Only path data and pixel geometry are shipped. The app adds the colour, so it follows
    the UI theme, and no HTML has to be injected into the page.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit cannot parse {smiles!r}")
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DSVG(*CANVAS)
    o = d.drawOptions()
    o.useBWAtomPalette()
    o.clearBackground = False
    o.padding = 0.04
    o.bondLineWidth = 1.4
    o.maxFontSize = 15
    o.minFontSize = 7
    o.fixedBondLength = 26
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    lines, shapes = [], []
    for tag in re.findall(r"<path\b[^>]*>", d.GetDrawingText(), flags=re.S):
        data = re.search(r"\bd='([^']+)'", tag).group(1)
        data = re.sub(r"(\d+\.\d)\d+", r"\1", re.sub(r"\s+", " ", data)).strip()
        if not re.fullmatch(r"[MLQCZHV0-9.,\- ]+", data):
            raise ValueError(f"unexpected path data: {data[:60]}")
        (lines if "fill:none" in tag else shapes).append(data)
    if not lines:
        raise ValueError(f"empty drawing for {smiles!r}")
    n_atoms = mol.GetNumAtoms()
    atoms: list[int] = []
    for i in range(n_atoms):
        pt = d.GetDrawCoords(i)
        x10 = int(round(pt.x * 10))
        y10 = int(round(pt.y * 10))
        if not (0 <= x10 <= CANVAS[0] * 10 and 0 <= y10 <= CANVAS[1] * 10):
            raise ValueError(f"atom {i} out of canvas bounds for {smiles!r}: ({pt.x}, {pt.y})")
        atoms.append(x10)
        atoms.append(y10)
    bonds: list[int] = []
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if not (0 <= u < n_atoms and 0 <= v < n_atoms):
            raise ValueError(f"bond ({u}, {v}) out of bounds for {smiles!r}")
        bonds.append(u)
        bonds.append(v)
    return "".join(lines), "".join(shapes), atoms, bonds


def core_spectrum_ids() -> set[str]:
    ids: set[str] = set()
    for pol in ("Pos", "Neg"):
        text = (REF / f"libraries/LipidCAT_{VERSION}_{pol}_Core_AHigh.msp").read_text(encoding="utf-8")
        ids.update(re.findall(r"LCAT_SPEC=([^;\s]+)", text))
    return ids


def main() -> None:
    comp = pd.read_parquet(TABLES / "compounds.parquet")
    feat = pd.read_parquet(TABLES / "features.parquet")
    evid = pd.read_parquet(TABLES / "feature_container_evidence.parquet")
    spec = pd.read_parquet(TABLES / "spectra.parquet")
    stds = pd.read_parquet(TABLES / "level1_authentic_standards.parquet")
    quar = pd.read_parquet(TABLES / "quarantine_artifacts.parquet")
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    core = core_spectrum_ids()

    comp = comp.sort_values("compound_id", kind="stable").reset_index(drop=True)
    feat = feat.sort_values(["polarity", "canonical_mz", "feature_id"],
                            ascending=[False, True, True], kind="stable").reset_index(drop=True)
    comp_ix = {v: i for i, v in enumerate(comp.compound_id)}
    feat_ix = {v: i for i, v in enumerate(feat.feature_id)}
    evid = evid.assign(_f=evid.feature_id.map(feat_ix), _c=evid.container.map(CONTAINERS.index))
    evid = evid.sort_values(["_f", "_c"], kind="stable").reset_index(drop=True)
    inst_order = {v: i for i, v in enumerate(INSTRUMENTS)}
    spec = spec.assign(_f=spec.feature_id.map(feat_ix), _i=spec.instrument.map(inst_order))
    spec = spec.sort_values(["_f", "is_primary_representative", "_i", "collision_energy", "spectrum_id"],
                            ascending=[True, False, True, True, True], kind="stable").reset_index(drop=True)
    stds = stds.sort_values("std_spectrum_id", kind="stable").reset_index(drop=True)

    s = Vocab([""])          # free text
    classes = Vocab()        # raw chemical_class
    adducts, sources, evidence_tiers = Vocab(), Vocab([""]), Vocab()
    acq, energies, coverage = Vocab(), Vocab(), Vocab()
    series = Vocab()
    cat_codes = [c for c, _ in CATEGORIES]

    # structures -----------------------------------------------------------
    smiles: dict[str, str] = {}
    for table in (comp, stds):
        for smi, key in zip(table.smiles, table.inchikey):
            if clean(smi):
                smiles[clean(smi)] = clean(key)
    structure_list = sorted(smiles)
    structure_ix = {v: i for i, v in enumerate(structure_list)}
    structures = {"smiles": structure_list, "inchikey": [smiles[v] for v in structure_list],
                  "size": list(CANVAS), "lines": [], "shapes": [], "atoms": [], "bonds": []}
    for smi in structure_list:
        lines, shapes, atoms, bonds = draw_structure(smi)
        structures["lines"].append(lines)
        structures["shapes"].append(shapes)
        structures["atoms"].append(atoms)
        structures["bonds"].append(bonds)

    # compounds ------------------------------------------------------------
    # A name is "family-level" when >=3 compounds share it and it is not an exact ID (Level 3).
    shared = comp[comp.structural_name != ""].structural_name.value_counts()
    family = [int(bool(n) and shared.get(n, 0) >= 3 and lv == "Level_3")
              for n, lv in zip(comp.structural_name, comp.schymanski_level)]
    compounds = {
        "id": comp.compound_id.tolist(),
        "name": [s.add(v) for v in comp.structural_name],
        "short": [s.add(short_name(v)) for v in comp.structural_name],
        "family": family,
        "formula": [s.add(v) for v in comp.formula],
        "structure": [structure_ix.get(clean(v), -1) for v in comp.smiles],
        "cls": [classes.add(v) for v in comp.chemical_class],
        "cat": [cat_codes.index(category_of(v)) for v in comp.chemical_class],
        "series": [series.add(v) if clean(v) else -1 for v in comp.homologue_series_id],
        "step": [s.add(v) for v in comp.homologue_step_name],
        "keller": [s.add(v) for v in comp.keller2008_putative_note],
        "note": [s.add(v) for v in comp.annotation_rationale],
    }

    # features -------------------------------------------------------------
    features = {
        "id": feat.feature_id.tolist(),
        "comp": [comp_ix[v] for v in feat.compound_id],
        "pol": [0 if v == "Pos" else 1 for v in feat.polarity],
        "mz": scaled(feat.canonical_mz, 1e5),
        "z": feat.charge.astype(int).tolist(),
        "adduct": [adducts.add(v) for v in feat.adduct],
        "rt": scaled(feat.canonical_rt_dionex_min, 1e3),
        "rtB": scaled(feat.rt_bruker_min, 1e3),
        "rtQ": scaled(feat.rt_qehf_min, 1e3),
        "rtA": scaled(feat.rt_agilent_min, 1e3),
        "rtAs": [RT_SOURCES.index(clean(v)) for v in feat.rt_agilent_source],
        "rtE": scaled(feat.rt_exploris_min, 1e3),
        "rtEs": [RT_SOURCES.index(clean(v)) for v in feat.rt_exploris_source],
        "cont": [mask(v, CONTAINERS) for v in feat.containers_list],
        "plat": [mask(v, INSTRUMENTS) for v in feat.platforms_list],
        "action": [ACTIONS.index(v) for v in feat.recommended_action],
        "level": [LEVELS.index(v) for v in feat.schymanski_level],
        "grade": [GRADES.index(v) for v in feat.quality_grade],
        "elution": [ELUTION.index(v) for v in feat.elution_profile],
        "source": [sources.add(v) for v in feat.annotation_source],
        "canopus": [s.add(v) for v in feat.sirius_canopus_class],
        "note": [s.add(v) for v in feat.annotation_rationale],
        "blank": [evidence_tiers.add(v) for v in feat.blank_evidence_tier],
        "solvent": [s.add(v) for v in feat.solvent_overlap_source],
        "paper": [s.add(v) for v in feat.paper_id],
        "conflict": feat.ms2_conflict_flag.astype(int).tolist(),
    }

    evidence = {
        "feat": evid._f.astype(int).tolist(),
        "cont": evid._c.astype(int).tolist(),
        "plat": [mask(v, INSTRUMENTS) for v in evid.platforms_in_container],
        "fc": scaled(evid.blank_fc, 1e2),
        "reps": evid.n_replicates.astype(int).tolist(),
        "grade": [GRADES.index(v) for v in evid.best_ms2_grade_in_container],
        "ms2": evid.has_ms2.astype(int).tolist(),
        "coverage": [coverage.add(v) for v in evid.blank_coverage],
        "paper": [s.add(v) for v in evid.container_paper_id],
    }

    # spectra --------------------------------------------------------------
    peak_mz: list[int] = []
    peak_int: list[int] = []
    spec_peaks_parsed: list[list[list[float]]] = []
    std_peaks_parsed: list[list[list[float]]] = []

    def add_peaks(raw: str, store: list[list[list[float]]]) -> int:
        peaks = json.loads(raw)
        store.append(peaks)
        peak_mz.extend(int(round(p[0] * 1e5)) for p in peaks)
        peak_int.extend(int(round(p[1] * 1e3)) for p in peaks)
        return len(peaks)

    spectra = {
        "id": spec.spectrum_id.tolist(),
        "feat": spec._f.astype(int).tolist(),
        "inst": [INSTRUMENTS.index(v) for v in spec.instrument],
        "acq": [acq.add(v) for v in spec.acq_mode],
        "ce": [energies.add(v) for v in spec.collision_energy],
        "obs": scaled(spec.obs_prec_mz, 1e5),
        "rtObs": scaled(spec.obs_rt_min, 1e3),
        "rt": scaled(spec.dionex_rt_min, 1e3),
        "tier": [TIERS.index(v) for v in spec.quality_tier],
        "purity": scaled(spec.precursor_purity, 1e3),
        "snr": scaled(spec.ms2_snr, 10),
        "xcos": scaled(spec.cross_plat_ms2_max_cos, 1e3),
        "core": [int(v in core) for v in spec.spectrum_id],
        "rep": spec.is_primary_representative.astype(int).tolist(),
        "conflict": spec.ms2_conflict_flag.astype(int).tolist(),
        "n": [add_peaks(v, spec_peaks_parsed) for v in spec.peaks_json],
    }

    standards = {
        "id": stds.std_spectrum_id.tolist(),
        "inst": [INSTRUMENTS.index(v) for v in stds.platform],
        "ce": [energies.add(v) for v in stds.collision_energy],
        "pol": [0 if v == "Pos" else 1 for v in stds.polarity],
        "group": [s.add(v) for v in stds.series_id],
        "n_unit": stds.oligomer_n.astype(int).tolist(),
        "name": [s.add(v) for v in stds.chemical_name],
        "short": [s.add(short_name(v)) for v in stds.chemical_name],
        "formula": [s.add(v) for v in stds.formula],
        "structure": [structure_ix.get(clean(v), -1) for v in stds.smiles],
        "adduct": [adducts.add(v) for v in stds.adduct],
        "z": stds.charge.astype(int).tolist(),
        "iso": [s.add(v) for v in stds.isotope_tag],
        "mz": scaled(stds.theo_prec_mz, 1e5),
        "obs": scaled(stds.obs_prec_mz, 1e5),
        "rtObs": scaled(stds.obs_rt_min, 1e3),
        "rt": scaled(stds.dionex_rt_min, 1e3),
        "tier": [TIERS.index(v) for v in stds.quality_tier],
        "purity": scaled(stds.precursor_purity, 1e3),
        "snr": scaled(stds.ms2_snr, 10),
        "n": [add_peaks(v, std_peaks_parsed) for v in stds.peaks_json],
    }

    # fragment explanations (3-layer: Tier 1 structure + Layer 2 mech + Layer 3 products + Tier 2 formula)
    explainer = FragmentExplainer()
    frag_formulas: list[str] = [""]
    frag_f_ix: dict[str, int] = {"": 0}

    def add_frag_formula(text: str) -> int:
        idx = frag_f_ix.get(text)
        if idx is None:
            idx = len(frag_formulas)
            frag_f_ix[text] = idx
            frag_formulas.append(text)
        return idx

    atom_sets: list[tuple[int, ...]] = [()]  # index 0 = empty (formula/product/isotope/artifact)
    atom_set_ix: dict[tuple[int, ...], int] = {(): 0}

    def add_atom_set(atoms: tuple[int, ...]) -> int:
        idx = atom_set_ix.get(atoms)
        if idx is None:
            idx = len(atom_sets)
            atom_set_ix[atoms] = idx
            atom_sets.append(atoms)
        return idx

    prod_entries: list[tuple[str, str]] = []
    prod_ix: dict[tuple[str, str], int] = {}
    prod_svg_cache: dict[str, tuple[str, str]] = {}

    def add_product(smi: str, label: str) -> int:
        if not smi:
            return 0
        key = (smi, label)
        idx = prod_ix.get(key)
        if idx is None:
            idx = len(prod_entries)
            prod_ix[key] = idx
            prod_entries.append(key)
            if smi not in prod_svg_cache:
                lines, shapes, _, _ = draw_structure(smi)
                prod_svg_cache[smi] = (lines, shapes)
        return idx + 1

    n_spec = len(spec)
    n_std = len(stds)
    n_all_spec = n_spec + n_std
    f_tier = np.zeros(n_all_spec, dtype="<u1")
    f_total = np.zeros(n_all_spec, dtype="<u2")
    f_expl = np.zeros(n_all_spec, dtype="<u2")
    f_pct = np.zeros(n_all_spec, dtype="<u2")
    f_acov = np.zeros(n_all_spec, dtype="<u1")
    f_orbits_cov = np.zeros(n_all_spec, dtype="<u1")
    f_orbits_tot = np.zeros(n_all_spec, dtype="<u1")
    f_spec_flags = np.zeros(n_all_spec, dtype="<u1")
    f_prec = np.zeros(n_all_spec, dtype="<u2")
    f_prec_mono = np.zeros(n_all_spec, dtype="<u2")
    f_n = np.zeros(n_all_spec, dtype="<u2")

    p_peak: list[int] = []
    p_form: list[int] = []
    p_atoms: list[int] = []
    p_alt: list[int] = []
    p_meta: list[int] = []
    p_mech: list[int] = []
    p_prod: list[int] = []
    p_parent: list[int] = []
    p_adduct_loss: list[int] = []

    comp_smiles = [clean(v) for v in comp.smiles]
    comp_formulas = [clean(v) for v in comp.formula]
    comp_classes = [clean(v) for v in comp.chemical_class]
    feat_comp = features["comp"]
    feat_pol = feat.polarity.tolist()
    feat_adduct = [clean(v) for v in feat.adduct]
    feat_charge = feat.charge.astype(int).tolist()
    feat_mz = feat.canonical_mz.tolist()
    spec_feat_idx = spectra["feat"]

    def record_explanation(
        slot: int,
        peaks: list[list[float]],
        pol: str,
        adduct_str: str,
        charge_val: int,
        form_str: str,
        smi_str: str,
        struct_idx: int,
        iso_tag: str = "M0",
        theo_mz: float | None = None,
        instrument: str = "",
        chemical_class: str = "",
        precursor_purity: float | None = None,
        ms2_snr: float | None = None,
    ) -> None:
        if not smi_str and not form_str:
            return
        res = explainer.explain_spectrum(
            peaks=peaks,
            polarity=pol,
            adduct=adduct_str,
            charge=charge_val,
            formula=form_str,
            smiles=smi_str,
            isotope_tag=iso_tag,
            theo_prec_mz=theo_mz,
            instrument=instrument,
            chemical_class=chemical_class,
            precursor_purity=precursor_purity,
            ms2_snr=ms2_snr,
        )
        if res is None:
            return
        n_pk = len(peaks)
        n_struct_atoms = len(structures["atoms"][struct_idx]) // 2 if struct_idx >= 0 else 0
        assert 0 <= res.orbits_covered <= 255, f"orbits_covered out of range: {res.orbits_covered}"
        assert 0 <= res.total_orbits <= 255, f"total_orbits out of range: {res.total_orbits}"
        assert res.orbits_covered <= res.total_orbits, (
            f"orbits_covered ({res.orbits_covered}) > total_orbits ({res.total_orbits})"
        )
        assert 0 <= res.spec_flags <= 255, f"spec_flags out of range: {res.spec_flags}"
        f_tier[slot] = res.tier
        f_total[slot] = res.total_peaks
        f_expl[slot] = res.explained_peaks
        f_pct[slot] = int(round(res.explained_intensity_pct * 10))
        f_acov[slot] = res.atoms_covered
        f_orbits_cov[slot] = res.orbits_covered
        f_orbits_tot[slot] = res.total_orbits
        f_spec_flags[slot] = res.spec_flags
        f_prec[slot] = add_frag_formula(res.prec_formula)
        prec_mono = res.prec_mono_formula
        f_prec_mono[slot] = (
            add_frag_formula(prec_mono)
            if prec_mono and prec_mono != res.prec_formula
            else 0
        )
        f_n[slot] = len(res.items)
        for it in res.items:
            assert 0 <= it.peak < n_pk, f"peak {it.peak} out of range {n_pk}"
            if it.atoms:
                assert struct_idx >= 0 and max(it.atoms) < n_struct_atoms, "atom index out of range"
            assert not (it.atoms and it.product_smiles), "item cannot carry both parent atoms and Layer-3 product"
            assert 0 <= it.mech <= 10, f"mech {it.mech} out of range 0..10"
            assert -1 <= it.parent_peak < n_pk, f"parent_peak {it.parent_peak} out of range {n_pk}"
            assert it.parent_peak < 65535, f"parent_peak overflow: {it.parent_peak}"
            p_peak.append(it.peak)
            p_form.append(add_frag_formula(it.formula))
            p_atoms.append(add_atom_set(it.atoms))
            p_alt.append(min(255, it.alternatives))
            meta = (it.color + 1) | ((min(4, max(1, it.charge)) - 1) << 4) | ((1 if it.iso_prec else 0) << 6)
            p_meta.append(meta)
            p_mech.append((it.mech & 0x0F) | (0x10 if it.symmetry_only else 0))
            p_prod.append(add_product(it.product_smiles, it.product_label))
            p_parent.append(0 if it.parent_peak < 0 else it.parent_peak + 1)
            p_adduct_loss.append(add_frag_formula(it.adduct_loss) if it.adduct_loss else 0)

    spec_insts = spec.instrument.tolist()
    spec_purities = spec.precursor_purity.tolist()
    spec_snrs = spec.ms2_snr.tolist()
    for i in range(n_spec):
        fi = spec_feat_idx[i]
        ci = feat_comp[fi]
        smi = comp_smiles[ci]
        record_explanation(
            slot=i,
            peaks=spec_peaks_parsed[i],
            pol=feat_pol[fi],
            adduct_str=feat_adduct[fi],
            charge_val=feat_charge[fi],
            form_str=comp_formulas[ci],
            smi_str=smi,
            struct_idx=compounds["structure"][ci],
            theo_mz=float(feat_mz[fi]) if pd.notna(feat_mz[fi]) else None,
            instrument=spec_insts[i],
            chemical_class=comp_classes[ci],
            precursor_purity=float(spec_purities[i]) if pd.notna(spec_purities[i]) else None,
            ms2_snr=float(spec_snrs[i]) if pd.notna(spec_snrs[i]) else None,
        )

    std_pols = stds.polarity.tolist()
    std_adducts = [clean(v) for v in stds.adduct]
    std_charges = stds.charge.astype(int).tolist()
    std_formulas = [clean(v) for v in stds.formula]
    std_smiles = [clean(v) for v in stds.smiles]
    std_isos = [clean(v) for v in stds.isotope_tag]
    std_mzs = stds.theo_prec_mz.tolist()
    std_insts = stds.platform.tolist()
    std_purities = stds.precursor_purity.tolist()
    std_snrs = stds.ms2_snr.tolist()
    for j in range(n_std):
        record_explanation(
            slot=n_spec + j,
            peaks=std_peaks_parsed[j],
            pol=std_pols[j],
            adduct_str=std_adducts[j],
            charge_val=std_charges[j],
            form_str=std_formulas[j],
            smi_str=std_smiles[j],
            struct_idx=standards["structure"][j],
            iso_tag=std_isos[j] or "M0",
            theo_mz=float(std_mzs[j]) if pd.notna(std_mzs[j]) else None,
            instrument=std_insts[j],
            precursor_purity=float(std_purities[j]) if pd.notna(std_purities[j]) else None,
            ms2_snr=float(std_snrs[j]) if pd.notna(std_snrs[j]) else None,
        )

    assert len(frag_formulas) < 65536, f"formula pool overflow: {len(frag_formulas)}"
    assert len(atom_sets) < 65536, f"atom-set pool overflow: {len(atom_sets)}"
    assert len(prod_entries) < 65535, f"product pool overflow: {len(prod_entries)}"
    atom_len = np.array([len(a) for a in atom_sets], dtype="<u1")
    atom_flat = np.array([x for a in atom_sets for x in a], dtype="<u1")
    products = {
        "size": list(CANVAS),
        "smiles": [smi for smi, _ in prod_entries],
        "labels": [lbl for _, lbl in prod_entries],
        "lines": [prod_svg_cache[smi][0] for smi, _ in prod_entries],
        "shapes": [prod_svg_cache[smi][1] for smi, _ in prod_entries],
    }
    frag = {
        "formulas": frag_formulas,
        "atomLen": b64_arr(atom_len, "<u1"),
        "atomIdx": b64_arr(atom_flat, "<u1"),
        "products": products,
        "tier": b64_arr(f_tier, "<u1"),
        "total": b64_arr(f_total, "<u2"),
        "explained": b64_arr(f_expl, "<u2"),
        "pct": b64_arr(f_pct, "<u2"),
        "atomsCov": b64_arr(f_acov, "<u1"),
        "orbitsCov": b64_arr(f_orbits_cov, "<u1"),
        "orbitsTot": b64_arr(f_orbits_tot, "<u1"),
        "specFlags": b64_arr(f_spec_flags, "<u1"),
        "prec": b64_arr(f_prec, "<u2"),
        "precMono": b64_arr(f_prec_mono, "<u2"),
        "n": b64_arr(f_n, "<u2"),
        "count": len(p_peak),
        "peak": b64_arr(p_peak, "<u2"),
        "formula": b64_arr(p_form, "<u2"),
        "atoms": b64_arr(p_atoms, "<u2"),
        "alt": b64_arr(p_alt, "<u1"),
        "meta": b64_arr(p_meta, "<u1"),
        "mech": b64_arr(p_mech, "<u1"),
        "prod": b64_arr(p_prod, "<u2"),
        "parent": b64_arr(p_parent, "<u2"),
        "adductLoss": b64_arr(p_adduct_loss, "<u2"),
    }

    quar_cols = ["artifact_id", "artifact_type", "polarity", "mz", "rt_dionex_min", "name", "adduct", "reason"]
    quarantine = [
        {"id": a, "type": t, "pol": 0 if p == "Pos" else 1, "mz": round(float(m), 5),
         "rt": round(float(rt), 3), "name": clean(n), "adduct": clean(ad), "reason": clean(why)}
        for a, t, p, m, rt, n, ad, why in
        quar.sort_values("artifact_id")[quar_cols].itertuples(index=False, name=None)
    ]

    # RT helpers -------------------------------------------------------------
    std_table = pd.read_csv(STANDARDS_CSV)
    prim = std_table[(std_table.isotopologue_type == "M0") & std_table.is_primary_s20_adduct]
    anchors = [
        {"name": n, "pol": 0 if p == "Pos" else 1, "adduct": a, "mz": round(float(m), 5),
         "rt": round(float(rt), 4), "default": bool(use)}
        for n, p, a, m, rt, use in prim[["standard_name", "polarity", "adduct", "theoretical_mz",
                                         "avg_rt_dionex_min", "used_for_rt_standardization"]]
        .sort_values(["polarity", "avg_rt_dionex_min"], ascending=[False, True])
        .itertuples(index=False, name=None)
    ]
    ex = pd.read_csv(RT_MAP_EXPLORIS)
    ag = json.loads(RT_MAP_AGILENT.read_text(encoding="utf-8"))
    rt_maps = {
        "exploris_2026": {"from": ex.exploris2026_rt_min.round(3).tolist(),
                          "to": ex.dionex_rt_pred_min.round(4).tolist()},
        "agilent_6546": {"from": [round(v, 4) for v in ag["knots_agilent_rt"]],
                         "to": [round(v, 4) for v in ag["knots_bruker_rt"]]},
    }

    bundle = {
        "schema": 1,
        "version": VERSION,
        "source": fingerprint(),  # prepare-public.mjs compares it: app data and downloads from the same ref_db
        "counts": summary["counts"],
        "vocab": {
            "containers": CONTAINERS, "instruments": INSTRUMENTS, "actions": ACTIONS,
            "levels": LEVELS, "grades": GRADES, "tiers": TIERS, "elution": ELUTION,
            "rtSources": RT_SOURCES, "categories": [{"code": c, "label": t} for c, t in CATEGORIES],
            "classes": classes.items, "adducts": adducts.items, "sources": sources.items,
            "blankTiers": evidence_tiers.items, "coverage": coverage.items,
            "acq": acq.items, "energies": energies.items, "series": series.items,
        },
        "strings": s.items,
        "structures": structures,
        "compounds": compounds,
        "features": features,
        "evidence": evidence,
        "spectra": spectra,
        "standards": standards,
        "peaks": {"count": len(peak_mz), "mz": b64_u32(peak_mz), "intensity": b64_u32(peak_int)},
        "frag": frag,
        "quarantine": quarantine,
        "rtAnchors": anchors,
        "rtMaps": rt_maps,
    }

    # checks before writing --------------------------------------------------
    c = summary["counts"]
    assert len(compounds["id"]) == c["compounds"]
    assert len(features["id"]) == c["features"]
    assert len(evidence["feat"]) == c["feature_container_evidence"]
    assert len(spectra["id"]) == c["spectra"]
    assert len(standards["id"]) == c["level1_authentic_standards"]
    assert len(quarantine) == c["quarantine_artifacts"]
    assert sum(spectra["core"]) == summary["library_exports"]["Pos_Core_AHigh"] + summary["library_exports"]["Neg_Core_AHigh"]
    assert sum(1 for t in spectra["tier"] if TIERS[t] != "C_LowSignal") == (
        summary["library_exports"]["Pos_Extended"] + summary["library_exports"]["Neg_Extended"])
    assert sum(1 for g in features["grade"] if g < 3) == c["primary_ms2_features"]
    assert sum(spectra["n"]) + sum(standards["n"]) == len(peak_mz) == len(peak_int)
    assert (
        int(f_n.sum())
        == len(p_peak)
        == len(p_form)
        == len(p_atoms)
        == len(p_alt)
        == len(p_meta)
        == len(p_mech)
        == len(p_prod)
        == len(p_parent)
        == len(p_adduct_loss)
    )
    def is_eligible(form_str: str, smi_str: str, add_str: str, pol: str, z: int, iso: str, chem_cls: str = "") -> bool:
        if not smi_str and not form_str:
            return False
        nf, ic = parse_formula(form_str)
        if nf is None and smi_str:
            mol = Chem.MolFromSmiles(smi_str)
            if mol is None:
                return False
            nf = {}
            h_tot = 0
            for a in mol.GetAtoms():
                el = a.GetSymbol()
                nf[el] = nf.get(el, 0) + 1
                h_tot += int(a.GetTotalNumHs())
            if h_tot:
                nf["H"] = h_tot
            ic = int(Chem.GetFormalCharge(mol))
        if nf is None:
            return False
        cls_low = chem_cls.lower()
        if ("siloxane" in cls_low or "pdms" in cls_low) and nf.get("Si", 0) == 0:
            return False
        sp = parse_adduct(add_str, nf, ic, pol, z, iso)
        return sp.iso_shift == 0 and sp.adduct_known

    expected_t1 = (
        sum(
            1 for i in range(n_spec)
            if comp_smiles[feat_comp[spec_feat_idx[i]]]
            and is_eligible(
                comp_formulas[feat_comp[spec_feat_idx[i]]],
                comp_smiles[feat_comp[spec_feat_idx[i]]],
                feat_adduct[spec_feat_idx[i]],
                feat_pol[spec_feat_idx[i]],
                feat_charge[spec_feat_idx[i]],
                "M0",
                comp_classes[feat_comp[spec_feat_idx[i]]],
            )
        )
        + sum(
            1 for j in range(n_std)
            if std_smiles[j]
            and is_eligible(std_formulas[j], std_smiles[j], std_adducts[j], std_pols[j], std_charges[j], std_isos[j] or "M0")
        )
    )
    expected_t2 = (
        sum(
            1 for i in range(n_spec)
            if not comp_smiles[feat_comp[spec_feat_idx[i]]]
            and comp_formulas[feat_comp[spec_feat_idx[i]]]
            and is_eligible(
                comp_formulas[feat_comp[spec_feat_idx[i]]],
                "",
                feat_adduct[spec_feat_idx[i]],
                feat_pol[spec_feat_idx[i]],
                feat_charge[spec_feat_idx[i]],
                "M0",
                comp_classes[feat_comp[spec_feat_idx[i]]],
            )
        )
        + sum(
            1 for j in range(n_std)
            if not std_smiles[j]
            and std_formulas[j]
            and is_eligible(std_formulas[j], "", std_adducts[j], std_pols[j], std_charges[j], std_isos[j] or "M0")
        )
    )
    assert int((f_tier == 1).sum()) == expected_t1
    assert int((f_tier == 2).sum()) == expected_t2

    raw = check(json.dumps(bundle, ensure_ascii=False, separators=(",", ":"), allow_nan=False), OUT.name).encode("utf-8")
    OUT.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    print(f"{OUT.relative_to(ROOT)}  raw {len(raw)/1e6:.2f} MB  gz {OUT.stat().st_size/1e6:.3f} MB")
    print(f"structures {len(structure_list)}  strings {len(s.items)}  peaks {len(peak_mz)}")
    print(
        f"fragments  T1={int((f_tier == 1).sum())}  T2={int((f_tier == 2).sum())}  "
        f"items={len(p_peak)}  formulas={len(frag_formulas)}  atomSets={len(atom_sets)}  "
        f"products={len(prod_entries)}"
    )


if __name__ == "__main__":
    main()
