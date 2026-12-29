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


def draw_structure(smiles: str) -> tuple[str, str]:
    """2D structure as two SVG path strings on a 360 x 200 canvas: (stroked bonds, filled shapes).

    Only path data is shipped. The app adds the colour, so it follows the UI theme, and no
    HTML has to be injected into the page.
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
    return "".join(lines), "".join(shapes)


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
                  "size": list(CANVAS), "lines": [], "shapes": []}
    for smi in structure_list:
        lines, shapes = draw_structure(smi)
        structures["lines"].append(lines)
        structures["shapes"].append(shapes)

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

    def add_peaks(raw: str) -> int:
        peaks = json.loads(raw)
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
        "n": [add_peaks(v) for v in spec.peaks_json],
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
        "n": [add_peaks(v) for v in stds.peaks_json],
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

    raw = check(json.dumps(bundle, ensure_ascii=False, separators=(",", ":"), allow_nan=False), OUT.name).encode("utf-8")
    OUT.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    print(f"{OUT.relative_to(ROOT)}  raw {len(raw)/1e6:.2f} MB  gz {OUT.stat().st_size/1e6:.2f} MB")
    print(f"structures {len(structure_list)}  strings {len(s.items)}  peaks {len(peak_mz)}")


if __name__ == "__main__":
    main()
