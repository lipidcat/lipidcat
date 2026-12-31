#!/usr/bin/env python3
"""
Lipid CAT v0.3.2 Exact RT-Free Screening Harness (Case-Study Analyst).

Replicates the exact Web App matching engine (similarity.ts, search.ts, screen.ts,
library.ts, bundle.ts) against ref_db/web_bundle_v0.3.2.json.gz enriched with
full metadata from ref_db/lipid_cat_v0.3.2.sqlite.

Supports:
  - MGF (.mgf, .mgf.gz)
  - MSP (.msp, .msp.gz)
  - mzML (.mzML, .mzml, .mzML.gz) using pure Python stdlib
    (handles 32/64-bit float/int, zlib & uncompressed, referenceableParamGroupRef,
     MS2 ms level=2, positive/negative scan polarity, scan start time in min/sec)
  - Paired feature tables (CSV, TSV, MetaboLights MAF, MS-DIAL, MZmine, XCMS)
"""

from __future__ import annotations

import base64
import bisect
import csv
import gzip
import io
import json
import math
import os
import re
import sqlite3
import struct
import sys
import time
import xml.etree.ElementTree as ET
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

# ---------------------------------------------------------------------------
# Constants matching webapp/src/engine/search.ts, screen.ts, types.ts
# ---------------------------------------------------------------------------

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_BUNDLE = str(REPO_ROOT / "ref_db" / "web_bundle_v0.3.2.json.gz")
DEFAULT_SQLITE = str(REPO_ROOT / "ref_db" / "lipid_cat_v0.3.2.sqlite")

MATCH = 0.7
WEAK = 0.5
DEFAULT_PPM = 10.0
DEFAULT_TOL = 0.02
LINK_TOL = 0.05

ACTION_EXOGENOUS = 0
ACTION_UNANNOTATED = 1
ACTION_SOLVENT = 2
ACTION_LIPID = 3
GRADE_D = 3

EVIDENCE_NONE = 0
EVIDENCE_MZ = 1
EVIDENCE_MSMS = 2

VERDICT_KEEP = 0
VERDICT_REVIEW = 1
VERDICT_FLAG = 2
VERDICT_REMOVE = 3
VERDICT_NAMES = ("keep", "review", "flag", "remove")

REASON_NONE = 0
REASON_MSMS = 1
REASON_LIPID = 2
REASON_MZ_ONLY = 3
REASON_NO_ENTRY_MSMS = 4
REASON_NAMED = 5
REASON_MSMS_DISAGREES = 6
REASON_WEAK_MSMS = 7
REASON_NO_MZ = 8
REASON_OTHER_POL = 9
REASON_NAMES = (
    "",
    "msms_match",
    "lipid_look_alike",
    "mz_only",
    "entry_without_msms",
    "already_named",
    "msms_disagrees",
    "weak_msms",
    "no_mz",
    "other_polarity",
)

MZ_SHIFTS = (-5, -4, -3, 3, 4, 5)

NO_NAME_RE = re.compile(
    r"^(unknown.*|#?n/?a|nan|none|null|-+|\?+|unsettled|unassigned|unidentified|"
    r"no (name|match|hit)|not (identified|found))$",
    re.IGNORECASE,
)
LABEL_RE = re.compile(
    r"^((x|f|ft|id|peak|feature|compound)?[ _-]*\d+(\.\d+)?([_@/|]\d+(\.\d+)?)?\s*(m/z|n)?|"
    r"m\d+(\.\d+)?t\d+(\.\d+)?(_\d+)?)$",
    re.IGNORECASE,
)


def is_named(s: Optional[str]) -> bool:
    t = (s or "").strip()
    return t != "" and not NO_NAME_RE.match(t) and not LABEL_RE.match(t)


def polarity_of_text(text: Optional[str]) -> Optional[int]:
    """Match spectra-io.ts polarityOf(): 0=Pos, 1=Neg, None=unspecified."""
    t = (text or "").strip().lower()
    if not t:
        return None
    if re.match(r"^(p|pos|positive|\+|\+?[1-9]\d*\+?)$", t) and not re.match(r"^\d+$", t):
        return 0
    if re.match(r"^(n|neg|negative|-|-?[1-9]\d*-?)$", t) and not re.match(r"^\d+$", t):
        return 1
    m = re.search(r"\]\d*([+-])\d*$", t)
    if m:
        return 0 if m.group(1) == "+" else 1
    if "positive" in t or t in ("esi+", "ms+"):
        return 0
    if "negative" in t or t in ("esi-", "ms-"):
        return 1
    return None


def polarity_of_adduct(adduct: Optional[str]) -> Optional[int]:
    s = adduct or ""
    if re.search(r"\]\d*\+", s):
        return 0
    if re.search(r"\]\d*-", s):
        return 1
    return None


# ---------------------------------------------------------------------------
# Vector preparation & similarity (1:1 port of similarity.ts)
# ---------------------------------------------------------------------------

@dataclass
class Vec:
    mz: np.ndarray  # float64, sorted ascending
    y: np.ndarray   # float64, L2-normalized intensity
    rel: np.ndarray # float64, relative intensity (0..1, max=1) for forensic reporting


@dataclass
class QuerySpectrum:
    title: str
    mz: float
    pol: Optional[int]  # 0=Pos, 1=Neg, None=unknown
    rt: Optional[float]  # minutes
    peaks_mz: np.ndarray
    peaks_int: np.ndarray
    key: Optional[str] = None
    source_file: str = ""
    sample_group: str = ""  # e.g. 'blank' or 'sample'
    precursor_intensity: Optional[float] = None
    spectrum_rep: str = ""  # 'centroid' | 'profile' | ''


def prepare(peaks_mz: np.ndarray, peaks_int: np.ndarray, precursor: float, min_mz: float) -> Optional[Vec]:
    """Exact port of similarity.ts prepare()."""
    if peaks_mz.size == 0:
        return None
    d = peaks_mz - precursor
    mask = (peaks_mz >= min_mz) & ((d < -0.5) | (d > 2.5))
    if not np.any(mask):
        return None
    mz = peaks_mz[mask].astype(np.float64, copy=True)
    ints = peaks_int[mask].astype(np.float64, copy=True)
    mx = float(np.max(ints))
    if not (mx > 0.0):
        return None
    # Sort ascending by m/z if needed (stable sort matches JS Array.prototype.sort)
    if mz.size > 1 and np.any(mz[1:] < mz[:-1]):
        order = np.argsort(mz, kind="mergesort")
        mz = mz[order]
        ints = ints[order]
    rel = ints / mx
    norm = math.sqrt(float(np.dot(rel, rel)))
    if not (norm > 0.0):
        return None
    y = rel / norm
    return Vec(mz=mz, y=y, rel=rel)


def greedy_cosine(a: Optional[Vec], b: Optional[Vec], tol: float = DEFAULT_TOL) -> Tuple[float, List[Tuple[int, int]]]:
    """Exact port of similarity.ts greedy() + cosine()."""
    if a is None or b is None:
        return 0.0, []
    amz = a.mz
    bmz = b.mz
    ay = a.y
    by = b.y
    na = amz.size
    nb = bmz.size
    pairs_cand: List[Tuple[float, int, int]] = []
    j0 = 0
    for i in range(na):
        x = float(amz[i])
        lo = x - tol
        hi = x + tol
        while j0 < nb and bmz[j0] < lo:
            j0 += 1
        j = j0
        while j < nb and bmz[j] <= hi:
            pairs_cand.append((float(ay[i] * by[j]), i, j))
            j += 1
    if not pairs_cand:
        return 0.0, []
    # Exact same tie-break order as similarity.ts line 62:
    # q[0] - p[0] || q[1] - p[1] || q[2] - p[2]
    pairs_cand.sort(reverse=True)
    used_a = bytearray(na)
    used_b = bytearray(nb)
    dot = 0.0
    matched: List[Tuple[int, int]] = []
    for prod, i, j in pairs_cand:
        if used_a[i] or used_b[j]:
            continue
        used_a[i] = 1
        used_b[j] = 1
        dot += prod
        matched.append((i, j))
    return (1.0 if dot > 1.0 else dot), matched


def entropy_similarity(a: Optional[Vec], b: Optional[Vec], pairs: Sequence[Tuple[int, int]]) -> float:
    """Exact port of similarity.ts entropySimilarity()."""
    if a is None or b is None or not pairs:
        return 0.0
    sa = float(np.sum(a.y))
    sb = float(np.sum(b.y))
    if not (sa > 0.0 and sb > 0.0):
        return 0.0
    pa = a.y / sa
    pb = b.y / sb
    total = 0.0
    for i, j in pairs:
        x = float(pa[i])
        y = float(pb[j])
        xy = x + y
        if xy > 0.0:
            total += xy * math.log2(xy)
        if x > 0.0:
            total -= x * math.log2(x)
        if y > 0.0:
            total -= y * math.log2(y)
    val = total / 2.0
    if val < 0.0:
        return 0.0
    if val > 1.0:
        return 1.0
    return val


# ---------------------------------------------------------------------------
# Bundle + SQLite Loader (1:1 port of bundle.ts + library.ts)
# ---------------------------------------------------------------------------

@dataclass
class RefEntry:
    kind: str   # 'db' | 'std'
    index: int  # index in spec or std
    feat: int   # index in feat (-1 for std)
    mz: float
    rt: float
    core: bool


@dataclass
class SpectrumHit:
    kind: str
    index: int
    feat: int
    ppm: float
    cosine: float
    entropy: float
    matched: int
    pairs: List[Tuple[int, int]] = field(default_factory=list)
    # Sensitivity metrics populated on top hits if requested
    cosine_50: Optional[float] = None
    matched_50: Optional[int] = None


class LipidCatEngine:
    """Exact Lipid CAT v0.3.2 library & RT-free search/screen engine."""

    def __init__(self, bundle_path: str = DEFAULT_BUNDLE, sqlite_path: str = DEFAULT_SQLITE):
        self.bundle_path = bundle_path
        self.sqlite_path = sqlite_path
        with gzip.open(bundle_path, "rt", encoding="utf-8") as fh:
            raw = json.load(fh)
        if raw.get("schema") != 1:
            raise ValueError(f"Unsupported bundle schema: {raw.get('schema')}")

        self.version: str = raw["version"]
        self.counts: Dict[str, int] = raw["counts"]
        self.vocab: Dict[str, Any] = raw["vocab"]
        self.strings: List[str] = raw["strings"]

        # Compounds
        self.comp = raw["compounds"]
        # Features
        f = raw["features"]
        self.feat = f
        self.feat_id: List[str] = f["id"]
        self.feat_pol: List[int] = f["pol"]
        self.feat_mz = np.array([math.nan if v is None else v / 1e5 for v in f["mz"]], dtype=np.float64)
        self.feat_rt = np.array([math.nan if v is None else v / 1e3 for v in f["rt"]], dtype=np.float64)
        self.feat_comp: List[int] = f["comp"]
        self.feat_cont: List[int] = f["cont"]
        self.feat_action: List[int] = f["action"]
        self.feat_level: List[int] = f["level"]
        self.feat_grade: List[int] = f["grade"]
        self.feat_adduct: List[int] = f["adduct"]
        self.feat_conflict: List[int] = f["conflict"]
        self.n_feat = len(self.feat_id)

        # Spectra & Standards
        s = raw["spectra"]
        t = raw["standards"]
        self.spec = s
        self.std = t
        self.n_spec = len(s["id"])
        self.n_std = len(t["id"])
        self.spec_rt = np.array([math.nan if v is None else v / 1e3 for v in s["rt"]], dtype=np.float64)
        self.std_mz = np.array([math.nan if v is None else v / 1e5 for v in t["mz"]], dtype=np.float64)
        self.std_rt = np.array([math.nan if v is None else v / 1e3 for v in t["rt"]], dtype=np.float64)

        # Decode peak blocks (little-endian uint32)
        n_peaks_total = int(raw["peaks"]["count"])
        mz_bytes = base64.b64decode(raw["peaks"]["mz"])
        int_bytes = base64.b64decode(raw["peaks"]["intensity"])
        if len(mz_bytes) != n_peaks_total * 4 or len(int_bytes) != n_peaks_total * 4:
            raise ValueError("Damaged peak block in web bundle")
        self.peak_mz = np.frombuffer(mz_bytes, dtype="<u4").astype(np.float64) / 1e5
        self.peak_int = np.frombuffer(int_bytes, dtype="<u4").astype(np.float64) / 1e3

        lengths = list(s["n"]) + list(t["n"])
        peak_start = [0] * (len(lengths) + 1)
        acc = 0
        for idx, ln in enumerate(lengths):
            acc += ln
            peak_start[idx + 1] = acc
        if acc != n_peaks_total:
            raise ValueError(f"Peak count mismatch: {acc} != {n_peaks_total}")
        self.peak_start = peak_start

        # specStart offsets (features sorted grouping, exact port of offsets())
        spec_start = [0] * (self.n_feat + 1)
        for fi in s["feat"]:
            spec_start[fi + 1] += 1
        for g in range(self.n_feat):
            spec_start[g + 1] += spec_start[g]
        self.spec_start = spec_start

        # Build feature indices sorted by m/z per polarity
        self.feat_index_mz: List[np.ndarray] = []
        self.feat_index_id: List[List[int]] = []
        for pol in (0, 1):
            ids = [i for i in range(self.n_feat) if self.feat_pol[i] == pol]
            ids.sort(key=lambda i: (self.feat_mz[i], i))
            self.feat_index_mz.append(np.array([self.feat_mz[i] for i in ids], dtype=np.float64))
            self.feat_index_id.append(ids)

        # Build spectrum entries per polarity (excluding C_LowSignal), matching library.ts
        self.low_tier = self.vocab["tiers"].index("C_LowSignal")
        self.entries: List[List[RefEntry]] = [[], []]
        self.entry_mz: List[List[float]] = [[], []]
        for pol in (0, 1):
            out: List[RefEntry] = []
            for i in range(self.n_spec):
                fi = s["feat"][i]
                if self.feat_pol[fi] != pol or s["tier"][i] == self.low_tier:
                    continue
                out.append(
                    RefEntry(
                        kind="db",
                        index=i,
                        feat=fi,
                        mz=float(self.feat_mz[fi]),
                        rt=float(self.spec_rt[i]),
                        core=(s["core"][i] == 1),
                    )
                )
            for i in range(self.n_std):
                if t["pol"][i] != pol or t["tier"][i] == self.low_tier:
                    continue
                out.append(
                    RefEntry(
                        kind="std",
                        index=i,
                        feat=-1,
                        mz=float(self.std_mz[i]),
                        rt=float(self.std_rt[i]),
                        core=True,
                    )
                )
            out.sort(key=lambda e: (e.mz, e.index))
            self.entries[pol] = out
            self.entry_mz[pol] = [e.mz for e in out]

        self._vec_cache: Dict[Tuple[str, int, float], Optional[Vec]] = {}

        # Load enriched metadata from SQLite
        self.sql_feat_meta: Dict[str, Dict[str, Any]] = {}
        self.sql_spec_meta: Dict[str, Dict[str, Any]] = {}
        if sqlite_path and os.path.exists(sqlite_path):
            self._load_sqlite_metadata(sqlite_path)

    def _load_sqlite_metadata(self, sqlite_path: str) -> None:
        con = sqlite3.connect(sqlite_path)
        con.row_factory = sqlite3.Row
        q_feat = """
            SELECT f.feature_id, f.compound_id, f.polarity, f.containers_list, f.n_containers,
                   f.is_cross_container, f.canonical_mz, f.adduct, f.canonical_rt_dionex_min,
                   f.recommended_action, f.schymanski_level, f.quality_grade,
                   f.is_endogenous_lipid_mimic, f.solvent_overlap_flag, f.elution_profile,
                   f.blank_evidence_tier, f.ms2_conflict_flag, f.sirius_canopus_class,
                   f.annotation_rationale, f.platforms_list,
                   c.structural_name, c.formula, c.chemical_class, c.smiles, c.inchikey,
                   c.homologue_series_id
            FROM features f
            LEFT JOIN compounds c ON f.compound_id = c.compound_id
        """
        for row in con.execute(q_feat):
            self.sql_feat_meta[row["feature_id"]] = dict(row)
        q_spec = """
            SELECT spectrum_id, feature_id, instrument, acq_mode, collision_energy,
                   quality_tier, precursor_purity, ms2_snr, n_peaks, ms2_conflict_flag
            FROM spectra
        """
        for row in con.execute(q_spec):
            self.sql_spec_meta[row["spectrum_id"]] = dict(row)
        con.close()

    def peaks_of(self, kind: str, index: int) -> Tuple[np.ndarray, np.ndarray]:
        k = index if kind == "db" else self.n_spec + index
        a = self.peak_start[k]
        b = self.peak_start[k + 1]
        return self.peak_mz[a:b], self.peak_int[a:b]

    def vector(self, e: RefEntry, min_mz: float) -> Optional[Vec]:
        key = (e.kind, e.index, min_mz)
        if key not in self._vec_cache:
            pmz, pint = self.peaks_of(e.kind, e.index)
            self._vec_cache[key] = prepare(pmz, pint, e.mz, min_mz)
        return self._vec_cache[key]

    def spectra_of(self, feat_idx: int) -> List[RefEntry]:
        out: List[RefEntry] = []
        s = self.spec
        for i in range(self.spec_start[feat_idx], self.spec_start[feat_idx + 1]):
            if s["tier"][i] == self.low_tier:
                continue
            out.append(
                RefEntry(
                    kind="db",
                    index=i,
                    feat=feat_idx,
                    mz=float(self.feat_mz[feat_idx]),
                    rt=float(self.spec_rt[i]),
                    core=(s["core"][i] == 1),
                )
            )
        return out

    def near(self, pol: int, mz: float, ppm: float) -> List[RefEntry]:
        """Exact port of library.ts near()."""
        d = mz * ppm * 1e-6
        mzs = self.entry_mz[pol]
        entries = self.entries[pol]
        lo = bisect.bisect_left(mzs, mz - d)
        hi_val = mz + d
        out: List[RefEntry] = []
        n = len(mzs)
        i = lo
        while i < n and mzs[i] <= hi_val:
            out.append(entries[i])
            i += 1
        return out

    # ---- Metadata helpers ----

    def feat_containers_list(self, feat_idx: int) -> List[str]:
        mask = self.feat_cont[feat_idx]
        return [c for k, c in enumerate(self.vocab["containers"]) if mask & (1 << k)]

    def feat_info(self, feat_idx: int) -> Dict[str, Any]:
        fid = self.feat_id[feat_idx]
        ci = self.feat_comp[feat_idx]
        name = self.strings[self.comp["name"][ci]] or "Unknown"
        short = self.strings[self.comp["short"][ci]] or name
        formula = self.strings[self.comp["formula"][ci]] or ""
        cat_obj = self.vocab["categories"][self.comp["cat"][ci]]
        cls_name = self.vocab["classes"][self.comp["cls"][ci]] if self.comp["cls"][ci] >= 0 else ""
        adduct = self.vocab["adducts"][self.feat_adduct[feat_idx]]
        action = self.vocab["actions"][self.feat_action[feat_idx]]
        level = self.vocab["levels"][self.feat_level[feat_idx]]
        grade = self.vocab["grades"][self.feat_grade[feat_idx]]
        containers = self.feat_containers_list(feat_idx)
        sql = self.sql_feat_meta.get(fid, {})
        return {
            "feature_id": fid,
            "compound_id": sql.get("compound_id", self.comp["id"][ci]),
            "name": name,
            "short_name": short,
            "formula": formula,
            "adduct": adduct,
            "category_code": cat_obj["code"],
            "category_label": cat_obj["label"],
            "chemical_class": sql.get("chemical_class") or cls_name,
            "sirius_canopus_class": sql.get("sirius_canopus_class") or "",
            "action": action,
            "action_idx": self.feat_action[feat_idx],
            "level": level,
            "grade": grade,
            "containers": containers,
            "containers_str": "+".join(containers),
            "n_containers": len(containers),
            "db_mz": float(self.feat_mz[feat_idx]),
            "db_rt": float(self.feat_rt[feat_idx]) if not math.isnan(self.feat_rt[feat_idx]) else None,
            "elution_profile": sql.get("elution_profile") or "",
            "ms2_conflict": bool(self.feat_conflict[feat_idx]),
            "is_lipid_mimic": self.feat_action[feat_idx] == ACTION_LIPID,
        }

    def std_info(self, std_idx: int) -> Dict[str, Any]:
        st = self.std
        name = self.strings[st["name"][std_idx]]
        adduct = self.vocab["adducts"][st["adduct"][std_idx]]
        formula = self.strings[st["formula"][std_idx]]
        return {
            "feature_id": st["id"][std_idx],
            "compound_id": st["id"][std_idx],
            "name": f"{name} [Level 1 Standard]",
            "short_name": name,
            "formula": formula,
            "adduct": adduct,
            "category_code": "standard",
            "category_label": "Authentic Standard (L1)",
            "chemical_class": "Level1_Authentic_Standard",
            "sirius_canopus_class": "",
            "action": "EXCLUDE_CONFIRMED_EXOGENOUS",
            "action_idx": ACTION_EXOGENOUS,
            "level": "Level_1",
            "grade": "A",
            "containers": ["AuthenticStandard"],
            "containers_str": "AuthenticStandard",
            "n_containers": 0,
            "db_mz": float(self.std_mz[std_idx]),
            "db_rt": float(self.std_rt[std_idx]) if not math.isnan(self.std_rt[std_idx]) else None,
            "elution_profile": "chromatographic_peak",
            "ms2_conflict": False,
            "is_lipid_mimic": False,
        }

    def hit_info(self, hit: SpectrumHit) -> Dict[str, Any]:
        if hit.kind == "db":
            info = self.feat_info(hit.feat)
            info["spectrum_id"] = self.spec["id"][hit.index]
            info["spec_tier"] = self.vocab["tiers"][self.spec["tier"][hit.index]]
            info["spec_inst"] = self.vocab["instruments"][self.spec["inst"][hit.index]]
            info["spec_ce"] = self.vocab["energies"][self.spec["ce"][hit.index]]
            return info
        info = self.std_info(hit.index)
        info["spectrum_id"] = self.std["id"][hit.index]
        info["spec_tier"] = self.vocab["tiers"][self.std["tier"][hit.index]]
        info["spec_inst"] = self.vocab["instruments"][self.std["inst"][hit.index]]
        info["spec_ce"] = self.vocab["energies"][self.std["ce"][hit.index]]
        return info

    # ---- Exact Spectrum Search (search.ts) ----

    def search_one(
        self,
        q: QuerySpectrum,
        pol: Optional[int] = None,
        ppm: float = DEFAULT_PPM,
        tol: float = DEFAULT_TOL,
        min_mz: float = 85.0,
        scope: str = "extended",
        include_std: bool = True,
    ) -> Dict[str, Any]:
        """Exact port of search.ts searchOne() + judge()."""
        use_pol = q.pol if q.pol is not None else (0 if pol is None else pol)
        vq = prepare(q.peaks_mz, q.peaks_int, q.mz, min_mz)
        best: Dict[str, SpectrumHit] = {}
        st = self.std

        for e in self.near(use_pol, q.mz, ppm):
            if scope == "core" and not e.core:
                continue
            if not include_std and e.kind == "std":
                continue
            vr = self.vector(e, min_mz)
            score, pairs = greedy_cosine(vq, vr, tol)
            ent = entropy_similarity(vq, vr, pairs)
            hit = SpectrumHit(
                kind=e.kind,
                index=e.index,
                feat=e.feat,
                ppm=((q.mz - e.mz) / e.mz) * 1e6,
                cosine=score,
                entropy=ent,
                matched=len(pairs),
                pairs=pairs,
            )
            if e.kind == "db":
                key = f"f{e.feat}"
            else:
                key = f"s{st['name'][e.index]}|{st['adduct'][e.index]}|{st['iso'][e.index]}"
            old = best.get(key)
            if old is None or hit.cosine > old.cosine:
                best[key] = hit

        hits = sorted(
            best.values(),
            key=lambda h: (-h.cosine, -h.entropy, abs(h.ppm)),
        )
        verdict, decisive = self._judge_search(hits)
        return {
            "verdict": verdict,
            "decisive": decisive,
            "hits": hits[:50],
            "candidates": len(hits),
            "usable": int(vq.mz.size) if vq is not None else 0,
            "pol": use_pol,
            "vq": vq,
        }

    def _judge_search(self, hits: List[SpectrumHit]) -> Tuple[str, int]:
        good = [h for h in hits if h.cosine >= MATCH]
        if good:
            for idx, h in enumerate(good):
                if h.kind == "db" and self.feat_action[h.feat] == ACTION_LIPID:
                    return "flag", idx
            return "remove", 0
        if hits and hits[0].cosine >= WEAK:
            return "review", 0
        return "keep", -1

    def overlapping_fragments(
        self, q: QuerySpectrum, hit: SpectrumHit, min_mz: float = 85.0, top_k: int = 8
    ) -> List[Dict[str, float]]:
        """Return top overlapping fragment pairs (sorted by product contribution)."""
        vq = prepare(q.peaks_mz, q.peaks_int, q.mz, min_mz)
        e_mz = float(self.feat_mz[hit.feat]) if hit.kind == "db" else float(self.std_mz[hit.index])
        ref_entry = RefEntry(kind=hit.kind, index=hit.index, feat=hit.feat, mz=e_mz, rt=0.0, core=True)
        vr = self.vector(ref_entry, min_mz)
        if vq is None or vr is None or not hit.pairs:
            return []
        rows = []
        for i, j in hit.pairs:
            contrib = float(vq.y[i] * vr.y[j])
            rows.append(
                {
                    "q_mz": round(float(vq.mz[i]), 4),
                    "ref_mz": round(float(vr.mz[j]), 4),
                    "dmz_mda": round(float((vq.mz[i] - vr.mz[j]) * 1000.0), 2),
                    "q_rel": round(float(vq.rel[i]), 3),
                    "ref_rel": round(float(vr.rel[j]), 3),
                    "contrib": round(contrib, 4),
                }
            )
        rows.sort(key=lambda r: -r["contrib"])
        return rows[:top_k]

    # ---- Exact Feature Table Screening (screen.ts) ----

    def screen_rows(
        self,
        rows: Sequence[Dict[str, Any]],
        pol: int,
        ppm: float = DEFAULT_PPM,
        containers_mask: int = 0,
        min_mz: float = 85.0,
        tol: float = DEFAULT_TOL,
    ) -> Dict[str, Any]:
        """
        Exact port of screen.ts screen().
        Each row dict has:
          mz: float
          label: str
          name: str (optional, '')
          pol: int (-1 if unspecified, 0=Pos, 1=Neg)
          ms2: List[Tuple[np.ndarray, np.ndarray]] (zero or more spectra linked to row)
        """
        t0 = time.perf_counter()
        n = len(rows)
        pols = [r.get("pol", -1) for r in rows]
        mixed = (0 in pols) and (1 in pols)

        ix_mz = self.feat_index_mz[pol]
        ix_feat = self.feat_index_id[pol]

        results: List[Dict[str, Any]] = []
        with_ms2 = 0
        other_pol = 0
        unproven = 0
        unmatched_mzs: List[float] = []

        for i, row in enumerate(rows):
            mz = float(row.get("mz", math.nan))
            label = str(row.get("label", i + 1))
            name = str(row.get("name", "") or "")
            rpol = int(row.get("pol", -1))

            rec: Dict[str, Any] = {
                "row_idx": i,
                "label": label,
                "name": name,
                "mz": mz,
                "verdict": VERDICT_KEEP,
                "verdict_name": "keep",
                "evidence": EVIDENCE_NONE,
                "reason": REASON_NONE,
                "reason_name": "",
                "feat": -1,
                "spec_idx": -1,
                "ppm": math.nan,
                "cosine": math.nan,
                "matched": 0,
                "candidates": 0,
                "has_ms2": False,
            }

            if not (mz > 0):
                rec["reason"] = REASON_NO_MZ
                rec["reason_name"] = REASON_NAMES[REASON_NO_MZ]
                results.append(rec)
                continue

            if mixed and rpol == (1 - pol):
                rec["reason"] = REASON_OTHER_POL
                rec["reason_name"] = REASON_NAMES[REASON_OTHER_POL]
                other_pol += 1
                results.append(rec)
                continue

            vecs: List[Vec] = []
            for pmz, pint in row.get("ms2", []):
                v = prepare(pmz, pint, mz, min_mz)
                if v is not None:
                    vecs.append(v)
            if vecs:
                with_ms2 += 1
                rec["has_ms2"] = True

            # candidates() exact port
            d = mz * ppm * 1.01e-6
            lo = int(np.searchsorted(ix_mz, mz - d, side="left"))
            hi = int(np.searchsorted(ix_mz, mz + d, side="right"))
            all_cands: List[Dict[str, Any]] = []
            for k in range(lo, hi):
                fi = ix_feat[k]
                other = (containers_mask != 0) and not (self.feat_cont[fi] & containers_mask)
                if other and self.feat_action[fi] != ACTION_LIPID:
                    continue
                fmz = float(ix_mz[k])
                dppm = ((mz - fmz) / fmz) * 1e6
                if abs(dppm) > ppm:
                    continue
                spectra = [e for e in self.spectra_of(fi) if self.vector(e, min_mz) is not None] if vecs else []
                cos = 0.0 if spectra else math.nan
                best_matched = 0
                best_spec_idx = -1
                best_pairs: List[Tuple[int, int]] = []
                best_qvec_idx = -1
                for e in spectra:
                    vr = self.vector(e, min_mz)
                    for qi, vq in enumerate(vecs):
                        sc, prs = greedy_cosine(vq, vr, tol)
                        if sc > cos or best_spec_idx < 0:
                            cos = sc
                            best_matched = len(prs)
                            best_spec_idx = e.index
                            best_pairs = prs
                            best_qvec_idx = qi
                ev = EVIDENCE_MSMS if (not math.isnan(cos) and cos >= MATCH) else EVIDENCE_MZ
                all_cands.append(
                    {
                        "feat": fi,
                        "ppm": dppm,
                        "cos": cos,
                        "matched": best_matched,
                        "spec_idx": best_spec_idx,
                        "pairs": best_pairs,
                        "qvec_idx": best_qvec_idx,
                        "evidence": ev,
                        "other": other,
                        "blind": bool(vecs) and not spectra,
                    }
                )

            def _cand_key(c: Dict[str, Any]) -> Tuple[int, float, float]:
                cr = c["cos"] if (not math.isnan(c["cos"]) and c["cos"] >= WEAK) else -1.0
                return (-c["evidence"], -cr, abs(c["ppm"]))

            all_cands.sort(key=_cand_key)
            cands = [c for c in all_cands if not c["other"]]
            rec["candidates"] = len(cands)

            if not cands:
                unmatched_mzs.append(mz)
                results.append(rec)
                continue

            best = cands[0]
            named = is_named(name)
            verdict, reason, pick = self._decide_screen(cands, named)
            if verdict == VERDICT_REMOVE and len(all_cands) > len(cands):
                verdict, reason, pick = self._decide_screen(all_cands, named)

            rec["verdict"] = verdict
            rec["verdict_name"] = VERDICT_NAMES[verdict]
            rec["evidence"] = pick["evidence"]
            rec["reason"] = reason
            rec["reason_name"] = REASON_NAMES[reason]
            rec["feat"] = pick["feat"]
            rec["spec_idx"] = pick["spec_idx"]
            rec["ppm"] = pick["ppm"]
            rec["cosine"] = pick["cos"]
            rec["matched"] = pick["matched"]
            if pick["evidence"] == EVIDENCE_MZ:
                unproven += 1
            results.append(rec)

        # chanceRate() exact port
        chance = self._chance_rate(pol, ppm, containers_mask, unmatched_mzs, unproven)
        counts = Counter(r["verdict_name"] for r in results)
        return {
            "rows": n,
            "with_ms2": with_ms2,
            "other_pol": other_pol,
            "unproven": unproven,
            "chance": chance,
            "counts": {k: counts.get(k, 0) for k in VERDICT_NAMES},
            "ms": (time.perf_counter() - t0) * 1000.0,
            "results": results,
        }

    def _decide_screen(self, cands: List[Dict[str, Any]], named: bool) -> Tuple[int, int, Dict[str, Any]]:
        best = cands[0]
        if best["evidence"] == EVIDENCE_MSMS:
            for c in cands:
                if self.feat_action[c["feat"]] == ACTION_LIPID and c["evidence"] == EVIDENCE_MSMS:
                    return VERDICT_FLAG, REASON_LIPID, c
            if named:
                return VERDICT_REVIEW, REASON_NAMED, best
            return VERDICT_REMOVE, REASON_MSMS, best
        if not math.isnan(best["cos"]) and best["cos"] >= WEAK:
            return VERDICT_REVIEW, REASON_WEAK_MSMS, best
        if best["blind"]:
            return VERDICT_REVIEW, REASON_NO_ENTRY_MSMS, best
        if not math.isnan(best["cos"]) and best["cos"] < WEAK:
            return VERDICT_REVIEW, REASON_MSMS_DISAGREES, best
        if self.feat_grade[best["feat"]] == GRADE_D:
            for c in cands:
                if self.feat_grade[c["feat"]] != GRADE_D:
                    return VERDICT_REVIEW, REASON_MZ_ONLY, c
            return VERDICT_REVIEW, REASON_NO_ENTRY_MSMS, best
        return VERDICT_REVIEW, REASON_MZ_ONLY, best

    def _chance_rate(
        self, pol: int, ppm: float, containers_mask: int, unmatched_mzs: List[float], unproven: int
    ) -> float:
        ix_mz = self.feat_index_mz[pol]
        ix_feat = self.feat_index_id[pol]

        def hit(mz: float) -> bool:
            d = mz * ppm * 1.01e-6
            lo = int(np.searchsorted(ix_mz, mz - d, side="left"))
            hi = int(np.searchsorted(ix_mz, mz + d, side="right"))
            for k in range(lo, hi):
                fi = ix_feat[k]
                if containers_mask and not (self.feat_cont[fi] & containers_mask):
                    continue
                if abs(((mz - float(ix_mz[k])) / float(ix_mz[k])) * 1e6) <= ppm:
                    return True
            return False

        total = 0.0
        n_shifts = len(MZ_SHIFTS)
        for mz in unmatched_mzs:
            hits = 0
            for s in MZ_SHIFTS:
                if hit(mz * (1.0 + s * ppm * 1e-6)):
                    hits += 1
            if hits > 0:
                total += 1.0 if hits == n_shifts else min(1.0, hits / (n_shifts - hits))
        return min(float(unproven), total)


# ---------------------------------------------------------------------------
# File Parsers: MGF, MSP, mzML, Feature Tables
# ---------------------------------------------------------------------------

def _open_text(path: str):
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def _open_binary(path: str):
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def _field_key(name: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", name.upper())


def _first_float(text: Optional[str]) -> float:
    if not text:
        return math.nan
    m = re.match(r"^\s*(-?\d+(?:[.,]\d+)?(?:[eE][+-]?\d+)?)", text)
    if not m:
        return math.nan
    val = m.group(1)
    if "," in val and "." not in val:
        val = val.replace(",", ".")
    try:
        return float(val)
    except ValueError:
        return math.nan


def _parse_peak_tokens(line: str, mz_list: List[float], int_list: List[float]) -> None:
    """Parse one peak line (supports 'mz int', 'mz\\tint', 'mz int; mz int', 'mz:int ...')."""
    s = line.strip()
    if not s or not s[0].isdigit():
        return
    # Fast path: two numbers separated by space/tab
    parts = s.split()
    if len(parts) == 2 and ":" not in parts[0]:
        try:
            m = float(parts[0])
            v = float(parts[1])
            if m > 0.0 and v > 0.0:
                mz_list.append(m)
                int_list.append(v)
            return
        except ValueError:
            pass
    # Inline mz:int format
    if ":" in s:
        for tok in re.split(r"[\s;|,]+", s):
            if ":" in tok:
                a, b = tok.split(":", 1)
                try:
                    m, v = float(a), float(b)
                    if m > 0.0 and v > 0.0:
                        mz_list.append(m)
                        int_list.append(v)
                except ValueError:
                    pass
        return
    # Semicolon-separated pairs or annotated peaks (e.g. '147.04 100 "annotation"; 185.0 50')
    cleaned = re.sub(r'"[^"]*"', " ", s)
    chunks = re.split(r"[;|]", cleaned) if (";" in cleaned or "|" in cleaned) else [cleaned]
    for ch in chunks:
        toks = re.split(r"[\s,]+", ch.strip())
        if len(toks) >= 2:
            try:
                m = float(toks[0])
                v = float(toks[1])
                if m > 0.0 and v > 0.0 and m < 10000.0:
                    mz_list.append(m)
                    int_list.append(v)
            except ValueError:
                pass


def parse_mgf(
    path: str,
    default_pol: Optional[int] = None,
    sample_group: str = "",
) -> Tuple[List[QuerySpectrum], Dict[str, Any]]:
    spectra: List[QuerySpectrum] = []
    skipped = 0
    meta: Optional[Dict[str, str]] = None
    mzs: List[float] = []
    ints: List[float] = []
    src = os.path.basename(path)

    with _open_text(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            up = line.upper()
            if up == "BEGIN IONS":
                meta = {}
                mzs = []
                ints = []
            elif up == "END IONS":
                m = meta or {}
                mz = _first_float(m.get("PEPMASS") or m.get("PRECURSORMZ"))
                mslvl = (m.get("MSLEVEL") or "").strip()
                is_ms1 = bool(re.match(r"^(ms)?1(\.0+)?$", mslvl, re.IGNORECASE))
                if not math.isnan(mz) and mz > 0 and mzs and not is_ms1:
                    pol = (
                        polarity_of_text(m.get("IONMODE"))
                        if m.get("IONMODE")
                        else None
                    )
                    if pol is None:
                        pol = polarity_of_text(m.get("ADDUCT") or m.get("ION"))
                    if pol is None:
                        pol = polarity_of_text(m.get("CHARGE"))
                    if pol is None:
                        pol = default_pol
                    rt_sec = _first_float(m.get("RTINSECONDS"))
                    rt_min = _first_float(m.get("RTINMINUTES"))
                    if not math.isnan(rt_sec) and rt_sec > 0:
                        rt = rt_sec / 60.0
                    elif not math.isnan(rt_min) and rt_min > 0:
                        rt = rt_min
                    else:
                        rt = None
                    # Optional precursor intensity as second token in PEPMASS
                    pint = None
                    pepmass_str = (m.get("PEPMASS") or "").strip().split()
                    if len(pepmass_str) >= 2:
                        v = _first_float(pepmass_str[1])
                        if not math.isnan(v):
                            pint = v
                    key = m.get("FEATUREID") or m.get("SCANS")
                    title = (
                        m.get("TITLE")
                        or m.get("NAME")
                        or m.get("COMPOUNDNAME")
                        or (f"Feature {m['FEATUREID']}" if "FEATUREID" in m else None)
                        or (f"Scan {m['SCANS']}" if "SCANS" in m else f"Spectrum {len(spectra) + 1}")
                    )
                    spectra.append(
                        QuerySpectrum(
                            title=title,
                            mz=mz,
                            pol=pol,
                            rt=rt,
                            peaks_mz=np.array(mzs, dtype=np.float64),
                            peaks_int=np.array(ints, dtype=np.float64),
                            key=key,
                            source_file=src,
                            sample_group=sample_group,
                            precursor_intensity=pint,
                        )
                    )
                else:
                    skipped += 1
                meta = None
            elif meta is not None:
                eq = line.find("=")
                if eq > 0 and not line[0].isdigit():
                    meta[_field_key(line[:eq])] = line[eq + 1 :].strip()
                else:
                    _parse_peak_tokens(line, mzs, ints)

    stats = {
        "file": src,
        "format": "mgf",
        "spectra_parsed": len(spectra),
        "skipped": skipped,
        "pos": sum(1 for s in spectra if s.pol == 0),
        "neg": sum(1 for s in spectra if s.pol == 1),
        "unknown_pol": sum(1 for s in spectra if s.pol is None),
    }
    return spectra, stats


def parse_msp(
    path: str,
    default_pol: Optional[int] = None,
    sample_group: str = "",
) -> Tuple[List[QuerySpectrum], Dict[str, Any]]:
    spectra: List[QuerySpectrum] = []
    skipped = 0
    meta: Dict[str, str] = {}
    mzs: List[float] = []
    ints: List[float] = []
    in_peaks = False
    src = os.path.basename(path)

    kv_re = re.compile(r"^([A-Za-z][\w /$#-]*?)\s*:\s*(.*)$")

    def flush():
        nonlocal meta, mzs, ints, in_peaks, skipped
        if not meta and not mzs:
            return
        mz = _first_float(meta.get("PRECURSORMZ") or meta.get("PEPMASS"))
        mslvl = (meta.get("MSLEVEL") or meta.get("SPECTRUMTYPE") or "").strip()
        is_ms1 = bool(re.match(r"^(ms)?1(\.0+)?$", mslvl, re.IGNORECASE))
        if not math.isnan(mz) and mz > 0 and mzs and not is_ms1:
            pol = polarity_of_text(meta.get("IONMODE"))
            if pol is None:
                pol = polarity_of_text(meta.get("PRECURSORTYPE"))
            if pol is None:
                pol = polarity_of_text(meta.get("ADDUCT"))
            if pol is None:
                pol = default_pol
            rt_raw = (meta.get("RETENTIONTIME") or meta.get("RT") or "").strip()
            rt_val = _first_float(rt_raw)
            if not math.isnan(rt_val) and rt_val > 0:
                if re.search(r"\d\s*s(ec|econds?)?$", rt_raw, re.IGNORECASE):
                    rt = rt_val / 60.0
                else:
                    rt = rt_val
            else:
                rt = None
            key = meta.get("FEATUREID") or meta.get("SCANNUMBER") or meta.get("SCANS") or meta.get("ALIGNMENTID")
            spectra.append(
                QuerySpectrum(
                    title=meta.get("NAME") or f"Spectrum {len(spectra) + 1}",
                    mz=mz,
                    pol=pol,
                    rt=rt,
                    peaks_mz=np.array(mzs, dtype=np.float64),
                    peaks_int=np.array(ints, dtype=np.float64),
                    key=key,
                    source_file=src,
                    sample_group=sample_group,
                )
            )
        else:
            skipped += 1
        meta = {}
        mzs = []
        ints = []
        in_peaks = False

    with _open_text(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                if in_peaks:
                    flush()
                continue
            m = kv_re.match(line)
            if m and not line[0].isdigit():
                key = _field_key(m.group(1))
                if key == "NAME" and in_peaks:
                    flush()
                if key == "NUMPEAKS":
                    in_peaks = True
                else:
                    meta[key] = m.group(2).strip()
            elif in_peaks:
                _parse_peak_tokens(line, mzs, ints)
    flush()

    stats = {
        "file": src,
        "format": "msp",
        "spectra_parsed": len(spectra),
        "skipped": skipped,
        "pos": sum(1 for s in spectra if s.pol == 0),
        "neg": sum(1 for s in spectra if s.pol == 1),
        "unknown_pol": sum(1 for s in spectra if s.pol is None),
    }
    return spectra, stats


def _local_tag(tag: str) -> str:
    if "}" in tag:
        return tag.split("}", 1)[1]
    return tag


def _decode_mzml_binary(
    b64_text: str,
    dtype_code: str,
    compressed: bool,
    compression_type: str = "",
) -> np.ndarray:
    if not b64_text or not b64_text.strip():
        return np.empty(0, dtype=np.float64)
    raw = base64.b64decode(b64_text.strip())
    if not raw:
        return np.empty(0, dtype=np.float64)
    if compression_type.startswith("numpress"):
        raise NotImplementedError(f"MS-Numpress compression ({compression_type}) not decoded by pure stdlib parser")
    if compressed:
        raw = zlib.decompress(raw)
    if dtype_code == "f32":
        return np.frombuffer(raw, dtype="<f4").astype(np.float64)
    if dtype_code == "f64":
        return np.frombuffer(raw, dtype="<f8").astype(np.float64)
    if dtype_code == "i32":
        return np.frombuffer(raw, dtype="<i4").astype(np.float64)
    if dtype_code == "i64":
        return np.frombuffer(raw, dtype="<i8").astype(np.float64)
    raise ValueError(f"Unsupported mzML binary dtype: {dtype_code}")


def parse_mzml(
    path: str,
    default_pol: Optional[int] = None,
    sample_group: str = "",
    max_spectra: Optional[int] = None,
    centroid_profile: bool = True,
) -> Tuple[List[QuerySpectrum], Dict[str, Any]]:
    """
    Streaming pure-Python mzML parser (stdlib xml.etree.ElementTree + base64 + zlib + struct/numpy).
    Handles:
      - referenceableParamGroup / referenceableParamGroupRef
      - 32-bit & 64-bit float (MS:1000521, MS:1000523) and 32/64-bit int
      - zlib-compressed (MS:1000574) & uncompressed (MS:1000576)
      - ms level=2 (MS:1000511)
      - positive (MS:1000130) & negative (MS:1000129) scan polarity
      - selected ion m/z (MS:1000744) with fallback to isolation window target m/z (MS:1000827)
      - scan start time (MS:1000016) in minutes (UO:0000031) or seconds (UO:0000010)
    """
    spectra: List[QuerySpectrum] = []
    ref_groups: Dict[str, List[Tuple[str, str, str]]] = {}
    src = os.path.basename(path)

    total_scans = 0
    ms1_scans = 0
    ms2_scans = 0
    ms2_empty = 0
    ms2_no_prec = 0
    centroid_cnt = 0
    profile_cnt = 0
    numpress_errors = 0

    def collect_cv(elem: ET.Element) -> List[Tuple[str, str, str]]:
        out: List[Tuple[str, str, str]] = []
        for child in elem:
            lt = _local_tag(child.tag)
            if lt == "cvParam":
                out.append(
                    (
                        child.attrib.get("accession", ""),
                        child.attrib.get("value", ""),
                        child.attrib.get("unitAccession", ""),
                    )
                )
            elif lt == "referenceableParamGroupRef":
                ref_id = child.attrib.get("ref", "")
                if ref_id in ref_groups:
                    out.extend(ref_groups[ref_id])
        return out

    with _open_binary(path) as fh:
        context = ET.iterparse(fh, events=("end",))
        for _event, elem in context:
            lt = _local_tag(elem.tag)
            if lt == "referenceableParamGroup":
                gid = elem.attrib.get("id", "")
                cvs = []
                for child in elem:
                    if _local_tag(child.tag) == "cvParam":
                        cvs.append(
                            (
                                child.attrib.get("accession", ""),
                                child.attrib.get("value", ""),
                                child.attrib.get("unitAccession", ""),
                            )
                        )
                if gid:
                    ref_groups[gid] = cvs
                elem.clear()
                continue

            if lt != "spectrum":
                continue

            total_scans += 1
            spec_cvs = collect_cv(elem)
            ms_level = None
            pol = None
            rep = ""
            for acc, val, _uacc in spec_cvs:
                if acc == "MS:1000511":
                    ms_level = val
                elif acc == "MS:1000130":
                    pol = 0
                elif acc == "MS:1000129":
                    pol = 1
                elif acc == "MS:1000127":
                    rep = "centroid"
                elif acc == "MS:1000128":
                    rep = "profile"

            if ms_level == "1":
                ms1_scans += 1
                elem.clear()
                continue
            if ms_level != "2":
                elem.clear()
                continue

            ms2_scans += 1
            if rep == "centroid":
                centroid_cnt += 1
            elif rep == "profile":
                profile_cnt += 1

            # Extract RT from scanList/scan
            rt_min: Optional[float] = None
            prec_mz: Optional[float] = None
            iso_target_mz: Optional[float] = None
            prec_int: Optional[float] = None
            mz_arr: Optional[np.ndarray] = None
            int_arr: Optional[np.ndarray] = None

            for child in elem:
                clt = _local_tag(child.tag)
                if clt == "scanList":
                    for scan in child:
                        if _local_tag(scan.tag) == "scan":
                            for acc, val, uacc in collect_cv(scan):
                                if acc == "MS:1000016":
                                    v = _first_float(val)
                                    if not math.isnan(v):
                                        if uacc == "UO:0000010":  # second
                                            rt_min = v / 60.0
                                        else:
                                            rt_min = v
                elif clt == "precursorList":
                    for prec in child:
                        if _local_tag(prec.tag) != "precursor":
                            continue
                        for pchild in prec:
                            plt = _local_tag(pchild.tag)
                            if plt == "isolationWindow":
                                for acc, val, _ in collect_cv(pchild):
                                    if acc == "MS:1000827":
                                        v = _first_float(val)
                                        if not math.isnan(v):
                                            iso_target_mz = v
                            elif plt == "selectedIonList":
                                for sion in pchild:
                                    if _local_tag(sion.tag) == "selectedIon":
                                        for acc, val, _ in collect_cv(sion):
                                            if acc == "MS:1000744" and prec_mz is None:
                                                v = _first_float(val)
                                                if not math.isnan(v):
                                                    prec_mz = v
                                            elif acc == "MS:1000042" and prec_int is None:
                                                v = _first_float(val)
                                                if not math.isnan(v):
                                                    prec_int = v
                elif clt == "binaryDataArrayList":
                    for bda in child:
                        if _local_tag(bda.tag) != "binaryDataArray":
                            continue
                        b_cvs = collect_cv(bda)
                        arr_kind = ""
                        dtype_code = "f64"
                        compressed = False
                        comp_type = ""
                        for acc, _val, _ in b_cvs:
                            if acc == "MS:1000514":
                                arr_kind = "mz"
                            elif acc == "MS:1000515":
                                arr_kind = "int"
                            elif acc == "MS:1000521":
                                dtype_code = "f32"
                            elif acc == "MS:1000523":
                                dtype_code = "f64"
                            elif acc == "MS:1000519":
                                dtype_code = "i32"
                            elif acc == "MS:1000522":
                                dtype_code = "i64"
                            elif acc == "MS:1000574":
                                compressed = True
                            elif acc == "MS:1000576":
                                compressed = False
                            elif acc in ("MS:1002312", "MS:1002313", "MS:1002314", "MS:1002746", "MS:1002747", "MS:1002748"):
                                comp_type = f"numpress:{acc}"
                        if arr_kind not in ("mz", "int"):
                            continue
                        btext = ""
                        for bc in bda:
                            if _local_tag(bc.tag) == "binary" and bc.text:
                                btext = bc.text
                                break
                        try:
                            arr = _decode_mzml_binary(btext, dtype_code, compressed, comp_type)
                        except NotImplementedError:
                            numpress_errors += 1
                            arr = np.empty(0, dtype=np.float64)
                        if arr_kind == "mz":
                            mz_arr = arr
                        else:
                            int_arr = arr

            if prec_mz is None:
                prec_mz = iso_target_mz
            if prec_mz is None or not (prec_mz > 0):
                ms2_no_prec += 1
                elem.clear()
                continue
            if mz_arr is None or int_arr is None or mz_arr.size == 0 or mz_arr.size != int_arr.size:
                ms2_empty += 1
                elem.clear()
                continue

            # Filter zero/negative intensity peaks
            valid = (mz_arr > 0.0) & (int_arr > 0.0)
            if not np.any(valid):
                ms2_empty += 1
                elem.clear()
                continue
            mz_arr = mz_arr[valid]
            int_arr = int_arr[valid]

            # If profile MS2, perform simple local-maximum centroiding so cosine isn't distorted by profile width
            if rep == "profile" and centroid_profile and mz_arr.size >= 3:
                is_max = np.zeros(mz_arr.size, dtype=bool)
                is_max[1:-1] = (int_arr[1:-1] >= int_arr[:-2]) & (int_arr[1:-1] > int_arr[2:])
                is_max[0] = int_arr[0] > int_arr[1]
                is_max[-1] = int_arr[-1] > int_arr[-2]
                if np.any(is_max):
                    mz_arr = mz_arr[is_max]
                    int_arr = int_arr[is_max]

            scan_id = elem.attrib.get("id", f"index={elem.attrib.get('index', total_scans)}")
            # Try to extract scan number for linking
            m_scan = re.search(r"scan=(\d+)", scan_id)
            key = m_scan.group(1) if m_scan else elem.attrib.get("index")
            spectra.append(
                QuerySpectrum(
                    title=f"{src} | {scan_id}",
                    mz=prec_mz,
                    pol=pol if pol is not None else default_pol,
                    rt=rt_min,
                    peaks_mz=mz_arr,
                    peaks_int=int_arr,
                    key=key,
                    source_file=src,
                    sample_group=sample_group,
                    precursor_intensity=prec_int,
                    spectrum_rep=rep,
                )
            )
            elem.clear()
            if max_spectra is not None and len(spectra) >= max_spectra:
                break

    stats = {
        "file": src,
        "format": "mzml",
        "total_scans": total_scans,
        "ms1_scans": ms1_scans,
        "ms2_scans": ms2_scans,
        "spectra_parsed": len(spectra),
        "ms2_empty": ms2_empty,
        "ms2_no_prec": ms2_no_prec,
        "centroid_ms2": centroid_cnt,
        "profile_ms2": profile_cnt,
        "numpress_errors": numpress_errors,
        "pos": sum(1 for s in spectra if s.pol == 0),
        "neg": sum(1 for s in spectra if s.pol == 1),
        "unknown_pol": sum(1 for s in spectra if s.pol is None),
    }
    return spectra, stats


def parse_spectra_file(
    path: str,
    default_pol: Optional[int] = None,
    sample_group: str = "",
    max_spectra: Optional[int] = None,
) -> Tuple[List[QuerySpectrum], Dict[str, Any]]:
    low = path.lower()
    if low.endswith((".mzml", ".mzml.gz")):
        return parse_mzml(path, default_pol=default_pol, sample_group=sample_group, max_spectra=max_spectra)
    if low.endswith((".mgf", ".mgf.gz")):
        return parse_mgf(path, default_pol=default_pol, sample_group=sample_group)
    if low.endswith((".msp", ".msp.gz")):
        return parse_msp(path, default_pol=default_pol, sample_group=sample_group)
    raise ValueError(f"Unsupported spectrum format: {path}")


# ---------------------------------------------------------------------------
# Feature Table Parser (CSV / TSV / MetaboLights MAF / MS-DIAL / MZmine)
# ---------------------------------------------------------------------------

def parse_feature_table_file(
    path: str,
    mz_col: Optional[str] = None,
    id_col: Optional[str] = None,
    name_col: Optional[str] = None,
    adduct_col: Optional[str] = None,
    rt_col: Optional[str] = None,
    ms2_col: Optional[str] = None,
    delimiter: Optional[str] = None,
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """Parse CSV/TSV/MAF/MS-DIAL/MZmine feature table into rows for LipidCatEngine.screen_rows()."""
    with _open_text(path) as fh:
        lines = fh.readlines()
    if not lines:
        raise ValueError(f"Empty table: {path}")

    # Detect delimiter
    if delimiter is None:
        ext = path.lower().replace(".gz", "")
        if ext.endswith((".tsv", ".txt", ".maf")):
            delimiter = "\t"
        else:
            sample_text = "".join(lines[:30])
            tabs = sample_text.count("\t")
            commas = sample_text.count(",")
            semis = sample_text.count(";")
            delimiter = "\t" if tabs >= max(commas, semis) else ("," if commas >= semis else ";")

    # Find header row (handles MS-DIAL 4-line preamble)
    mz_pats = [
        re.compile(r"^average mz$", re.I),
        re.compile(r"^row m/z$", re.I),
        re.compile(r"^mzmed$", re.I),
        re.compile(r"^mass_to_charge$", re.I),  # MetaboLights MAF!
        re.compile(r"^(m/z|mz|m\.z\.?)$", re.I),
        re.compile(r"^(obs|observed|exp|experimental|measured|precursor)[ _.-]*(m/z|mz)$", re.I),
        re.compile(r"^(?!.*(ref|theo|calc|delta|error|range|min$|max$|match|simil|diff|fwhm)).*(m/z|\bmz\b|mass_to_charge)", re.I),
    ]
    name_pats = [
        re.compile(r"^metabolite_identification$", re.I),  # MetaboLights MAF!
        re.compile(r"^metabolite name$", re.I),
        re.compile(r"^accepted description$", re.I),
        re.compile(r"^(compound|lipid|metabolite|feature)[ _]?name$", re.I),
        re.compile(r"^(name|lipid|lipidion|identity|identification|annotation|compound|metabolite)$", re.I),
        re.compile(r"^row identity \(main id\)$", re.I),
        re.compile(r"compound_name$", re.I),
    ]
    id_pats = [
        re.compile(r"^alignment id$", re.I),
        re.compile(r"^row id$", re.I),
        re.compile(r"^(id|feature[ _]?id|featureid|feature|peak[ _]?id|compound id|index|no\.?|#|database_identifier)$", re.I),
    ]
    adduct_pats = [
        re.compile(r"^adduct( type| ion| name)?s?$", re.I),
        re.compile(r"^(ion|adduct).*(adduct|type)$", re.I),
        re.compile(r"^(reference|best) ion$", re.I),
    ]
    rt_pats = [
        re.compile(r"^retention_time$", re.I),
        re.compile(r"^average rt\(min\)$", re.I),
        re.compile(r"^row retention time$", re.I),
        re.compile(r"^(rt|rtmed|retention[ _]?time).*$", re.I),
    ]
    ms2_pats = [
        re.compile(r"^(ms/ms|msms|ms2|ms\^2) ?spectrum$", re.I),
        re.compile(r"^(ms/ms|msms|ms2)[ _]?(peaks|spectra|fragments)?$", re.I),
    ]

    def match_col(headers: List[str], explicit: Optional[str], pats: List[re.Pattern]) -> int:
        if explicit:
            for i, h in enumerate(headers):
                if h.strip().lower() == explicit.strip().lower():
                    return i
        for p in pats:
            for i, h in enumerate(headers):
                if p.match(h.strip()):
                    return i
        return -1

    header_idx = 0
    headers: List[str] = []
    for idx in range(min(20, len(lines))):
        row = next(csv.reader([lines[idx]], delimiter=delimiter))
        if match_col(row, mz_col, mz_pats) >= 0:
            header_idx = idx
            headers = [c.strip().lstrip("\ufeff") for c in row]
            break
    if not headers:
        headers = [c.strip().lstrip("\ufeff") for c in next(csv.reader([lines[0]], delimiter=delimiter))]
        header_idx = 0

    i_mz = match_col(headers, mz_col, mz_pats)
    i_id = match_col(headers, id_col, id_pats)
    i_name = match_col(headers, name_col, name_pats)
    i_adduct = match_col(headers, adduct_col, adduct_pats)
    i_rt = match_col(headers, rt_col, rt_pats)
    i_ms2 = match_col(headers, ms2_col, ms2_pats)

    reader = csv.reader(lines[header_idx + 1 :], delimiter=delimiter)
    rows: List[Dict[str, Any]] = []
    for r_i, cells in enumerate(reader):
        if not cells or all(not c.strip() for c in cells):
            continue
        mz = _first_float(cells[i_mz]) if (0 <= i_mz < len(cells)) else math.nan
        lbl = cells[i_id].strip() if (0 <= i_id < len(cells) and cells[i_id].strip()) else str(r_i + 1)
        nm = cells[i_name].strip() if (0 <= i_name < len(cells)) else ""
        add = cells[i_adduct].strip() if (0 <= i_adduct < len(cells)) else ""
        rt = _first_float(cells[i_rt]) if (0 <= i_rt < len(cells)) else math.nan
        pol = polarity_of_adduct(add)
        ms2_list: List[Tuple[np.ndarray, np.ndarray]] = []
        if 0 <= i_ms2 < len(cells) and ":" in cells[i_ms2]:
            pmzs: List[float] = []
            pints: List[float] = []
            _parse_peak_tokens(cells[i_ms2], pmzs, pints)
            if pmzs:
                ms2_list.append((np.array(pmzs, dtype=np.float64), np.array(pints, dtype=np.float64)))
        rows.append(
            {
                "label": lbl,
                "name": nm,
                "mz": mz,
                "rt": None if math.isnan(rt) else rt,
                "adduct": add,
                "pol": -1 if pol is None else pol,
                "ms2": ms2_list,
                "raw": dict(zip(headers, cells)),
            }
        )

    info = {
        "file": os.path.basename(path),
        "delimiter": repr(delimiter),
        "header_row": header_idx,
        "rows": len(rows),
        "detected_columns": {
            "mz": headers[i_mz] if i_mz >= 0 else None,
            "id": headers[i_id] if i_id >= 0 else None,
            "name": headers[i_name] if i_name >= 0 else None,
            "adduct": headers[i_adduct] if i_adduct >= 0 else None,
            "rt": headers[i_rt] if i_rt >= 0 else None,
            "ms2": headers[i_ms2] if i_ms2 >= 0 else None,
        },
        "named_rows": sum(1 for r in rows if is_named(r["name"])),
    }
    return rows, info


def link_spectra_to_rows(
    rows: List[Dict[str, Any]],
    spectra: Sequence[QuerySpectrum],
    link_tol: float = LINK_TOL,
) -> int:
    """Link MGF/MSP spectra to feature table rows by key (FEATURE_ID/SCANS) + m/z tolerance (exact port of screen.ts)."""
    by_key: Dict[str, List[QuerySpectrum]] = defaultdict(list)
    for s in spectra:
        if s.key:
            by_key[str(s.key).strip()].append(s)
    linked = 0
    for r in rows:
        cands = by_key.get(str(r["label"]).strip(), [])
        mz = r["mz"]
        if math.isnan(mz):
            continue
        matched = [(s.peaks_mz, s.peaks_int) for s in cands if abs(s.mz - mz) <= link_tol]
        if matched:
            r["ms2"].extend(matched)
            linked += 1
    return linked


# ---------------------------------------------------------------------------
# Dataset-Level Analysis, Container Provenance, Blank/Sample, Forensic Audit
# ---------------------------------------------------------------------------

def container_bucket(containers: Sequence[str]) -> str:
    if not containers:
        return "AuthenticStandard"
    if containers == ["AuthenticStandard"]:
        return "AuthenticStandard"
    if len(containers) >= 2:
        return "Cross-container (>=2)"
    c = containers[0]
    if c == "Fisher":
        return "Fisherbrand-only"
    return f"{c}-only"


def analyze_spectra_collection(
    engine: LipidCatEngine,
    spectra: Sequence[QuerySpectrum],
    dataset_meta: Dict[str, Any],
    ppm: float = DEFAULT_PPM,
    tol: float = DEFAULT_TOL,
    scope: str = "extended",
    include_std: bool = True,
    top_n_audit: int = 15,
) -> Dict[str, Any]:
    """
    Screen a collection of MS2 spectra (from MGF/MSP/mzML) using Lipid CAT v0.3.2
    and compute all case-study metrics, sensitivity checks, container provenance,
    blank vs sample comparisons, and forensic top-hit audits.
    """
    t0 = time.perf_counter()

    n_total = len(spectra)
    pol_counts = Counter(s.pol for s in spectra)
    group_counts = Counter(s.sample_group or "unspecified" for s in spectra)

    # Primary pass: minMz=85 (cross-platform default)
    # Also compute sensitivity at minMz=50 (SpectrumPage default) and matched>=3
    verdict_counts_85 = Counter()
    verdict_counts_85_mp3 = Counter()
    verdict_counts_50 = Counter()
    verdict_counts_50_mp3 = Counter()
    usable_85 = 0
    usable_50 = 0

    action_counts_85 = Counter()
    cat_counts_85 = Counter()
    cont_bucket_scans = Counter()
    cont_marginal_scans = Counter()

    # Track unique matched Lipid CAT features (at cos>=0.70, minMz=85)
    # feature_id -> best hit record + occurrence stats
    unique_hits_85: Dict[str, Dict[str, Any]] = {}
    unique_hits_85_mp3: set = set()
    unique_hits_50: set = set()
    unique_hits_50_mp3: set = set()
    weak_review_features: set = set()

    # Blank vs sample tracking
    # feature_id -> {'blank': scan_count, 'sample': scan_count, ...}
    feat_groups: Dict[str, Counter] = defaultdict(Counter)
    feat_files: Dict[str, Counter] = defaultdict(Counter)
    group_hit_scans: Counter = Counter()
    group_usable_scans: Counter = Counter()

    all_confirmed_records: List[Dict[str, Any]] = []

    for idx, q in enumerate(spectra):
        grp = q.sample_group or "unspecified"
        res85 = engine.search_one(q, ppm=ppm, tol=tol, min_mz=85.0, scope=scope, include_std=include_std)
        if res85["usable"] > 0:
            usable_85 += 1
            group_usable_scans[grp] += 1

        v85 = res85["verdict"]
        verdict_counts_85[v85] += 1

        # Sensitivity at matched >= 3 (minMz=85)
        dec85 = res85["decisive"]
        if v85 in ("remove", "flag") and dec85 >= 0:
            hit85: SpectrumHit = res85["hits"][dec85]
            if hit85.matched >= 3:
                verdict_counts_85_mp3[v85] += 1
            else:
                verdict_counts_85_mp3["low_peak_demoted"] += 1
        else:
            verdict_counts_85_mp3[v85] += 1

        # Sensitivity at minMz=50 (only need to run if there are near candidates in DB)
        if res85["candidates"] > 0:
            res50 = engine.search_one(q, ppm=ppm, tol=tol, min_mz=50.0, scope=scope, include_std=include_std)
            if res50["usable"] > 0:
                usable_50 += 1
            v50 = res50["verdict"]
            verdict_counts_50[v50] += 1
            if v50 in ("remove", "flag") and res50["decisive"] >= 0:
                h50 = res50["hits"][res50["decisive"]]
                h50_info = engine.hit_info(h50)
                unique_hits_50.add(h50_info["feature_id"])
                if h50.matched >= 3:
                    verdict_counts_50_mp3[v50] += 1
                    unique_hits_50_mp3.add(h50_info["feature_id"])
                else:
                    verdict_counts_50_mp3["low_peak_demoted"] += 1
            else:
                verdict_counts_50_mp3[v50] += 1
        else:
            vq50 = prepare(q.peaks_mz, q.peaks_int, q.mz, 50.0)
            if vq50 is not None:
                usable_50 += 1
            verdict_counts_50["keep"] += 1
            verdict_counts_50_mp3["keep"] += 1
            res50 = None

        if v85 == "review" and dec85 >= 0:
            h_rev = res85["hits"][dec85]
            weak_review_features.add(engine.hit_info(h_rev)["feature_id"])

        if v85 in ("remove", "flag") and dec85 >= 0:
            hit: SpectrumHit = res85["hits"][dec85]
            info = engine.hit_info(hit)
            fid = info["feature_id"]
            group_hit_scans[grp] += 1
            feat_groups[fid][grp] += 1
            feat_files[fid][q.source_file] += 1

            action_counts_85[info["action"]] += 1
            cat_counts_85[info["category_label"]] += 1
            cb = container_bucket(info["containers"])
            cont_bucket_scans[cb] += 1
            for c in info["containers"]:
                cont_marginal_scans[c] += 1
            if hit.matched >= 3:
                unique_hits_85_mp3.add(fid)

            # Check minMz=50 score on this exact hit
            cos50 = None
            mp50 = None
            if res50 is not None:
                for hh in res50["hits"]:
                    if hh.kind == hit.kind and hh.feat == hit.feat and (hh.kind == "db" or hh.index == hit.index):
                        cos50 = hh.cosine
                        mp50 = hh.matched
                        break

            # Forensic quality flags
            frags = engine.overlapping_fragments(q, hit, min_mz=85.0, top_k=6)
            flags = []
            if hit.matched <= 2:
                flags.append(f"LOW_PEAKS_{hit.matched}")
            if frags and frags[0]["contrib"] >= 0.85 * hit.cosine and hit.matched <= 2:
                flags.append("SINGLE_PEAK_DOMINATED")
            if info["ms2_conflict"]:
                flags.append("DB_MS2_CONFLICT")
            if info["spec_tier"].startswith("B1_"):
                flags.append("DB_TIER_B1_CHIMERIC")
            if info["spec_tier"].startswith("B2_"):
                flags.append("DB_TIER_B2_LOWFRAG")
            if hit.kind == "std":
                flags.append("LEVEL1_STANDARD_MATCH")

            rec = {
                "query_idx": idx,
                "query_title": q.title,
                "query_key": q.key,
                "source_file": q.source_file,
                "sample_group": grp,
                "query_pol": "Pos" if res85["pol"] == 0 else "Neg",
                "query_mz": round(q.mz, 5),
                "query_rt": round(q.rt, 3) if q.rt is not None else None,
                "query_usable_peaks_85": res85["usable"],
                "verdict": v85,
                "hit_kind": hit.kind,
                "feature_id": fid,
                "spectrum_id": info["spectrum_id"],
                "name": info["name"],
                "short_name": info["short_name"],
                "formula": info["formula"],
                "adduct": info["adduct"],
                "category": info["category_label"],
                "chemical_class": info["chemical_class"],
                "level": info["level"],
                "grade": info["grade"],
                "spec_tier": info["spec_tier"],
                "action": info["action"],
                "containers": info["containers"],
                "containers_str": info["containers_str"],
                "container_bucket": cb,
                "db_mz": round(info["db_mz"], 5),
                "db_rt": round(info["db_rt"], 3) if info["db_rt"] is not None else None,
                "ppm": round(hit.ppm, 2),
                "cosine_85": round(hit.cosine, 4),
                "entropy_85": round(hit.entropy, 4),
                "matched_peaks_85": hit.matched,
                "cosine_50": round(cos50, 4) if cos50 is not None else None,
                "matched_peaks_50": mp50,
                "top_fragments": frags,
                "audit_flags": flags,
            }
            all_confirmed_records.append(rec)

            # Update unique feature best representative (prefer highest cosine, then matched peaks)
            prev = unique_hits_85.get(fid)
            if prev is None or (rec["cosine_85"], rec["matched_peaks_85"]) > (
                prev["cosine_85"],
                prev["matched_peaks_85"],
            ):
                unique_hits_85[fid] = dict(rec)

    # Enrich unique_hits_85 with scan/file/group occurrence counts
    for fid, urec in unique_hits_85.items():
        urec["n_matched_scans"] = sum(feat_groups[fid].values())
        urec["group_scan_counts"] = dict(feat_groups[fid])
        urec["n_files_detected"] = len(feat_files[fid])
        urec["files_detected"] = dict(feat_files[fid])

    # Unique-feature breakdowns
    unique_list = list(unique_hits_85.values())
    unique_verdicts = Counter(u["verdict"] for u in unique_list)
    unique_actions = Counter(u["action"] for u in unique_list)
    unique_categories = Counter(u["category"] for u in unique_list)
    unique_cont_buckets = Counter(u["container_bucket"] for u in unique_list)
    unique_cont_marginal = Counter()
    for u in unique_list:
        for c in u["containers"]:
            unique_cont_marginal[c] += 1

    # Strict multi-peak (>=3) unique breakdown
    unique_mp3_list = [u for u in unique_list if u["feature_id"] in unique_hits_85_mp3]
    unique_mp3_cont = Counter(u["container_bucket"] for u in unique_mp3_list)
    unique_mp3_verdicts = Counter(u["verdict"] for u in unique_mp3_list)

    # Blank vs sample summary (when both 'blank' and 'sample' groups exist)
    blank_vs_sample = None
    if "blank" in group_counts and "sample" in group_counts:
        blank_only = [f for f, gc in feat_groups.items() if gc.get("blank", 0) > 0 and gc.get("sample", 0) == 0]
        shared = [f for f, gc in feat_groups.items() if gc.get("blank", 0) > 0 and gc.get("sample", 0) > 0]
        sample_only = [f for f, gc in feat_groups.items() if gc.get("blank", 0) == 0 and gc.get("sample", 0) > 0]
        blank_rate = (group_hit_scans["blank"] / group_usable_scans["blank"]) if group_usable_scans["blank"] else 0.0
        sample_rate = (group_hit_scans["sample"] / group_usable_scans["sample"]) if group_usable_scans["sample"] else 0.0
        blank_vs_sample = {
            "blank_spectra_total": group_counts["blank"],
            "blank_spectra_usable_85": group_usable_scans["blank"],
            "blank_hit_scans": group_hit_scans["blank"],
            "blank_hit_rate_pct": round(100.0 * blank_rate, 2),
            "sample_spectra_total": group_counts["sample"],
            "sample_spectra_usable_85": group_usable_scans["sample"],
            "sample_hit_scans": group_hit_scans["sample"],
            "sample_hit_rate_pct": round(100.0 * sample_rate, 2),
            "enrichment_ratio_blank_vs_sample": round(blank_rate / sample_rate, 2) if sample_rate > 0 else None,
            "unique_features_blank_only": len(blank_only),
            "unique_features_shared_blank_and_sample": len(shared),
            "unique_features_sample_only": len(sample_only),
            "shared_feature_ids": sorted(shared),
            "blank_only_feature_ids": sorted(blank_only),
            "sample_only_feature_ids": sorted(sample_only),
        }

    # Sort unique hits for forensic audit:
    # Prioritize annotated / high-cosine / multi-peak / frequent hits, plus explicitly inspect suspicious low-peak hits
    def _audit_rank(u: Dict[str, Any]):
        is_named_db = u["name"] != "Unknown"
        return (
            1 if u["matched_peaks_85"] >= 3 else 0,
            1 if is_named_db else 0,
            u["n_matched_scans"],
            u["cosine_85"],
            u["matched_peaks_85"],
        )

    top_audit = sorted(unique_list, key=_audit_rank, reverse=True)[:top_n_audit]
    # Also collect top hits purely by cosine/scans (even if unannotated) and suspicious low-peak hits
    top_by_scans = sorted(unique_list, key=lambda u: (-u["n_matched_scans"], -u["cosine_85"]))[:top_n_audit]
    low_peak_hits = [u for u in unique_list if u["matched_peaks_85"] <= 2]
    low_peak_hits.sort(key=lambda u: (-u["n_matched_scans"], -u["cosine_85"]))

    elapsed = time.perf_counter() - t0
    return {
        "dataset": dataset_meta,
        "engine_version": engine.version,
        "parameters": {
            "ppm": ppm,
            "tol_da": tol,
            "primary_min_mz": 85,
            "sensitivity_min_mz": 50,
            "match_cosine": MATCH,
            "weak_cosine": WEAK,
            "scope": scope,
            "include_std": include_std,
        },
        "runtime_sec": round(elapsed, 2),
        "spectra_summary": {
            "total_ms2_spectra": n_total,
            "pos_spectra": pol_counts.get(0, 0),
            "neg_spectra": pol_counts.get(1, 0),
            "unknown_pol_spectra": pol_counts.get(None, 0),
            "usable_spectra_min85": usable_85,
            "usable_spectra_min50": usable_50,
            "sample_groups": dict(group_counts),
        },
        "scan_level_hits": {
            "min85_cos070": dict(verdict_counts_85),
            "min85_cos070_mp3": dict(verdict_counts_85_mp3),
            "min50_cos070": dict(verdict_counts_50),
            "min50_cos070_mp3": dict(verdict_counts_50_mp3),
            "confirmed_total_min85": verdict_counts_85.get("remove", 0) + verdict_counts_85.get("flag", 0),
            "confirmed_rate_pct_of_usable85": round(
                100.0 * (verdict_counts_85.get("remove", 0) + verdict_counts_85.get("flag", 0)) / usable_85, 3
            )
            if usable_85
            else 0.0,
            "actions_min85": dict(action_counts_85),
            "categories_min85": dict(cat_counts_85),
            "container_buckets_min85": dict(cont_bucket_scans),
            "container_marginal_min85": dict(cont_marginal_scans),
        },
        "unique_feature_hits": {
            "total_unique_confirmed_min85": len(unique_list),
            "total_unique_confirmed_min85_mp3": len(unique_hits_85_mp3),
            "total_unique_confirmed_min50": len(unique_hits_50),
            "total_unique_confirmed_min50_mp3": len(unique_hits_50_mp3),
            "total_unique_weak_review_min85": len(weak_review_features),
            "verdicts_min85": dict(unique_verdicts),
            "verdicts_min85_mp3": dict(unique_mp3_verdicts),
            "actions_min85": dict(unique_actions),
            "categories_min85": dict(unique_categories),
            "container_buckets_min85": dict(unique_cont_buckets),
            "container_buckets_min85_mp3": dict(unique_mp3_cont),
            "container_marginal_min85": dict(unique_cont_marginal),
            "low_peak_1_or_2_count": len(low_peak_hits),
        },
        "blank_vs_sample": blank_vs_sample,
        "forensic_top_annotated_and_multipeak": top_audit,
        "forensic_top_by_scan_frequency": top_by_scans,
        "forensic_low_peak_sample": low_peak_hits[:10],
        "all_unique_hits": sorted(unique_list, key=lambda u: (-u["cosine_85"], -u["matched_peaks_85"])),
    }


def format_forensic_markdown(report: Dict[str, Any]) -> str:
    """Format a concise human-readable markdown summary + forensic table for a screened dataset."""
    ds = report["dataset"]
    sp = report["spectra_summary"]
    sh = report["scan_level_hits"]
    uf = report["unique_feature_hits"]
    lines = [
        f"## {ds.get('study_id', 'Dataset')} — {ds.get('title', '')}",
        f"- **Stated Container**: {ds.get('stated_container', 'N/A')}",
        f"- **Instrument / Polarity**: {ds.get('instrument', 'N/A')} | Pos={sp['pos_spectra']}, Neg={sp['neg_spectra']} (Total MS2={sp['total_ms2_spectra']}, Usable >=85 Da={sp['usable_spectra_min85']})",
        f"- **Confirmed MS/MS Hits (minMz=85, cos>=0.70, +-10 ppm)**: "
        f"{sh['confirmed_total_min85']} scans ({sh['confirmed_rate_pct_of_usable85']}%) -> "
        f"**{uf['total_unique_confirmed_min85']} unique Lipid CAT entries** "
        f"(Remove={uf['verdicts_min85'].get('remove', 0)}, Keep & flag={uf['verdicts_min85'].get('flag', 0)}; "
        f"Weak Review={uf['total_unique_weak_review_min85']})",
        f"- **Sensitivity**: minMz=85 & matched>=3: **{uf['total_unique_confirmed_min85_mp3']}** unique "
        f"({sh['min85_cos070_mp3'].get('remove', 0) + sh['min85_cos070_mp3'].get('flag', 0)} scans); "
        f"minMz=50: **{uf['total_unique_confirmed_min50']}** unique (matched>=3: **{uf['total_unique_confirmed_min50_mp3']}**)",
        f"- **Container Provenance (unique minMz=85)**: {uf['container_buckets_min85']}",
        f"- **Container Provenance (unique minMz=85, mp>=3)**: {uf['container_buckets_min85_mp3']}",
        f"- **Categories (unique)**: {uf['categories_min85']}",
    ]
    if report.get("blank_vs_sample"):
        bvs = report["blank_vs_sample"]
        lines.append(
            f"- **Blank vs Sample**: Blank={bvs['blank_hit_scans']}/{bvs['blank_spectra_usable_85']} "
            f"({bvs['blank_hit_rate_pct']}%) vs Sample={bvs['sample_hit_scans']}/{bvs['sample_spectra_usable_85']} "
            f"({bvs['sample_hit_rate_pct']}%), enrichment={bvs['enrichment_ratio_blank_vs_sample']}x; "
            f"unique features: Blank-only={bvs['unique_features_blank_only']}, "
            f"Shared={bvs['unique_features_shared_blank_and_sample']}, Sample-only={bvs['unique_features_sample_only']}"
        )
    lines.append("")
    lines.append("### Top Forensic Hits (Annotated & Multi-Peak Priority)")
    lines.append(
        "| # | Query m/z | RT | Lipid CAT ID | Name | Category | Verdict / Action | dppm | Cos85 (mp) | Cos50 (mp) | Scans | DB Containers | Top Overlapping m/z (q/ref) | Flags |"
    )
    lines.append("|---:|---:|---:|---|---|---|---|---:|---:|---:|---:|---|---|---|")
    for rank, u in enumerate(report["forensic_top_annotated_and_multipeak"], 1):
        frags_str = ", ".join(f"{f['q_mz']:.2f}({f['q_rel']:.2f}/{f['ref_rel']:.2f})" for f in u["top_fragments"][:4])
        c50 = f"{u['cosine_50']:.3f} ({u['matched_peaks_50']})" if u["cosine_50"] is not None else "—"
        rt_s = f"{u['query_rt']:.2f}" if u["query_rt"] is not None else "—"
        flags_s = ",".join(u["audit_flags"]) if u["audit_flags"] else "OK"
        lines.append(
            f"| {rank} | {u['query_mz']:.4f} | {rt_s} | {u['feature_id']} | {u['short_name']} | "
            f"{u['category']} | {u['verdict']} ({u['action']}) | {u['ppm']:+.2f} | "
            f"{u['cosine_85']:.3f} ({u['matched_peaks_85']}) | {c50} | {u['n_matched_scans']} | "
            f"{u['containers_str']} | {frags_str} | {flags_s} |"
        )
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI Entrypoint
# ---------------------------------------------------------------------------

def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="Lipid CAT v0.3.2 Exact RT-Free Screening Harness")
    ap.add_argument("--manifest", help="JSON manifest describing dataset files, polarities, and blank/sample labels")
    ap.add_argument("--files", nargs="*", help="Direct spectrum files (.mgf/.msp/.mzML) to screen")
    ap.add_argument("--table", help="Optional feature table (CSV/TSV/MAF) to screen via exact screen.ts logic")
    ap.add_argument("--pol", choices=["pos", "neg", "auto"], default="auto", help="Default polarity if absent in spectra")
    ap.add_argument("--ppm", type=float, default=DEFAULT_PPM)
    ap.add_argument("--tol", type=float, default=DEFAULT_TOL)
    ap.add_argument("--scope", choices=["extended", "core"], default="extended")
    ap.add_argument("--no-std", action="store_true", help="Exclude Level 1 authentic standards from search")
    ap.add_argument("--out-json", help="Write full JSON output")
    ap.add_argument("--out-md", help="Write forensic Markdown summary")
    args = ap.parse_args(argv)

    engine = LipidCatEngine()
    default_pol = 0 if args.pol == "pos" else (1 if args.pol == "neg" else None)

    spectra: List[QuerySpectrum] = []
    file_stats: List[Dict[str, Any]] = []
    ds_meta: Dict[str, Any] = {}

    if args.manifest:
        with open(args.manifest, "rt", encoding="utf-8") as fh:
            man = json.load(fh)
        ds_meta = man.get("dataset", {})
        for fentry in man.get("files", []):
            fpath = fentry["path"]
            fpol = fentry.get("pol")
            p_int = 0 if fpol in (0, "pos", "Pos", "positive") else (1 if fpol in (1, "neg", "Neg", "negative") else default_pol)
            grp = fentry.get("group", "")
            sp, st = parse_spectra_file(fpath, default_pol=p_int, sample_group=grp)
            spectra.extend(sp)
            file_stats.append(st)
    elif args.files:
        ds_meta = {"study_id": Path(args.files[0]).stem, "title": "CLI Run"}
        for fpath in args.files:
            sp, st = parse_spectra_file(fpath, default_pol=default_pol)
            spectra.extend(sp)
            file_stats.append(st)
    else:
        ap.error("Provide --manifest or --files")

    report = analyze_spectra_collection(
        engine,
        spectra,
        dataset_meta=ds_meta,
        ppm=args.ppm,
        tol=args.tol,
        scope=args.scope,
        include_std=not args.no_std,
    )
    report["file_parse_stats"] = file_stats

    if args.table:
        rows, tinfo = parse_feature_table_file(args.table)
        linked = link_spectra_to_rows(rows, spectra)
        tpol = 0 if default_pol is None else default_pol
        tres = engine.screen_rows(rows, pol=tpol, ppm=args.ppm)
        report["table_screening"] = {
            "table_info": tinfo,
            "linked_spectra": linked,
            "rows": tres["rows"],
            "with_ms2": tres["with_ms2"],
            "unproven": tres["unproven"],
            "chance": round(tres["chance"], 2),
            "counts": tres["counts"],
        }

    md = format_forensic_markdown(report)
    print(md)
    if args.out_json:
        os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
        with open(args.out_json, "wt", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2)
    if args.out_md:
        os.makedirs(os.path.dirname(os.path.abspath(args.out_md)), exist_ok=True)
        with open(args.out_md, "wt", encoding="utf-8") as fh:
            fh.write(md + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
