import os as _os
from pathlib import Path as _Path
_REPO_ROOT = _Path(_os.environ.get("LIPIDCAT_ROOT", _Path(__file__).resolve().parents[3]))
import os, glob, re, json, html
import xml.etree.ElementTree as ET
import pandas as pd
import numpy as np

EPP_DIR = str(_REPO_ROOT / "raw_data/Eppendorf/Agilent_6546_QTOF")
BLK_DIR = str(_REPO_ROOT / "raw_data/Blanks/Agilent_6546_QTOF")
OUT_DIR = str(_REPO_ROOT / "processed_data/exploration/02_multi_inst_eppendorf/agilent/step1_pilot")
os.makedirs(OUT_DIR, exist_ok=True)

def parse_acq_method(d_path):
    xml_path = os.path.join(d_path, "AcqData", "AcqMethod.xml")
    if not os.path.exists(xml_path):
        return {"error": "no AcqMethod.xml"}, []
    raw_txt = open(xml_path, encoding="utf-8", errors="replace").read()
    m_name = re.search(r"<MethodName>([^<]+)</MethodName>", raw_txt)
    # The QTOF section XML is HTML-escaped inside <Data> or similar! Unescape and extract SectionInfo blocks directly
    txt = html.unescape(raw_txt)
    meta = {
        "method_name": m_name.group(1) if m_name else "",
        "ion_polarity": "",
        "storage_mode": "",
        "acq_mode": "",
        "ms1_scan_rate": "",
        "ms2_scan_rate": "",
        "fixed_ce": "",
        "ref_masses": [],
        "ms1_min_mz": "",
        "ms1_max_mz": "",
        "ms2_min_mz": "",
        "ms2_max_mz": "",
        "iso_widths": set(),
    }
    targets_by_row = {}

    def get_tag(blk, tag):
        m = re.search(rf"<{tag}>([^<]*)</{tag}>", blk)
        return m.group(1) if m else ""

    for m in re.finditer(r"<SectionInfo>(.*?)</SectionInfo>", txt, re.S):
        blk = m.group(1)
        pid = get_tag(blk, "ParentID")
        sid = get_tag(blk, "ID")
        name = get_tag(blk, "Name")
        val = get_tag(blk, "Value")
        stype = get_tag(blk, "SectionType")

        if sid == "IonPolarity":
            meta["ion_polarity"] = val
        elif sid == "StorageMode":
            meta["storage_mode"] = val
        elif sid == "TS_1_AcqMode":
            meta["acq_mode"] = val
        elif sid in ("TS_1_AcqScan_ScanRate", "TS_1_AcqTargetedMS2_MS1ScanRate"):
            meta["ms1_scan_rate"] = val
        elif sid == "TS_1_AcqTargetedMS2_MS2ScanRate":
            meta["ms2_scan_rate"] = val
        elif sid == "TS_1_AcqTargetedMS2_CollisionEnergyFixed":
            meta["fixed_ce"] = val
        elif sid in ("TS_1_AcqScan_MinRange", "TS_1_AcqTargetedMS2_MS1MinRange"):
            meta["ms1_min_mz"] = val
        elif sid in ("TS_1_AcqScan_MaxRange", "TS_1_AcqTargetedMS2_MS1MaxRange"):
            meta["ms1_max_mz"] = val
        elif sid == "TS_1_AcqTargetedMS2_MS2MinRange":
            meta["ms2_min_mz"] = val
        elif sid == "TS_1_AcqTargetedMS2_MS2MaxRange":
            meta["ms2_max_mz"] = val
        elif pid == "ReferenceMasses" and val:
            meta["ref_masses"].append(f"{name}={val}")

        if pid == "TS_1_AcqTargetedMS2_Target" and stype == "Column":
            ridx_s = get_tag(blk, "RowIndex")
            if ridx_s:
                ridx = int(ridx_s)
                row = targets_by_row.setdefault(ridx, {})
                row[sid] = val
                if sid == "TargetIsolationWidth":
                    meta["iso_widths"].add(val)

    meta["iso_widths"] = ";".join(sorted(meta["iso_widths"]))
    meta["ref_masses"] = "; ".join(meta["ref_masses"][:6])

    targets = []
    for ridx in sorted(targets_by_row.keys()):
        r = targets_by_row[ridx]
        if "TargetMass" in r:
            targets.append({
                "row_idx": ridx,
                "target_mz": float(r["TargetMass"]),
                "charge": int(float(r.get("TargetCharge", 1) or 1)),
                "sched_rt_min": float(r.get("TargetRetentionTime", np.nan) or np.nan),
                "delta_rt_min": float(r.get("TargetDeltaRetentionTime", np.nan) or np.nan),
                "iso_width": r.get("TargetIsolationWidth", ""),
                "ce": float(r.get("TargetCollisionEnergy", np.nan) or np.nan),
                "acq_time_ms": float(r.get("TargetScanRate", np.nan) or np.nan),
            })

    # Also read acquisition timestamp from Contents.xml or sample_info.xml
    cpath = os.path.join(d_path, "AcqData", "Contents.xml")
    if os.path.exists(cpath):
        ctxt = open(cpath, encoding="utf-8", errors="replace").read()
        m = re.search(r"<AcquiredTime>([^<]+)</AcquiredTime>", ctxt)
        meta["acquired_time"] = m.group(1) if m else ""
    else:
        meta["acquired_time"] = ""

    # File sizes
    meta["msprofile_mb"] = round(os.path.getsize(os.path.join(d_path, "AcqData", "MSProfile.bin")) / 1e6, 1) if os.path.exists(os.path.join(d_path, "AcqData", "MSProfile.bin")) else 0.0
    meta["mspeak_mb"] = round(os.path.getsize(os.path.join(d_path, "AcqData", "MSPeak.bin")) / 1e6, 1) if os.path.exists(os.path.join(d_path, "AcqData", "MSPeak.bin")) else 0.0

    return meta, targets

def classify_file(bn, is_blank=False):
    pol = "Pos" if bn.startswith("Pos_") else ("Neg" if bn.startswith("Neg_") else "Unk")
    if is_blank:
        kind = "Blank_IPA" if "Blank-IPA" in bn else "Blank_Solvent"
        m = re.search(r"_(\d{8})\.d$", bn)
        date = m.group(1) if m else ""
        return pol, kind, "Blank", date
    if "_MS1_" in bn:
        kind = "MS1"
    elif "_MS2_" in bn:
        kind = "MS2"
    else:
        kind = "Other"
    if "E27-BX_" in bn:
        batch = "E27-BX"
    elif "E30-BX3X_" in bn:
        batch = "E30-BX3X"
    elif "E30-BX_" in bn:
        batch = "E30-BX"
    else:
        batch = "Other"
    m = re.search(r"_(\d{8})\.d$", bn)
    date = m.group(1) if m else ""
    return pol, kind, batch, date

def main():
    file_rows = []
    target_rows = []

    for root_dir, is_blk in [(EPP_DIR, False), (BLK_DIR, True)]:
        d_files = sorted(glob.glob(os.path.join(root_dir, "*.d")))
        for d in d_files:
            bn = os.path.basename(d)
            pol, kind, batch, date = classify_file(bn, is_blk)
            meta, targets = parse_acq_method(d)
            file_rows.append({
                "file": bn,
                "path": d,
                "is_blank": is_blk,
                "polarity": pol,
                "kind": kind,
                "batch": batch,
                "date": date,
                "n_targets": len(targets),
                **meta
            })
            for t in targets:
                target_rows.append({
                    "file": bn,
                    "polarity": pol,
                    "batch": batch,
                    "date": date,
                    **t
                })

    fdf = pd.DataFrame(file_rows)
    tdf = pd.DataFrame(target_rows)
    fdf.to_csv(os.path.join(OUT_DIR, "agilent_file_inventory.csv"), index=False)
    tdf.to_csv(os.path.join(OUT_DIR, "agilent_inclusion_targets.csv"), index=False)

    print("=== FILE INVENTORY SUMMARY ===")
    print(fdf.groupby(["is_blank", "polarity", "kind", "batch", "date"]).agg(
        n_files=("file", "count"),
        n_targets=("n_targets", "sum"),
        storage=("storage_mode", lambda x: ",".join(sorted(set(x)))),
        acq_modes=("acq_mode", lambda x: ",".join(sorted(set(x)))),
        iso=("iso_widths", lambda x: ",".join(sorted(set(x)))),
    ).to_string())

    print("\n=== MS1 FILES DETAILS ===")
    ms1_epp = fdf[(~fdf["is_blank"]) & (fdf["kind"] == "MS1")]
    print(ms1_epp[["file", "storage_mode", "acq_mode", "ms1_scan_rate", "ms1_min_mz", "ms1_max_mz", "msprofile_mb", "mspeak_mb", "acquired_time"]].to_string())

    print("\n=== B07 VARIANTS IN E30-BX3X ===")
    b07 = fdf[fdf["file"].str.contains("B07")]
    print(b07[["file", "n_targets", "ms1_scan_rate", "ms2_scan_rate", "fixed_ce", "iso_widths", "msprofile_mb", "acquired_time"]].to_string())

    print("\n=== DUPLICATE B13/B14 IN E27 ===")
    dups = fdf[(fdf["batch"] == "E27-BX") & (fdf["file"].str.contains("_B13_|_B14_"))]
    print(dups[["file", "n_targets", "msprofile_mb", "mspeak_mb", "acquired_time"]].to_string())

    print("\n=== TARGET COUNTS BY POLARITY & BATCH ===")
    for (pol, batch), g in tdf.groupby(["polarity", "batch"]):
        # deduplicate targets by (round(mz,3), round(rt,1))
        uniq = g.assign(mzk=g["target_mz"].round(3), rtk=g["sched_rt_min"].round(1)).drop_duplicates(["mzk", "rtk"])
        print(f"  {pol} {batch}: {len(g)} total target slots across {g['file'].nunique()} files, {len(uniq)} unique (mz,rt), CE={sorted(g['ce'].dropna().unique())}, deltaRT={sorted(g['delta_rt_min'].dropna().unique())}, acq_time_ms={sorted(g['acq_time_ms'].dropna().unique())}")

    # Check overlap between E27, E30, E30-BX3X target lists
    for pol in ["Pos", "Neg"]:
        sub = tdf[tdf["polarity"] == pol]
        sets = {}
        for batch, g in sub.groupby("batch"):
            sets[batch] = set(zip(g["target_mz"].round(3), g["sched_rt_min"].round(1)))
        print(f"\n=== {pol} TARGET LIST OVERLAP ===")
        for b, s in sets.items():
            print(f"  {b}: {len(s)} unique targets")
        bnames = list(sets.keys())
        for i in range(len(bnames)):
            for j in range(i+1, len(bnames)):
                inter = sets[bnames[i]] & sets[bnames[j]]
                print(f"  {bnames[i]} & {bnames[j]}: {len(inter)} shared")

if __name__ == "__main__":
    main()
