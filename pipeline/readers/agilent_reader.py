import os, sys, re, html, shutil
from pathlib import Path
import numpy as np


def _find_pwiz_dir() -> str:
    env_dir = os.environ.get("PROTEOWIZARD_DIR", "").strip()
    if env_dir:
        return env_dir
    msconvert = shutil.which("msconvert")
    if msconvert:
        return str(Path(msconvert).resolve().parent)
    raise RuntimeError(
        "Set the PROTEOWIZARD_DIR environment variable to the ProteoWizard directory containing Agilent MHDAC DLLs."
    )


PWIZ_DIR = _find_pwiz_dir()
if PWIZ_DIR not in sys.path:
    sys.path.append(PWIZ_DIR)
if PWIZ_DIR not in os.environ.get("PATH", ""):
    os.environ["PATH"] = PWIZ_DIR + os.pathsep + os.environ.get("PATH", "")

import clr
clr.AddReference(os.path.join(PWIZ_DIR, "BaseCommon.dll"))
clr.AddReference(os.path.join(PWIZ_DIR, "BaseDataAccess.dll"))
clr.AddReference(os.path.join(PWIZ_DIR, "MassSpecDataReader.dll"))

from System import IntPtr
from System.Runtime.InteropServices import Marshal
from Agilent.MassSpectrometry.DataAnalysis import (
    MassSpecDataReader,
    IMsdrDataReader,
    DesiredMSStorageType,
    MsdrPeakFilter,
)

def _to_np_double(arr):
    if arr is None or arr.Length == 0:
        return np.empty(0, dtype=np.float64)
    n = int(arr.Length)
    out = np.empty(n, dtype=np.float64)
    Marshal.Copy(arr, 0, IntPtr(out.ctypes.data), n)
    return out

def _to_np_float(arr):
    if arr is None or arr.Length == 0:
        return np.empty(0, dtype=np.float32)
    n = int(arr.Length)
    out = np.empty(n, dtype=np.float32)
    Marshal.Copy(arr, 0, IntPtr(out.ctypes.data), n)
    return out

class AgilentReader:
    """Fast direct reader for Agilent .d folders via MassHunter MHDAC (MassSpecDataReader.dll)."""

    def __init__(self, d_path):
        self.d_path = d_path
        self._reader = None
        self._pf = MsdrPeakFilter()

    def __enter__(self):
        self._reader = IMsdrDataReader(MassSpecDataReader())
        ok = self._reader.OpenDataFile(self.d_path)
        if not ok:
            raise RuntimeError(f"Failed to open Agilent .d file: {self.d_path}")
        self.n_scans = int(self._reader.FileInformation.MSScanFileInformation.TotalScansPresent)
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self._reader is not None:
            try:
                self._reader.CloseDataFile()
            except Exception:
                pass
            self._reader = None

    def get_scan_records(self, rt_min_lo=0.15, rt_min_hi=25.5):
        """Return list of scan metadata dicts."""
        recs = []
        last_ms1 = -1
        for i in range(self.n_scans):
            sr = self._reader.GetScanRecord(i)
            rt = float(sr.RetentionTime)
            if rt < rt_min_lo or rt > rt_min_hi:
                continue
            lv_str = sr.MSLevel.ToString()
            ms_level = 1 if lv_str == "MS" else 2
            if ms_level == 1:
                last_ms1 = i
            recs.append({
                "scan_idx": i,
                "rt_min": rt,
                "ms_level": ms_level,
                "parent_ms1_idx": last_ms1 if ms_level == 2 else -1,
                "prec_mz": float(sr.MZOfInterest) if ms_level == 2 else 0.0,
                "ce": float(sr.CollisionEnergy) if ms_level == 2 else 0.0,
                "tic": float(sr.Tic),
                "base_peak_int": float(sr.BasePeakIntensity),
                "base_peak_mz": float(sr.BasePeakMZ),
            })
        return recs

    def get_centroid_spectrum(self, scan_idx):
        """Return (mzs: float64, ints: float32) centroided exactly like msconvert peakPicking vendor."""
        sp = self._reader.GetSpectrum(scan_idx, self._pf, self._pf, DesiredMSStorageType.PeakElseProfile)
        if sp is None or sp.TotalDataPoints == 0:
            return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float32)
        mzs = _to_np_double(sp.XArray)
        ints = _to_np_float(sp.YArray)
        return mzs, ints


def parse_inclusion_list(d_path):
    """Parse Agilent AcqMethod.xml TargetedMS2 inclusion table."""
    xml_path = os.path.join(d_path, "AcqData", "AcqMethod.xml")
    if not os.path.exists(xml_path):
        return []
    txt = html.unescape(open(xml_path, encoding="utf-8", errors="replace").read())
    targets_by_row = {}

    def get_tag(blk, tag):
        m = re.search(rf"<{tag}>([^<]*)</{tag}>", blk)
        return m.group(1) if m else ""

    for m in re.finditer(r"<SectionInfo>(.*?)</SectionInfo>", txt, re.S):
        blk = m.group(1)
        if get_tag(blk, "ParentID") != "TS_1_AcqTargetedMS2_Target":
            continue
        if get_tag(blk, "SectionType") != "Column":
            continue
        ridx_s = get_tag(blk, "RowIndex")
        if not ridx_s:
            continue
        ridx = int(ridx_s)
        row = targets_by_row.setdefault(ridx, {})
        row[get_tag(blk, "ID")] = get_tag(blk, "Value")

    targets = []
    for ridx in sorted(targets_by_row.keys()):
        r = targets_by_row[ridx]
        if "TargetMass" in r:
            targets.append({
                "row_idx": ridx,
                "target_mz": float(r["TargetMass"]),
                "charge": int(float(r.get("TargetCharge", 1) or 1)),
                "sched_rt_min": float(r.get("TargetRetentionTime", 0.0) or 0.0),
                "delta_rt_min": float(r.get("TargetDeltaRetentionTime", 1.5) or 1.5),
                "iso_width": r.get("TargetIsolationWidth", "Narrow (~1.3 amu)"),
                "ce": float(r.get("TargetCollisionEnergy", 40.0) or 40.0),
                "acq_time_ms": float(r.get("TargetScanRate", 1000.0) or 1000.0),
            })
    return targets
