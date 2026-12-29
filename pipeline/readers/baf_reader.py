import os, shutil, sqlite3, ctypes, time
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
        "Set the PROTEOWIZARD_DIR environment variable to the ProteoWizard directory containing baf2sql_c.dll."
    )


# Ensure ProteoWizard dir is on DLL search path so baf2sql_c.dll finds its dependencies
PWIZ_DIR = _find_pwiz_dir()
if hasattr(os, "add_dll_directory"):
    os.add_dll_directory(PWIZ_DIR)

class BafReader:
    """Direct, fast, exact Bruker .d (analysis.baf + analysis.sqlite) reader via official baf2sql_c.dll."""
    _dll = None

    @classmethod
    def _get_dll(cls):
        if cls._dll is None:
            dll = ctypes.cdll.LoadLibrary(os.path.join(PWIZ_DIR, "baf2sql_c.dll"))
            dll.baf2sql_array_open_storage.argtypes = [ctypes.c_int, ctypes.c_char_p]
            dll.baf2sql_array_open_storage.restype = ctypes.c_uint64
            dll.baf2sql_array_close_storage.argtypes = [ctypes.c_uint64]
            dll.baf2sql_array_close_storage.restype = None
            dll.baf2sql_array_get_num_elements.argtypes = [ctypes.c_uint64, ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64)]
            dll.baf2sql_array_get_num_elements.restype = ctypes.c_int
            dll.baf2sql_array_read_double.argtypes = [ctypes.c_uint64, ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)]
            dll.baf2sql_array_read_double.restype = ctypes.c_int
            dll.baf2sql_array_read_float.argtypes = [ctypes.c_uint64, ctypes.c_uint64, ctypes.POINTER(ctypes.c_float)]
            dll.baf2sql_array_read_float.restype = ctypes.c_int
            cls._dll = dll
        return cls._dll

    def __init__(self, d_path, raw_calibration=False):
        self.d_path = d_path
        self.baf_path = os.path.join(d_path, "analysis.baf")
        self.sq_path = os.path.join(d_path, "analysis.sqlite")
        self.dll = self._get_dll()
        # raw_calibration=0 -> use recalibrated mass axis (same as ProteoWizard default!)
        self.handle = self.dll.baf2sql_array_open_storage(1 if raw_calibration else 0, self.baf_path.encode("utf-8"))
        if self.handle == 0:
            raise RuntimeError(f"Failed to open BAF: {self.baf_path}")
        self.con = sqlite3.connect(self.sq_path)

    def close(self):
        if self.handle:
            self.dll.baf2sql_array_close_storage(self.handle)
            self.handle = 0
        if self.con:
            self.con.close()
            self.con = None

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def read_double(self, array_id):
        if array_id is None:
            return np.empty(0, dtype=np.float64)
        n = ctypes.c_uint64(0)
        rc = self.dll.baf2sql_array_get_num_elements(self.handle, int(array_id), ctypes.byref(n))
        if rc == 0 or n.value == 0:
            return np.empty(0, dtype=np.float64)
        buf = np.empty(n.value, dtype=np.float64)
        self.dll.baf2sql_array_read_double(self.handle, int(array_id), buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        return buf

    def read_float(self, array_id):
        if array_id is None:
            return np.empty(0, dtype=np.float32)
        n = ctypes.c_uint64(0)
        rc = self.dll.baf2sql_array_get_num_elements(self.handle, int(array_id), ctypes.byref(n))
        if rc == 0 or n.value == 0:
            return np.empty(0, dtype=np.float32)
        buf = np.empty(n.value, dtype=np.float32)
        self.dll.baf2sql_array_read_float(self.handle, int(array_id), buf.ctypes.data_as(ctypes.POINTER(ctypes.c_float)))
        return buf

    def get_spectra_table(self):
        cur = self.con.cursor()
        cols = [c[1] for c in cur.execute("PRAGMA table_info(Spectra)").fetchall()]
        rows = cur.execute("SELECT Id, Rt, AcquisitionKey, Parent, LineMzId, LineIntensityId, ProfileMzId, ProfileIntensityId FROM Spectra ORDER BY Id").fetchall()
        # Also load Steps for MS2 precursor mass
        steps = {}
        tables = [r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
        if "Steps" in tables:
            scols = [c[1] for c in cur.execute("PRAGMA table_info(Steps)").fetchall()]
            for sr in cur.execute("SELECT TargetSpectrum, Number, IsolationType, ReactionType, MsLevel, Mass FROM Steps").fetchall():
                steps[sr[0]] = sr[5]  # precursor mass
        return rows, steps

if __name__ == "__main__":
    import pyopenms as oms
    _repo = Path(os.environ.get("LIPIDCAT_ROOT", Path(__file__).resolve().parents[2]))
    d1 = str(_repo / "raw_data/Eppendorf/Bruker_maXisII/Pos_Eppendorf-E27n30-BX_MS1_Full_FullRange_Rep01_20241027-ID60525.d")
    d2 = str(_repo / "raw_data/Eppendorf/Bruker_maXisII/Pos_Eppendorf-E27n30-BX_MS2_CID40_FullRange_B01_20241027-ID60526.d")

    t0 = time.time()
    with BafReader(d1) as r:
        rows, _ = r.get_spectra_table()
        # Read ALL MS1 scans in RT [12, 1500]s
        cnt = 0
        for sid, rt, ak, parent, lmz, lint, pmz, pint in rows:
            if ak == 1 and 12.0 <= rt <= 1500.0:
                m = r.read_double(lmz)
                i = r.read_float(lint)
                cnt += 1
    print(f"BafReader read {cnt} MS1 centroid scans from ID60525.d in {time.time()-t0:.2f}s!")

    # Cross-check exact equality against pilot mzML on scan 500!
    exp = oms.MSExperiment()
    oms.MzMLFile().load(str(_repo / "processed_data/exploration/01_bruker_eppendorf/mzml_pilot/Pos_Eppendorf-E27n30-BX_MS1_Full_FullRange_Rep01_20241027-ID60525.mzML"), exp)
    s_mzml = exp[500]
    m_mzml, i_mzml = s_mzml.get_peaks()
    with BafReader(d1) as r:
        rows, _ = r.get_spectra_table()
        sid, rt, ak, parent, lmz, lint, pmz, pint = rows[500]
        m_baf = r.read_double(lmz)
        i_baf = r.read_float(lint)
    print(f"Scan 500 cross-check: mzML(n={len(m_mzml)}, rt={s_mzml.getRT():.3f}) vs BAF(n={len(m_baf)}, rt={rt:.3f})")
    if len(m_mzml) == len(m_baf):
        print(f"  max |mz_diff| = {np.max(np.abs(m_mzml - m_baf)):.2e}, max |int_diff| = {np.max(np.abs(i_mzml - i_baf)):.2e}")

    # Test MS2 reading speed on ID60526.d!
    t1 = time.time()
    with BafReader(d2) as r:
        rows, steps = r.get_spectra_table()
        by_id = {row[0]: row for row in rows}
        ms2_rows = [row for row in rows if row[2] == 2]
        for sid, rt, ak, parent, lmz, lint, pmz, pint in ms2_rows:
            m2 = r.read_double(lmz)
            i2 = r.read_float(lint)
            if parent in by_id:
                p_row = by_id[parent]
                m1 = r.read_double(p_row[4])
                i1 = r.read_float(p_row[5])
    print(f"BafReader read all {len(ms2_rows)} MS2 + parent MS1 scans from ID60526.d in {time.time()-t1:.2f}s! Sample step mass: {list(steps.items())[:3]}")
