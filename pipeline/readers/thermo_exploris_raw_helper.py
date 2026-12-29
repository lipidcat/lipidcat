import os
import numpy as np
import clr

THERMO_DLL_DIR = os.environ.get("THERMO_RAWFILEREADER_DIR", "").strip()
if not THERMO_DLL_DIR:
    raise RuntimeError(
        "Set the THERMO_RAWFILEREADER_DIR environment variable to the directory containing ThermoFisher.CommonCore.*.dll."
    )
clr.AddReference(os.path.join(THERMO_DLL_DIR, "ThermoFisher.CommonCore.Data.dll"))
clr.AddReference(os.path.join(THERMO_DLL_DIR, "ThermoFisher.CommonCore.RawFileReader.dll"))
from ThermoFisher.CommonCore.RawFileReader import RawFileReaderAdapter
from ThermoFisher.CommonCore.Data.Business import Device
from System.Runtime.InteropServices import Marshal
from System import IntPtr


def dotnet_double_to_np(arr):
    if arr is None:
        return np.empty(0, dtype=np.float64)
    n = arr.Length
    if n == 0:
        return np.empty(0, dtype=np.float64)
    out = np.empty(n, dtype=np.float64)
    Marshal.Copy(arr, 0, IntPtr(out.ctypes.data), n)
    return out


def get_centroid_arrays(raw, scan_num):
    cs = raw.GetCentroidStream(scan_num, False)
    if cs is None or cs.Length == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)
    return dotnet_double_to_np(cs.Masses), dotnet_double_to_np(cs.Intensities)


def open_raw(path):
    raw = RawFileReaderAdapter.FileFactory(path)
    raw.SelectInstrument(Device.MS, 1)
    return raw
