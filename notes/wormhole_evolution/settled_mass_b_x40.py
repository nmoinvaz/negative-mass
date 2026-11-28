#!/usr/bin/env python3
"""#266's settled_mass_b.py near the end of G's stall (#286 part 1): X = 40 and a longer chain, then its main() unchanged.

    python3 settled_mass_b_x40.py pstar  --B=0.15 --h=0.01 --out=DIR
    python3 settled_mass_b_x40.py job    --B=0.15 --h=0.01 --out=DIR --pstar=ROOT
    python3 settled_mass_b_x40.py member --B=0.15 --h=0.01 --out=DIR --pstar=ROOT

At B = 0.15 #266 found the bisection stopping "static through X" at hi - lo 9e-14 to 2e-13 with X = 28, and the chain (dxp = 12)
ending by "columns exhausted" at e^-f = 9e5, short of the limit 1.57e6. Here X = 40 (threshold.CRIT's X of family G at D = 4)
and dxp = DXP (settled_mass.CRIT), and B = 0.155 takes B = 0.15's bracket. Nothing else changes; settled_mass_b.py's checks of
#41's declared chain (analyze, CFG) are not run by these commands.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
X40 = 40.0
DXP = 18.0


def win_resource():
    """No `resource` on Windows: ru_maxrss (KB) from the peak working set, as settled_mass_rn.py does (#285)."""
    import ctypes
    import types
    from ctypes import wintypes

    class PMC(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [(n, ctypes.c_size_t) for n in (
            "PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage", "QuotaPagedPoolUsage",
            "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]

    gpmi = ctypes.WinDLL("psapi", use_last_error=True).GetProcessMemoryInfo
    gpmi.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
    gcp = ctypes.WinDLL("kernel32").GetCurrentProcess
    gcp.restype = wintypes.HANDLE

    def getrusage(_who):
        m = PMC()
        m.cb = ctypes.sizeof(m)
        if not gpmi(gcp(), ctypes.byref(m), m.cb):
            raise ctypes.WinError(ctypes.get_last_error())
        return types.SimpleNamespace(ru_maxrss=m.PeakWorkingSetSize / 1024.0)

    sys.modules["resource"] = types.SimpleNamespace(RUSAGE_SELF=0, getrusage=getrusage)


def main():
    if os.name == "nt":
        win_resource()
    import settled_mass_b as b
    b.th.CRIT["X"]["G"][b.ND] = X40
    b.sm.CRIT["dxp"] = DXP
    b.BRACKET.setdefault(("G", 0.155), b.BRACKET[("G", 0.15)])
    print(f"settled_mass_b_x40.py: X = {X40:g}, dxp = {DXP:g}, brackets {b.BRACKET[('G', 0.15)]} (B = 0.15, 0.155)", flush=True)
    sys.argv = [os.path.join(HERE, "settled_mass_b.py")] + sys.argv[1:]
    b.main()


if __name__ == "__main__":
    main()
