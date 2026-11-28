#!/usr/bin/env python3
"""#267's settled_mass_member.py with a roundoff realization on every run's data (#285).

    python3 settled_mass_rn.py --noise=U --seed=S job    --h=H --e=E --out=DIR --pstar=ROOT
    python3 settled_mass_rn.py --noise=U --seed=S member --h=H --e=E --out=DIR --pstar=ROOT

dn.ellis_rays is wrapped so that each data it returns gets #253's add_noise (relative noise U x 2^-52, uniform, on every node but
the corner) with the seed S x 1000 + k for its k-th call in this process; settled_mass_member.py then runs unchanged. U = 0 leaves every
run bit for bit (add_noise returns at once). The number of wrapped calls and their seeds are printed at the end.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def main():
    argv = sys.argv[1:]
    opt = {a.split("=", 1)[0]: a.split("=", 1)[1] for a in argv if a.startswith("--noise=") or a.startswith("--seed=")}
    if set(opt) != {"--noise", "--seed"}:
        raise SystemExit(__doc__)
    u, s = float(opt["--noise"]), int(opt["--seed"])
    if os.name == "nt":                                   # no `resource` on Windows: ru_maxrss (KB) from the peak working set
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
    import dn
    import settled_mass_g as g
    import settled_mass_member as smm
    orig = dn.ellis_rays
    calls = []

    def noisy(*a, **k):
        d = orig(*a, **k)
        seed = s * 1000 + len(calls)
        g.add_noise(d, u * g.ULP, seed)
        calls.append(seed)
        return d

    dn.ellis_rays = noisy
    print(f"settled_mass_rn.py: noise {u:g} x 2^-52, seed {s}", flush=True)
    sys.argv = [os.path.join(HERE, "settled_mass_member.py")] + [a for a in argv if not (a.startswith("--noise=") or a.startswith("--seed="))]
    try:
        smm.main()
    finally:
        print(f"settled_mass_rn.py: {len(calls)} data with noise {u:g} x 2^-52, seeds {calls}", flush=True)


if __name__ == "__main__":
    main()
