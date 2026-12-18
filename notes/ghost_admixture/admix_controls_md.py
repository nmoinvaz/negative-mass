#!/usr/bin/env python3
"""The observed check matrix of admix.md section 6, as a markdown table with exit codes.

    python3 admix_controls_md.py RAW_DIR          RAW_DIR = the I45-rpi5 folder of negative-mass-raw

Reads RAW_DIR/controls/<check>__<mutation>.rc (run_controls.sh) and RAW_DIR/planted/{planted,mut_<mutation>}.rc. The
expected column is the section 6 matrix: no mutation passes (exit 0), a listed mutation fires (exit non-zero), and a
mutation section 6 names as known not to fire stays silent (exit 0). A row whose observation differs from the expected
one is marked MISMATCH and the script exits 1. `planted` without a mutation is declared NOT MET in the record, so its
row shows what ran and is not counted as a mismatch of the matrix.
"""
import os
import sys

FIRES = {
    "cld": ["lapse_coeff", "ham_coeff"],
    "equiv": ["ghostsign_ham", "ghostdrop_slice", "ghostsign_slice", "ghost_speed"],
    "planted": ["ghostsign_ham", "ghostdrop_slice"],
    "constraint": ["ghostsign_ham", "ghostsign_slice"],
    "diag": ["ghostsign_ham", "tpp_sign", "psi_input"],
    "fits": ["period", "window", "gamma_plant"],
    "report": ["plant_gamma", "plant_Delta", "plant_fade", "plant_tpp", "plant_control", "one_dx", "seam_key"],
}
SILENT = {
    "cld": ["ghostsign_ham"],
    "equiv": ["lapse_coeff", "ham_coeff"],
    "constraint": ["ghost_speed", "lapse_coeff", "ham_coeff"],
    "diag": ["ghostsign_slice", "ghostdrop_slice"],
}


def rc_of(raw, check, mut):
    if check == "planted":
        f = os.path.join(raw, "planted", "planted.rc" if mut == "none" else f"mut_{mut}.rc")
    elif check == "rates":
        f = os.path.join(raw, "controls", "rates__none.rc")
    else:
        f = os.path.join(raw, "controls", f"{check}__{mut}.rc")
    try:
        return int(open(f).read().split()[0])
    except (OSError, ValueError, IndexError):
        return None


def main():
    raw = sys.argv[1]
    rows = []
    for check in ("cld", "equiv", "planted", "constraint", "diag", "fits", "report", "rates"):
        rows.append((check, "none", "pass"))
        for m in FIRES.get(check, []):
            rows.append((check, m, "fires"))
        for m in SILENT.get(check, []):
            rows.append((check, m, "silent"))
    print("| check | mutation | expected | exit code | observed |")
    print("|---|---|---|---|---|")
    bad = 0
    for check, mut, exp in rows:
        rc = rc_of(raw, check, mut)
        if rc is None:
            obs, flag = "not run", "MISSING"
        else:
            obs = "pass" if rc == 0 else ("fails" if mut == "none" else "fires")
            if mut != "none" and exp == "silent" and rc == 0:
                obs = "silent"
            ok = (exp == "pass" and rc == 0) or (exp == "fires" and rc != 0) or (exp == "silent" and rc == 0)
            flag = "" if ok else ("declared NOT MET" if (check, mut) == ("planted", "none") else "MISMATCH")
        if flag in ("MISMATCH", "MISSING"):
            bad += 1
        print(f"| `{check}` | {mut} | {exp} | {'-' if rc is None else rc} | {obs}{' ' + flag if flag else ''} |")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
