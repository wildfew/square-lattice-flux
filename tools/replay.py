"""Run the exact checks. Optional flags add Lean and NumPy diagnostics."""
from pathlib import Path
import subprocess
import sys
import argparse
import platform

ROOT = Path(__file__).resolve().parents[1]


def run(*args):
    print("\n$", *args, flush=True)
    result = subprocess.run(args, cwd=ROOT)
    print("Exit code:", result.returncode, flush=True)
    result.check_returncode()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lean", metavar="LEAN", help="path to the Lean 4.36 executable")
    ap.add_argument("--numerical", action="store_true", help="also run optional NumPy checks")
    ap.add_argument("--only-ratio", action="store_true", help="only the quarter-ratio calculations and inputs")
    ap.add_argument("--only-half", action="store_true", help="only the gapless half-filling work")
    args = ap.parse_args()
    if not __debug__ or sys.version_info < (3,10):
        raise RuntimeError("Python 3.10+ without -O required.")
    print("Python", platform.python_version())
    if args.only_half and args.only_ratio:
        ap.error("Select at most one restricted replay")
    for name in (() if args.only_ratio else ("verify_half", "verify_dirac")):
        run(sys.executable, "-B", "-S", "tools/"+name+".py")
    previous = ("verify_third", "audit_third", "verify_global_sos", "audit_global_sos",
                 "verify_ten_step", "verify_finite_test", "check_xy", "test_rejection",
                 "third_current_review", "third_quintic_review", "third_series_review",
                 "third_flat_test", "verify_wall_tension", "verify_straight_walls")
    ratio = ("verify_sharp_response", "verify_detuned", "verify_quarter_mixed",
             "verify_quarter_eight", "audit_quarter_eight")
    if args.only_ratio:
        previous = ("verify_global_sos","verify_ten_step","verify_finite_test")
    for name in (() if args.only_half else previous+ratio):
        run(sys.executable, "-B", "-S", "tools/"+name+".py")
    if args.lean:
        run(args.lean, "--version")
        previous_lean = () if args.only_half else ("LocalCertificate", "ThirdFlux", "GlobalSOS")
        selected = ("QuarterRatio",) if args.only_ratio else ("HalfFlux",)+previous_lean
        if not args.only_half and not args.only_ratio:
            selected += ("QuarterRatio",)
        for name in selected:
            run(args.lean, "lean/"+name+".lean")
    if args.numerical:
        previous_num = () if args.only_half else (
            "check_third", "check_third_current", "check_global_sos", "check_twist_locking",
            "third_gain_review", "check_wall_tension")
        selected = () if args.only_ratio else ("check_half", "check_dirac")+previous_num
        if not args.only_half:
            selected += ("check_quarter_detuning",)
        for name in selected:
            run(sys.executable, "-B", "tools/"+name+".py")
    print("\nAll selected checks passed.")


if __name__ == "__main__":
    main()
