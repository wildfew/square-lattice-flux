"""In-memory negative controls for the exact checkers. No data files are changed."""
import json
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

import verify_third as third
import verify_global_sos as fourth
import verify_quarter_eight as eight


def rejection(name, test, value, change):
    data = json.loads(value)
    change(data)
    try:
        with redirect_stdout(StringIO()):
            test(data)
    except AssertionError:
        print("Rejected", name)
        return
    raise RuntimeError("Accepted altered data: " + name)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required.")
    root = Path(__file__).resolve().parents[1] / "verification"
    a = (root / "third-gram.json").read_text(encoding="utf8")
    b = (root / "global-gram.json").read_text(encoding="utf8")
    c = (root / "quarter-eight.json").read_text(encoding="utf8")
    for key, fn, payload in (("edge", third.replay, a), ("short", third.replay, a),
                             ("quarter", fourth.replay, b), ("eight", eight.replay, c)):
        def alter(d, sign):
            val = (d if key in ("quarter","eight") else d[key])["blocks"][0][0]
            val[0] = val[0]+1 if sign else -1
        rejection(key+" diagonal +1", fn, payload, lambda d: alter(d, True))
        rejection(key+" diagonal -1", fn, payload, lambda d: alter(d, False))


if __name__ == "__main__":
    main()
