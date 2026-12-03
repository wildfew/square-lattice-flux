"""Optional NumPy reconstruction of the eight-step certificate. Never overwrites."""
from pathlib import Path
import json
import sys
import build_global_sos as builder
import verify_quarter_eight as proof


def main(path):
    builder.blocks = proof.blocks
    builder.difference = proof.difference
    builder.BASE = proof.BASE
    d,cs = builder.tables()
    t = proof.target()
    assert len(d)==2629 and not t.keys()-d.keys()
    y = builder.solve(d,cs,t,margin=.002)
    data = builder.exact(cs,d,t,y,scale=10**6)
    proof.replay(data)
    with path.open('x',encoding='utf8') as f:
        json.dump(data,f,separators=(',',':'))


if __name__ == '__main__':
    if len(sys.argv)!=2 or not __debug__:
        raise SystemExit("Usage: python -B tools/build_quarter_eight.py NEW.json")
    main(Path(sys.argv[1]))
