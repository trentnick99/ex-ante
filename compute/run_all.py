"""Compute ground truth for every question and write results/answers.json.

Usage:  python3 compute/run_all.py [id ...]
"""
import json
import os
import platform
import sys
import time
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

from registry import REGISTRY  # noqa: E402
import numtheory, combinatorics, games, analysis  # noqa: E402,F401


def main(ids):
    preds = tomllib.load(open(os.path.join(ROOT, "predictions.toml"), "rb"))["q"]
    known = [q["id"] for q in preds]
    missing = [q for q in known if q not in REGISTRY]
    extra = [q for q in REGISTRY if q not in known]
    assert not missing and not extra, (missing, extra)

    out_path = os.path.join(ROOT, "results", "answers.json")
    answers = json.load(open(out_path)) if os.path.exists(out_path) else {"answers": {}}
    answers["environment"] = {
        "python": platform.python_version(),
        "implementation": platform.python_implementation(),
        "platform": platform.platform(),
    }
    for qid in ids or known:
        fn, method = REGISTRY[qid]
        t0 = time.time()
        res = fn()
        dt = time.time() - t0
        entry = res if isinstance(res, dict) else {"value": res}
        entry.update(method=method, seconds=round(dt, 2))
        answers["answers"][qid] = entry
        print(f"{qid:24s} {entry['value']!r:>24}  ({dt:.1f}s)", flush=True)
        json.dump(answers, open(out_path, "w"), indent=1, sort_keys=True)
    answers["answers"] = {k: answers["answers"][k] for k in known if k in answers["answers"]}
    json.dump(answers, open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
