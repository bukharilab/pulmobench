"""
Canonical digests of PulmoBench result files, for independent reproduction.

A result file is digested after removing run-specific fields (timestamps and
per-run wall-clock times), with keys sorted, so two runs that produced the same
results produce the same digest regardless of when or how fast they ran.

    python pulmobench/result_digest.py write  > release_v5/expected_results.sha256
    python pulmobench/result_digest.py check release_v5/expected_results.sha256
"""
import hashlib
import json
import os
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = ["tempResults/pulmobench_v5.json",
         "tempResults/pulmobench_v5_learned.json",
         "tempResults/pulmokg_association_rebuild_v5.json",
         "tempResults/pulmobench_mapping_v5.tsv",
         "pulmobench/extension_panel_v5.json"]
VOLATILE = {"generated", "seconds"}


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k not in VOLATILE}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def digest(path):
    p = os.path.join(BASE, path)
    if path.endswith(".json"):
        data = json.dumps(strip(json.load(open(p))), sort_keys=True).encode()
    else:
        data = open(p, "rb").read()
    return hashlib.sha256(data).hexdigest()


if __name__ == "__main__":
    if sys.argv[1] == "write":
        for f in FILES:
            print(f"{digest(f)}  {f}")
    else:
        ok = True
        for line in open(sys.argv[2]):
            h, f = line.split()
            got = digest(f)
            same = got == h
            ok &= same
            print(f"{'MATCH   ' if same else 'DIFFERS '} {f}")
        print("ALL RESULTS REPRODUCED" if ok else "SOME RESULTS DIFFER -- see above")
        sys.exit(0 if ok else 1)
