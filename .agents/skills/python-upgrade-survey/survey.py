#!/usr/bin/env python3
"""Survey conda build availability of our requirements across Python versions.

For every spec in docker/requirements/*.txt, and for each target Python version
and architecture, find the newest package version that (a) satisfies our spec
and (b) has a build installable on that Python. Only each package's own
`python` / `python_abi` dependency is evaluated; this is NOT a full solve.

Needs `conda` (for MatchSpec / VersionOrder) and `zstandard`. Downloads the
full conda-forge and bioconda repodata (several GB in memory): run it on a
large-memory machine (e.g. e2-highmem-4 via dsub), not a laptop or small VM.

Usage: survey.py <requirements_dir> <out.json> [3.12 3.13 ...]
"""
import gc
import glob
import io
import json
import os
import sys
import urllib.request

import zstandard
from conda.models.match_spec import MatchSpec
from conda.models.version import VersionOrder

ARCHES = ["linux-64", "linux-aarch64"]
CHANNELS = ["conda-forge", "bioconda"]


def read_requirements(req_dir):
    reqs = {}
    for path in sorted(glob.glob(os.path.join(req_dir, "*.txt"))):
        base = os.path.basename(path)
        for line in open(path):
            line = line.split("#")[0].strip()
            if not line:
                continue
            ms = MatchSpec(line)
            r = reqs.setdefault(ms.name, {"specs": [], "files": set()})
            r["specs"].append(ms)
            r["files"].add(base)
    return reqs


def fetch(channel, subdir, names):
    """Return the records in one channel/subdir whose name is in `names`."""
    url = f"https://conda.anaconda.org/{channel}/{subdir}/repodata.json.zst"
    print("fetch", url, file=sys.stderr, flush=True)
    raw = urllib.request.urlopen(url, timeout=600).read()
    data = zstandard.ZstdDecompressor().stream_reader(io.BytesIO(raw)).read()
    del raw
    repodata = json.loads(data)
    del data
    recs = []
    for key in ("packages", "packages.conda"):
        for r in repodata.get(key, {}).values():
            if r.get("name") in names:
                recs.append({"name": r["name"], "version": r["version"],
                             "build": r.get("build", ""), "build_number": r.get("build_number", 0),
                             "depends": r.get("depends", [])})
    del repodata
    gc.collect()
    return recs


def fake_python(pyver):
    """Stand-in records for an interpreter: CPython, not free-threaded (cp313, not cp313t)."""
    tag = pyver.replace(".", "")
    return {"python": {"name": "python", "version": pyver + ".0", "build": "h_cpython", "build_number": 0},
            "python_abi": {"name": "python_abi", "version": pyver, "build": f"8_cp{tag}", "build_number": 0}}


def python_ok(rec, pyver):
    fake = fake_python(pyver)
    for dep in rec["depends"]:
        n = dep.split()[0]
        if n in fake:
            try:
                if not MatchSpec(dep).match(fake[n]):
                    return False
            except Exception:
                return False
    return True


def uses_python(rec):
    return any(dep.split()[0] in ("python", "python_abi") for dep in rec["depends"])


def newest(versions):
    return max(versions, key=VersionOrder) if versions else None


def main():
    req_dir, out_path = sys.argv[1], sys.argv[2]
    pys = sys.argv[3:] or ["3.12", "3.13", "3.14", "3.15"]
    reqs = read_requirements(req_dir)
    names = set(reqs)
    print(len(names), "package names", file=sys.stderr)

    records = {sd: [] for sd in ARCHES + ["noarch"]}
    for ch in CHANNELS:
        for sd in ARCHES + ["noarch"]:
            records[sd] += fetch(ch, sd, names)

    results = {}
    for name, r in sorted(reqs.items()):
        for arch in ARCHES:
            cand = [x for x in records[arch] + records["noarch"] if x["name"] == name]
            in_spec = [x for x in cand if all(ms.match(x) for ms in r["specs"])]
            row = {"newest_any": newest([x["version"] for x in cand]),
                   "n_in_spec": len(in_spec),
                   "python_agnostic": bool(in_spec) and not any(uses_python(x) for x in in_spec),
                   "newest_by_python": {py: newest([x["version"] for x in in_spec if python_ok(x, py)])
                                        for py in pys}}
            results.setdefault(name, {})[arch] = row

    out = {"pythons": pys,
           "requirements": {n: {"specs": [str(s) for s in r["specs"]], "files": sorted(r["files"])}
                            for n, r in reqs.items()},
           "results": results}
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", out_path, file=sys.stderr)


if __name__ == "__main__":
    main()
