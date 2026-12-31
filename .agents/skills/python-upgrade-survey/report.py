#!/usr/bin/env python3
"""Turn survey.py output into markdown tables for the Python-upgrade tracking issue.

Reads which requirement files each image installs from docker/Dockerfile.* (the
install-conda-deps.sh call), so it follows the Dockerfiles as they change.
Standard library only; runs anywhere.

Usage: report.py <survey.json> <repo_root>
"""
import glob
import json
import os
import re
import sys

ARCHES = ["linux-64", "linux-aarch64"]
ARCH_LABEL = {"linux-64": "amd64", "linux-aarch64": "arm64"}


def image_files(repo_root):
    """image -> list of (requirements file basename, x86_only)."""
    images = {}
    for path in sorted(glob.glob(os.path.join(repo_root, "docker", "Dockerfile.*"))):
        image = path.rsplit(".", 1)[1]
        text = open(path).read().replace("\\\n", " ")
        files = []
        for line in text.splitlines():
            if "install-conda-deps.sh" not in line or not line.lstrip().startswith("RUN"):
                continue
            for tok in re.findall(r"(--x86-only:)?(\S+\.txt)", line.split("&&")[0]):
                files.append((os.path.basename(tok[1]), bool(tok[0])))
        images[image] = files
    return images


def version_key(v):
    return [int(x) for x in v.split(".")]


def loose_version(v):
    """Rough ordering for package versions (stdlib only): numeric runs, compared in order."""
    return [int(x) for x in re.findall(r"\d+", v)]


def main():
    survey = json.load(open(sys.argv[1]))
    images = image_files(sys.argv[2])
    pys = survey["pythons"]
    baseline, targets = pys[0], pys[1:]
    reqs, res = survey["requirements"], survey["results"]

    def x86_only(name):
        return all(f.endswith("-x86.txt") for f in reqs[name]["files"])

    # package -> arch -> [target pythons that lack an in-spec build, or only have one older than
    # the baseline's newest (an old build with a loose `python >=` bound is usually not real
    # support)]. Packages that don't work on the baseline are left out: that's a spec problem.
    blockers, downgrades = {}, {}
    for name, by_arch in res.items():
        for arch, row in by_arch.items():
            nb = row["newest_by_python"]
            if row["python_agnostic"] or nb[baseline] is None or (arch != "linux-64" and x86_only(name)):
                continue
            missing = []
            for py in targets:
                if nb[py] is None:
                    missing.append(py)
                elif loose_version(nb[py]) < loose_version(nb[baseline]):
                    missing.append(py)
                    downgrades.setdefault(name, {})[(arch, py)] = nb[py]
            if missing:
                blockers.setdefault(name, {})[arch] = missing

    def image_blockers(image, py):
        out = set()
        for fname, x86 in images[image]:
            for arch in ARCHES:
                if x86 and arch != "linux-64":
                    continue
                for name, r in reqs.items():
                    if fname in r["files"] and py in blockers.get(name, {}).get(arch, []):
                        out.add(name)
        return sorted(out)

    print(f"| Image | {' | '.join(targets)} |")
    print("|---|" + "---|" * len(targets))
    for image in sorted(images, key=lambda i: (i != "baseimage", i)):
        if not images[image]:
            continue
        cells = []
        for py in targets:
            b = image_blockers(image, py)
            cells.append("✅" if not b else "❌ " + ", ".join(b))
        print(f"| {image} | {' | '.join(cells)} |")

    print()
    print("| Package | Spec | Files | Newest Python with an in-spec build | Missing for |")
    print("|---|---|---|---|---|")
    for name in sorted(blockers):
        newest_py, missing = [], []
        for arch in ARCHES:
            if arch not in res[name] or (arch != "linux-64" and x86_only(name)):
                continue
            nb = res[name][arch]["newest_by_python"]
            ok = [py for py in pys if nb[py] is not None and (arch, py) not in downgrades.get(name, {})]
            label = ARCH_LABEL[arch]
            newest_py.append(f"{label}: {max(ok, key=version_key) if ok else 'none'}")
            if arch in blockers[name]:
                notes = [py + (f" (only {downgrades[name][(arch, py)]})" if (arch, py) in downgrades.get(name, {}) else "")
                         for py in blockers[name][arch]]
                missing.append(f"{label}: {', '.join(notes)}")
        print(f"| {name} | `{', '.join(reqs[name]['specs'])}` | {', '.join(reqs[name]['files'])} "
              f"| {'; '.join(newest_py)} | {'; '.join(missing)} |")

    unavailable = sorted(n for n, by_arch in res.items()
                         for arch, row in by_arch.items() if row["n_in_spec"] == 0
                         and not (arch != "linux-64" and x86_only(n)))
    if unavailable:
        print()
        print("No in-spec build at all (check the spec or the channel): " + ", ".join(sorted(set(unavailable))))


if __name__ == "__main__":
    main()
