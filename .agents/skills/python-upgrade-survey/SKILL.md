# Python Upgrade Survey

Checks which of our conda dependencies have builds for newer Python versions, on both
amd64 (linux-64) and arm64 (linux-aarch64). Use it to refresh the tracking issue for
moving the images off their current Python
([#1176](https://github.com/broadinstitute/viral-ngs/issues/1176)).

## What it checks (and what it doesn't)

`survey.py` reads every spec in `docker/requirements/*.txt`. It downloads the full
conda-forge and bioconda repodata for linux-64, linux-aarch64 and noarch. For each package,
Python version and arch, it records the newest version that:

1. satisfies our spec (e.g. `tensorflow<2.19`), and
2. has a build whose own `python` / `python_abi` dependency allows that Python. A build with
   neither dependency counts as Python-agnostic and is available everywhere.

It does **not** solve environments. Two packages can each have 3.14 builds and still conflict
through their dependencies. For that, follow up with full dry-run solves
(`micromamba create --dry-run python=3.X --file ...`) for each image, the way
`install-conda-deps.sh` installs them.

`report.py` turns the JSON into the two markdown tables used in the tracking issue:
- image × Python, with the blocking packages for each;
- blocking packages, with the newest Python each supports.

It works out which requirement files each image installs by parsing the
`install-conda-deps.sh` call in each `docker/Dockerfile.*`, including `--x86-only:` files.
It flags a target Python as blocked when:
- no in-spec build exists for it, or
- the only builds are *older* than what the baseline (first) Python gets. In practice that
  means an ancient build with a loose `python >=3.x` bound, e.g. tensorflow 1.13.2. It is
  shown as "(only X)".

## Running it

The repodata takes several GB of memory once parsed. Run `survey.py` on Batch, not locally
(see the `dsub-batch-jobs` skill). It finishes in about 5 minutes on an `e2-highmem-4`.

```bash
STAGE=gs://<bucket>/python-upgrade-survey
gcloud storage cp docker/requirements/*.txt $STAGE/in/req/
gcloud storage cp .agents/skills/python-upgrade-survey/survey.py $STAGE/in/

dsub --provider google-batch --project <gcp-project> --regions us-central1 \
  --logging $STAGE/logs/ \
  --image mambaorg/micromamba:2.9.0-ubuntu26.04 \
  --machine-type e2-highmem-4 --boot-disk-size 30 --disk-size 30 \
  --input-recursive IN=$STAGE/in \
  --output OUT=$STAGE/out/survey.json \
  --command 'micromamba install -y -n base -c conda-forge python=3.12 conda zstandard >/dev/null 2>&1 &&
             /opt/conda/bin/python3 ${IN}/survey.py ${IN}/req ${OUT} 3.12 3.13 3.14 3.15' \
  --wait

gcloud storage cp $STAGE/out/survey.json /tmp/survey.json
python3 .agents/skills/python-upgrade-survey/report.py /tmp/survey.json .
gcloud storage rm -r $STAGE   # clean up
```

The Python versions are positional arguments. The **first is the baseline**, normally the
images' current Python, and the rest are the targets. When a new Python comes out, add it to
the list. When the images move to a new Python, make that the baseline.

## Refreshing the tracking issue

1. Run the survey and the report as above.
2. Replace the tables in the issue body with the new ones, and update the "as of" date and
   the hand-written notes, such as why a pin exists or arch caveats. Edit the body with
   `gh issue edit <n> --body-file`.
3. Add a dated comment saying what changed since the last refresh, e.g. "pysam now has 3.15
   builds; 3.14 is now blocked only by tensorflow". This keeps a history.

## Gotchas

- **Old builds with loose bounds.** Some packages have very old builds that declare only
  `python >=3.5` and so "match" any future Python (tensorflow 1.13.2 is one). `report.py`
  treats those as blockers, but read the "(only X)" notes.
- **Spec pins matter.** A blocker can come from our own pin, not from upstream. tensorflow
  2.21 has py3.13 builds on amd64, but our `<2.19` pin excludes them. Check the comment above
  a pin before reporting a package as blocked upstream.
- **Free-threaded builds** (`cp313t`) are not counted as support for the normal interpreter.
- **`freebayes.txt`** goes into its own environment, not the base Python's. Treat its result
  as informational.
