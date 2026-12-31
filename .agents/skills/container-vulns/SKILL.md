# Container Vulnerability Management

Guidance for scanning, triaging, and mitigating container image vulnerabilities
in the viral-ngs Docker image hierarchy.

## Scanning

Container images are scanned for vulnerabilities using [Trivy](https://aquasecurity.github.io/trivy/):

### PR/Push Scans (`docker.yml`)

- Runs on every PR/push after image build
- **SARIF scan**: CRITICAL/HIGH, fixable-only → uploads to GitHub Security tab
- **JSON scan**: CRITICAL/HIGH, fixable-only, **exit-code: 1** → gates CI (fails if CVEs found)
- Both apply `.trivyignore.yaml` and `.trivy-ignore-policy.rego`

### Scheduled Scans (`container-scan.yml`)

- Runs daily at 09:00 UTC on published `main-mega-amd64` image
- **SARIF scan**: CRITICAL/HIGH, fixable-only → uploads to GitHub Security tab
- **JSON scan**: CRITICAL/HIGH/MEDIUM, all vulnerabilities (fixable + non-fixable), **exit-code: 0** → uploaded as artifact for comprehensive debugging and Claude analysis
- When new fixable HIGH/CRITICAL CVEs are detected (i.e. IDs that no open or closed GH issue title names, directly or by a CVE/GHSA alias — `.github/scripts/cve_pipeline.py new-ids`), the workflow invokes Claude Sonnet 5.5 on Vertex AI to triage each one and files a GitHub issue per CVE (labels: `security`, `cve`)
- **Auto-fix PR (`cve-fix-pr` job)**: after new issues are filed, Claude assesses *all* currently-open `cve` issues and fixes **as many as it can in one PR** — each issue judged on its own against the moderate confidence bar (version-floor bump, precedent-mirroring Dockerfile mitigation, precedent-mirroring `.trivyignore.yaml` entry, or a `REBUILD_EPOCH` bump for an issue the apt probe found `actionable`). The ones it cannot fix today are listed under **"Not assessed"** in the PR body with a reason each; that list is normally non-empty and is the handover to a human. It writes a `SKIPPED.md` decision-log artifact only when it can fix *nothing*. This replaced an all-or-nothing rule — "every open issue cleanly or no PR" — under which a single CVE awaiting an upstream patch blocked every other fix indefinitely. The PR is authored with a GitHub App token so it triggers the required CI checks. Its title, which is what release notes list, names the advisories it closes: the agent writes `TITLE.txt`, and `cve_pipeline.py pr-title` uses it only if it is plain text naming every closed advisory, otherwise it lists the closed issues' IDs grouped by package.
- **Recovery / manual re-run**: the auto-fix job fires when the scan finds a *new* CVE **or** when the apt probe reports an already-open issue as `actionable`. A fix run that failed or skipped for some other reason still will not retry on its own; to re-run it on demand against all currently-open `cve` issues, dispatch manually: `gh workflow run container-scan.yml -f force_fix_pr=true`
- **Apt probe and the waiting/actionable lifecycle (`backlog` job)**: `cve_pipeline.py backlog` sorts the open `cve` issues this workflow filed. It runs in its own job **after `file-issues`**, so the issues filed by today's run are classified too — computing it inside `scan` meant a CVE filed this morning was in neither list when the agent read the file, leaving it no legal move. An issue is classified on its Ubuntu (`os-pkgs`) findings and starts out **`waiting`** — no requirements pin can fix an os-package, so there is nothing for the agent to propose until the archive moves. The job then runs `apt-cache policy` for each waiting package **inside the image `Dockerfile.baseimage` builds `FROM`**, which is where the real `apt-get upgrade` runs, and compares with `dpkg --compare-versions`. An issue becomes **`actionable`** only when *every* package it names has a candidate satisfying *every* fixed version it carries — a rebuild that clears only some leaves a fixable finding in the scan, so the PR's own CI would fail. Only findings at the gate's own severities (`HIGH`/`CRITICAL`) are classified. `trivy-results.json` is deliberately generated *wider* than the gate — `CRITICAL,HIGH,MEDIUM` and `ignore-unfixed: false` — so downstream readers get the fuller picture and because tools disagree about severity; so anything here that mirrors a gate decision narrows explicitly rather than assuming the file is already narrow. A MEDIUM finding never fails CI, so it must not hold an issue in `waiting`, must not force `closes` false and keep it open for ever, and must not on its own justify a 12-image rebuild.

  Three arrays qualify the Ubuntu findings. **`unfixed`** (Trivy reports no fixed version at all) does **not** block, because `docker.yml`'s gate sets `ignore-unfixed: true` so such a finding never fails CI — blocking on it would leave the issue's *other* packages, which do fail CI, unfixable for good. **`nonos`** (a conda/pip copy of the same library, which one advisory often hits alongside Ubuntu's) does not block either: a rebuild refetches the Ubuntu archive only, so the conda copy is a remainder, fixable separately by a version floor. Earlier the whole issue was discarded when any finding was non-Ubuntu, which left its Ubuntu half unfixable for good. **`unparseable`** (a fix exists but the name or version was not Debian-shaped, so the probe was never asked) does block, because there we genuinely cannot tell.

  **`unfixed` and `nonos` are remainders, and a remainder means the issue must stay open.** Each `actionable` entry carries **`closes`**, false when either is non-empty, and the agent writes a bare `#N` reference instead of `Closes #N` for those. **This is enforced, not merely asked for:** before `cve-fix-pr-open` turns `PROCEED.md` into a PR body, `cve_pipeline.py check-pr-body` refuses a body that closes an issue the backlog marked `closes: false`, that closes anything which is not an open `cve` issue (the hazard being a stray "fixes #1192" in prose, which GitHub acts on), that uses a closing form other than `Closes #<N>` (GitHub honours `owner/repo#N`, `GH-N` and issue URLs, none of which the workflow's own parsers read — so they would close an issue with every check bypassed), or whose "Still open after this" list names an issue that does not exist — that list is read as coverage, so a wrong number there can mark an unrelated PR superseded. The backlog comes from a job that runs no agent, so it is evidence the agent could not have written. This is not a nicety: `new-ids` dedups against closed issues as well as open ones, so closing an issue whose remainder is still live removes that advisory from the pipeline permanently — no new issue, no backlog entry, no auto-fix — while the Trivy gate still turns the whole repo red the day Ubuntu publishes the rest. The two lists are disjoint, so the agent is never told both to ignore an issue and to fix it. `actionable_ids` widens the `cve-fix-pr` gate, which is what lets an issue filed weeks ago still get a PR: once filed, a CVE is never "new" again. `update-cve-issue-state` puts a `waiting-upstream` label on waiting issues and comments once; the label is the state, so nothing is said on the days that follow. Fails soft — a broken probe means nothing is actionable that run, and the `probe_ok` flag it writes stops `update-cve-issue-state` from telling every issue it is waiting again on the strength of a picture nobody probed.
- **A new auto-fix PR supersedes any earlier one it provably covers.** An unmerged PR has landed nothing, so the CVEs it names are still live and still the agent's to fix — each run proposes today's full fixable set. That set is usually, but not always, a superset of an open PR's: the agent opens its PR even when its set is smaller, so two open auto-fix PRs are a legitimate state. `cve-fix-pr-open` then labels the older PR `superseded` and comments; **it does not close it** (every closure in this pipeline is a human's). Supersession is **computed, not trusted**: `cve_pipeline.py supersedes` compares `Closes` lines and marks a PR only when the new one **closes** every issue it covers. Coverage is closures **plus** the "Still open after this" entries, because an issue fixed in part but deliberately left open is real work that lives only in that PR; and the match has to be a closure, because two PRs can fix *different halves* of one issue (the conda copy and the Ubuntu copy) and the issue number cannot tell them apart. Further: its number is lower (so overlapping runs cannot each declare the other obsolete), and its branch is `cve-fix/*` (so a maintainer's own PR carrying the label is never touched). Issues a maintainer has already closed by hand are discounted first — they are not outstanding work, and without that one hand-closed issue would pin an obsolete PR open for good. The prompt asks the agent for a superset, but that is an instruction to a model: two runs can produce incomparable sets, and telling a maintainer their PR is obsolete when it carries the only fix for something invites them to close it. This matters most for `REBUILD_EPOCH`: a bump refetches everything the archive has published, not just the packages the PR names, so a later bump subsumes an earlier one entirely and two epoch PRs always conflict on the same line. Related and counter-intuitive: **re-running CI on a blocked epoch PR does not help** — `docker.yml` caches per branch (`cache-baseimage-amd64-<prefix>`), so it rebuilds from its own cache and refetches nothing. Only a new epoch value forces a refetch, which is why a stuck PR is replaced rather than retried. So the agent's dedup rule reads the open PR's **check status**, not just its `Closes` lines: an identical issue set whose checks are green means there is nothing to add, but an identical set whose checks are *failing* means that PR is stuck and wants replacing. A PR already labelled `superseded` is filtered out of the agent's view entirely, or a human closing the newer PR would leave the older one as a same-set match and trap the agent into skipping for good.
- **Red CI while a CVE waits on upstream is expected and is yours to action.** `docker.yml`'s Trivy gate (`severity: CRITICAL,HIGH`, `ignore-unfixed: true`, `exit-code: 1`) fails on **any** fixable HIGH/CRITICAL regardless of what the PR under test changes — so while one CVE waits on the Ubuntu archive, *every* PR in the repo is red, auto-fix PRs included. That is accepted rather than routed around: it is a signal for maintainers, not something the pipeline should suppress. What is not accepted is letting it stall the pipeline, which is why the all-or-nothing rule and whole-run dedup are both gone.
- **Conda availability probe**: both Claude steps are preceded by `.github/scripts/probe-conda-availability.py`, which queries the conda-forge and bioconda APIs and writes `.cve-fix-context/conda-availability.json`. Per affected package it reports whether the Trivy `FixedVersion` exists on a channel, whether it is built for **both** `linux-64` and `linux-aarch64` (or is `noarch`), whether a requirements pin can fix the finding at all (`fix_shape` — an Ubuntu `os-package` or a `bundled-jar` cannot), and which other pinned packages carry a constraint that would exclude the fix version (`constrained_by`, e.g. `pyopenssl<50` capping `cryptography`). Uploaded as a workflow artifact. Before this existed the agents had no network tool at all and skipped *every* version-floor bump as unverifiable — the primary category the pipeline was built for.
- **CI verifies ARM64, so the agent does not have to**: `docker.yml` builds all six tiers for both amd64 and native arm64 on every PR and re-scans each with Trivy, so a solver conflict from a floor bump fails required checks before merge. The auto-fix prompt says so explicitly and instructs the agent to reserve SKIP for "I cannot determine *what* the fix is", not "I cannot prove the fix works". Unproven solvability used to be the standard reason for skipping.
- **Steering the bot via issue comments**: maintainer comments on a `cve` issue are passed to the auto-fix agent and outrank the machine-generated issue body — use them to specify or amend a fix. Comments are hard-filtered to `OWNER`/`MEMBER`/`COLLABORATOR` in the workflow's `jq`, not in the prompt: this is a public repo, so an unfiltered comments array would be an untrusted-instruction channel into an agent that edits files and opens PRs.
- **Agent guardrails**: each agent runs in a job of its own (`triage`, `cve-fix-pr`) whose `GITHUB_TOKEN` is read-only. Writes happen in jobs no agent ran in: `scan` uploads SARIF, `file-issues` files the triage reports (only for the IDs it asked about), and `cve-fix-pr-open` applies the auto-fix agent's patch to a fresh checkout and is the only job holding the GitHub App token. That split matters because claude-code-action exports its `github_token` into the agent's environment, and an agent with Write has to be assumed able to run code in its job (`git grep -O<cmd>` is on its allowlist; `.git/config` it writes is obeyed by any later git command). `cve-fix-pr-open` treats the patch as untrusted: it must stay inside the path allowlist (`docker/requirements/*.txt`, `docker/Dockerfile.*`, `.trivyignore.yaml`), change only the text content of regular files (no binary content, symlinks, modes or renames), and pass gitleaks along with the PR body and title. It checks out `github.sha` itself rather than taking a commit from the agent's job. The auto-fix agent has domain-scoped `WebFetch` (no `WebSearch`, since its output is committed); the triage agent gets `WebSearch` too.
- The Vertex/WIF infra used here is documented in `.agents/skills/claude-on-vertex-ci/SKILL.md`

**Key difference**: The scheduled scan's JSON output includes MEDIUM severity and non-fixable vulnerabilities to provide full visibility for risk assessment and debugging, while the control flow (issue filing, CI gates) still filters to fixable HIGH/CRITICAL only.

Per-CVE exceptions go in `.trivyignore.yaml` with mandatory justification comments.

The file uses Trivy's **YAML** ignore format rather than the one-CVE-per-line plain text
format, because a plain-text line matches a CVE ID *globally* -- it suppresses that CVE
anywhere in the image, including copies nobody assessed. Every entry must be scoped:

- `paths: [...]` -- match by file location; globs work (`opt/conda/share/snpeff-*/snpEff.jar`),
  which survives version bumps. Use for findings that carry a `PkgPath`, e.g. a dependency
  inside a fat JAR.
- `purls: [...]` -- match by package identity + version (`pkg:pypi/setuptools@70.3.0`). Use
  for findings with **no** `PkgPath`. In particular, anything Trivy derives from an embedded
  SBOM (the record shows `"AnalyzedBy": "sbom"`) has no file path, so `paths` cannot match it
  -- pip ships such an SBOM at `pip/_vendor/bom.cdx.json` describing its vendored deps.

Scoping means that if the same CVE later appears somewhere unassessed, it is reported
instead of silently suppressed.

**Key entries by CVE ID when there is one.** Trivy reports a GitHub advisory under its GHSA ID
only while no CVE is assigned. Once one is, the finding's `VulnerabilityID` becomes the CVE and
the GHSA ID moves to `VendorIDs`. Ignore entries match `VulnerabilityID` only, so a GHSA-keyed
entry stops matching and the finding comes back. When the scheduled scan sees a finding whose
alias is already tracked by an issue, it files no new issue and logs a warning naming both IDs:
that is the cue to re-key the entry.

## Rego Policy (`.trivy-ignore-policy.rego`)

The Rego policy filters CVEs that are architecturally inapplicable to ephemeral batch containers:

- **AV:P** (Physical access required) -- containers are cloud-hosted
- **AV:A** (Adjacent network required) -- no attacker on same network segment
- **AV:L + UI:R** (Local + user interaction) -- no interactive sessions
- **AV:L + PR:H** (Local + high privileges) -- containers run non-root
- **AV:L + S:U** (Local + scope unchanged) -- attacker already has code execution and impact stays within the ephemeral container

Changes to this policy should be reviewed carefully. The comments in the file explain the rationale and risk for each rule.

## Ubuntu packages, the layer cache, and `ARG REBUILD_EPOCH`

**Never add package names to an `apt-get upgrade` line.** `apt-get upgrade` upgrades every
installed package whether or not names follow it, so appending one changes nothing about what
gets upgraded. What it *did* change was the `RUN` command string -- and Docker keys a layer on
the command string, not on what that command fetches from the network. The append busted the
layer cache, which forced a refetch from the Ubuntu archive. That was the whole mechanism, and
nobody designed it: the list had reached fourteen packages and read like a pin list.

`docker/Dockerfile.baseimage` now carries `ARG REBUILD_EPOCH`, a UTC datetime referenced from
the first `RUN`. **Bumping it to the current time is the fix** for a CVE whose upstream fix is
published but is not reaching the image through a cached layer. It invalidates that layer and
everything beneath it, and because the five derivative tiers build `FROM` the baseimage, one
bump refreshes all six. The bumped value records in git history *when* the refetch happened and
the PR records *why* — and one bump clears every waiting os-package CVE at once.

`cve-fix-pr-open` rejects any auto-fix patch that appends package names to an `apt-get upgrade`
line. The guard is narrow by design: it checks the resulting file (with backslash continuations joined and `#` comments stripped) for an `apt-get upgrade` given a
package list, so a bare `apt-get upgrade -y` and unrelated edits in the same `RUN` block (such
as `1e1eadef`, which dropped pebble) pass.

It also rejects a patch that bumps `ARG REBUILD_EPOCH` **and** changes any other line of
`docker/Dockerfile.baseimage`. The prompt asks for the ARG's value and nothing else; this is
where that becomes a control. Neither neighbouring guard covers it — the path allowlist admits
any `docker/Dockerfile.*`, and the apt guard only catches the append shape — so without it a
rewritten `RUN` line could ride into a PR described as a cache-busting refetch. An inline
mitigation (shape **b**) on this file does not need the bump anyway: changing a `RUN` line busts
the cache by itself.

Because the PR's own CI rebuilds all twelve images and re-scans each with Trivy, **green checks
are the proof the refetch actually cleared the CVE**. Nothing reaches quay without a human merge.

## Common Vulnerability Sources

**Python transitive deps**: Pin minimum versions in `docker/requirements/*.txt`. Prefer conda packages over pip. Check conda-forge availability before assuming a version exists -- conda-forge often lags PyPI by days/weeks.

**Java fat JARs** (picard, gatk, snpeff, fgbio): Bioinformatics Java tools are distributed as uber JARs with all dependencies bundled inside. Trivy detects vulnerable libraries (log4j, commons-compress, etc.) baked into these JARs. Version bumps can cause ARM64 conda solver conflicts because Java tools pull in openjdk -> harfbuzz -> icu version chains that clash with other packages (r-base, boost-cpp, pyicu). Always check:
1. Whether the tool is actually flagged by Trivy (don't bump versions unnecessarily)
2. Whether the CVE applies (e.g., log4j 1.x is NOT vulnerable to Log4Shell)
3. Whether the desired version resolves on ARM64 before pushing

**Go binaries**: Some conda packages bundle compiled Go binaries (e.g., mafft's `dash_client`, google-cloud-sdk's `gcloud-crc32c`). If the binary is unused, delete it in the Dockerfile. Delete from **both** the installed location and `/opt/conda/pkgs/*/` (conda package cache) -- Trivy scans the full filesystem. `gcloud storage` still needs a fast CRC32C for sliced and composite-object downloads; `Dockerfile.baseimage` provides it by linking conda's `google-crc32c` C extension into gcloud's `lib/third_party`, so don't reinstall `gcloud-crc32c` to fix those downloads.

**Vendored copies**: Packages like google-cloud-sdk and setuptools bundle their own copies of Python libraries that may be older than what's in the conda environment. Trivy flags these vendored copies separately. Options: delete the vendored directory (if not needed at runtime), or accept the risk in `.trivyignore.yaml` with justification. Prefer an ignore entry over deleting an embedded SBOM: the SBOM usually describes several vendored packages, so deleting it to silence one mis-mapped CVE hides real future findings in the rest.

## ARM64 Solver Conflicts

The conda solver on ARM64 (linux-aarch64) is more constrained than amd64 because fewer package builds exist. Common conflict patterns:

- **icu version conflicts**: Many packages (openjdk, r-base, boost-cpp, pyicu) pin specific icu version ranges. Bumping one package can make the entire environment unsolvable.
- **libdeflate/htslib conflicts**: lofreq 2.1.5 pins old htslib/libdeflate versions that conflict with newer pillow/libtiff.
- **openjdk version escalation**: snpeff 5.2+ requires openjdk>=11, 5.3+ requires openjdk>=21. Higher openjdk versions pull in harfbuzz->icu chains that conflict with everything.

When a solver conflict occurs: revert the change, check what version the solver was picking before, and pin to that exact version if it already addresses the CVE.

## Mitigation Decision Process

When triaging a CVE:

1. **Check the CVSS vector** -- does the Rego policy already filter it?
2. **Identify the source package** -- use Trivy JSON output (`PkgName`, `PkgPath`, `InstalledVersion`)
3. **For an Ubuntu `os-package`, skip to the archive, not conda.** No requirements pin can
   fix one, and `probe-conda-availability.py` will say so (`fix_shape`). The question is
   whether the Ubuntu archive has published the fixed version yet, which the daily `backlog`
   step answers with `apt-cache policy` inside the base image. If it has, the fix is a
   `REBUILD_EPOCH` bump; if it has not, the issue carries `waiting-upstream` and there is
   nothing to do but wait. See the `ARG REBUILD_EPOCH` section above.
   One advisory often hits **both** Ubuntu's copy of a library and conda's. Those are two
   separate fixes — an epoch bump for the system copy, a version floor for the conda one —
   and the backlog reports the conda side under `nonos`. Fixing one half does not close
   the issue.
4. **Check if a fix version exists on conda-forge/bioconda** -- not just on PyPI. Run
   `.github/scripts/probe-conda-availability.py --trivy-json trivy-results.json --cve-ids "<CVE-ID>" --out /tmp/avail.json`
   (works locally against a downloaded scan artifact) rather than checking by hand; it also
   reports which other pinned packages constrain the version you want.
5. **Test on ARM64** -- solver conflicts are the most common failure mode. Opening a PR is
   a legitimate way to test this: `docker.yml` builds native arm64 for every tier.
6. **If the fix version conflicts**: consider whether the CVE is exploitable in your deployment model. Document the risk assessment in `.trivyignore.yaml` or `vulnerability-mitigation-status.md`.
7. **If the vulnerable code is unused**: delete the binary/file inline in the Dockerfile (same RUN layer as install to avoid bloating images)

## Key Files

| File | Purpose |
|------|---------|
| `.trivy-ignore-policy.rego` | Rego policy for class-level CVE filtering |
| `.trivyignore.yaml` | Per-CVE exceptions, scoped by `paths` or `purls`, with justifications |
| `.github/workflows/docker.yml` | Build-time scanning (SARIF + JSON), amd64 + native arm64 |
| `.github/workflows/container-scan.yml` | Daily scheduled scanning, Claude triage, apt probe, issue state, auto-fix PR |
| `.github/scripts/probe-conda-availability.py` | Pre-agent conda-forge/bioconda availability + reverse-constraint probe |
| `.github/scripts/cve_pipeline.py` | Advisory-ID decisions: `new-ids`, `backlog` (waiting/actionable), `supersedes`, `check-pr-body` (the write-token job's veto), `names`, `pr-title` |
| `vulnerability-mitigation-status.md` | Local-only tracking doc (not committed) |
