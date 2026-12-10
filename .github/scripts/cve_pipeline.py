#!/usr/bin/env python3
"""Advisory-ID decisions for the container-scan.yml CVE pipeline.

The workflow fetches the inputs (Trivy report, GitHub issues); this script only decides,
so the matching rules are unit-tested instead of living in inline bash.

  new-ids   Fixable HIGH/CRITICAL findings in a Trivy report that no issue tracks yet.
            An issue tracks a finding when its title names the finding's VulnerabilityID
            or one of its CVE/GHSA aliases in VendorIDs. Trivy reports a GitHub advisory
            under its CVE once one is assigned and moves the GHSA ID to VendorIDs, so
            without the alias check a GHSA-titled issue would be filed again under the CVE.
  backlog   What today's scan says about the `cve` issues already open. An issue whose
            every matching finding is an Ubuntu package is `waiting`: only a refetch from
            the archive can fix it, so the fix agent has nothing to propose until Ubuntu
            publishes. Given --published (the apt probe's answer), an issue whose every
            affected package now has a new enough candidate becomes `actionable`, and the
            fix agent is asked for a REBUILD_EPOCH bump.
  supersedes
            Which open auto-fix PRs a newly opened one provably replaces: every issue
            they cover -- closures plus partial fixes listed under "Still open after
            this" -- is CLOSED by the new PR, their number is lower, and their branch is
            one this workflow created. Checked rather than assumed, so a maintainer is
            never told a PR is obsolete while it still carries the only fix for something.
  check-pr-body
            Refuse the agent's PROCEED.md before it becomes a PR body: it must not close
            an issue the backlog marked `closes: false`, must not close anything that is
            not an open cve issue, and must not claim coverage of an issue that does not
            exist. Exit 1 if it must not be opened.
  names     Exit 0 if --text names --id as a whole ID, 1 if not: the file-issues job's
            check that an issue title will be recognized by new-ids.
  pr-title  Title for the auto-fix PR. Uses the agent's TITLE.txt when it is one line of
            plain text, at most MAX_TITLE_LENGTH characters, and names every advisory the
            PR closes; otherwise builds one from the closed issues' titles.

IDs match as whole IDs only: CVE-2026-1123 is not named by a title about CVE-2026-11234.

Usage:
    cve_pipeline.py new-ids --trivy-json trivy-results.json \\
        --issues-json all-issues.json --out new-ids.txt
    cve_pipeline.py backlog --trivy-json trivy-results.json \\
        --issues-json open-cve-issues.json --waiting-pkgs-out waiting-pkgs.txt \\
        --out backlog.json
    cve_pipeline.py supersedes --new-pr 1234 --new-body PROCEED.md \\
        --open-prs-json open-fix-prs.json --open-issues-json open-issues.json \\
        --out superseded.txt
    cve_pipeline.py check-pr-body --pr-body PROCEED.md \\
        --backlog-json backlog.json --issues-json open-issues.json
    cve_pipeline.py names --id CVE-2026-1123 --text "$title"
    cve_pipeline.py pr-title --title-file .claude-fix-pr/TITLE.txt \\
        --pr-body .claude-fix-pr/PROCEED.md \\
        --issues-json .cve-fix-context/open-issues.json --out pr-title.txt

Every subcommand but `names` writes its result to --out and reports decisions on stdout,
as workflow annotations when run under GitHub Actions.
"""

import argparse
import json
import os
import re
import string
import sys

ADVISORY_ID = re.compile(r'CVE-\d{4}-\d{4,}|GHSA(?:-[0-9a-z]{4}){3}', re.IGNORECASE)
# GitHub's closing keywords ("Closes #12", "fixes #12", "Resolved: #12").
# `[ \t]+`, not `\s+`: `\s` spans newlines, so a bare `#12` on the line after a
# `## Closes` heading read as "Closes #12" -- the normal shape of a PR that fixes an
# issue in part and deliberately leaves it open. GitHub wants keyword and reference on
# one line, so this also matches what GitHub itself acts on more closely.
CLOSING_REF = re.compile(r'\b(?:close[sd]?|fix(?:e[sd])?|resolve[sd]?):?[ \t]+#(\d+)\b', re.IGNORECASE)
# The "## Still open after this" section of PROCEED.md: issues a PR fixes in part but
# deliberately does NOT close, because a remainder survives it. They are real coverage --
# the fix is in that PR and nowhere else -- so supersession has to count them.
# `[ \t]+` after the hashes, in both the heading and the terminator: a list item like
# `#2 - conda copy of libssl` is otherwise read as a heading, which ended the section at
# its first entry and silently captured nothing.
PARTIAL_SECTION = re.compile(r'^[ \t]*#{1,6}[ \t]+Still open after this[ \t]*$(.*?)'
                             r'(?=^[ \t]*#{1,6}[ \t]+\S|\Z)',
                             re.IGNORECASE | re.MULTILINE | re.DOTALL)
# Anything that looks like the heading but is not it: `## Still open after this PR`,
# `**Still open after this**`, `## Still open after this:`. A near miss parses to no
# coverage at all, and that fails open.
NEAR_PARTIAL_HEADING = re.compile(r'^.*still open after this.*$', re.IGNORECASE | re.MULTILINE)
# Line-anchored: the first reference on a list item is the issue the entry is about.
# Reading every `#N` in the section turned "none (#10 is cleared)" and "#7 - conda
# remains; see PR #1150" into refusals of the whole proposal.
ISSUE_REF = re.compile(r'^[ \t]*[-*+]?[ \t]*#(\d+)\b', re.MULTILINE)
# The triage job titles issues "[<ID>] <package>: <description>". Maven packages contain
# ':' themselves, so the package ends at the first ': '.
ISSUE_TITLE = re.compile(r'^\[[^\]]+\]\s*(.+?):\s')

MAX_TITLE_LENGTH = 200  # GitHub allows 256
# Plain text plus what version specifiers need. No '@' (mentions), '#' (issue links),
# backticks, brackets or other markdown: PR titles are rendered in release notes.
TITLE_CHARS = frozenset(string.ascii_letters + string.digits + " .,:;()<>=+/_'~-")
GENERIC_TITLE = 'Auto-fix: address open CVE issues'

# Only issues this workflow filed are managed: a maintainer's own `cve` issue is left alone,
# and so is a test issue filed by workflow_dispatch.
BOT_LOGINS = frozenset({'github-actions', 'app/github-actions', 'github-actions[bot]'})
# Debian package names and versions (Debian Policy 5.6.1 and 5.6.12). Anything else is
# dropped before it reaches the apt probe, which interpolates these into a shell loop.
DEB_NAME = re.compile(r'[a-z0-9][a-z0-9+.-]+')
DEB_VERSION = re.compile(r'[0-9][A-Za-z0-9.+~:-]*')


def annotate(out, level, message):
    if os.environ.get('GITHUB_ACTIONS') == 'true':
        print(f'::{level}::{message}', file=out)
    else:
        print(f'{level.upper()}: {message}', file=out)


def mentions(text, advisory_id):
    """True if text names advisory_id as a whole ID."""
    pattern = rf'(?<![0-9A-Za-z]){re.escape(advisory_id)}(?![0-9A-Za-z])'
    return re.search(pattern, text, re.IGNORECASE) is not None


def tracking_issue(advisory_id, issues):
    return next((i for i in issues if mentions(i['title'], advisory_id)), None)


# What docker.yml's gating scan acts on (`severity: CRITICAL,HIGH`). trivy-results.json is
# deliberately generated WIDER than this -- `severity: CRITICAL,HIGH,MEDIUM` and
# `ignore-unfixed: false` -- so that downstream readers get the fuller picture, and
# because tools disagree about severity. So every decision here that mirrors the gate
# narrows explicitly rather than assuming the file is already narrow.
GATE_SEVERITIES = ('HIGH', 'CRITICAL')
# Stands in for a finding Trivy gave no PkgName. Never passed to apt.
UNNAMED = '(unnamed package)'
# GitHub also closes on `Closes owner/repo#10`, `Closes GH-10` and `Closes <issue URL>`.
# The template mandates `Closes #<N>` and every reader here parses only that, so these
# forms are invisible to us and live on GitHub -- the one combination that turns the PR
# body check into a rubber stamp. They are refused outright rather than parsed: one
# canonical form is the thing that makes the check meaningful.
NONCANONICAL_CLOSE = re.compile(
    r'\b(?:close[sd]?|fix(?:e[sd])?|resolve[sd]?):?[ \t]+'
    r'(GH-\d+|[A-Za-z0-9._-]+/[A-Za-z0-9._-]+#\d+|<?https?://\S*?/issues/\d+>?'
    r'|\[[^\]]*\]\([^)]*\)|www\.\S*?/issues/\d+)',
    re.IGNORECASE)


def at_gate_severity(vuln):
    return (vuln.get('Severity') or '').upper() in GATE_SEVERITIES


def fixable_findings(report):
    for result in report.get('Results') or []:
        for vuln in result.get('Vulnerabilities') or []:
            if at_gate_severity(vuln) and vuln.get('FixedVersion'):
                yield vuln


def new_advisories(report, issues, out=sys.stdout):
    """Sorted IDs of fixable HIGH/CRITICAL findings that no issue title names, by ID or alias."""
    aliases = {}
    for vuln in fixable_findings(report):
        vuln_id = vuln['VulnerabilityID']
        aliases.setdefault(vuln_id, set()).update(
            a for a in vuln.get('VendorIDs') or [] if ADVISORY_ID.fullmatch(a) and a != vuln_id)
    if not aliases:
        annotate(out, 'notice', 'No fixable HIGH/CRITICAL CVEs in scan.')
        return []

    new = []
    for vuln_id in sorted(aliases):
        tracked = tracking_issue(vuln_id, issues)
        if tracked:
            print(f'  existing issue #{tracked["number"]} for {vuln_id}, skipping', file=out)
            continue
        for alias in sorted(aliases[vuln_id]):
            tracked = tracking_issue(alias, issues)
            if tracked:
                annotate(out, 'warning',
                         f'{vuln_id} is already tracked as {alias} in #{tracked["number"]}, so no new issue '
                         f'is filed. Trivy now reports it as {vuln_id} and matches .trivyignore.yaml entries '
                         f'on that ID only: any entry keyed {alias} must be re-keyed to {vuln_id}.')
                break
        else:
            print(f'  NEW: {vuln_id}', file=out)
            new.append(vuln_id)
    annotate(out, 'notice', f'Found {len(new)} new fixable CVE(s)')
    return new


def _login(author):
    return author.get('login') if isinstance(author, dict) else author


def _filed_by_this_workflow(issue):
    labels = {label.get('name') if isinstance(label, dict) else label for label in issue.get('labels') or []}
    return _login(issue.get('author')) in BOT_LOGINS and 'test' not in labels


def parse_published(text, out=sys.stdout):
    """The apt probe's "<package> <fixed> <candidate>" lines as {(package, fixed): candidate}."""
    published = {}
    for line in (text or '').splitlines():
        fields = line.split()
        if not fields:
            continue
        if len(fields) != 3:
            annotate(out, 'warning', f'Ignoring a malformed apt probe line: {line!r}')
            continue
        name, fixed, candidate = fields
        published[(name, fixed)] = candidate
    return published


def backlog(issues, report, published=None, out=sys.stdout):
    """Sort the open `cve` issues this workflow filed by what report says about them.

    An issue is classified on its Ubuntu (`os-pkgs`) findings: a requirements pin cannot
    fix one, so nothing can be proposed until Ubuntu publishes the fix and a refetch picks
    it up. An issue with no Ubuntu finding at all is left out entirely -- the fix agent can
    still act on it the usual way. An issue with *both* is classified on its Ubuntu half,
    and its conda/pip packages are recorded under `nonos`.

    published is {(package, fixed version): candidate} from the apt probe, or None if the
    probe did not run. An issue is `actionable` only when EVERY package it names has a
    candidate at least as new as every fixed version it carries: a rebuild that clears
    only some of an issue's packages leaves a fixable finding in the scan, so the PR's own
    CI would fail and its `Closes` would shut a live issue.

    Neither `nonos` nor `unfixed` blocks promotion; both are *remainders*, things a
    rebuild provably cannot clear. They do clear `closes`, which tells the fix agent
    whether a merged PR may close the issue outright -- a remainder means it may not.

    A finding Trivy reports with no FixedVersion at all is recorded under `unfixed` and
    does NOT block promotion. docker.yml's gating scan sets `ignore-unfixed: true`, so
    such a finding never fails CI -- while the issue's other packages do. Blocking on it
    would hold the whole repo red with the one fix for it disabled. `unparseable` (a fix
    exists but the name or version is not Debian-shaped, so the probe was never asked)
    does block: there we genuinely do not know.

    The two lists are disjoint. An issue is in exactly one of them, or in neither when
    the fix agent can still handle it the usual way.
    """
    results = (report or {}).get('Results') or []
    findings = []  # (every ID and alias, upper-cased; is an Ubuntu package; the finding)
    for result in results:
        is_os = result.get('Class') == 'os-pkgs'
        for vuln in result.get('Vulnerabilities') or []:
            names = {a.upper() for a in [vuln.get('VulnerabilityID') or '', *(vuln.get('VendorIDs') or [])]
                     if ADVISORY_ID.fullmatch(a)}
            findings.append((names, is_os, vuln))

    waiting, actionable = [], []
    for issue in sorted(issues, key=lambda i: i['number']):
        ids = list(dict.fromkeys(ADVISORY_ID.findall(issue.get('title') or '')))
        if not ids or not _filed_by_this_workflow(issue):
            continue
        wanted = {i.upper() for i in ids}
        found = [(is_os, vuln) for names, is_os, vuln in findings if names & wanted]
        if not found:
            continue
        # Narrow to what the gate acts on. trivy-results.json carries MEDIUM too, and a
        # MEDIUM has no bearing on any decision made here: it never fails CI, so it must
        # not hold an issue in `waiting`, must not force `closes` false and keep an issue
        # open for ever, and must not on its own justify a 12-image rebuild.
        matched = [(is_os, vuln) for is_os, vuln in found if at_gate_severity(vuln)]
        if not matched:
            print(f'  #{issue["number"]} {",".join(ids)}: not classified; all '
                  f'{len(found)} matching finding(s) are below {"/".join(GATE_SEVERITIES)}',
                  file=out)
            continue
        # Partition, rather than discard. One advisory can hit the same library twice: the
        # Ubuntu system copy in an `os-pkgs` result, and a conda copy in a library one. A
        # rebuild refetches only the Ubuntu archive, so the conda copy is a remainder it
        # cannot clear -- but dropping the whole issue over it (which this used to do) left
        # the Ubuntu half unfixable for good, even once Ubuntu published a fix for it.
        os_matched = [vuln for is_os, vuln in matched if is_os]
        nonos = []
        for vuln in (v for is_os, v in matched if not is_os):
            name = vuln.get('PkgName') or UNNAMED
            if name not in nonos:
                nonos.append(name)
        if not os_matched:
            continue
        packages, unfixed, unparseable = {}, [], []
        for vuln in os_matched:
            name = vuln.get('PkgName') or ''
            raw = (vuln.get('FixedVersion') or '').strip()
            fixed = [v.strip() for v in raw.split(',') if v.strip()]
            # EVERY component must be readable, not just one. "1.1, unknown" used to
            # reduce to ["1.1"], and a candidate satisfying 1.1 then made the whole
            # package look checked -- promoted, and `closes` true, with a fixed version
            # nobody had looked at. We cannot tell which branch applies, so we say so.
            readable = all(DEB_VERSION.fullmatch(v) for v in fixed)
            if not name:
                # Nothing to name in a comment and nothing to hand the probe. With a fix
                # published we must still not promote -- we cannot check it. With none, it
                # can never fail CI, so it is not a remainder and must not clear `closes`:
                # that would hold the issue open for ever with nothing to show for it.
                if raw and UNNAMED not in unparseable:
                    unparseable.append(UNNAMED)
                continue
            if DEB_NAME.fullmatch(name) and fixed and readable:
                versions = packages.setdefault(name, [])
                versions.extend(v for v in fixed if v not in versions)
            elif not raw:
                # Ubuntu has published no fix for this one. It does NOT block a rebuild:
                # docker.yml's gating scan sets `ignore-unfixed: true`, so an unfixed
                # finding never fails CI. Blocking on it would leave the issue's *other*
                # packages -- which do fail CI -- unfixable for good.
                if name not in unfixed:
                    unfixed.append(name)
            elif name not in unparseable:
                # A fix exists, but the name or version is not Debian-shaped and we will
                # not hand it to `apt-cache policy`. We cannot tell whether a refetch
                # would clear it, so it does block: promoting on a guess would open a PR
                # whose own Trivy gate still fails on a fixable finding.
                unparseable.append(name)
        # Validated, not raw: these reach $GITHUB_OUTPUT, and a finding matched only
        # through VendorIDs need not carry a well-formed VulnerabilityID of its own.
        vuln_ids = sorted({vid for vuln in os_matched
                           if ADVISORY_ID.fullmatch(vid := (vuln.get('VulnerabilityID') or ''))})
        entry = {'number': issue['number'], 'ids': ids, 'vuln_ids': vuln_ids,
                 'packages': [{'name': n, 'fixed': f} for n, f in sorted(packages.items())],
                 'unfixed': sorted(n for n in unfixed if n),
                 'nonos': sorted(nonos),
                 'unparseable': sorted(n for n in unparseable if n)}
        candidates = []
        if published and packages and not unparseable:
            for name, fixed in sorted(packages.items()):
                # EVERY fixed version this package carries, not any one of them. A title
                # can name two advisories against one package ("incomplete fix for ..."),
                # and a candidate new enough for the older one may still be vulnerable to
                # the newer. The probe only emits a pair whose candidate satisfies it, so
                # requiring all pairs requires the candidate to satisfy the highest.
                if any((name, f) not in published for f in fixed):
                    candidates = None
                    break
                candidates.append({'name': name, 'candidate': published[(name, fixed[0])]})
        else:
            candidates = None
        # The two lists are disjoint: the fix agent is told to ignore `waiting` and to act
        # on `actionable`, so an issue in both would be a contradiction.
        if candidates:
            actionable.append({'number': issue['number'], 'ids': ids, 'vuln_ids': vuln_ids,
                               'published': candidates,
                               'unfixed': sorted(n for n in unfixed if n),
                               'nonos': sorted(nonos),
                               # Whether a merged PR may close this issue outright. A
                               # remainder a rebuild cannot clear means it may not: the
                               # issue has to stay open so a later scan reclassifies it.
                               # `new-ids` dedups against closed issues too, so closing
                               # early would bury the remainder for good.
                               'closes': not [n for n in unfixed if n] and not nonos})
        else:
            waiting.append(entry)

    for entry in sorted(waiting + actionable, key=lambda e: e['number']):
        if 'published' in entry:
            state = 'actionable: ' + ', '.join(f'{p["name"]}={p["candidate"]}' for p in entry['published'])
            if not entry['closes']:
                state += ', but stays open'
        elif entry['unparseable']:
            state = 'waiting; cannot check ' + ', '.join(entry['unparseable'])
        elif not entry['packages']:
            state = 'waiting, and no fix exists for ' + ', '.join(entry['unfixed'])
        else:
            state = 'waiting on the archive'
        if entry['unfixed'] and entry.get('packages'):
            state += ' (no fix published for ' + ', '.join(entry['unfixed']) + ')'
        if entry['nonos']:
            state += ' (not an Ubuntu package: ' + ', '.join(entry['nonos']) + ')'
        print(f'  #{entry["number"]} {",".join(entry["ids"])}: {state}', file=out)
    annotate(out, 'notice', f'{len(waiting)} open cve issue(s) wait on an Ubuntu package; '
                            f'{len(actionable)} now have a published fix')
    return {'waiting': waiting, 'actionable': actionable,
            'waiting_ids': sorted({v for e in waiting for v in e['vuln_ids']}),
            'actionable_ids': sorted({v for e in actionable for v in e['vuln_ids']})}


def _lf(body):
    """Line endings normalised. A PR body edited in GitHub's web UI comes back CRLF, and
    every `$`-anchored pattern here would stop matching."""
    return (body or '').replace('\r\n', '\n').replace('\r', '\n')


def partial_refs(body):
    """Issue numbers a PR body says it fixes in part without closing.

    Read from the `## Still open after this` section. An issue with a remainder gets a
    bare `#N` instead of `Closes #N`, so `CLOSING_REF` alone no longer describes what a
    PR covers -- and a PR marked superseded on closures alone can be the only place a
    half-fix lives.
    """
    refs = set()
    for m in PARTIAL_SECTION.finditer(_lf(body)):
        refs.update(int(n) for n in ISSUE_REF.findall(m.group(1)))
    return refs


def superseded_prs(new_number, new_body, open_prs, out=sys.stdout, open_issues=None,
                   new_files=None):
    """Which open auto-fix PRs the new PR provably replaces.

    An auto-fix PR is replaced only when the new one covers every issue it covers, where
    covering is its `Closes` lines plus the partial fixes listed under `Still open after
    this`. Counting the partial fixes matters because an issue can now be fixed without
    being closed, so closures alone would call a PR obsolete while it held the only fix
    for one.

    A CLOSURE on the old side must be matched by a closure on the new side. A PARTIAL on
    the old side may be matched by a partial on the new side, but only with evidence:
    `new_files` must contain every file the old PR touched. Two PRs can fix *different
    parts* of one issue -- the conda copy and the Ubuntu copy -- and the issue number
    does not say which part, so without that check the newer PR would retire the only
    fix for the other half. Comparing the files they change is something we can verify
    rather than take on trust, and it is exactly right for the case this exists for: two
    REBUILD_EPOCH bumps touching the same line of the same Dockerfile.

    Without `new_files`, a partial is retired only by a full closure -- correct, but it
    deadlocks the epoch case, where no PR may ever close the issue. The workflow used to assume that, because the prompt tells the agent to cover an
    open PR's issues too -- but that is an instruction to a model, not a guarantee. Two
    runs can produce overlapping-but-incomparable sets (the agent judges one issue
    unfixable today), and telling a maintainer their PR is superseded when it is not
    invites them to close the only PR carrying a fix.

    Two further guards:
      - `number < new_number`, so two overlapping runs cannot each declare the other
        obsolete. The older proposal never supersedes the newer.
      - `cve-fix/` branch prefix, so a PR a maintainer wrote and labelled `cve-fix` by
        hand is never touched. Only branches this workflow created qualify.

    open_issues, when given, is the set of still-open cve issue numbers. An issue a
    maintainer has already closed is not outstanding work, so it is not evidence that the
    older PR covers ground the new one misses -- without this, one hand-closed issue pins
    an obsolete PR open for good.
    """
    new_closes = {int(n) for n in CLOSING_REF.findall(_lf(new_body))}
    new_partial = partial_refs(new_body)
    replaced = []
    for pr in sorted(open_prs, key=lambda p: p.get('number', 0)):
        number = pr.get('number')
        if not isinstance(number, int) or number >= new_number:
            continue
        if not str(pr.get('headRefName') or '').startswith('cve-fix/'):
            annotate(out, 'notice', f'#{number} is labelled cve-fix but was not opened by '
                                    f'this workflow; leaving it alone')
            continue
        # The old PR's coverage: closures plus partial fixes. Both must be matched by a
        # CLOSURE in the new PR. Matching a partial with a partial would retire a PR
        # holding the conda half of an issue on the strength of one holding its Ubuntu
        # half -- same issue number, different work, and the comment we post tells the
        # maintainer there is nothing to salvage.
        closes = {int(n) for n in CLOSING_REF.findall(_lf(pr.get('body')))} \
            | partial_refs(pr.get('body'))
        if open_issues is not None:
            stale = closes - set(open_issues)
            if stale:
                closes -= stale
                if not closes:
                    print(f'  #{number} closes only issues that are already closed '
                          f'({sorted(stale)}); leaving it alone', file=out)
                    continue
                print(f'  #{number} also closes {sorted(stale)}, already closed; '
                      f'not counted against #{new_number}', file=out)
        if not closes:
            continue
        old_partial = partial_refs(pr.get('body')) & closes
        old_closes = closes - old_partial
        missing = sorted(old_closes - new_closes)
        covered = not missing
        if covered and old_partial:
            # Partial-for-partial, so prove the new PR does at least what this one did.
            uncovered = sorted(old_partial - (new_closes | new_partial))
            old_files = {f for f in (pr.get('files') or []) if isinstance(f, str)}
            if uncovered:
                covered, missing = False, uncovered
            elif not old_partial <= new_closes:
                if new_files is None or not old_files or not old_files <= set(new_files):
                    covered = False
                    missing = [f'{sorted(old_partial)} (fixed in part here; '
                               f'#{new_number} does not change every file this does)']
        if covered:
            replaced.append(number)
            print(f'  #{number} covers {sorted(closes)}: superseded by #{new_number}', file=out)
        else:
            print(f'  #{number} covers {sorted(closes)}: NOT superseded, '
                  f'#{new_number} leaves {missing or ["nothing it names"]}', file=out)
    return replaced


def check_pr_body(pr_body, backlog_json, issues, out=sys.stdout, risk_accepted=False):
    """Reasons the agent's PR body must not be opened as a PR, as a list of strings.

    The prompt tells the agent which issues it may close, but a prompt is a request, not
    a control: PROCEED.md goes to `gh pr create` under the App token, and a closing
    keyword in it closes a real issue on merge. These are the checks a write-token job
    can make from artifacts a non-agent job produced.

    `closes: false` is the one that matters most. An issue this workflow filed is never
    re-filed -- `new-ids` dedups against closed issues as well as open ones -- so closing
    one whose remainder is still live removes that advisory from the pipeline for good.
    """
    errors = []
    open_numbers = {i['number'] for i in issues}
    for form in dict.fromkeys(NONCANONICAL_CLOSE.findall(_lf(pr_body))):
        errors.append(f'the body uses the closing reference "{form}". GitHub acts on that '
                      f'form, but every check here reads `Closes #<N>` only, so it would '
                      f'close the issue unchecked. Write `Closes #<N>`.')
    closes = [int(n) for n in dict.fromkeys(CLOSING_REF.findall(_lf(pr_body)))]
    partial = sorted(partial_refs(pr_body))

    entries = {}
    for key in ('actionable', 'waiting'):
        for entry in (backlog_json or {}).get(key) or []:
            entries[entry['number']] = (key, entry)

    for number in closes:
        if number not in open_numbers:
            errors.append(f'the body closes #{number}, which is not an open cve issue. '
                          f'If it is open, a closing keyword here closes it on merge; if '
                          f'it is already closed, say so without the keyword.')
            continue
        key, entry = entries.get(number, (None, None))
        if key == 'actionable' and entry.get('closes') is False:
            left = ', '.join(entry.get('unfixed', []) + entry.get('nonos', [])) or 'a remainder'
            errors.append(f'the body closes #{number}, but the backlog says closes=false: '
                          f'{left} survives this fix. Closing it buries that advisory -- '
                          f'reference it as a bare #{number} under "Still open after this".')
        elif key == 'waiting' and not risk_accepted:
            # A `waiting` issue has a live Ubuntu finding with a published fix the archive
            # has not got. The only honest way to close it is to accept the risk, which
            # means changing .trivyignore.yaml -- so require that, rather than warning
            # into a run log no reviewer reads.
            errors.append(f'the body closes #{number}, which the backlog lists as waiting '
                          f'on the Ubuntu archive, and this PR changes no .trivyignore.yaml. '
                          f'Its Ubuntu finding is still live; closing it buries the advisory.')

    # A near miss on the heading parses to NO coverage, which fails open: the PR's
    # half-fixes go unrecorded and a later PR retires it with "nothing to salvage".
    if not PARTIAL_SECTION.search(_lf(pr_body)):
        for line in NEAR_PARTIAL_HEADING.findall(_lf(pr_body)):
            errors.append(f'the line {line.strip()!r} looks like the "Still open after '
                          f'this" heading but is not it, so nothing under it is read as '
                          f'coverage. Write it as `## Still open after this`.')
            break

    for number in partial:
        if number not in open_numbers:
            errors.append(f'"Still open after this" names #{number}, which is not an open '
                          f'cve issue. That list is read as coverage, so a wrong number '
                          f'can mark an unrelated PR superseded.')
        elif number in closes:
            errors.append(f'#{number} is both closed and listed under "Still open after '
                          f'this". It cannot be both.')

    for e in errors:
        annotate(out, 'error', e[0].upper() + e[1:])
    if not errors:
        annotate(out, 'notice',
                 f'PR body check passed: closes {closes or "nothing"}, '
                 f'leaves {partial or "nothing"} open')
    return errors


def issue_package(title):
    """The package from a "[<ID>] <package>: ..." title, or None if absent or not plain text."""
    m = ISSUE_TITLE.match(title)
    if m and set(m.group(1)) <= TITLE_CHARS and '://' not in m.group(1):
        return m.group(1).strip()
    return None


def closed_advisories(pr_body, issues, out):
    """{advisory ID: package} for each open cve issue the PR body addresses, in order.

    Issues fixed only in part count too. They carry no `Closes` line -- that is the whole
    point of them -- but the advisories are still what this PR did, and the title is what
    release notes and `git log --grep CVE-` read.
    """
    by_number = {i['number']: i for i in issues}
    advisories = {}
    addressed = list(dict.fromkeys(int(n) for n in CLOSING_REF.findall(_lf(pr_body))))
    addressed += sorted(n for n in partial_refs(pr_body) if n not in addressed)
    for number in addressed:
        closed = by_number.get(number)
        if closed is None:
            annotate(out, 'warning', f'The PR body addresses #{number}, which is not an open cve issue')
            continue
        m = ADVISORY_ID.search(closed['title'])
        if not m:
            annotate(out, 'warning', f'#{number} has no advisory ID in its title: {closed["title"]!r}')
            continue
        advisories.setdefault(m.group(0), issue_package(closed['title']))
    return advisories


def rejection_reason(agent_title, advisory_ids):
    """Why agent_title can't be the PR title, or None if it can."""
    if agent_title is None:
        return 'the agent wrote no TITLE.txt'
    lines = [line.strip() for line in agent_title.splitlines() if line.strip()]
    if not lines:
        return 'TITLE.txt is empty'
    if len(lines) > 1:
        return f'TITLE.txt has {len(lines)} lines'
    title = lines[0]
    if len(title) > MAX_TITLE_LENGTH:
        return f'it is {len(title)} characters (limit {MAX_TITLE_LENGTH})'
    disallowed = sorted(set(title) - TITLE_CHARS)
    if disallowed:
        return f'it contains disallowed characters {"".join(disallowed)!r}'
    if '://' in title:
        return 'it contains a URL'
    if CLOSING_REF.search(title) or NONCANONICAL_CLOSE.search(title):
        # The title becomes the commit message, and GitHub acts on closing keywords in
        # commit messages merged to the default branch -- around every check on the body.
        return 'it contains an issue-closing reference'
    missing = [a for a in advisory_ids if not mentions(title, a)]
    if missing:
        return f'it does not name {", ".join(missing)}'
    return None


def fallback_title(advisories):
    """A title built from the closed issues: IDs grouped by package, shortened to fit.

    Package names go first when shortening: the IDs are what release notes and
    `git log --grep CVE-` need.
    """
    groups = {}
    for advisory_id, package in advisories.items():
        groups.setdefault(package, []).append(advisory_id)
    parts = [' '.join(filter(None, (package, ', '.join(ids)))) for package, ids in groups.items()]
    title = 'Auto-fix: ' + '; '.join(parts)
    if len(title) <= MAX_TITLE_LENGTH:
        return title
    title = 'Auto-fix: ' + ', '.join(advisories)
    if len(title) <= MAX_TITLE_LENGTH:
        return title
    packages = [p for p in groups if p]
    count = f'{len(advisories)} advisories'
    title = f'Auto-fix: {", ".join(packages)} ({count})' if packages else f'Auto-fix: {count}'
    if len(title) <= MAX_TITLE_LENGTH:
        return title
    return f'Auto-fix: {count} in {len(packages)} packages'


def pr_title(agent_title, pr_body, issues, out=sys.stdout):
    advisories = closed_advisories(pr_body, issues, out)
    if not advisories:
        annotate(out, 'warning', 'The PR body closes no open cve issue; using a generic PR title')
        return GENERIC_TITLE
    reason = rejection_reason(agent_title, list(advisories))
    if reason is None:
        title = agent_title.strip()
        print(f"Using the agent's PR title: {title}", file=out)
        return title
    title = fallback_title(advisories)
    annotate(out, 'warning', f"Not using the agent's PR title ({reason}); using {title!r} instead")
    return title


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    commands = parser.add_subparsers(dest='command', required=True)
    p = commands.add_parser('new-ids', help='fixable findings no issue tracks yet')
    p.add_argument('--trivy-json', required=True)
    p.add_argument('--issues-json', required=True, help='every issue, open and closed: [{number, title}]')
    p.add_argument('--out', required=True, help='written with the new IDs, space-separated')
    p = commands.add_parser('backlog', help='what this scan says about the open cve issues')
    p.add_argument('--trivy-json', required=True)
    p.add_argument('--issues-json', required=True,
                   help='open cve issues: [{number, title, author, labels}]')
    p.add_argument('--published', help="the apt probe's '<package> <fixed> <candidate>' lines")
    p.add_argument('--waiting-pkgs-out', help="written with the '<package> <fixed>' lines to probe")
    p.add_argument('--out', required=True, help='written with the backlog as JSON')
    p = commands.add_parser('supersedes', help='open auto-fix PRs the new PR provably replaces')
    p.add_argument('--new-pr', required=True, type=int, help="the PR just opened")
    p.add_argument('--new-body', required=True, help="its body, to read `Closes #N` from")
    p.add_argument('--open-prs-json', required=True,
                   help='open cve-fix PRs: [{number, body, headRefName}]')
    p.add_argument('--open-issues-json', required=True,
                   help='open cve issues: [{number, ...}]; already-closed ones are not '
                        'counted as work an older PR still carries')
    p.add_argument('--new-files', help='file listing the paths the new PR changes, one '
                                       'per line; lets a partial fix retire a partial fix')
    p.add_argument('--out', required=True, help='written with the PR numbers, one per line')
    p = commands.add_parser('check-pr-body', help="refuse the agent's PR body if it closes "
                                                   'an issue it must not')
    p.add_argument('--pr-body', required=True)
    p.add_argument('--backlog-json', help='backlog.json; omitted if the probe did not run')
    p.add_argument('--issues-json', required=True, help='open cve issues: [{number, ...}]')
    p.add_argument('--risk-accepted', action='store_true',
                   help='this PR changes .trivyignore.yaml, so it may close a waiting issue')
    p = commands.add_parser('names', help='exit 0 if --text names --id as a whole ID')
    p.add_argument('--id', required=True, dest='advisory_id')
    p.add_argument('--text', required=True)
    p = commands.add_parser('pr-title', help='title for the auto-fix PR')
    p.add_argument('--title-file', required=True, help="the agent's TITLE.txt (may be absent)")
    p.add_argument('--pr-body', required=True)
    p.add_argument('--issues-json', required=True, help='open cve issues: [{number, title, ...}]')
    p.add_argument('--out', required=True, help='written with the title')
    args = parser.parse_args(argv)

    if args.command == 'names':
        return 0 if mentions(args.text, args.advisory_id) else 1
    if args.command == 'check-pr-body':
        with open(args.pr_body) as f:
            body = f.read()
        with open(args.issues_json) as f:
            issues = json.load(f)
        backlog_json = None
        if args.backlog_json and os.path.exists(args.backlog_json):
            with open(args.backlog_json) as f:
                backlog_json = json.load(f)
        else:
            annotate(sys.stdout, 'warning',
                     'No backlog.json: the closes=false rule cannot be checked this run')
        return 1 if check_pr_body(body, backlog_json, issues, sys.stdout,
                                  risk_accepted=args.risk_accepted) else 0
    if args.command == 'supersedes':
        with open(args.new_body) as f:
            new_body = f.read()
        with open(args.open_prs_json) as f:
            open_prs = json.load(f)
        with open(args.open_issues_json) as f:
            open_issues = {i['number'] for i in json.load(f)}
        new_files = None
        if args.new_files:
            with open(args.new_files) as f:
                new_files = [line.strip() for line in f if line.strip()]
        replaced = superseded_prs(args.new_pr, new_body, open_prs, sys.stdout,
                                  open_issues=open_issues, new_files=new_files)
        annotate(sys.stdout, 'notice',
                 f'{len(replaced)} open auto-fix PR(s) superseded by #{args.new_pr}')
        with open(args.out, 'w') as f:
            f.write(''.join(f'{n}\n' for n in replaced))
        return 0
    with open(args.issues_json) as f:
        issues = json.load(f)
    if args.command == 'backlog':
        with open(args.trivy_json) as f:
            report = json.load(f)
        published = None
        if args.published:
            with open(args.published) as f:
                published = parse_published(f.read(), sys.stdout)
        decided = backlog(issues, report, published, sys.stdout)
        # One line per fixed version: a package with two fixed versions is worth probing
        # for either, and the probe reports back whichever the archive offers.
        if args.waiting_pkgs_out:
            lines = dict.fromkeys(f'{pkg["name"]} {v}' for entry in decided['waiting']
                                  for pkg in entry['packages'] for v in pkg['fixed'])
            with open(args.waiting_pkgs_out, 'w') as f:
                f.write(''.join(line + '\n' for line in lines))
        with open(args.out, 'w') as f:
            json.dump(decided, f, indent=2)
            f.write('\n')
        return 0
    if args.command == 'new-ids':
        with open(args.trivy_json) as f:
            result = ' '.join(new_advisories(json.load(f), issues, sys.stdout))
    else:
        try:
            with open(args.title_file) as f:
                agent_title = f.read()
        except FileNotFoundError:
            agent_title = None
        with open(args.pr_body) as f:
            result = pr_title(agent_title, f.read(), issues, sys.stdout)
    with open(args.out, 'w') as f:
        f.write(result + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main())
