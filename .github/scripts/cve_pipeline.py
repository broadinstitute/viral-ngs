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
CLOSING_REF = re.compile(r'\b(?:close[sd]?|fix(?:e[sd])?|resolve[sd]?):?\s+#(\d+)\b', re.IGNORECASE)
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


def fixable_findings(report):
    for result in report.get('Results') or []:
        for vuln in result.get('Vulnerabilities') or []:
            if vuln.get('Severity') in ('HIGH', 'CRITICAL') and vuln.get('FixedVersion'):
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

    An issue is `waiting` when every finding matching its advisory IDs is an Ubuntu
    package: a requirements pin cannot fix one, so nothing can be proposed until Ubuntu
    publishes the fix and a refetch picks it up. An issue with any conda/pip finding is
    left out entirely -- the fix agent can still act on it the usual way.

    published is {(package, fixed version): candidate} from the apt probe, or None if the
    probe did not run. An issue is `actionable` only when EVERY package it names has a
    candidate at least as new as a fixed version, and none of its findings is unfixable:
    a rebuild that clears only some of an issue's packages leaves the finding in the
    scan, so the PR's own CI would fail and its `Closes` would shut a live issue.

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
        matched = [(is_os, vuln) for names, is_os, vuln in findings if names & wanted]
        if not matched or not all(is_os for is_os, _ in matched):
            continue
        packages, unfixable = {}, []
        for _, vuln in matched:
            name = vuln.get('PkgName') or ''
            fixed = [v.strip() for v in (vuln.get('FixedVersion') or '').split(',')]
            fixed = [v for v in fixed if DEB_VERSION.fullmatch(v)]
            if DEB_NAME.fullmatch(name) and fixed:
                versions = packages.setdefault(name, [])
                versions.extend(v for v in fixed if v not in versions)
            elif name not in unfixable:
                # No fixed version Ubuntu could publish, or a name/version we refuse to
                # hand the probe. Either way a refetch cannot clear this finding, so the
                # issue can never be actionable -- promoting it would open a PR whose own
                # Trivy gate still fails, and whose `Closes` would shut an issue that is
                # still live.
                unfixable.append(name)
        # Validated, not raw: these reach $GITHUB_OUTPUT, and a finding matched only
        # through VendorIDs need not carry a well-formed VulnerabilityID of its own.
        vuln_ids = sorted({vid for _, vuln in matched
                           if ADVISORY_ID.fullmatch(vid := (vuln.get('VulnerabilityID') or ''))})
        entry = {'number': issue['number'], 'ids': ids, 'vuln_ids': vuln_ids,
                 'packages': [{'name': n, 'fixed': f} for n, f in sorted(packages.items())],
                 'unfixable': sorted(n for n in unfixable if n)}
        candidates = []
        if published and packages and not unfixable:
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
                               'published': candidates})
        else:
            waiting.append(entry)

    for entry in sorted(waiting + actionable, key=lambda e: e['number']):
        if 'published' in entry:
            state = 'actionable: ' + ', '.join(f'{p["name"]}={p["candidate"]}' for p in entry['published'])
        elif entry['unfixable']:
            state = 'waiting, and no fix exists for ' + ', '.join(entry['unfixable'])
        else:
            state = 'waiting on the archive'
        print(f'  #{entry["number"]} {",".join(entry["ids"])}: {state}', file=out)
    annotate(out, 'notice', f'{len(waiting)} open cve issue(s) wait on an Ubuntu package; '
                            f'{len(actionable)} now have a published fix')
    return {'waiting': waiting, 'actionable': actionable,
            'waiting_ids': sorted({v for e in waiting for v in e['vuln_ids']}),
            'actionable_ids': sorted({v for e in actionable for v in e['vuln_ids']})}


def issue_package(title):
    """The package from a "[<ID>] <package>: ..." title, or None if absent or not plain text."""
    m = ISSUE_TITLE.match(title)
    if m and set(m.group(1)) <= TITLE_CHARS and '://' not in m.group(1):
        return m.group(1).strip()
    return None


def closed_advisories(pr_body, issues, out):
    """{advisory ID: package} for each open cve issue the PR body closes, in closing order."""
    by_number = {i['number']: i for i in issues}
    advisories = {}
    for number in dict.fromkeys(int(n) for n in CLOSING_REF.findall(pr_body)):
        closed = by_number.get(number)
        if closed is None:
            annotate(out, 'warning', f'The PR body closes #{number}, which is not an open cve issue')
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
