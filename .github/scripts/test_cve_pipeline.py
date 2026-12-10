"""Unit tests for cve_pipeline.py (no network access).

Run with: python3 -m unittest discover -s .github/scripts -p 'test_*.py' -v
"""

import io
import json
import os
import tempfile
import unittest
from unittest import mock

import cve_pipeline as cp


def finding(vuln_id, severity='HIGH', fixed='1.2.3', vendor_ids=None):
    vuln = {'VulnerabilityID': vuln_id, 'PkgName': 'pkg', 'Severity': severity, 'FixedVersion': fixed}
    if vendor_ids is not None:
        vuln['VendorIDs'] = vendor_ids
    return vuln


def report(*vulns):
    return {'Results': [{'Target': 'image', 'Vulnerabilities': list(vulns)}]}


def issue(number, title):
    return {'number': number, 'title': title}


# Modeled on the five issues PR #1137 closed.
ISSUES_1137 = [
    issue(1132, '[CVE-2026-112403] pillow: heap buffer overflow in JPEG draft-scale decoding (potential RCE)'),
    issue(1133, '[CVE-2026-112404] pillow: out-of-bounds read in TIFF tile/RGBA decoding'),
    issue(1134, '[CVE-2026-112896] pillow: out-of-bounds read in TIFF encoder when re-saving a crafted ColorMap'),
    issue(1135, '[CVE-2026-112897] pillow: uninitialized heap memory disclosure in short TIFF strip/tile decodes'),
    issue(1136, '[GHSA-6q48-6c7w-9gw2] certifi: bundled emSign root CA chains to compromised intermediate CA keys'),
]
BODY_1137 = '''## Summary

Bumps Pillow to 13.0.0 and floors certifi.

## Closes

Closes #1132
Closes #1133
Closes #1134
Closes #1135
Closes #1136

## Per-CVE rationale
'''
GOOD_TITLE = ('Bump pillow to 13.0.0, floor certifi (CVE-2026-112403, CVE-2026-112404, '
              'CVE-2026-112896, CVE-2026-112897, GHSA-6q48-6c7w-9gw2)')
FALLBACK_1137 = ('Auto-fix: pillow CVE-2026-112403, CVE-2026-112404, CVE-2026-112896, CVE-2026-112897; '
                 'certifi GHSA-6q48-6c7w-9gw2')


class MentionsTest(unittest.TestCase):

    def test_bracketed_id_is_mentioned(self):
        self.assertTrue(cp.mentions('[CVE-2026-1001] foo: bar', 'CVE-2026-1001'))

    def test_longer_id_does_not_mention_its_prefix(self):
        self.assertFalse(cp.mentions('[CVE-2026-10011] foo: bar', 'CVE-2026-1001'))

    def test_id_preceded_by_a_letter_is_not_mentioned(self):
        self.assertFalse(cp.mentions('[NOTCVE-2026-1001] foo: bar', 'CVE-2026-1001'))

    def test_match_ignores_case(self):
        self.assertTrue(cp.mentions('[ghsa-6q48-6c7w-9gw2] certifi: x', 'GHSA-6q48-6c7w-9gw2'))


class NewAdvisoriesTest(unittest.TestCase):

    def new(self, scan, issues):
        out = io.StringIO()
        return cp.new_advisories(scan, issues, out), out.getvalue()

    def test_untracked_finding_is_new(self):
        new, _ = self.new(report(finding('CVE-2026-1001')), [])
        self.assertEqual(new, ['CVE-2026-1001'])

    def test_finding_named_in_an_issue_title_is_not_new(self):
        new, out = self.new(report(finding('CVE-2026-1001')), [issue(10, '[CVE-2026-1001] foo: bar')])
        self.assertEqual(new, [])
        self.assertIn('#10', out)

    def test_only_fixable_high_and_critical_findings_count(self):
        scan = report(
            finding('CVE-2026-1001', severity='MEDIUM'),
            finding('CVE-2026-1002', fixed=''),
            {'VulnerabilityID': 'CVE-2026-1003', 'Severity': 'HIGH'},
            finding('CVE-2026-1004', severity='CRITICAL'),
        )
        new, _ = self.new(scan, [])
        self.assertEqual(new, ['CVE-2026-1004'])

    def test_id_that_prefixes_a_tracked_id_is_still_new(self):
        new, _ = self.new(report(finding('CVE-2026-1123')), [issue(10, '[CVE-2026-11234] foo: bar')])
        self.assertEqual(new, ['CVE-2026-1123'])

    def test_advisory_rekeyed_from_ghsa_to_cve_is_not_filed_again(self):
        # Trivy reports a GitHub advisory under its CVE once one is assigned, and moves
        # the GHSA ID to VendorIDs.
        scan = report(finding('CVE-2026-2002', vendor_ids=['GHSA-6q48-6c7w-9gw2']))
        new, out = self.new(scan, [ISSUES_1137[4]])
        self.assertEqual(new, [])
        for expected in ('CVE-2026-2002', 'GHSA-6q48-6c7w-9gw2', '#1136', '.trivyignore.yaml'):
            self.assertIn(expected, out)

    def test_aliases_are_pooled_across_findings_of_the_same_id(self):
        scan = {'Results': [
            {'Target': 'a', 'Vulnerabilities': [finding('CVE-2026-2002')]},
            {'Target': 'b', 'Vulnerabilities': [finding('CVE-2026-2002', vendor_ids=['GHSA-6q48-6c7w-9gw2'])]},
        ]}
        new, _ = self.new(scan, [ISSUES_1137[4]])
        self.assertEqual(new, [])

    def test_only_cve_and_ghsa_vendor_ids_count_as_aliases(self):
        # Distro IDs such as Debian's DSA-* are not how issues are titled.
        scan = report(finding('CVE-2026-3003', vendor_ids=['DSA-5555-1']))
        new, _ = self.new(scan, [issue(30, '[DSA-5555-1] tracked under a distro ID')])
        self.assertEqual(new, ['CVE-2026-3003'])

    def test_new_ids_are_sorted_and_unique(self):
        scan = report(finding('CVE-2026-1002'), finding('CVE-2026-1001'), finding('CVE-2026-1002'))
        new, _ = self.new(scan, [])
        self.assertEqual(new, ['CVE-2026-1001', 'CVE-2026-1002'])

    def test_results_without_vulnerabilities(self):
        scan = {'Results': [{'Target': 'a', 'Vulnerabilities': None}, {'Target': 'b'}]}
        new, _ = self.new(scan, [])
        self.assertEqual(new, [])

    def test_warning_is_a_workflow_annotation_under_actions(self):
        scan = report(finding('CVE-2026-2002', vendor_ids=['GHSA-6q48-6c7w-9gw2']))
        with mock.patch.dict(os.environ, {'GITHUB_ACTIONS': 'true'}):
            _, out = self.new(scan, [ISSUES_1137[4]])
        self.assertIn('::warning::', out)


class PrTitleTest(unittest.TestCase):

    def title(self, agent_title, body=BODY_1137, issues=ISSUES_1137):
        out = io.StringIO()
        return cp.pr_title(agent_title, body, issues, out), out.getvalue()

    def test_agent_title_naming_every_closed_advisory_is_used(self):
        title, out = self.title(GOOD_TITLE + '\n')
        self.assertEqual(title, GOOD_TITLE)
        self.assertNotIn('WARNING', out.upper())

    def test_no_title_file_falls_back(self):
        title, out = self.title(None)
        self.assertEqual(title, FALLBACK_1137)
        self.assertIn('TITLE.txt', out)

    def test_title_missing_an_advisory_falls_back(self):
        title, out = self.title('Bump pillow to 13.0.0 (CVE-2026-112403, CVE-2026-112404, '
                                'CVE-2026-112896, CVE-2026-112897)')
        self.assertEqual(title, FALLBACK_1137)
        self.assertIn('GHSA-6q48-6c7w-9gw2', out)

    def test_longer_id_in_title_does_not_name_its_prefix(self):
        title, _ = self.title('Bump foo (CVE-2026-11234)', body='Closes #5',
                              issues=[issue(5, '[CVE-2026-1123] foo: bar')])
        self.assertEqual(title, 'Auto-fix: foo CVE-2026-1123')

    def test_multiline_title_falls_back(self):
        title, _ = self.title(GOOD_TITLE + '\n\nAlso fixes the build.')
        self.assertEqual(title, FALLBACK_1137)

    def test_blank_title_falls_back(self):
        title, _ = self.title('  \n')
        self.assertEqual(title, FALLBACK_1137)

    def test_overlong_title_falls_back(self):
        title, out = self.title(GOOD_TITLE + ' ' + 'x' * cp.MAX_TITLE_LENGTH)
        self.assertEqual(title, FALLBACK_1137)
        self.assertIn(str(cp.MAX_TITLE_LENGTH), out)

    def test_mentions_links_and_markup_fall_back(self):
        for extra in (' @someone', ' `pillow`', ' #1137', ' see https://example.com', ' [x](y)', ' *now*'):
            with self.subTest(extra=extra):
                title, _ = self.title(GOOD_TITLE + extra)
                self.assertEqual(title, FALLBACK_1137)

    def test_version_specifiers_are_allowed(self):
        agent = ("Pin certifi>=2026.10.19 and pillow~=13.0, drop pip's vendored copy_ "
                 "(CVE-2026-112403, CVE-2026-112404, CVE-2026-112896, CVE-2026-112897, GHSA-6q48-6c7w-9gw2)")
        title, _ = self.title(agent)
        self.assertEqual(title, agent)

    def test_any_github_closing_keyword_counts(self):
        title, _ = self.title('Bump pillow (CVE-2026-112403)', body='Fixes #1132\nresolves #1136\n')
        self.assertEqual(title, 'Auto-fix: pillow CVE-2026-112403; certifi GHSA-6q48-6c7w-9gw2')

    def test_closed_issue_that_is_not_an_open_cve_issue_is_reported_and_skipped(self):
        title, out = self.title('Bump pillow (CVE-2026-112403)', body='Closes #1132\nCloses #999\n')
        self.assertEqual(title, 'Bump pillow (CVE-2026-112403)')
        self.assertIn('#999', out)

    def test_body_closing_nothing_gets_the_generic_title(self):
        for agent in (None, GOOD_TITLE):
            with self.subTest(agent=agent):
                title, out = self.title(agent, body='## Summary\n\nNo closing lines.\n')
                self.assertEqual(title, cp.GENERIC_TITLE)
                self.assertIn('closes no', out)

    def test_fallback_groups_by_package_in_closing_order(self):
        title, _ = self.title(None, body='Closes #1136\nCloses #1132\nCloses #1133\n')
        self.assertEqual(title, 'Auto-fix: certifi GHSA-6q48-6c7w-9gw2; pillow CVE-2026-112403, CVE-2026-112404')

    def test_fallback_shortens_when_the_ids_do_not_fit(self):
        issues = [issue(100 + n, f'[CVE-2026-1000{n:02d}] pillow: bug {n}') for n in range(15)]
        body = '\n'.join(f'Closes #{i["number"]}' for i in issues)
        title, _ = self.title(None, body=body, issues=issues)
        self.assertEqual(title, 'Auto-fix: pillow (15 advisories)')

    def test_fallback_keeps_the_ids_when_only_the_package_names_do_not_fit(self):
        # IDs outrank package names: release notes and `git log --grep CVE-` both need them.
        issues = [issue(200 + n, f'[CVE-2026-1000{n:02d}] org.example.very.long.group.name{n}:artifact-{n}: bug')
                  for n in range(7)]
        body = '\n'.join(f'Closes #{i["number"]}' for i in issues)
        title, _ = self.title(None, body=body, issues=issues)
        self.assertEqual(title, 'Auto-fix: ' + ', '.join(f'CVE-2026-1000{n:02d}' for n in range(7)))

    def test_fallback_keeps_maven_coordinates_whole(self):
        issues = [issue(7, '[CVE-2025-68161] org.apache.logging.log4j:log4j-core: socket appender skips TLS hostname check')]
        title, _ = self.title(None, body='Closes #7', issues=issues)
        self.assertEqual(title, 'Auto-fix: org.apache.logging.log4j:log4j-core CVE-2025-68161')

    def test_fallback_omits_a_package_it_cannot_parse_or_trust(self):
        for issue_title in ('CVE-2026-1001 in some package', '[CVE-2026-1001] `pkg`@evil: bug'):
            with self.subTest(issue_title=issue_title):
                title, _ = self.title(None, body='Closes #8', issues=[issue(8, issue_title)])
                self.assertEqual(title, 'Auto-fix: CVE-2026-1001')


def os_finding(vuln_id, pkg, installed, fixed, severity='HIGH'):
    return {'VulnerabilityID': vuln_id, 'PkgName': pkg, 'InstalledVersion': installed,
            'FixedVersion': fixed, 'Severity': severity}


def os_scan(*vulns):
    return {'Results': [{'Target': 'x (ubuntu 26.04)', 'Class': 'os-pkgs', 'Type': 'ubuntu',
                         'Vulnerabilities': list(vulns)}]}


BOT = {'login': 'app/github-actions', 'is_bot': True}


def cve_issue(number, title, author=BOT, labels=('security', 'cve')):
    """A `cve` issue as `gh issue list --json number,title,author,labels` gives it."""
    return {'number': number, 'title': title, 'author': author,
            'labels': [{'name': n} for n in labels]}


# One scheduled scan of main-mega-amd64: two Ubuntu findings of one advisory, a MEDIUM
# Ubuntu finding nothing tracks, and a conda finding a requirements pin could fix.
APT_REPORT = {'Results': [
    {'Target': 'viral-ngs:main-mega-amd64 (ubuntu 26.04)', 'Class': 'os-pkgs', 'Type': 'ubuntu',
     'Vulnerabilities': [
         os_finding('CVE-2026-109518', 'apt', '3.2.0', '3.2.1ubuntu0.1'),
         os_finding('CVE-2026-109518', 'libapt-pkg7.0', '3.2.0', '3.2.1ubuntu0.1'),
         os_finding('CVE-2026-5555', 'libpcre2-8-0', '10.46-1build1', '10.46-1ubuntu0.1', severity='MEDIUM'),
     ]},
    {'Target': 'opt/conda/conda-meta/pillow.json', 'Class': 'lang-pkgs', 'Type': 'conda-pkg',
     'Vulnerabilities': [os_finding('CVE-2026-7777', 'pillow', '12.3.0', '13.0.0', severity='CRITICAL')]},
]}
APT_ISSUE = cve_issue(1144, '[CVE-2026-109518] apt: unverified package installed as root via hard-link reuse')
PILLOW_ISSUE = cve_issue(1151, '[CVE-2026-7777] pillow: out-of-bounds read')
BROTLI_ISSUE = cve_issue(1142, '[CVE-2026-111497] libbrotli1: Out-of-bounds write in Brotli decoder')
# The apt probe's answer: {(package, fixed version): the archive's candidate}.
APT_FIX = {('apt', '3.2.1ubuntu0.1'): '3.2.1ubuntu0.1', ('libapt-pkg7.0', '3.2.1ubuntu0.1'): '3.2.1ubuntu0.1'}
# One advisory against two copies of the same library: Ubuntu's, and conda's.
MIXED_SCAN = {'Results': [
    {'Target': 'x (ubuntu 26.04)', 'Class': 'os-pkgs', 'Type': 'ubuntu',
     'Vulnerabilities': [os_finding('CVE-2026-4444', 'libssl3t64', '3.5.0-1', '3.5.0-1ubuntu0.1')]},
    {'Target': 'opt/conda/conda-meta/openssl.json', 'Class': 'lang-pkgs', 'Type': 'conda-pkg',
     'Vulnerabilities': [os_finding('CVE-2026-4444', 'openssl', '3.5.0', '3.5.1')]},
]}


class BacklogTest(unittest.TestCase):
    """What the scan says about the open `cve` issues this workflow filed: waiting on the
    Ubuntu archive (so the fix agent has nothing to propose), and -- once the apt probe
    finds every affected package published -- actionable by a REBUILD_EPOCH bump."""

    def backlog(self, issues, scan, published=None):
        out = io.StringIO()
        return cp.backlog(issues, scan, published, out), out.getvalue()

    def numbers(self, entries):
        return [e['number'] for e in entries]

    def test_an_issue_whose_findings_are_all_ubuntu_packages_is_waiting(self):
        b, _ = self.backlog([BROTLI_ISSUE, APT_ISSUE, PILLOW_ISSUE], APT_REPORT)
        self.assertEqual(self.numbers(b['waiting']), [1144])
        self.assertEqual(b['waiting'][0]['vuln_ids'], ['CVE-2026-109518'])
        self.assertEqual(b['waiting'][0]['packages'],
                         [{'name': 'apt', 'fixed': ['3.2.1ubuntu0.1']},
                          {'name': 'libapt-pkg7.0', 'fixed': ['3.2.1ubuntu0.1']}])
        self.assertEqual(b['waiting_ids'], ['CVE-2026-109518'])

    def test_an_issue_with_a_conda_finding_is_left_alone(self):
        # A requirements pin can fix it, so the fix agent keeps it in its batch.
        b, _ = self.backlog([PILLOW_ISSUE], APT_REPORT)
        self.assertEqual(b['waiting'], [])

    def test_a_mixed_issue_is_classified_on_its_ubuntu_half(self):
        # One advisory, two copies of the library: Ubuntu's and conda's. A rebuild can
        # clear the Ubuntu one, so the issue is classified rather than discarded -- but
        # the conda copy is recorded, because nothing here can fix it.
        b, _ = self.backlog([cve_issue(1160, '[CVE-2026-4444] openssl: bug')], MIXED_SCAN)
        self.assertEqual(b['waiting'][0]['packages'],
                         [{'name': 'libssl3t64', 'fixed': ['3.5.0-1ubuntu0.1']}])
        self.assertEqual(b['waiting'][0]['nonos'], ['openssl'])

    def test_a_mixed_issue_is_promoted_but_may_not_be_closed(self):
        # The Ubuntu half is published, so the rebuild goes ahead. The conda half is not
        # something a rebuild touches, so the issue must survive the merge.
        b, _ = self.backlog([cve_issue(1160, '[CVE-2026-4444] openssl: bug')], MIXED_SCAN,
                            {('libssl3t64', '3.5.0-1ubuntu0.1'): '3.5.0-1ubuntu0.2'})
        self.assertEqual(b['waiting'], [])
        self.assertEqual(b['actionable'][0]['nonos'], ['openssl'])
        self.assertIs(b['actionable'][0]['closes'], False)

    def test_an_actionable_issue_with_nothing_left_over_may_be_closed(self):
        b, _ = self.backlog([APT_ISSUE], APT_REPORT, APT_FIX)
        self.assertIs(b['actionable'][0]['closes'], True)

    def test_an_unfixed_remainder_also_stops_the_issue_being_closed(self):
        # Same rule as the conda case, different reason: Ubuntu has published nothing for
        # libbar, so a merge that closed this issue would bury it -- new-ids dedups
        # against closed issues, so it would never be refiled once the fix lands.
        scan = os_scan(os_finding('CVE-2026-5001', 'libfoo1', '1.0', '1.0-1ubuntu0.1'),
                       dict(os_finding('CVE-2026-5001', 'libbar1', '2.0', ''), FixedVersion=''))
        b, _ = self.backlog([cve_issue(1161, '[CVE-2026-5001] libfoo1: bug')], scan,
                            {('libfoo1', '1.0-1ubuntu0.1'): '1.0-1ubuntu0.1'})
        self.assertEqual(b['actionable'][0]['unfixed'], ['libbar1'])
        self.assertIs(b['actionable'][0]['closes'], False)

    def test_a_mixed_issue_claims_credit_only_for_what_a_rebuild_clears(self):
        # vuln_ids feeds $GITHUB_OUTPUT and the PR's "fixes" list. An advisory that only
        # the conda copy carries must not appear there.
        scan = {'Results': [
            {'Target': 'x (ubuntu 26.04)', 'Class': 'os-pkgs', 'Type': 'ubuntu',
             'Vulnerabilities': [os_finding('CVE-2026-4444', 'libssl3t64', '3.5.0-1', '3.5.0-1ubuntu0.1')]},
            {'Target': 'conda', 'Class': 'lang-pkgs', 'Type': 'conda-pkg',
             'Vulnerabilities': [os_finding('CVE-2026-4445', 'openssl', '3.5.0', '3.5.1')]},
        ]}
        issue = cve_issue(1162, '[CVE-2026-4444] openssl: bug, also CVE-2026-4445')
        b, _ = self.backlog([issue], scan)
        self.assertEqual(b['waiting'][0]['vuln_ids'], ['CVE-2026-4444'])
        self.assertEqual(b['waiting'][0]['nonos'], ['openssl'])

    def test_an_issue_with_no_ubuntu_finding_at_all_is_still_left_alone(self):
        scan = {'Results': [
            {'Target': 'conda', 'Class': 'lang-pkgs', 'Type': 'conda-pkg',
             'Vulnerabilities': [os_finding('CVE-2026-4444', 'openssl', '3.5.0', '3.5.1')]},
        ]}
        b, _ = self.backlog([cve_issue(1160, '[CVE-2026-4444] openssl: bug')], scan)
        self.assertEqual((b['waiting'], b['actionable']), ([], []))

    def test_an_issue_the_scan_no_longer_reports_is_left_alone(self):
        # Closing it is the merged fix PR's job, not this scan's.
        b, _ = self.backlog([BROTLI_ISSUE], APT_REPORT)
        self.assertEqual((b['waiting'], b['actionable']), ([], []))

    def test_an_issue_titled_with_an_alias_is_still_matched(self):
        # Filed under the GHSA; Trivy now reports the CVE, with the GHSA in VendorIDs.
        scan = os_scan(dict(os_finding('CVE-2026-2002', 'libfoo1', '1.0', '1.0-1ubuntu0.1'),
                            VendorIDs=['GHSA-6q48-6c7w-9gw2']))
        ghsa_issue = cve_issue(1136, ISSUES_1137[4]['title'])
        b, _ = self.backlog([ghsa_issue], scan)
        self.assertEqual(self.numbers(b['waiting']), [1136])

    def test_only_issues_this_workflow_filed_are_managed(self):
        human = cve_issue(1180, '[CVE-2026-109518] apt: filed by hand', author={'login': 'dpark01'})
        test = cve_issue(1181, '[CVE-2026-109518] apt: test issue', labels=('security', 'cve', 'test'))
        b, _ = self.backlog([human, test], APT_REPORT)
        self.assertEqual(b['waiting'], [])

    def test_an_issue_with_no_advisory_id_in_its_title_is_left_alone(self):
        b, _ = self.backlog([cve_issue(1182, 'Container scan follow-up')], APT_REPORT)
        self.assertEqual(b['waiting'], [])

    def test_every_fixed_version_is_listed(self):
        scan = os_scan(os_finding('CVE-2026-4445', 'libfoo1', '1.0-1', '1.0-1ubuntu0.1, 1.1-1'))
        b, _ = self.backlog([cve_issue(1190, '[CVE-2026-4445] libfoo1: bug')], scan)
        self.assertEqual(b['waiting'][0]['packages'],
                         [{'name': 'libfoo1', 'fixed': ['1.0-1ubuntu0.1', '1.1-1']}])

    def test_names_and_versions_that_are_not_debian_shaped_are_dropped(self):
        # They are interpolated into the apt probe's shell loop.
        scan = os_scan(os_finding('CVE-2026-4446', 'evil;touch x', '1.0', '1.1'),
                       os_finding('CVE-2026-4446', 'libok1', '1.0', '$(touch x)'),
                       os_finding('CVE-2026-4446', 'libok3', '1.0', '1.1;touch x'),
                       os_finding('CVE-2026-4446', 'libok2', '1.0', '1:1.1~rc1+dfsg-2ubuntu0.1'))
        b, _ = self.backlog([cve_issue(1191, '[CVE-2026-4446] libok: bug')], scan)
        self.assertEqual(b['waiting'][0]['packages'],
                         [{'name': 'libok2', 'fixed': ['1:1.1~rc1+dfsg-2ubuntu0.1']}])

    def test_a_medium_finding_does_not_hold_an_issue_in_waiting(self):
        # trivy-results.json is generated wider than the gate (it includes MEDIUM, and
        # unfixed findings) so downstream readers see the fuller picture. A MEDIUM never
        # fails CI, so it must not force `closes` false and keep an issue open for ever.
        scan = os_scan(os_finding('CVE-2026-7001', 'libfoo1', '1.0', '1.0-1ubuntu0.1'),
                       dict(os_finding('CVE-2026-7001', 'libmed1', '2.0', '',
                                       severity='MEDIUM'), FixedVersion=''))
        b, _ = self.backlog([cve_issue(1180, '[CVE-2026-7001] libfoo1: bug')], scan,
                            {('libfoo1', '1.0-1ubuntu0.1'): '1.0-1ubuntu0.1'})
        self.assertEqual(b['actionable'][0]['unfixed'], [])
        self.assertIs(b['actionable'][0]['closes'], True)

    def test_an_issue_with_only_medium_findings_is_not_classified(self):
        # Nothing to do: the gate ignores it, so a rebuild cannot be justified by it.
        scan = os_scan(os_finding('CVE-2026-7002', 'libmed1', '1.0', '1.0-1ubuntu0.1',
                                  severity='MEDIUM'))
        b, log = self.backlog([cve_issue(1181, '[CVE-2026-7002] libmed1: bug')], scan)
        self.assertEqual((b['waiting'], b['actionable']), ([], []))
        self.assertIn('below HIGH/CRITICAL', log)

    def test_one_unreadable_version_makes_the_whole_package_unparseable(self):
        # "1.1, unknown" used to reduce to ["1.1"], so a candidate satisfying 1.1 made the
        # package look fully checked -- promoted, and closable, on a version nobody read.
        scan = os_scan(dict(os_finding('CVE-2026-6001', 'libfoo1', '1.0', ''),
                            FixedVersion='1.0-1ubuntu0.1, unknown-version'))
        b, _ = self.backlog([cve_issue(1170, '[CVE-2026-6001] libfoo1: bug')], scan,
                            {('libfoo1', '1.0-1ubuntu0.1'): '1.0-1ubuntu0.1'})
        self.assertEqual(b['actionable'], [])
        self.assertEqual(b['waiting'][0]['unparseable'], ['libfoo1'])

    def test_every_readable_version_in_a_list_is_still_kept(self):
        scan = os_scan(dict(os_finding('CVE-2026-6002', 'libfoo1', '1.0', ''),
                            FixedVersion='1.0-1ubuntu0.1, 2.0-1ubuntu0.1'))
        b, _ = self.backlog([cve_issue(1171, '[CVE-2026-6002] libfoo1: bug')], scan)
        self.assertEqual(b['waiting'][0]['packages'],
                         [{'name': 'libfoo1', 'fixed': ['1.0-1ubuntu0.1', '2.0-1ubuntu0.1']}])

    def test_a_name_we_refuse_to_probe_is_unparseable_and_blocks(self):
        # A fix exists, but the name is not Debian-shaped so it never reached the probe.
        # We cannot tell whether a refetch would clear it, and the finding is fixable, so
        # it would still fail the PR's own Trivy gate. Block.
        scan = os_scan(os_finding('CVE-2026-4449', 'evil;touch x', '1.0', '1.1'))
        b, _ = self.backlog([cve_issue(1192, '[CVE-2026-4449] evil: bug')], scan)
        self.assertEqual(self.numbers(b['waiting']), [1192])
        self.assertEqual((b['waiting'][0]['packages'], b['waiting'][0]['unparseable']),
                         ([], ['evil;touch x']))

    def test_a_finding_with_no_fixed_version_does_not_block_promotion(self):
        # docker.yml's gating scan sets `ignore-unfixed: true`, so a finding Ubuntu has
        # published no fix for never fails CI. Blocking on it would leave the issue's
        # OTHER package -- which does fail CI -- unfixable for good, holding the whole
        # repo red with the one mechanism that would clear it switched off.
        scan = os_scan(os_finding('CVE-2026-4451', 'libfoo1', '1.0', '1.0-1ubuntu0.1'),
                       os_finding('CVE-2026-4451', 'libbar1', '2.0', ''))
        issues = [cve_issue(1196, '[CVE-2026-4451] libfoo1: bug')]
        published = {('libfoo1', '1.0-1ubuntu0.1'): '1.0-1ubuntu0.1'}
        b, _ = self.backlog(issues, scan, published=published)
        self.assertEqual(self.numbers(b['actionable']), [1196])
        # ... and the remainder is carried through, so the PR can say what it leaves.
        self.assertEqual(b['actionable'][0]['unfixed'], ['libbar1'])

    def test_an_issue_with_nothing_fixable_at_all_stays_waiting(self):
        # No package to publish, so no rebuild will ever change anything here.
        scan = os_scan(os_finding('CVE-2026-4452', 'libbar1', '2.0', ''))
        b, _ = self.backlog([cve_issue(1197, '[CVE-2026-4452] libbar1: bug')], scan,
                            published={('libbar1', '2.0'): '2.0'})
        self.assertEqual(self.numbers(b['waiting']), [1197])
        self.assertEqual((b['waiting'][0]['packages'], b['waiting'][0]['unfixed']),
                         ([], ['libbar1']))

    def test_waiting_and_actionable_are_disjoint(self):
        # The prompt tells the agent to ignore `waiting` and to act on `actionable`;
        # an issue in both would be a contradiction.
        b, _ = self.backlog([APT_ISSUE], APT_REPORT, published=APT_FIX)
        self.assertEqual((self.numbers(b['waiting']), self.numbers(b['actionable'])), ([], [1144]))

    def test_a_package_is_published_only_when_every_fixed_version_is(self):
        # One package, two advisories: "[CVE-A] libfoo: incomplete fix for CVE-B" gives the
        # finding two fixed versions. A candidate new enough for the older one leaves the
        # newer live, so an any-of test would promote an issue a rebuild cannot clear.
        issue = cve_issue(1199, '[CVE-2026-700001] libfoo1: incomplete fix for CVE-2026-700002')
        report = os_scan(os_finding('CVE-2026-700001', 'libfoo1', '1.0', '1.1'),
                         os_finding('CVE-2026-700002', 'libfoo1', '1.0', '1.2'))
        half = {('libfoo1', '1.1'): '1.1'}
        b, _ = self.backlog([issue], report, published=half)
        self.assertEqual((self.numbers(b['waiting']), self.numbers(b['actionable'])), ([1199], []))
        both = {('libfoo1', '1.1'): '1.2', ('libfoo1', '1.2'): '1.2'}
        b, _ = self.backlog([issue], report, published=both)
        self.assertEqual(self.numbers(b['actionable']), [1199])

    def test_a_finding_without_a_well_formed_id_is_left_out_of_vuln_ids(self):
        # vuln_ids reaches $GITHUB_OUTPUT. A finding matched through VendorIDs need not
        # carry a well-formed VulnerabilityID of its own, and must not crash the step.
        vuln = os_finding('not an id\nactionable_ids=pwned', 'libfoo1', '1.0', '1.1')
        vuln['VendorIDs'] = ['CVE-2026-700003']
        issue = cve_issue(1198, '[CVE-2026-700003] libfoo1: something')
        b, _ = self.backlog([issue], os_scan(vuln))
        self.assertEqual((self.numbers(b['waiting']), b['waiting_ids']), ([1198], []))

    # --- what the apt probe makes actionable ---

    def test_without_the_apt_probe_nothing_is_actionable(self):
        b, _ = self.backlog([APT_ISSUE], APT_REPORT)
        self.assertEqual((b['actionable'], b['actionable_ids']), ([], []))

    def test_an_issue_whose_every_package_is_published_is_actionable(self):
        b, _ = self.backlog([APT_ISSUE, PILLOW_ISSUE], APT_REPORT, published=APT_FIX)
        self.assertEqual(self.numbers(b['actionable']), [1144])
        self.assertEqual(b['actionable'][0]['published'],
                         [{'name': 'apt', 'candidate': '3.2.1ubuntu0.1'},
                          {'name': 'libapt-pkg7.0', 'candidate': '3.2.1ubuntu0.1'}])
        self.assertEqual(b['actionable_ids'], ['CVE-2026-109518'])

    def test_an_issue_with_only_some_packages_published_is_not_actionable(self):
        # A rebuild would leave the finding in the scan, so the PR's own CI would fail.
        half = {('apt', '3.2.1ubuntu0.1'): '3.2.1ubuntu0.1'}
        b, _ = self.backlog([APT_ISSUE], APT_REPORT, published=half)
        self.assertEqual(self.numbers(b['waiting']), [1144])
        self.assertEqual((b['actionable'], b['actionable_ids']), ([], []))

    def test_a_newer_candidate_than_the_fixed_version_is_actionable(self):
        b, _ = self.backlog([cve_issue(1193, '[CVE-2026-4450] libfoo1: bug')],
                            os_scan(os_finding('CVE-2026-4450', 'libfoo1', '1.0', '1.0-1ubuntu0.1')),
                            published={('libfoo1', '1.0-1ubuntu0.1'): '1.0-1ubuntu0.3'})
        self.assertEqual(b['actionable'][0]['published'],
                         [{'name': 'libfoo1', 'candidate': '1.0-1ubuntu0.3'}])

    def test_a_published_version_counts_only_for_the_issues_it_fixes(self):
        # Two advisories in one package: Ubuntu published the first one's fix, not the second's.
        scan = os_scan(os_finding('CVE-2026-4447', 'libssl3t64', '3.5.0-1', '3.5.0-1ubuntu0.1'),
                       os_finding('CVE-2026-4448', 'libssl3t64', '3.5.0-1', '3.5.0-1ubuntu0.2'))
        issues = [cve_issue(1194, '[CVE-2026-4447] libssl3t64: first'),
                  cve_issue(1195, '[CVE-2026-4448] libssl3t64: second')]
        b, _ = self.backlog(issues, scan, published={('libssl3t64', '3.5.0-1ubuntu0.1'): '3.5.0-1ubuntu0.1'})
        self.assertEqual(self.numbers(b['actionable']), [1194])

    def test_the_decisions_are_reported(self):
        _, out = self.backlog([APT_ISSUE], APT_REPORT, published=APT_FIX)
        self.assertIn('#1144 CVE-2026-109518: actionable: apt=3.2.1ubuntu0.1', out)
        _, out = self.backlog([APT_ISSUE], APT_REPORT)
        self.assertIn('#1144 CVE-2026-109518: waiting on the archive', out)
        _, out = self.backlog([cve_issue(1197, '[CVE-2026-4452] libbar1: bug')],
                              os_scan(os_finding('CVE-2026-4452', 'libbar1', '2.0', '')))
        self.assertIn('#1197 CVE-2026-4452: waiting, and no fix exists for libbar1', out)


class ParsePublishedTest(unittest.TestCase):
    """The apt probe's stdout, which is shell output and may be truncated or empty."""

    def parse(self, text):
        out = io.StringIO()
        return cp.parse_published(text, out), out.getvalue()

    def test_each_line_is_a_package_a_fixed_version_and_a_candidate(self):
        parsed, _ = self.parse('apt 3.2.1ubuntu0.1 3.2.1ubuntu0.2\nlibapt-pkg7.0 1.0 1.1\n')
        self.assertEqual(parsed, {('apt', '3.2.1ubuntu0.1'): '3.2.1ubuntu0.2',
                                  ('libapt-pkg7.0', '1.0'): '1.1'})

    def test_nothing_published_is_not_an_error(self):
        for text in ('', '\n', None):
            with self.subTest(text=text):
                self.assertEqual(self.parse(text)[0], {})

    def test_a_malformed_line_is_dropped_with_a_warning(self):
        with mock.patch.dict(os.environ, {'GITHUB_ACTIONS': 'true'}):
            parsed, out = self.parse('apt 3.2.1ubuntu0.1\napt 1.0 1.1 extra\nlibok1 1.0 1.1\n')
        self.assertEqual(parsed, {('libok1', '1.0'): '1.1'})
        self.assertEqual(out.count('::warning::Ignoring a malformed apt probe line'), 2)


def fix_pr(number, closes, branch=None):
    """An open auto-fix PR as `gh pr list --json number,body,headRefName` gives it."""
    body = '## Closes\n\n' + ''.join(f'Closes #{n}\n' for n in closes)
    return {'number': number, 'body': body,
            'headRefName': branch if branch is not None else f'cve-fix/2026-12-01-{number}'}


class SupersededPrsTest(unittest.TestCase):
    def superseded(self, new_number, closes, open_prs, open_issues=None):
        body = ''.join(f'Closes #{n}\n' for n in closes)
        return self.superseded_body(new_number, body, open_prs, open_issues)

    def superseded_body(self, new_number, body, open_prs, open_issues=None):
        out = io.StringIO()
        return (cp.superseded_prs(new_number, body, open_prs, out, open_issues=open_issues),
                out.getvalue())

    def test_a_crlf_body_keeps_its_partial_coverage(self):
        # GitHub stores a body edited in the browser as CRLF. Losing the partial section
        # there silently under-reads the old PR's coverage, which is the unsafe direction.
        old = fix_pr(500, [1])
        old['body'] += '\n## Still open after this\n\n#2 — conda copy\n'
        old['body'] = old['body'].replace('\n', '\r\n')
        got, _ = self.superseded(600, [1], [old])
        self.assertEqual(got, [])

    def test_a_bare_ref_under_the_closes_heading_is_not_a_closure(self):
        # `\s+` spanned the newline, so "## Closes\n\n#12" parsed as "Closes #12" -- the
        # exact shape of a PR that fixes an issue in part and leaves it open.
        self.assertEqual(cp.CLOSING_REF.findall('## Closes\n\n#12\n'), [])
        self.assertEqual(cp.CLOSING_REF.findall('## Closes\n\nCloses #12\n'), ['12'])

    def test_a_pr_holding_a_partial_fix_is_not_superseded_without_it(self):
        # #2's Ubuntu half is fixed in the old PR and nowhere else. Marking it superseded
        # would invite a maintainer to discard the only fix for a still-open issue.
        old = fix_pr(500, [1])
        old['body'] += '\n## Still open after this\n\n#2 — conda copy of libssl\n'
        got, log = self.superseded(600, [1], [old])
        self.assertEqual(got, [])
        self.assertIn('[2]', log)

    def test_a_partial_fix_is_retired_only_by_a_full_closure(self):
        # Both PRs fix #2 in part, and the issue number does not say which part: one may
        # hold the conda fix and the other the Ubuntu one. Only finishing the job retires
        # the older PR.
        old = fix_pr(500, [1])
        old['body'] += '\n## Still open after this\n\n#2 — conda copy of libssl\n'
        both_partial = 'Closes #1\n\n## Still open after this\n\n#2 — conda copy of libssl\n'
        out = io.StringIO()
        self.assertEqual(cp.superseded_prs(600, both_partial, [old], out), [])
        self.assertEqual(cp.superseded_prs(600, 'Closes #1\nCloses #2\n', [old], io.StringIO()),
                         [500])

    def test_a_closure_is_never_retired_by_a_mere_partial(self):
        # The mirror image: the old PR closes #5 outright, the new one only part-fixes it.
        # Marking it superseded tells a maintainer to discard the complete fix.
        new_body = 'Closes #9\n\n## Still open after this\n\n#5 — not touched\n'
        got, log = self.superseded_body(600, new_body, [fix_pr(500, [5])])
        self.assertEqual(got, [])
        self.assertIn('[5]', log)

    def test_a_partial_reference_outside_that_section_is_not_coverage(self):
        # "Not assessed" lists issues the PR did NOT touch. Counting those as coverage
        # would let an untouched issue supersede a PR that actually fixes it.
        old = fix_pr(500, [1])
        old['body'] += '\n## Not assessed\n\n#2 — waiting on the Ubuntu archive\n'
        got, _ = self.superseded(600, [1], [old])
        self.assertEqual(got, [500])

    def test_the_partial_section_stops_at_the_next_heading(self):
        # #3 belongs to "Not assessed" -- the PR did not touch it, so it is not coverage.
        old = fix_pr(500, [1])
        old['body'] += ('\n## Still open after this\n\n#2 — conda copy\n'
                        '\n## Not assessed\n\n#3 — waiting on the archive\n')
        self.assertEqual(cp.partial_refs(old['body']), {2})

    def test_an_issue_closed_by_hand_is_not_work_the_old_pr_still_carries(self):
        # #3 is gone, so the old PR's outstanding set is {1, 2}, which the new one covers.
        # Without this, one hand-closed issue pins an obsolete PR open for good.
        got, log = self.superseded(600, [1, 2], [fix_pr(500, [1, 2, 3])], open_issues={1, 2})
        self.assertEqual(got, [500])
        self.assertIn('already closed', log)

    def test_a_still_open_issue_the_new_pr_leaves_out_still_blocks(self):
        got, _ = self.superseded(600, [1, 2], [fix_pr(500, [1, 2, 3])], open_issues={1, 2, 3})
        self.assertEqual(got, [])

    def test_a_pr_whose_issues_are_all_closed_already_is_left_alone(self):
        # Nothing to supersede, and nothing to claim: a human closed its issues, so the
        # PR is theirs to deal with.
        got, log = self.superseded(600, [1], [fix_pr(500, [8, 9])], open_issues={1})
        self.assertEqual(got, [])
        self.assertIn('leaving it alone', log)

    def test_a_pr_whose_every_issue_the_new_one_closes_is_superseded(self):
        got, _ = self.superseded(600, [1, 2, 3], [fix_pr(500, [1, 2])])
        self.assertEqual(got, [500])

    def test_an_identical_set_is_superseded(self):
        got, _ = self.superseded(600, [1, 2], [fix_pr(500, [1, 2])])
        self.assertEqual(got, [500])

    def test_a_pr_closing_an_issue_the_new_one_leaves_is_not_superseded(self):
        # The incomparable case: the old PR fixes #3, the new one does not. Telling a
        # maintainer it is superseded would invite them to close the only PR with that fix.
        got, log = self.superseded(600, [1, 2, 4], [fix_pr(500, [1, 2, 3])])
        self.assertEqual(got, [])
        self.assertIn('NOT superseded', log)
        self.assertIn('[3]', log)

    def test_a_newer_pr_is_never_superseded_by_an_older_one(self):
        # Two overlapping runs: without the number guard each marks the other obsolete.
        got, _ = self.superseded(500, [1, 2], [fix_pr(600, [1])])
        self.assertEqual(got, [])

    def test_a_hand_written_pr_carrying_the_label_is_left_alone(self):
        got, log = self.superseded(600, [1, 2], [fix_pr(500, [1], branch='danny/fix-libfoo')])
        self.assertEqual(got, [])
        self.assertIn('not opened by this workflow', log)

    def test_a_pr_that_closes_nothing_is_left_alone(self):
        # No Closes lines means we cannot prove anything about it.
        got, _ = self.superseded(600, [1, 2], [fix_pr(500, [])])
        self.assertEqual(got, [])

    def test_other_closing_keywords_count(self):
        # GitHub closes on fixes/resolves too, and a maintainer may have edited the body.
        pr = {'number': 500, 'body': 'Fixes #1\nresolves #2', 'headRefName': 'cve-fix/x-500'}
        got, _ = self.superseded(600, [1, 2, 3], [pr])
        self.assertEqual(got, [500])

    def test_several_prs_are_judged_independently(self):
        got, _ = self.superseded(700, [1, 2], [fix_pr(500, [1]), fix_pr(600, [1, 9])])
        self.assertEqual(got, [500])


class CheckPrBodyTest(unittest.TestCase):
    """The write-token job's last look at what the agent wrote. A prompt instruction is a
    request; this is the control."""

    ISSUES = [{'number': 10}, {'number': 11}, {'number': 12}]

    def check(self, body, backlog_json=None, risk_accepted=False):
        out = io.StringIO()
        with mock.patch.dict(os.environ, {'GITHUB_ACTIONS': 'true'}):
            errors = cp.check_pr_body(body, backlog_json, self.ISSUES, out,
                                      risk_accepted=risk_accepted)
        return errors, out.getvalue()

    def backlog_with(self, number, closes, unfixed=(), nonos=()):
        return {'actionable': [{'number': number, 'closes': closes,
                                'unfixed': list(unfixed), 'nonos': list(nonos)}],
                'waiting': []}

    def test_closing_an_issue_the_backlog_says_to_keep_open_is_refused(self):
        errors, log = self.check('Closes #10\n',
                                 self.backlog_with(10, False, nonos=['openssl']))
        self.assertEqual(len(errors), 1)
        self.assertIn('openssl', errors[0])
        self.assertIn('::error::', log)

    def test_closing_an_issue_the_backlog_clears_is_allowed(self):
        errors, _ = self.check('Closes #10\n', self.backlog_with(10, True))
        self.assertEqual(errors, [])

    def test_a_cross_repo_or_url_closing_reference_is_refused(self):
        # GitHub acts on all of these; `Closes #<N>` is the only form this file reads.
        # Without the check they would close a `closes: false` issue unseen -- the one
        # combination that makes the whole PR-body check a rubber stamp.
        for form in ('Closes broadinstitute/viral-ngs#10',
                     'Closes https://github.com/broadinstitute/viral-ngs/issues/10',
                     'Closes GH-10'):
            with self.subTest(form=form):
                errors, _ = self.check(form + '\n', self.backlog_with(10, False,
                                                                     nonos=['openssl']))
                self.assertEqual(len(errors), 1)
                self.assertIn('Write `Closes #<N>`', errors[0])

    def test_an_issue_url_in_prose_is_not_a_closing_reference(self):
        errors, _ = self.check('Closes #10\n\nContext: '
                               'https://github.com/x/y/issues/9 explains it.\n')
        self.assertEqual(errors, [])

    def test_closing_something_that_is_not_an_open_cve_issue_is_refused(self):
        # The `fixes #1192` case: a closing keyword in prose closes a real issue on merge.
        errors, _ = self.check('Closes #10\n\nWe did not fix #1192; fixes #1192 later.\n')
        self.assertEqual(len(errors), 1)
        self.assertIn('#1192', errors[0])

    def test_a_partial_reference_to_an_unrelated_number_is_refused(self):
        # "Still open after this" is read as coverage, so a wrong number there can get an
        # unrelated PR labelled superseded.
        errors, _ = self.check('Closes #10\n\n## Still open after this\n\n#999 — x\n')
        self.assertEqual(len(errors), 1)
        self.assertIn('#999', errors[0])

    def test_an_issue_cannot_be_both_closed_and_left_open(self):
        errors, _ = self.check('Closes #10\n\n## Still open after this\n\n#10 — x\n')
        self.assertEqual(len(errors), 1)
        self.assertIn('cannot be both', errors[0])

    def test_closing_a_waiting_issue_needs_the_risk_accepted_in_writing(self):
        # A waiting issue has a live Ubuntu finding with a published fix. The only honest
        # way to close it is to accept the risk, which means touching .trivyignore.yaml.
        backlog_json = {'actionable': [], 'waiting': [{'number': 11}]}
        errors, _ = self.check('Closes #11\n', backlog_json)
        self.assertEqual(len(errors), 1)
        self.assertIn('.trivyignore.yaml', errors[0])
        errors, _ = self.check('Closes #11\n', backlog_json, risk_accepted=True)
        self.assertEqual(errors, [])

    def test_a_near_miss_on_the_partial_heading_is_refused(self):
        # It parses to no coverage at all, so a later PR retires this one as obsolete
        # while it holds the only half-fix. Failing open is the wrong direction.
        errors, _ = self.check('Closes #10\n\n## Still open after this PR\n\n#11 — x\n')
        self.assertEqual(len(errors), 1)
        self.assertIn('looks like', errors[0])

    def test_prose_in_the_partial_section_is_not_read_as_coverage(self):
        # "none (#10 is cleared)" and a trailing "see PR #1150" used to refuse the whole
        # proposal. Only the reference a list item starts with is the issue it is about.
        errors, _ = self.check('Closes #10\n\n## Still open after this\n\n'
                               'none (#10 and #11 are fully cleared)\n')
        self.assertEqual(errors, [])
        errors, _ = self.check('Closes #10\n\n## Still open after this\n\n'
                               '- #11 — conda openssl remains; see PR #1150\n')
        self.assertEqual(errors, [])

    def test_a_clean_body_passes_with_no_backlog_at_all(self):
        errors, log = self.check('Closes #10\nCloses #11\n')
        self.assertEqual(errors, [])
        self.assertIn('::notice::', log)


class CliTest(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)

    def path(self, name, content=None):
        p = os.path.join(self.dir.name, name)
        if content is not None:
            with open(p, 'w') as f:
                f.write(content if isinstance(content, str) else json.dumps(content))
        return p

    def read(self, name):
        with open(self.path(name)) as f:
            return f.read()

    def run_main(self, argv):
        with mock.patch('sys.stdout', io.StringIO()):
            return cp.main(argv)

    def test_backlog_lists_the_packages_to_probe_then_the_actionable_issues(self):
        args = ['backlog', '--trivy-json', self.path('trivy.json', APT_REPORT),
                '--issues-json', self.path('issues.json', [APT_ISSUE, PILLOW_ISSUE])]
        self.assertEqual(self.run_main(args + ['--waiting-pkgs-out', self.path('pkgs.txt'),
                                               '--out', self.path('backlog.json')]), 0)
        # One line per package and fixed version, for the apt probe's read loop.
        self.assertEqual(self.read('pkgs.txt'),
                         'apt 3.2.1ubuntu0.1\nlibapt-pkg7.0 3.2.1ubuntu0.1\n')
        first = json.loads(self.read('backlog.json'))
        self.assertEqual(([e['number'] for e in first['waiting']], first['actionable_ids']),
                         ([1144], []))
        waiting_before = first['waiting']

        # Then the probe's answer comes back and the issue becomes actionable.
        published = 'apt 3.2.1ubuntu0.1 3.2.1ubuntu0.1\nlibapt-pkg7.0 3.2.1ubuntu0.1 3.2.1ubuntu0.2\n'
        self.assertEqual(self.run_main(args + ['--published', self.path('published.txt', published),
                                               '--out', self.path('backlog.json')]), 0)
        second = json.loads(self.read('backlog.json'))
        self.assertEqual(second['actionable_ids'], ['CVE-2026-109518'])
        # Promoted out of `waiting`, not listed in both.
        self.assertEqual(second['waiting'], [])
        self.assertEqual([e['number'] for e in waiting_before], [1144])

    def test_supersedes_writes_the_pr_numbers_it_replaces(self):
        # #500 is covered and marked; #501 closes a still-open issue this PR leaves, so it
        # is left alone; #502's only issue is already closed, so it is nobody's to claim.
        rc = self.run_main([
            'supersedes', '--new-pr', '600',
            '--new-body', self.path('PROCEED.md', 'Closes #1\nCloses #2\n'),
            '--open-prs-json', self.path('prs.json',
                                         [fix_pr(500, [1, 2]), fix_pr(501, [1, 3]),
                                          fix_pr(502, [9])]),
            '--open-issues-json', self.path('issues.json',
                                            [{'number': 1}, {'number': 2}, {'number': 3}]),
            '--out', self.path('superseded.txt'),
        ])
        self.assertEqual(rc, 0)
        self.assertEqual(self.read('superseded.txt'), '500\n')

    def test_new_ids(self):
        rc = self.run_main([
            'new-ids',
            '--trivy-json', self.path('trivy.json', report(finding('CVE-2026-1002'), finding('CVE-2026-1001'))),
            '--issues-json', self.path('issues.json', []),
            '--out', self.path('new-ids.txt'),
        ])
        self.assertEqual(rc, 0)
        self.assertEqual(self.read('new-ids.txt'), 'CVE-2026-1001 CVE-2026-1002\n')

    def test_pr_title_uses_the_agent_title(self):
        rc = self.run_main([
            'pr-title',
            '--title-file', self.path('TITLE.txt', GOOD_TITLE + '\n'),
            '--pr-body', self.path('PROCEED.md', BODY_1137),
            '--issues-json', self.path('issues.json', ISSUES_1137),
            '--out', self.path('pr-title.txt'),
        ])
        self.assertEqual(rc, 0)
        self.assertEqual(self.read('pr-title.txt'), GOOD_TITLE + '\n')

    def test_names_matches_whole_ids_only(self):
        # The file-issues job's title guard: a title dedup won't recognize is refused.
        cases = [
            ('CVE-2026-1123', '[CVE-2026-1123] foo: bar', 0),
            ('CVE-2026-1123', '[CVE-2026-11234] foo: bar', 1),
            ('GHSA-6q48-6c7w-9gw2', '[ghsa-6q48-6c7w-9gw2] certifi: bar', 0),
        ]
        for advisory_id, text, rc in cases:
            with self.subTest(advisory_id=advisory_id, text=text):
                self.assertEqual(self.run_main(['names', '--id', advisory_id, '--text', text]), rc)

    def test_pr_title_without_a_title_file(self):
        rc = self.run_main([
            'pr-title',
            '--title-file', self.path('TITLE.txt'),
            '--pr-body', self.path('PROCEED.md', BODY_1137),
            '--issues-json', self.path('issues.json', ISSUES_1137),
            '--out', self.path('pr-title.txt'),
        ])
        self.assertEqual(rc, 0)
        self.assertEqual(self.read('pr-title.txt'), FALLBACK_1137 + '\n')


if __name__ == '__main__':
    unittest.main()
