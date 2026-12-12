"""Unit tests for dockerhub_oci_index.py (stdlib only, no network)."""

import io
import json
import os
import sys
import unittest
import urllib.error
from email.message import Message

sys.path.insert(0, os.path.dirname(__file__))
import dockerhub_oci_index as m  # noqa: E402

LAYER_A = 'sha256:' + 'a' * 64
LAYER_B = 'sha256:' + 'b' * 64
CONFIG = 'sha256:' + 'c' * 64


def docker_manifest(arch):
    return {
        'schemaVersion': 2,
        'mediaType': m.DOCKER_MANIFEST,
        'config': {'mediaType': m.DOCKER_CONFIG, 'size': 100 + len(arch), 'digest': CONFIG},
        'layers': [
            {'mediaType': m.DOCKER_LAYER_GZIP, 'size': 10, 'digest': LAYER_A},
            {'mediaType': m.DOCKER_LAYER_GZIP, 'size': 20, 'digest': LAYER_B},
        ],
    }


class FakeResponse:
    def __init__(self, status, headers, body):
        self.status = status
        self.headers = Message()
        for k, v in headers.items():
            self.headers[k] = v
        self._body = body

    def read(self):
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


class FakeRegistry:
    """Serves manifests by tag or digest; records PUTs. Demands a token first."""

    def __init__(self, manifests=None):
        self.manifests = dict(manifests or {})  # ref -> (media type, body)
        self.puts = []
        self.token_requests = []

    def add(self, ref, media_type, body):
        self.manifests[ref] = (media_type, body)
        self.manifests[m.digest_of(body)] = (media_type, body)

    def __call__(self, req, timeout=None):
        url = req.full_url
        if '/token' in url:
            self.token_requests.append(req)
            return FakeResponse(200, {}, json.dumps({'token': 'tok'}).encode())
        if req.get_header('Authorization') != 'Bearer tok':
            hdrs = Message()
            hdrs['WWW-Authenticate'] = 'Bearer realm="https://auth.example/token",service="svc"'
            raise urllib.error.HTTPError(url, 401, 'unauthorized', hdrs, io.BytesIO(b''))
        ref = url.rsplit('/manifests/', 1)[1]
        if req.get_method() == 'PUT':
            ctype = req.get_header('Content-type')
            self.puts.append((ref, ctype, req.data))
            self.add(ref, ctype, req.data)
            return FakeResponse(201, {'Docker-Content-Digest': m.digest_of(req.data)}, b'')
        if ref not in self.manifests:
            raise urllib.error.HTTPError(url, 404, 'not found', Message(), io.BytesIO(b'{}'))
        media_type, body = self.manifests[ref]
        accept = req.get_header('Accept') or ''
        if media_type not in accept:  # like mirror.gcr.io: no content negotiation
            raise urllib.error.HTTPError(url, 404, 'not found', Message(), io.BytesIO(b'{}'))
        return FakeResponse(200, {'Content-Type': media_type}, body)


def source_registry(extra_children=()):
    fake = FakeRegistry()
    children = []
    for arch in ('amd64', 'arm64'):
        body = m.canonical(docker_manifest(arch))
        fake.add(m.digest_of(body), m.DOCKER_MANIFEST, body)
        children.append({'mediaType': m.DOCKER_MANIFEST, 'digest': m.digest_of(body),
                         'size': len(body), 'platform': {'architecture': arch, 'os': 'linux'}})
    children.extend(extra_children)
    fake.add('3.0.31-core', m.DOCKER_LIST,
             m.canonical({'schemaVersion': 2, 'mediaType': m.DOCKER_LIST, 'manifests': children}))
    return fake


class ConversionTests(unittest.TestCase):
    def test_media_types_rewritten_blobs_kept(self):
        oci = m.to_oci_manifest(docker_manifest('amd64'))
        self.assertEqual(oci['mediaType'], m.OCI_MANIFEST)
        self.assertEqual(oci['config']['mediaType'], m.OCI_CONFIG)
        self.assertEqual(oci['config']['digest'], CONFIG)
        self.assertEqual([l['mediaType'] for l in oci['layers']], [m.OCI_LAYER_GZIP] * 2)
        self.assertEqual([(l['digest'], l['size']) for l in oci['layers']],
                         [(LAYER_A, 10), (LAYER_B, 20)])

    def test_already_oci_is_unchanged(self):
        oci = m.to_oci_manifest(docker_manifest('amd64'))
        self.assertEqual(m.to_oci_manifest(oci), oci)

    def test_unknown_layer_type_refused(self):
        bad = docker_manifest('amd64')
        bad['layers'][0]['mediaType'] = 'application/vnd.docker.image.rootfs.foreign.diff.tar.gzip'
        with self.assertRaises(m.PublishError):
            m.to_oci_manifest(bad)

    def test_single_manifest_source_refused(self):
        with self.assertRaises(m.PublishError):
            m.platform_children(docker_manifest('amd64'))

    def test_attestation_entries_skipped(self):
        index = {'mediaType': m.OCI_INDEX, 'manifests': [
            {'digest': 'sha256:1', 'platform': {'os': 'linux', 'architecture': 'amd64'}},
            {'digest': 'sha256:2', 'platform': {'os': 'unknown', 'architecture': 'unknown'}},
        ]}
        self.assertEqual([c['digest'] for c in m.platform_children(index)], ['sha256:1'])

    def test_index_points_at_pushed_bytes(self):
        body = m.canonical(m.to_oci_manifest(docker_manifest('amd64')))
        index = m.oci_index([({'os': 'linux', 'architecture': 'amd64'}, body)])
        self.assertEqual(index['mediaType'], m.OCI_INDEX)
        self.assertEqual(index['manifests'][0]['digest'], m.digest_of(body))
        self.assertEqual(index['manifests'][0]['size'], len(body))
        self.assertEqual(index['manifests'][0]['mediaType'], m.OCI_MANIFEST)

    def test_parse_ref(self):
        self.assertEqual(m.parse_ref('ghcr.io/org/repo:t'), ('ghcr.io', 'org/repo', 't'))
        self.assertEqual(m.parse_ref('docker.io/org/repo'), ('docker.io', 'org/repo', None))
        with self.assertRaises(m.PublishError):
            m.parse_ref('org/repo:t')


class FlowTests(unittest.TestCase):
    def test_end_to_end(self):
        src_fake, dest_fake = source_registry(), FakeRegistry()
        src = m.Registry('ghcr.io', 'org/repo', opener=src_fake)
        index_body, manifests, platforms = m.build(src, '3.0.31-core')
        self.assertEqual(platforms, ['linux/amd64', 'linux/arm64'])

        dest = m.Registry('docker.io', 'org/repo', 'u', 'p', push=True, opener=dest_fake)
        self.assertEqual(dest.host, 'registry-1.docker.io')
        m.publish(dest, ['3.0.31-core', '3.0-core'], index_body, manifests)
        m.verify(dest, ['3.0.31-core', '3.0-core'], index_body, manifests)

        # Children by digest first, then the index to each tag
        self.assertEqual([(ref, ctype) for ref, ctype, _ in dest_fake.puts], [
            (manifests[0][0], m.OCI_MANIFEST), (manifests[1][0], m.OCI_MANIFEST),
            ('3.0.31-core', m.OCI_INDEX), ('3.0-core', m.OCI_INDEX)])
        # Push token requested with credentials and push scope
        token_req = dest_fake.token_requests[0]
        self.assertIn('scope=repository%3Aorg%2Frepo%3Apull%2Cpush', token_req.full_url)
        self.assertTrue(token_req.get_header('Authorization').startswith('Basic '))

    def test_source_digest_mismatch_refused(self):
        src_fake = source_registry()
        digest = json.loads(src_fake.manifests['3.0.31-core'][1])['manifests'][0]['digest']
        src_fake.manifests[digest] = (m.DOCKER_MANIFEST, b'{"tampered":1}')
        with self.assertRaises(m.PublishError):
            m.build(m.Registry('ghcr.io', 'org/repo', opener=src_fake), '3.0.31-core')

    def test_retries_on_429(self):
        calls = []

        def opener(req, timeout=None):
            calls.append(req)
            if len(calls) < 3:
                raise urllib.error.HTTPError(req.full_url, 429, 'slow down', Message(),
                                             io.BytesIO(b''))
            return FakeResponse(200, {'Content-Type': m.OCI_INDEX}, b'{}')

        reg = m.Registry('ghcr.io', 'org/repo', opener=opener, sleep=lambda s: None)
        self.assertEqual(reg.get_manifest('t', m.OCI_INDEX), (m.OCI_INDEX, b'{}'))
        self.assertEqual(len(calls), 3)

    def test_main_refuses_dest_with_tag(self):
        # Fails on argument checks, before any network access
        rc = m.main(['--src', 'ghcr.io/org/repo:t', '--dest', 'docker.io/org/repo:bad',
                     '--tag', 'x'], env={})
        self.assertEqual(rc, 1)

if __name__ == '__main__':
    unittest.main()
