#!/usr/bin/env python3
"""Re-publish a multi-arch image's Docker Hub tags as an OCI image index.

Run by the deploy-to-dockerhub job in `.github/workflows/docker.yml`, after `crane copy` has
copied the GHCR image (a Docker manifest list) to the first Docker Hub tag. See issue #1163.

Why: Terra rewrites Docker Hub references to mirror.gcr.io. Cromwell resolves an image's
digest (needed for call caching) by asking for a Docker v2 manifest, then an OCI index or
OCI manifest. It never asks for a Docker manifest list. mirror.gcr.io does no content
negotiation: it answers 404 unless the Accept header names the stored media type. So for a
Docker manifest list Cromwell gets no digest, and every task runs with call caching off.
An OCI index (with OCI child manifests) matches Cromwell's fallback request.

quay.io and ghcr.io must stay Docker manifest lists (#1046, #1047); only Docker Hub changes.

What it does, for the source manifest list:
  1. Reads each platform's Docker v2 manifest from the source registry.
  2. Rewrites only the media types to OCI: manifest, config and layers. The blobs are the
     same bytes, already in the Docker Hub repo from the `crane copy`, so nothing is uploaded
     but manifests.
  3. Pushes each OCI manifest to Docker Hub by digest, then an OCI index pointing at them
     (with the same platforms) to every --tag.
  4. Reads each tag back, asking only for the OCI index type, and checks its digest.

Usage:
    DOCKERHUB_USERNAME=... DOCKERHUB_TOKEN=... dockerhub_oci_index.py \\
        --src ghcr.io/broadinstitute/viral-ngs:3.0.31-core \\
        --dest docker.io/broadinstitute/viral-ngs --tag 3.0.31-core --tag 3.0-core
    dockerhub_oci_index.py --src ... --dest ... --tag ... --dry-run   # print, push nothing

Exit status: 0 ok, 1 error.
"""

import argparse
import base64
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

DOCKER_LIST = 'application/vnd.docker.distribution.manifest.list.v2+json'
DOCKER_MANIFEST = 'application/vnd.docker.distribution.manifest.v2+json'
DOCKER_CONFIG = 'application/vnd.docker.container.image.v1+json'
DOCKER_LAYER_GZIP = 'application/vnd.docker.image.rootfs.diff.tar.gzip'
DOCKER_LAYER_TAR = 'application/vnd.docker.image.rootfs.diff.tar'
OCI_INDEX = 'application/vnd.oci.image.index.v1+json'
OCI_MANIFEST = 'application/vnd.oci.image.manifest.v1+json'
OCI_CONFIG = 'application/vnd.oci.image.config.v1+json'
OCI_LAYER_GZIP = 'application/vnd.oci.image.layer.v1.tar+gzip'
OCI_LAYER_TAR = 'application/vnd.oci.image.layer.v1.tar'
OCI_LAYER_ZSTD = 'application/vnd.oci.image.layer.v1.tar+zstd'

CONFIG_TYPES = {DOCKER_CONFIG: OCI_CONFIG, OCI_CONFIG: OCI_CONFIG}
LAYER_TYPES = {
    DOCKER_LAYER_GZIP: OCI_LAYER_GZIP,
    DOCKER_LAYER_TAR: OCI_LAYER_TAR,
    OCI_LAYER_GZIP: OCI_LAYER_GZIP,
    OCI_LAYER_TAR: OCI_LAYER_TAR,
    OCI_LAYER_ZSTD: OCI_LAYER_ZSTD,
}
# The registry API host for each registry name
API_HOSTS = {'docker.io': 'registry-1.docker.io', 'index.docker.io': 'registry-1.docker.io'}
RETRY_STATUSES = {429, 500, 502, 503, 504}
ATTEMPTS = 5


class PublishError(Exception):
    pass


# ---------------------------------------------------------------------------
# Pure manifest conversion (unit tested)
# ---------------------------------------------------------------------------

def canonical(obj):
    """The exact bytes pushed for a manifest; its digest is computed from these."""
    return json.dumps(obj, separators=(',', ':'), sort_keys=False).encode()


def digest_of(data):
    return 'sha256:' + hashlib.sha256(data).hexdigest()


def platform_children(index):
    """The source list's per-platform entries, skipping attestation entries (unknown/unknown)."""
    if index.get('mediaType') not in (DOCKER_LIST, OCI_INDEX):
        raise PublishError(f'source is not a manifest list or index: {index.get("mediaType")}')
    children = [m for m in index.get('manifests', [])
                if m.get('platform', {}).get('os') not in (None, 'unknown')]
    if not children:
        raise PublishError('source manifest list has no platform manifests')
    return children


def to_oci_manifest(manifest):
    """Same config and layer blobs, with OCI media types."""
    media_type = manifest.get('mediaType')
    if media_type not in (DOCKER_MANIFEST, OCI_MANIFEST):
        raise PublishError(f'unexpected platform manifest type: {media_type}')
    config = dict(manifest['config'])
    if config.get('mediaType') not in CONFIG_TYPES:
        raise PublishError(f'unexpected config type: {config.get("mediaType")}')
    config['mediaType'] = CONFIG_TYPES[config['mediaType']]
    layers = []
    for layer in manifest['layers']:
        if layer.get('mediaType') not in LAYER_TYPES:
            raise PublishError(f'unexpected layer type: {layer.get("mediaType")}')
        layers.append(dict(layer, mediaType=LAYER_TYPES[layer['mediaType']]))
    out = {'schemaVersion': 2, 'mediaType': OCI_MANIFEST, 'config': config, 'layers': layers}
    if manifest.get('annotations'):
        out['annotations'] = manifest['annotations']
    return out


def oci_index(entries):
    """entries: (platform dict, manifest bytes) in source order."""
    return {
        'schemaVersion': 2,
        'mediaType': OCI_INDEX,
        'manifests': [{'mediaType': OCI_MANIFEST, 'digest': digest_of(body), 'size': len(body),
                       'platform': platform} for platform, body in entries],
    }


def parse_ref(ref):
    """'ghcr.io/org/repo:tag' -> ('ghcr.io', 'org/repo', 'tag'); tag may be None."""
    registry, _, rest = ref.partition('/')
    if not rest or '.' not in registry:
        raise PublishError(f'need a full reference with a registry host: {ref}')
    repo, _, tag = rest.partition(':')
    return registry, repo, tag or None


# ---------------------------------------------------------------------------
# Registry HTTP (Bearer token auth via the WWW-Authenticate challenge)
# ---------------------------------------------------------------------------

class Registry:
    def __init__(self, registry, repo, user=None, password=None, push=False,
                 opener=urllib.request.urlopen, sleep=time.sleep):
        self.host = API_HOSTS.get(registry, registry)
        self.repo = repo
        self.user, self.password = user, password
        self.scope = f'repository:{repo}:{"pull,push" if push else "pull"}'
        self.opener, self.sleep = opener, sleep
        self.token = None

    def _fetch_token(self, challenge):
        params = dict(re.findall(r'(\w+)="([^"]*)"', challenge))
        if 'realm' not in params:
            raise PublishError(f'{self.host}: unexpected auth challenge: {challenge}')
        query = {'scope': self.scope}
        if 'service' in params:
            query['service'] = params['service']
        req = urllib.request.Request(params['realm'] + '?' + urllib.parse.urlencode(query))
        if self.user and self.password:
            basic = base64.b64encode(f'{self.user}:{self.password}'.encode()).decode()
            req.add_header('Authorization', f'Basic {basic}')
        try:
            with self.opener(req, timeout=60) as resp:
                body = json.load(resp)
        except urllib.error.HTTPError as e:
            raise PublishError(f'{self.host}: token request failed: HTTP {e.code}') from e
        self.token = body.get('token') or body.get('access_token')

    def request(self, method, path, headers=None, data=None):
        """Returns (status, headers, body). Retries on 401 once (new token) and on 429/5xx."""
        url = f'https://{self.host}/v2/{self.repo}/{path}'
        authed = False
        for attempt in range(1, ATTEMPTS + 1):
            req = urllib.request.Request(url, data=data, method=method, headers=dict(headers or {}))
            if self.token:
                req.add_header('Authorization', f'Bearer {self.token}')
            try:
                with self.opener(req, timeout=120) as resp:
                    return resp.status, resp.headers, resp.read()
            except urllib.error.HTTPError as e:
                if e.code == 401 and not authed:
                    authed = True
                    self._fetch_token(e.headers.get('WWW-Authenticate', ''))
                    continue
                if e.code in RETRY_STATUSES and attempt < ATTEMPTS:
                    self.sleep(min(60, 5 * 2 ** (attempt - 1)))
                    continue
                detail = e.read()[:500].decode(errors='replace')
                raise PublishError(f'{method} {url}: HTTP {e.code} {detail}') from e
        raise PublishError(f'{method} {url}: gave up after {ATTEMPTS} attempts')

    def get_manifest(self, ref, accept):
        _, headers, body = self.request('GET', f'manifests/{ref}', {'Accept': accept})
        return headers.get('Content-Type', '').split(';')[0], body

    def put_manifest(self, ref, media_type, body):
        _, headers, _ = self.request('PUT', f'manifests/{ref}', {'Content-Type': media_type}, body)
        return headers.get('Docker-Content-Digest')


# ---------------------------------------------------------------------------
# Main flow
# ---------------------------------------------------------------------------

def build(src, tag):
    """Read the source list; return (index bytes, [(digest, OCI manifest bytes)], platforms)."""
    _, body = src.get_manifest(tag, f'{DOCKER_LIST}, {OCI_INDEX}')
    children = platform_children(json.loads(body))
    entries, manifests = [], []
    for child in children:
        _, child_body = src.get_manifest(child['digest'], f'{DOCKER_MANIFEST}, {OCI_MANIFEST}')
        if digest_of(child_body) != child['digest']:
            raise PublishError(f'source manifest {child["digest"]} does not match its digest')
        oci_body = canonical(to_oci_manifest(json.loads(child_body)))
        entries.append((child['platform'], oci_body))
        manifests.append((digest_of(oci_body), oci_body))
    index_body = canonical(oci_index(entries))
    platforms = [f'{p["os"]}/{p["architecture"]}' + (f'/{p["variant"]}' if p.get('variant') else '')
                 for p, _ in entries]
    return index_body, manifests, platforms


def publish(dest, tags, index_body, manifests):
    for digest, body in manifests:
        got = dest.put_manifest(digest, OCI_MANIFEST, body)
        if got and got != digest:
            raise PublishError(f'pushed manifest digest {got}, expected {digest}')
        print(f'  pushed OCI manifest {digest}')
    index_digest = digest_of(index_body)
    for tag in tags:
        got = dest.put_manifest(tag, OCI_INDEX, index_body)
        if got and got != index_digest:
            raise PublishError(f'{tag}: pushed index digest {got}, expected {index_digest}')
        print(f'  pushed OCI index {index_digest} -> {tag}')


def verify(dest, tags, index_body, manifests):
    """Read back with only the OCI types accepted, like mirror.gcr.io requires."""
    index_digest = digest_of(index_body)
    for tag in tags:
        media_type, body = dest.get_manifest(tag, OCI_INDEX)
        if media_type != OCI_INDEX or digest_of(body) != index_digest:
            raise PublishError(f'{tag}: reads back as {media_type} {digest_of(body)}, '
                               f'expected {OCI_INDEX} {index_digest}')
    for digest, _ in manifests:
        media_type, body = dest.get_manifest(digest, OCI_MANIFEST)
        if media_type != OCI_MANIFEST or digest_of(body) != digest:
            raise PublishError(f'{digest}: reads back as {media_type}')
    print(f'  verified: {", ".join(tags)} serve OCI index {index_digest}')


def main(argv=None, env=os.environ):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--src', required=True, help='source image, e.g. ghcr.io/org/repo:tag')
    parser.add_argument('--dest', required=True, help='destination repo, e.g. docker.io/org/repo')
    parser.add_argument('--tag', action='append', required=True, help='destination tag (repeatable)')
    parser.add_argument('--dry-run', action='store_true', help='print what would be pushed')
    args = parser.parse_args(argv)

    try:
        src_registry, src_repo, src_tag = parse_ref(args.src)
        if not src_tag:
            raise PublishError(f'--src needs a tag: {args.src}')
        dest_registry, dest_repo, dest_tag = parse_ref(args.dest)
        if dest_tag:
            raise PublishError(f'--dest is a repository, without a tag: {args.dest}')

        src = Registry(src_registry, src_repo)
        index_body, manifests, platforms = build(src, src_tag)
        print(f'{args.src}: {len(manifests)} platforms ({", ".join(platforms)}), '
              f'OCI index {digest_of(index_body)}')
        if args.dry_run:
            print(json.dumps(json.loads(index_body), indent=2))
            return 0

        user, password = env.get('DOCKERHUB_USERNAME'), env.get('DOCKERHUB_TOKEN')
        if not user or not password:
            raise PublishError('needs DOCKERHUB_USERNAME and DOCKERHUB_TOKEN in the environment')
        dest = Registry(dest_registry, dest_repo, user, password, push=True)
        publish(dest, args.tag, index_body, manifests)
        verify(dest, args.tag, index_body, manifests)
    except PublishError as e:
        print(f'::error::{e}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
