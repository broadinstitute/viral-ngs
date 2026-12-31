# Integration / smoke tests for geNomad
#
# These are intentionally lightweight: a full geNomad run requires the
# multi-GB geNomad database, which is not bundled with the repo. The smoke
# tests here verify the binary and its neural-network runtime load
# without exercising classification, which is enough to catch dependency
# regressions (e.g., the conda-forge tensorflow 2.19.1 executable-stack
# import failure we hit before geNomad 1.15 replaced TensorFlow with
# ONNX Runtime).

import shutil
import subprocess

import pytest


pytestmark = pytest.mark.skipif(
    not shutil.which('genomad'),
    reason='geNomad executable is not installed',
)


def test_genomad_version_runs_cleanly():
    '''genomad --version should exit 0 with a non-empty version string.

    Catches the class of regressions where the genomad package installs
    but its python/native deps fail to import at runtime.
    '''
    result = subprocess.run(
        ['genomad', '--version'],
        capture_output=True,
        text=True,
        check=True,
    )
    output = (result.stdout or result.stderr).strip()
    assert output, 'genomad --version produced no output'
    assert 'genomad' in output.lower(), (
        f'unexpected genomad --version output: {output!r}'
    )


def test_genomad_end_to_end_help_runs_cleanly():
    '''genomad end-to-end --help should exit 0.

    A successful --help run loads geNomad's CLI and module imports
    without needing the multi-GB geNomad database. ONNX Runtime is
    imported lazily during classification, so it is checked separately
    below.
    '''
    subprocess.run(
        ['genomad', 'end-to-end', '--help'],
        capture_output=True,
        text=True,
        check=True,
    )


def test_onnxruntime_cpu_session_options_load():
    '''ONNX Runtime (geNomad's neural-network backend since 1.15) should
    import and expose the CPU execution provider.

    geNomad imports onnxruntime only when nn-classification starts, so
    the --help test above does not load its native library. This catches
    a broken onnxruntime build before a real classification would.
    '''
    import onnxruntime as ort
    ort.SessionOptions()
    assert 'CPUExecutionProvider' in ort.get_available_providers()
