"""Authorization, path and immutable-input guards; standard library only."""
import hashlib
import importlib.metadata
import json
import os
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
P2 = HERE.parent / 'phase2'
PHRASE = 'AUTHORIZE STAGE 32 PHASE III 22-UNIT QM PILOT'
PYTHON = '/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python'


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_json(path, data):
    path = Path(path).resolve()
    if HERE not in path.parents:
        raise ValueError('Writes are restricted to Phase III')
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + '.tmp')
    with temporary.open('w') as handle:
        json.dump(data, handle, indent=2, allow_nan=False)
        handle.write('\n'); handle.flush(); os.fsync(handle.fileno())
    temporary.replace(path)


def verify_frozen():
    path = P2 / 'SOURCE_DATA_MANIFEST_SHA256.json'
    manifest = json.loads(path.read_text())
    for section in ('source_data', 'frozen_artifacts'):
        for relative, entry in manifest[section].items():
            if sha(ROOT / relative) != entry['sha256']:
                raise RuntimeError('Frozen-input mismatch: ' + relative)
    return sha(path)


def verify_preparation():
    manifest_path = HERE / 'PREPARATION_MANIFEST_SHA256.json'
    manifest = json.loads(manifest_path.read_text())
    if sha(P2 / 'SOURCE_DATA_MANIFEST_SHA256.json') != manifest['phase2_manifest_sha256']:
        raise RuntimeError('Phase-II manifest changed since Phase-III preparation')
    for relative, expected in manifest['files'].items():
        path = (HERE / relative).resolve()
        if HERE not in path.parents or sha(path) != expected:
            raise RuntimeError('Preparation mismatch: ' + relative)
    return sha(manifest_path)


def require_authorization():
    path = HERE / 'HUMAN_AUTHORIZATION.json'
    if not path.is_file():
        raise PermissionError('QM NOT AUTHORIZED. Await the exact user authorization phrase.')
    approval = json.loads(path.read_text())
    if (approval.get('phrase') != PHRASE or approval.get('approved_by') != 'user'
            or approval.get('maximum_QM_units') != 22
            or approval.get('ceiling_allocated_core_h') != 13.0
            or approval.get('live_stop_allocated_core_h') != 12.5):
        raise PermissionError('Invalid human authorization')
    if approval['preparation_manifest_sha256'] != verify_preparation():
        raise PermissionError('Human authorization does not match this preparation')
    if approval['phase2_manifest_sha256'] != verify_frozen():
        raise PermissionError('Human authorization does not match the frozen study')
    environment = json.loads((HERE / 'ENVIRONMENT.json').read_text())
    for name in ('pyscf', 'pyscf-dispersion', 'geometric', 'numpy', 'scipy'):
        if importlib.metadata.version(name) != environment[name]:
            raise RuntimeError('Archived execution environment changed: ' + name)
    adapter = json.loads((HERE / 'ADAPTER_SOURCE_SHA256.json').read_text())
    for relative, expected in adapter['project_sources'].items():
        if sha(ROOT / relative) != expected:
            raise RuntimeError('Archived adapter source changed: ' + relative)
    for absolute, expected in adapter['installed_API_sources'].items():
        if sha(absolute) != expected:
            raise RuntimeError('Installed scientific API changed: ' + absolute)
    return approval


def study():
    data = json.loads((P2 / 'FROZEN_STUDY.json').read_text())
    ids = [unit['unit_id'] for unit in data['units']]
    if len(ids) != 22 or len(set(ids)) != 22:
        raise RuntimeError('Expected exactly 22 unique frozen units')
    return data
