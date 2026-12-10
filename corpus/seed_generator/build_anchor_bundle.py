#!/usr/bin/env python3
"""Materialize the ZQCBench anchor bundle outside git from the manifest.

usage: python3 corpus/seed_generator/build_anchor_bundle.py --out DIR --evidence-root DIR
       python3 corpus/seed_generator/build_anchor_bundle.py --verify DIR

The anchor bundle holds the real operands of the rows whose A+B+C fit in
64 MiB: the L1 data path loads them instead of generating.  build_manifest.py
already lists every file with its SHA-256 in the manifest's anchor_bundle
section, computed from the recordings; this script writes those bytes.

    --out DIR         write DIR/zqcbench-seed-v1/ (refused inside the repository:
                      the binaries stay out of git)
    --verify DIR      hash an existing bundle against the manifest

Every file is derived again from the recordings; the script stops at the
first file whose bytes do not hash to the manifest's value, before writing
that file.  A file that already exists with other bytes is never overwritten.
bundle.json is the manifest's index plus the manifest's own hash;
validation.json records that each written file reloads to the recorded array
(layout changed, values not) and still has its manifest scope table.
"""

import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build_manifest           # noqa: E402
from scope import scope_table   # noqa: E402

REPO = HERE.parents[1]
BUNDLE_SCHEMA = 'zqcbench-anchor-bundle/1'


def fail(message):
    print('build_anchor_bundle: %s' % message, file=sys.stderr)
    return 1


def inside_repo(path):
    path = Path(path).resolve()
    return REPO == path or REPO in path.parents


def source_array(entry, ev):
    """The bundle bytes of one file, from the recording the manifest names."""
    recorded = ev.operand(entry['recording'], entry['recorded_role'])
    arr = recorded['array']
    if entry['view'] == 'conj':
        arr = np.conj(arr)
    return np.ascontiguousarray(arr.reshape(entry['shape']))


def main(argv):
    if not build_manifest.OUT.is_file():
        return fail('%s is missing; run build_manifest.py --evidence-root DIR first'
                    % build_manifest.OUT.name)
    text = build_manifest.OUT.read_text(encoding='utf-8')
    manifest = json.loads(text)
    manifest_sha = hashlib.sha256(text.encode('utf-8')).hexdigest()
    bundle = manifest['anchor_bundle']
    root = None
    if '--evidence-root' in argv:
        root = argv[argv.index('--evidence-root') + 1]
    root = root or os.environ.get('ZQCBENCH_SEED_EVIDENCE')
    if '--verify' in argv:
        target = Path(argv[argv.index('--verify') + 1]) / bundle['name']
        bad = [f['file'] for f in bundle['files']
               if not (target / f['file']).is_file()
               or build_manifest.sha256_file(target / f['file']) != f['sha256']]
        expected = {f['file'] for f in bundle['files']} | {'bundle.json', 'validation.json'}
        unexpected = (p.name for p in target.iterdir()
                      if p.is_file() and p.name not in expected)
        extra = sorted(unexpected) if target.is_dir() else []
        if bad or extra or not target.is_dir():
            return fail('%s does not match the manifest: %d missing or altered files, %d unexpected'
                        % (target, len(bad), len(extra)))
        print('%s matches the manifest: %d files, %.2f MiB' % (
            target, len(bundle['files']), bundle['total_bytes'] / 2 ** 20))
        return 0
    if root is None or '--out' not in argv:
        print('usage: build_anchor_bundle.py --out DIR --evidence-root DIR   (or --verify DIR)',
              file=sys.stderr)
        return 2
    out = Path(argv[argv.index('--out') + 1]) / bundle['name']
    if inside_repo(out):
        return fail('%s is inside the repository; the bundle is binary evidence and stays out of '
                    'git: pass a directory outside %s' % (out, REPO))
    try:
        ev = build_manifest.Recordings(root)
    except build_manifest.BuildError as exc:
        return fail(str(exc))
    out.mkdir(parents=True, exist_ok=True)
    tensors = manifest['tensors']
    written = reused = 0
    checks = dict(sha256_equal_to_manifest=0, reload_equals_recording=0, scope_table_kept=0)
    for entry in bundle['files']:
        arr = source_array(entry, ev)
        data = arr.tobytes()
        if hashlib.sha256(data).hexdigest() != entry['sha256'] or len(data) != entry['bytes']:
            return fail('%s does not hash to the manifest value; the recordings changed or the '
                        'manifest is stale: rebuild it with build_manifest.py --evidence-root'
                        % entry['file'])
        path = out / entry['file']
        if path.exists():
            if build_manifest.sha256_file(path) != entry['sha256']:
                return fail('%s exists with other bytes; move it away, it is not overwritten'
                            % path)
            reused += 1
        else:
            tmp = path.with_name(path.name + '.tmp')
            with open(tmp, 'wb') as handle:
                handle.write(data)
            os.replace(tmp, path)
            written += 1
        dtype = np.dtype(entry['dtype']).newbyteorder('<')
        back = np.fromfile(path, dtype=dtype).reshape(entry['shape'])
        if not np.array_equal(back, arr):
            return fail('%s does not reload to the recorded array' % path)
        checks['reload_equals_recording'] += 1
        checks['sha256_equal_to_manifest'] += 1
        tensor = tensors.get(entry['tensor']) if entry['tensor'] else None
        if tensor and tensor['provenance']['kind'] == 'measured_reference':
            mine, want = scope_table(back), tensor['scope']
            keys = ('zero_frac', 'max_abs', 'elements', 'abs_quantiles', 'exactly_real')
            exact = all(mine[key] == want[key] for key in keys)
            near = all(abs(mine[key] - want[key]) <= 1e-12 * max(abs(want[key]), 1e-300)
                       for key in ('rms', 'im_frac'))
            if not (exact and near):
                return fail('%s no longer has the scope table of %s' % (path, entry['tensor']))
            checks['scope_table_kept'] += 1
    index = dict(schema=BUNDLE_SCHEMA, name=bundle['name'], rule=bundle['rule'],
                 layout=bundle['layout'], manifest=build_manifest.OUT.name,
                 manifest_sha256=manifest_sha, files=bundle['files'],
                 total_bytes=bundle['total_bytes'],
                 rows_without_real_operands=manifest['coverage'][
                     'anchor_rows_without_real_operands'])
    (out / 'bundle.json').write_text(json.dumps(index, indent=1) + '\n', encoding='utf-8')
    validation = dict(passed=True, files=len(bundle['files']), bytes=bundle['total_bytes'],
                      written=written, already_present=reused, checks=checks)
    (out / 'validation.json').write_text(json.dumps(validation, indent=1) + '\n', encoding='utf-8')
    print('%s: %d files, %.2f MiB (%d written, %d already present); %s' % (
        out, len(bundle['files']), bundle['total_bytes'] / 2 ** 20, written, reused, checks))
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
