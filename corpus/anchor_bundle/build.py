#!/usr/bin/env python3
"""Index, materialize and verify the ZQCBench anchor bundle outside git.

usage: python3 corpus/anchor_bundle/build.py --write-index --evidence-root DIR
       python3 corpus/anchor_bundle/build.py --check-index --evidence-root DIR
       python3 corpus/anchor_bundle/build.py --out DIR --evidence-root DIR
       python3 corpus/anchor_bundle/build.py --verify DIR

The anchor bundle holds the real operands of the rows whose A+B+C fit in
64 MiB.  It is external statistical and validation evidence (index.py): every
row of the suite runs on the seed generator, and the bundle is what the
real-versus-seeded statistics of seed_generator/verify_generator.py compare
against.  It is never read by a run.

    --write-index       rebuild corpus/anchor_bundle/index.json from the registry,
                        the selection and the recordings (through build_manifest's
                        build, so the index and the provenance artifact's anchor
                        records are one derivation); stopped by the build unless
                        the recordings reproduce every file's hash
    --check-index       rebuild the index in memory and compare with the file
    --out DIR           write DIR/zqcbench-seed-v1/ (refused inside the repository:
                        the binaries stay out of git)
    --verify DIR        hash an existing bundle against the index: the exact file
                        set, every size, SHA-256, dtype and shape

Every file is derived again from the recordings and stops the build at the
first file whose bytes do not hash to the index's value.  A file that already
exists with other bytes is never overwritten.  bundle.json is the index plus
the index's own hash; validation.json records that each written file reloads
to the recorded array (layout changed, values not) and still has the scope
table the builder recomputes from the recordings for its tensor (no artifact
carries a scope snapshot to compare with).
"""

import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = HERE.parent / 'seed_generator'
sys.path.insert(0, str(SEED))
sys.path.insert(0, str(HERE))
import build_manifest           # noqa: E402
import index as anchor_index    # noqa: E402
from scope import scope_table   # noqa: E402

REPO = HERE.parents[1]
INDEX = HERE / 'index.json'
BUNDLE_SCHEMA = 'zqcbench-anchor-bundle/1'


def fail(message):
    print('build_anchor_bundle: %s' % message, file=sys.stderr)
    return 1


def evidence_root(argv):
    root = argv[argv.index('--evidence-root') + 1] if '--evidence-root' in argv else None
    return root or os.environ.get('ZQCBENCH_SEED_EVIDENCE')


def built_index(root):
    """The index as build_manifest derives it from the registry and the recordings."""
    try:
        return build_manifest.build(root)['anchor_bundle']
    except build_manifest.BuildError as exc:
        raise SystemExit(fail(str(exc)))


def write_index(root):
    index = built_index(root)
    text = json.dumps(index, indent=1) + '\n'
    INDEX.write_text(text, encoding='utf-8', newline='\n')
    print('wrote %s: %d files, %d bytes; without real operands: %s' % (
        INDEX.relative_to(REPO), len(index['files']), index['total_bytes'],
        index['rows_without_real_operands']))
    return 0


def check_index(root):
    index = built_index(root)
    if not INDEX.is_file():
        return fail('%s is missing; write it with --write-index' % INDEX.name)
    if INDEX.read_text(encoding='utf-8') != json.dumps(index, indent=1) + '\n':
        return fail('%s is not what the registry and the recordings build; rewrite it with '
                    '--write-index' % INDEX.name)
    print('%s is up to date: %d files, %d bytes' % (
        INDEX.name, len(index['files']), index['total_bytes']))
    return 0


def source_array(entry, ev):
    """The bundle bytes of one file, from the recording the index names."""
    return anchor_index.anchor_bytes(ev, entry['recording'], entry['recorded_role'],
                                     entry['role'], entry['view'])


def verify(target, index):
    """The exact file set, every size, SHA-256, dtype and shape."""
    bad = []
    for entry in index['files']:
        path = target / entry['file']
        if not path.is_file():
            bad.append('%s is missing' % entry['file'])
            continue
        if path.stat().st_size != entry['bytes']:
            bad.append('%s has %d bytes, not %d' % (entry['file'], path.stat().st_size,
                                                    entry['bytes']))
            continue
        if build_manifest.sha256_file(path) != entry['sha256']:
            bad.append('%s is altered' % entry['file'])
            continue
        count = int(np.prod(entry['shape'])) if entry['shape'] else 1
        dtype = np.dtype(entry['dtype']).newbyteorder('<')
        if dtype.itemsize * count != entry['bytes'] or np.fromfile(path, dtype=dtype).size != count:
            bad.append('%s does not hold %s %s' % (entry['file'], entry['shape'], entry['dtype']))
    expected = {entry['file'] for entry in index['files']} | {'bundle.json', 'validation.json'}
    extra = sorted(p.name for p in target.iterdir() if p.is_file() and p.name not in expected) \
        if target.is_dir() else []
    if not target.is_dir():
        return fail('%s is not a directory' % target)
    if bad or extra:
        return fail('%s does not match the index: %d missing, altered or mis-shaped files, %d '
                    'unexpected: %s' % (target, len(bad), len(extra), (bad + extra)[:5]))
    total = sum(entry['bytes'] for entry in index['files'])
    print('%s matches the index: %d files, %d bytes, every dtype and shape' % (
        target, len(index['files']), total))
    return 0


def build(out, root, index, index_text, tensors):
    """Write the bundle's files from the recordings; `tensors` are the builder's,
    whose complete scope tables are recomputed from the same recordings."""
    if inside_repo(out):
        return fail('%s is inside the repository; the bundle is binary evidence and stays out of '
                    'git: pass a directory outside %s' % (out, REPO))
    try:
        ev = build_manifest.Recordings(root)
    except build_manifest.BuildError as exc:
        return fail(str(exc))
    out.mkdir(parents=True, exist_ok=True)
    written = reused = 0
    checks = dict(sha256_equal_to_index=0, reload_equals_recording=0, scope_table_kept=0)
    for entry in index['files']:
        arr = source_array(entry, ev)
        data = arr.tobytes()
        if hashlib.sha256(data).hexdigest() != entry['sha256'] or len(data) != entry['bytes']:
            return fail('%s does not hash to the index value; the recordings changed or the index '
                        'is stale: rewrite it with --write-index' % entry['file'])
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
        checks['sha256_equal_to_index'] += 1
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
    record = dict(index, schema=BUNDLE_SCHEMA, index=INDEX.name,
                  index_sha256=hashlib.sha256(index_text.encode('utf-8')).hexdigest())
    (out / 'bundle.json').write_text(json.dumps(record, indent=1) + '\n', encoding='utf-8')
    validation = dict(passed=True, files=len(index['files']), bytes=index['total_bytes'],
                      written=written, already_present=reused, checks=checks)
    (out / 'validation.json').write_text(json.dumps(validation, indent=1) + '\n',
                                         encoding='utf-8')
    print('%s: %d files, %.2f MiB (%d written, %d already present); %s' % (
        out, len(index['files']), index['total_bytes'] / 2 ** 20, written, reused, checks))
    return 0


def inside_repo(path):
    path = Path(path).resolve()
    return REPO == path or REPO in path.parents


def main(argv):
    if '--write-index' in argv:
        root = evidence_root(argv)
        if root is None:
            return fail('--write-index needs --evidence-root DIR (the recordings)')
        return write_index(root)
    if '--check-index' in argv:
        root = evidence_root(argv)
        if root is None:
            return fail('--check-index needs --evidence-root DIR (the recordings)')
        return check_index(root)
    if not INDEX.is_file():
        return fail('%s is missing; write it with --write-index --evidence-root DIR' % INDEX.name)
    index_text = INDEX.read_text(encoding='utf-8')
    index = json.loads(index_text)
    if '--verify' in argv:
        return verify(Path(argv[argv.index('--verify') + 1]) / index['name'], index)
    root = evidence_root(argv)
    if root is None or '--out' not in argv:
        print('usage: build.py --write-index --evidence-root DIR | --check-index --evidence-root '
              'DIR | --out DIR --evidence-root DIR | --verify DIR', file=sys.stderr)
        return 2
    try:
        tensors = build_manifest.build(root)['tensors']
    except build_manifest.BuildError as exc:
        return fail(str(exc))
    return build(Path(argv[argv.index('--out') + 1]) / index['name'], root, index, index_text,
                 tensors)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
