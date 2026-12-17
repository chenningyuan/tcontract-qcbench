"""The anchor index: the real operands of the rows whose A+B+C fit in 64 MiB.

The anchor bundle is external statistical and validation evidence, not an
input of the suite.  Every row of the suite, anchor-backed or not, runs on the
seed generator; the bundle exists so that the seeded operands can be compared
statistically with the recorded ones (`seed_generator/verify_generator.py`,
`real_vs_seeded_anchors_with_split_half_null`) and so that the recorded bytes
stay reproducible next to their recordings.

This module derives the index from the registry and the recordings, and
nothing else: `build.py --write-index` writes it to `corpus/anchor_bundle/
index.json`, `build.py --check-index` rebuilds it and compares, and `build.py
--out DIR` materializes the files outside git from the index and the recordings,
checking each file against the scope table the builder recomputes from the same
recordings.  The runtime manifest carries no
anchor section: a row is an anchor here by the rule below, which is evidence
about the recording, not a property the generator or a run reads.
"""

import hashlib

import numpy as np

SCHEMA = 'zqcbench-anchor-bundle-index/1'
NAME = 'zqcbench-seed-v1'
RULE = 'footprint A+B+C <= 64 MiB at the reference extents'
LAYOUT = 'C (row-major, label order), little-endian; .c128 complex128, .f64 float64'
ANCHOR_MAX_BYTES = 64 * 2 ** 20            # plan 1.4: an anchor row's A+B+C fit in 64 MiB
ROLES = 'ABC'
# Where the 37-file set was first indexed: the pre-cleanup manifest (schema 1)
# carried this section itself.  Recorded for byte identity of the set only; the
# index is not an index of the runtime manifest.
HISTORICAL_SOURCE = dict(manifest='zqcbench_seed_manifest.json',
                         schema='zqcbench-seed-manifest/1',
                         corpus_commit='576d0783fa351fb7ea7a4fc6e3b8ac665b23d1fd',
                         manifest_sha256='40004c98a54ab9915883dac759c8104b0fb7b160f7837b014f3e82907c9820ae')


def resolve(template, tag):
    """The tensor a row operand names at a call site; None is the site-less family holder."""
    if '{site}' not in template:
        return template
    return template.replace('@{site}', '') if tag is None else template.format(site=tag)


def anchor_bytes(ev, rec_id, rec_role, role, view):
    """The bytes of one anchor file: the operand's tensor, in the bundle's canonical layout.

    They are never a view of it: an engine reads a `conj` operand through the
    row's view, so the two files of an alias row are one array.  A recording's
    operand file holds the operand as the binary consumed it, view applied, and
    is conjugated back; a recorded output, which stands for an operand of a
    binary that was not recorded, is the tensor already and is taken as it is.
    """
    entry = ev.operand(rec_id, rec_role)
    arr = entry['array']
    if view == 'conj' and rec_role == role:
        arr = np.conj(arr)
    return np.ascontiguousarray(arr.reshape(entry['shape']))


def anchor_file(ev, row_name, tag, role, tid, rec_id, rec_role, view):
    """One real operand of an anchor row in the index; its bytes are anchor_bytes."""
    arr = anchor_bytes(ev, rec_id, rec_role, role, view)
    return dict(row=row_name, site=tag, role=role, tensor=tid, recording=rec_id,
                recorded_role=rec_role, view=view,
                file='%s__%s__%s.%s' % (row_name.replace('/', '__'), tag or 'call', role,
                                        'c128' if arr.dtype == np.complex128 else 'f64'),
                shape=list(arr.shape), dtype=arr.dtype.name, bytes=int(arr.nbytes),
                layout=LAYOUT.split(';')[0], sha256=hashlib.sha256(arr.tobytes()).hexdigest(),
                derived=None if rec_role == role else 'recorded as the output of %s' % rec_id)


def row_anchor(ev, row_name, registry_row, footprint_bytes, operands, tag):
    """(the row's anchor record, its files): eligible by the footprint rule, available
    when every operand has a recording at the reference extents."""
    if footprint_bytes > ANCHOR_MAX_BYTES:
        return dict(eligible=False, available=False, reason='A+B+C exceed 64 MiB'), []
    files = []
    for site in registry_row['sites']:
        if site.get('recording'):
            for role in ROLES:          # a scalar output (operand None) is recorded too
                spec = registry_row['operands'].get(role)
                if spec is not None or role == 'C':
                    files.append(anchor_file(
                        ev, row_name, site['tag'], role,
                        resolve(spec[0], site['tag']) if spec else None, site['recording'],
                        role, spec[1] if spec else None))
    for role, (rec_id, rec_role) in registry_row.get('real', {}).items():
        spec = registry_row['operands'][role]
        files.append(anchor_file(ev, row_name, '', role, resolve(spec[0], tag), rec_id, rec_role,
                                 spec[1]))
    roles = [role for role in ROLES if operands.get(role) is not None]
    missing = [role for role in roles if not any(f['role'] == role for f in files)]
    return (dict(eligible=True, available=not missing,
                 reason=None if not missing
                 else 'operand %s has no recording at the reference extents' % ' and '.join(missing)),
            files)


def index_dict(files, anchors):
    """The index: its files, and the eligible rows without every operand real."""
    return dict(schema=SCHEMA, name=NAME, rule=RULE, layout=LAYOUT, outside_git=True,
                historical_source=HISTORICAL_SOURCE, files=files,
                total_bytes=sum(f['bytes'] for f in files),
                rows_without_real_operands=sorted(
                    name for name, anchor in anchors.items()
                    if anchor['eligible'] and not anchor['available']))
