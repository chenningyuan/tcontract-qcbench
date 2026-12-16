#!/usr/bin/env python3
"""Build the ZQCBench seed manifest from the recordings and registry.py.

usage: python3 corpus/seed_generator/build_manifest.py --evidence-root DIR [--check]

    --evidence-root  the seed-probe directory holding the recordings (or set
                     ZQCBENCH_SEED_EVIDENCE); it is only read
    --check          rebuild in memory and compare with the committed manifest

The manifest (zqcbench_seed_manifest.json) is the contract between the
recordings and the seed generator: for every selected c64 row it names each
operand's tensor, its scope table and where the table comes from, and for
every recorded call site it records which recording holds the real operands.
Nothing large is written: the recordings stay where they are, the manifest
holds their hashes.

The build checks the registry against the evidence and stops on the first
claim that fails:

  * the sources of one measured tensor are equal array for array (recordings
    of one tensor in several binaries), up to the stated conjugation;
  * a recorded shape is the tensor's reference shape;
  * every operand of a recorded row equals its tensor, or the stated view of
    it: this is what proves the alias rows (exchange.matrix contracts one
    array with its conjugate; ao.eri_direct and t2.ring_t1t1_outer contract
    an array with itself);
  * a DIRAC row's recorded operand has the content hash of its tensor;
  * a recorded site tag that names k-point indices (`k0`, `k0-1`) names those
    its recording kept (`kptij`), so the call's external momentum is read off
    the recordings, never assumed;
  * a declared scope is based on measured tensors;
  * the selection's 70 c64 rows and the registry name the same rows, and 13
    of them are anchors;
  * the 12 periodic CCSD and (T) rows the registry realize are those that
    call_realizations.json says were checked call by call against the routes
    and passed, the 2 it only states are those the record lists (their call
    sites checked the same way), both count the calls the selection counts,
    every operand a realization or a stated call site builds has the bytes
    the selection gives it at the reference extents, and the record's
    kconserv of the reference mesh is a table of a - b + c.

Provenance is per tensor.  `measured_reference` means an exact-reference
recording holds that very array.  A row is `measured_reference` when its
binary was recorded at the reference extents and every operand tensor is.

A row's `recording.status` is one of three.  `exact_reference`: the row was
recorded at the reference extents.  `other_extents_only`: it was not, and
every operand tensor's scope is declared from recordings of the same binary
at other extents (`complex_jk_response`, and the `pbc_rccsd` and
`pbc_rccsd_t` rows from the pre-Rule-2A `kccsd@diamond221` recording).
`none`: it was not, and no such recording is behind the scopes, which come
from related measured tensors, recorded side files or tensors measured in
other rows.  The last two both carry declared scopes.  The seed probe's
inventory.py counts one row as recorded at other extents, not 15, because it
matches a row by corpus and equation string, and Rule 2A changed the
equations of the 14 periodic CCSD(T) rows.

One row is one equation and one executable binary call.  When a recording
holds several parallel call sites of the same equation, the canonical call is
the lexicographically smallest recorded tag; every other site is carried as
`rows[].retired_sites` provenance with its recording and the reason, and is
never an active `recording.sites` entry, tensor, anchor file or generation
work.  `rows[].canonical_call` records the choice and what the call's outer
momentum is, read off the recordings (`registry.external_momentum`):
`not_applicable` where there is none to record (a molecular row, a site-less
row, a periodic binary called once over the whole array),
`recorded_site_tag` where the tag carries the k-point indices,
`recorded_kptij` where the recording's `kptij` carries them and the tag is
only a call number, `unknown_fixed_representative` where a call made several
times has none recorded (`response.static`, the GW `screened.left`; no value
is claimed), `realization_metadata` for a Rule 2A row.  `rows[].calls` and
`rows[].unrecorded_sites` remain the
application's outer-loop provenance: they count how often the route makes the
call and are never enumerated by generation, verify or run.

The 14 periodic CCSD and (T) rows are those rows: no recording at the
reference extents, and none at other extents of their Rule 2A equations.  For
12 of them (tier 1) `rows[].realization` says how one call is made from its
parent tensors -- which block of which tensor, at what k-points gathered
through `momentum.kconserv`, the reference mesh's table -- and for the other 2
(tier 2) why they are only stated.  The build takes both from the registry and
trusts them only as far as call_realizations.json does: that file is written
by verify_call_realizations.py after it ran the fork's routes on small systems
and found every captured call's operands equal to what the realization builds.
The build refuses a record that did not pass, does not match the registry, or
counts calls differently from the selection, and it checks here, at the
reference extents, that every operand a realization builds has the bytes the
selection gives it.
"""

import collections
import copy
import csv
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'selection'))
import build_selection          # noqa: E402  (the single source of the selected rows)
import registry                 # noqa: E402
import rng                      # noqa: E402
from scope import QLEV, scope_table   # noqa: E402

OUT = HERE / 'zqcbench_seed_manifest.json'
SCHEMA = 'zqcbench-seed-manifest/1'
ANCHOR_MAX_BYTES = 64 * 2 ** 20            # plan 1.4: an anchor row's A+B+C fit in 64 MiB
ROLES = 'ABC'
LAYOUT = 'C (row-major, label order), little-endian'


class BuildError(Exception):
    """A registry claim the recordings contradict, or evidence that is missing."""


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def same_values(left, right, conj_right=False, slab=1 << 18):
    """Whether two arrays hold the same values (optionally conjugated on the right)."""
    if left.shape != right.shape:
        return False
    if left.ndim == 1 and left.shape[0] <= slab:
        return bool(np.array_equal(left, np.conj(right) if conj_right else right))
    for start in range(0, left.shape[0], slab):
        a = left[start:start + slab]
        b = right[start:start + slab]
        if not np.array_equal(a, np.conj(b) if conj_right else b):
            return False
    return True


def resolve(template, tag):
    """The tensor a row operand names at a call site; None is the site-less family holder."""
    if '{site}' not in template:
        return template
    return template.replace('@{site}', '') if tag is None else template.format(site=tag)


class Recordings:
    """Read-only access to the PySCF recordings and the DIRAC scope tables."""

    def __init__(self, root):
        self.root = Path(root)
        for name, rel in registry.EVIDENCE.items():
            if not (self.root / rel).is_file():
                raise BuildError('evidence file %s (%s) is not under %s; point --evidence-root at '
                                 'the seed-probe directory that holds the recordings' % (
                                     name, rel, self.root))
        self.evidence = {name: dict(path=rel, sha256=sha256_file(self.root / rel))
                         for name, rel in registry.EVIDENCE.items()}
        self.index = {}
        with open(self.root / registry.EVIDENCE['rows']) as handle:
            for line in handle:
                rec = json.loads(line)
                self.index[rec['id']] = rec
        with open(self.root / registry.EVIDENCE['dirac_manifest']) as handle:
            self.dirac_manifest = json.load(handle)
        with open(self.root / registry.EVIDENCE['dirac_scope']) as handle:
            self.dirac_scope = json.load(handle)
        with open(self.root / registry.EVIDENCE['chol_layout']) as handle:
            self.chol_layout = json.load(handle)
        self._operands = {}
        self._tables = {}
        self.systems = {}

    def recording(self, rec_id):
        if rec_id not in self.index:
            raise BuildError('recording %s is not in the seed-probe index; the recording must be '
                             'present before its tensors can be measured' % rec_id)
        return self.index[rec_id]

    def system_of(self, rec_id):
        rec_system = self.recording(rec_id)['system']
        if rec_system not in registry.RECORDING_SYSTEM:
            raise BuildError('recording %s runs on %s, a system the registry does not map to a '
                             'reference system; add it to registry.RECORDING_SYSTEM' % (
                                 rec_id, rec_system))
        return registry.RECORDING_SYSTEM[rec_system]

    def operand(self, rec_id, role):
        """(array as recorded, file sha256, dtype, shape) of one recorded operand."""
        key = (rec_id, role)
        if key in self._operands:
            return self._operands[key]
        rec = self.recording(rec_id)
        which = ROLES.index(role)
        rel = 'data/' + rec['files'][which]        # rows.jsonl paths are relative to data/
        path = self.root / rel
        if not path.is_file():
            raise BuildError('operand file %s of recording %s is missing under %s' % (
                rel, rec_id, self.root))
        shape = tuple(rec['shapes'][which])
        count = int(np.prod(shape)) if shape else 1
        size = path.stat().st_size
        if size == 16 * count:
            dtype = np.dtype('complex128')
        elif size == 8 * count:
            dtype = np.dtype('float64')        # an exactly-real operand, stored by the recorder
        else:
            raise BuildError('%s holds %d bytes, neither c64 nor f64 for shape %s' % (
                rel, size, shape))
        arr = np.memmap(path, dtype=dtype, mode='r', shape=shape or (1,), order='F')
        entry = dict(array=arr, sha256=sha256_file(path), dtype=dtype.name, shape=list(shape),
                     file=rel)
        self._operands[key] = entry
        if rec['system'] not in self.systems:
            self.systems[rec['system']] = self._system_info(rec['system'])
        return entry

    def _system_info(self, system):
        info_path = self.root / 'data' / system / 'info.json'
        if not info_path.is_file():
            raise BuildError('info.json of recording system %s is missing; it names the code '
                             'version and the system' % system)
        with open(info_path) as handle:
            info = json.load(handle)
        return dict(info=info, info_sha256=sha256_file(info_path))

    def table_of(self, entry):
        """The scope table of one recorded file, cached by content."""
        token = (entry['sha256'], entry['dtype'])
        if token not in self._tables:
            self._tables[token] = scope_table(entry['array'])
        return copy.deepcopy(self._tables[token])

    def pooled(self, system, case, role):
        """Every recorded call site of one binary operand at other extents."""
        recs = sorted((rec for rec in self.index.values()
                       if rec['system'] == system and rec['case'].split('@')[0] == case),
                      key=lambda rec: rec['id'])
        if not recs:
            raise BuildError('no recording of case %s on %s; the other-extents basis of a declared '
                             'scope must exist' % (case, system))
        return dict(recordings=[rec['id'] for rec in recs],
                    entries=[self.operand(rec['id'], role) for rec in recs])

    def dirac(self, stem):
        name = stem + '.c8'
        if name not in self.dirac_scope['tensors']:
            raise BuildError('%s is not in the DIRAC scope table; the reference recording must '
                             'cover every DIRAC tensor of the registry' % name)
        return self.dirac_scope['tensors'][name]

    def dirac_table(self, stem):
        entry = self.dirac(stem)
        if entry['nonfinite']:
            raise BuildError('%s holds %d non-finite values; a measured scope must be finite'
                             % (stem, entry['nonfinite']))
        qabs = None if entry['zero_frac'] == 1.0 else [float(x) for x in entry['qabs']]
        return dict(elements=int(entry['elements']), zero_frac=float(entry['zero_frac']),
                    denormal_frac=float(entry['denormal_frac']), nonfinite=int(entry['nonfinite']),
                    max_abs=float(entry['max_abs']),
                    rms=None if entry['rms'] is None else float(entry['rms']),
                    im_frac=float(entry['im_frac']), exactly_real=entry['im_frac'] == 0.0,
                    abs_quantiles=qabs,
                    abs_quantiles_log2=None if qabs is None else [float(x) for x in np.log2(qabs)])

    def dirac_shape(self, stem):
        """The recorded shape of a DIRAC file: the manifest's, or a side file's from its count."""
        recorded = self.dirac(stem)['shape']
        if recorded is not None:
            return [int(x) for x in recorded]
        dims = self.dirac_manifest['dimensions']
        nso = build_selection.REFERENCE['x2camf']['nso']
        side = {'input_chol_ao': [dims['naux'], dims['ao'], dims['ao']],
                'input_coefficients': [nso, dims['ao']],
                'input_oooo': [dims['o']] * 4}
        base = stem.split('__')[0]
        if base not in side:
            raise BuildError('%s is a side file without a shape; give it one in build_manifest.'
                             'Recordings.dirac_shape' % stem)
        shape = side[base]
        count = int(np.prod(shape))
        if count != self.dirac(stem)['elements']:
            raise BuildError('%s has %d elements, not the %d of shape %s' % (
                stem, self.dirac(stem)['elements'], count, shape))
        return shape


def scalar_block(ev):
    """The block facts the scalar-AO Cholesky scope is derived from (choltail evidence)."""
    layout, blocks = ev.chol_layout['layout'], ev.chol_layout['file_lower_blocks']
    if layout.get('diagonal_blocks_equal') is not True or any(
            x != 0.0 for x in layout['off_diagonal_blocks_largest']):
        raise BuildError('choltail evidence does not show two equal diagonal blocks and zero '
                         'off-diagonal blocks: the scalar-block scope of the AO Cholesky vectors '
                         'cannot be derived')
    block_elements, zeros = blocks['elements'] // 4, blocks['zeros']
    if 4 * block_elements != blocks['elements'] or (zeros - 2 * block_elements) % 2:
        raise BuildError('choltail element counts are not a 2x2 block structure of equal blocks')
    return dict(packed_elements=blocks['elements'], block_elements=block_elements,
                block_zeros=(zeros - 2 * block_elements) // 2)


def extents_of(domains, system):
    if domains is None:
        return None
    by_label, _ = build_selection.extents_of(
        {'index_domains': domains, 'pair_extents': '', 'case_id': 'tensor'},
        build_selection.REFERENCE[system])
    return [int(by_label[label]) for label in by_label]


def tensor_table(tid, spec, tensors, ev, block):
    """(scope table, provenance, recorded shape, storage dtype) of one tensor."""
    system = tid.split(':', 1)[0]
    if system not in build_selection.REFERENCE:
        raise BuildError('%s names system %s, which has no reference extents' % (tid, system))
    extents = extents_of(spec['domains'], system)
    if spec['labels'] is not None and extents is not None and len(spec['labels']) != len(extents):
        raise BuildError('%s: %d axis names for %d extents'
                         % (tid, len(spec['labels']), len(extents)))
    if spec['kind'] == 'measured':
        canonical, recorded, sources, storage = None, None, [], None
        for src in spec['sources']:
            if src['kind'] == 'recording':
                rec_system = ev.system_of(src['recording'])
                if rec_system != system:
                    raise BuildError('%s: recording %s runs on %s, not on %s' % (
                        tid, src['recording'], rec_system, system))
                entry = ev.operand(src['recording'], src['role'])
                if src['view'] not in (None, 'conj'):
                    raise BuildError('%s: view %r is not checked by the builder; implement the '
                                     'check before claiming it' % (tid, src['view']))
                if canonical is None:
                    canonical, recorded, storage = entry, entry['shape'], entry['dtype']
                    table = ev.table_of(entry)
                elif not same_values(canonical['array'], entry['array'],
                                     conj_right=(src['view'] == 'conj')):
                    first = spec['sources'][0]
                    raise BuildError('%s: recording %s operand %s is not the same array as %s '
                                     'operand %s (view %r); split the tensor or fix the view' % (
                                         tid, src['recording'], src['role'], first['recording'],
                                         first['role'], src['view']))
                sources.append(dict(recording=src['recording'], role=src['role'], view=src['view'],
                                    sha256=entry['sha256'], dtype=entry['dtype']))
            else:
                entry = ev.dirac(src['stem'])
                if canonical is None:
                    canonical = entry
                    recorded, storage = ev.dirac_shape(src['stem']), 'complex128'
                    table = ev.dirac_table(src['stem'])
                elif entry['sha256'] != canonical['sha256']:
                    raise BuildError('%s: DIRAC file %s has content hash %s, not the %s of %s; '
                                     'the sources of one tensor must be one array' % (
                                         tid, src['stem'], entry['sha256'], canonical['sha256'],
                                         spec['sources'][0]['stem']))
                sources.append(dict(stem=src['stem'], sha256=entry['sha256'], dtype='complex128'))
            if extents is not None and recorded != extents:
                raise BuildError('%s: recorded shape %s is not the reference extents %s' % (
                    tid, recorded, extents))
        provenance = dict(kind='measured_reference', source_extents=list(recorded),
                          recordings=sources, side_file=bool(spec.get('side_file')),
                          recording_id=None if spec['sources'][0]['kind'] == 'recording'
                          else registry.DIRAC_RECORDING)
        return table, provenance, list(recorded), storage
    if spec['kind'] == 'other_extents':
        groups = [ev.pooled(src['system'], src['case'], src['role']) for src in spec['pooled']]
        entries = [entry for group in groups for entry in group['entries']]
        table = scope_table([entry['array'] for entry in entries])
        content = hashlib.sha256(''.join(sorted(entry['sha256'] for entry in entries)).encode())
        provenance = dict(kind='declared', basis_kind='other_extents_recording',
                          source_extents=[list(shape) for shape in sorted(
                              {tuple(entry['shape']) for entry in entries})],
                          source_recordings=[dict(system=src['system'], case=src['case'],
                                                  role=src['role'], count=len(group['recordings']))
                                             for src, group in zip(spec['pooled'], groups)],
                          source_content_sha256=content.hexdigest(),
                          relation='the same binary operand recorded at other extents, pooled over '
                                   'every recorded call site',
                          limitation='recorded on %s, not on the reference system; the table at '
                                     'the reference extents is not measured' % '; '.join(sorted(
                                         registry.OTHER_EXTENTS[src['system']]['system']
                                         for src in spec['pooled'])),
                          confidence='medium')
        return table, provenance, None, None
    basis_id = spec['basis'][0]
    basis = tensors[basis_id]
    pooled_basis = basis['provenance']['kind'] == 'declared' and \
        basis['provenance']['basis_kind'] == 'other_extents_recording'
    if basis['provenance']['kind'] != 'measured_reference' and not pooled_basis:
        raise BuildError('%s is declared from %s, which is itself declared from related tensors; '
                         'a declared scope needs a measured or an other-extents basis' % (
                             tid, basis_id))
    table = copy.deepcopy(basis['scope'])
    if spec['adjust'].get('scalar_block'):
        if table['elements'] != block['packed_elements']:
            raise BuildError('%s: the packed Cholesky side file has %d elements, the layout '
                             'evidence %d' % (tid, table['elements'], block['packed_elements']))
        table['elements'] = block['block_elements']
        table['zero_frac'] = block['block_zeros'] / block['block_elements']
        if table['rms']:
            table['rms'] = math.sqrt(2.0) * table['rms']
    if spec['structure']:
        carrier = tensors[spec['structure']]
        if carrier['provenance']['kind'] != 'measured_reference':
            raise BuildError('%s takes its structure from %s, which is not measured' % (
                tid, spec['structure']))
        table['exactly_real'] = carrier['scope']['exactly_real']
        table['im_frac'] = carrier['scope']['im_frac']
    basis_kind = ('other_extents_recording' if pooled_basis else
                  'recorded_side_file' if basis['provenance'].get('side_file') else
                  'related_tensor')
    provenance = dict(kind='declared', basis_kind=basis_kind,
                      basis=list(spec['basis']), structure_from=spec['structure'],
                      source_extents=basis['provenance']['source_extents'],
                      relation=spec['relation'], limitation=spec['limitation'],
                      confidence=spec['confidence'])
    return table, provenance, None, None


def check_site(row_name, registry_row, site, tensors, ev):
    """A recorded row's operands are its tensors (PySCF: by value, DIRAC: by content hash)."""
    for role in ROLES:
        spec = registry_row['operands'].get(role)
        if spec is None:
            continue
        tid = resolve(spec[0], site['tag'])
        tensor = tensors.get(tid)
        if tensor is None or tensor['provenance']['kind'] != 'measured_reference':
            raise BuildError('%s: the recorded site %s uses %s, whose scope is not measured'
                             % (row_name, site['tag'], tid))
        if spec[1] not in (None, 'conj'):
            raise BuildError('%s: operand view %r is not checked by the builder' % (
                row_name, spec[1]))
        first = tensor['provenance']['recordings'][0]
        if site.get('recording'):
            entry, head = ev.operand(site['recording'], role), ev.operand(
                first['recording'], first['role'])
            if not same_values(head['array'], entry['array'], conj_right=(spec[1] == 'conj')):
                raise BuildError('%s: recorded operand %s of %s is not %s of tensor %s (view %r)'
                                 % (row_name, role, site['recording'],
                                    'the stated view' if spec[1] else 'the array', tid, spec[1]))
        else:
            stem = '%s__%06d__%s' % (site['dirac'][0], site['dirac'][1], role)
            if ev.dirac(stem)['sha256'] != first['sha256']:
                raise BuildError('%s: recorded operand %s does not have the content hash of '
                                 'tensor %s' % (row_name, stem, tid))


def anchor_bytes(rec_id, rec_role, role, view, ev):
    """The bytes of one anchor file: the operand's tensor, in the bundle's canonical layout.

    They are never a view of it: an engine reads a `conj` operand through the
    row's view (rows[].operands), so the two files of an alias row are one
    array.  A recording's operand file holds the operand as the binary consumed
    it, view applied, and is conjugated back; a recorded output, which stands
    for an operand of a binary that was not recorded, is the tensor already
    and is taken as it is.
    """
    entry = ev.operand(rec_id, rec_role)
    arr = entry['array']
    if view == 'conj' and rec_role == role:
        arr = np.conj(arr)
    return np.ascontiguousarray(arr.reshape(entry['shape']))


def anchor_file(row_name, tag, role, tid, rec_id, rec_role, view, ev):
    """One real operand of an anchor row in the bundle's index; its bytes are
    anchor_bytes(rec_id, rec_role, role, view, ev)."""
    arr = anchor_bytes(rec_id, rec_role, role, view, ev)
    return dict(row=row_name, site=tag, role=role, tensor=tid, recording=rec_id,
                recorded_role=rec_role, view=view,
                file='%s__%s__%s.%s' % (row_name.replace('/', '__'), tag or 'call', role,
                                        'c128' if arr.dtype == np.complex128 else 'f64'),
                shape=list(arr.shape), dtype=arr.dtype.name, bytes=int(arr.nbytes),
                layout=LAYOUT, sha256=hashlib.sha256(arr.tobytes()).hexdigest(),
                derived=None if rec_role == role else 'recorded as the output of %s' % rec_id)


REALIZATIONS = HERE / 'call_realizations.json'
REALIZATION_SCHEMA = 'zqcbench-call-realizations/1'
CORPUS_INDEX = HERE.parent / 'corpus_index.csv'
MOMENTUM_DOMAIN = 'nk'
CALL_KIND = {'pbc_rccsd_corpus': 'ccsd', 'pbc_rccsd_t_corpus': 'triples'}


def case_rows(corpus):
    """case -> the row of a corpus's cases.csv."""
    with open(CORPUS_INDEX, newline='', encoding='utf-8') as handle:
        where = next(rec['dir'] for rec in csv.DictReader(handle) if rec['corpus'] == corpus)
    with open(HERE.parent / where / 'cases.csv', newline='', encoding='utf-8') as handle:
        return {row['case_id']: row for row in csv.DictReader(handle)}


def realization_record():
    """call_realizations.json: what running the routes said about the realizations."""
    if not REALIZATIONS.is_file():
        raise BuildError('%s is missing: run verify_call_realizations.py against the PySCF fork '
                         'before building the manifest' % REALIZATIONS.name)
    record = json.loads(REALIZATIONS.read_text(encoding='utf-8'))
    if record.get('schema') != REALIZATION_SCHEMA or record.get('passed') is not True:
        raise BuildError('%s is schema %r and says passed = %r; the manifest is built only from a '
                         'record of schema %s that passed'
                         % (REALIZATIONS.name, record.get('schema'), record.get('passed'),
                            REALIZATION_SCHEMA))
    return record


def expression(expr, labels, metadata, where):
    """An index expression with its names resolved: the Gamma point is 0, an
    operand label is its position in the operand, the call's metadata ['meta', name]."""
    if isinstance(expr, list):
        if len(expr) != 4 or expr[0] != 'K':
            raise BuildError('%s: %r is not ["K", a, b, c]' % (where, expr))
        return ['K'] + [expression(part, labels, metadata, where) for part in expr[1:]]
    if expr == '0':
        return 0
    if expr in metadata:
        return ['meta', expr]
    if expr in labels:
        return labels.index(expr)
    raise BuildError('%s: %r is neither the Gamma point, the call\'s metadata %s, nor a label of %s'
                     % (where, expr, metadata, labels))


def positions(expr, found):
    """The operand positions an expression resolves to."""
    if isinstance(expr, list):
        for part in expr[1:]:
            positions(part, found)
    elif isinstance(expr, int):
        found.add(expr)


def operand_of(row_name, role, read, labels, metadata, registry_row, tensors, by_label, wanted_bytes):
    """One operand a call takes from its parent, checked against its tensor and
    the selection's bytes: (what the manifest says of it, what axes it maps)."""
    tensor = tensors.get(read['tensor'])
    if tensor is None:
        raise BuildError('%s: the realization of operand %s reads the undefined tensor %s'
                         % (row_name, role, read['tensor']))
    declared = registry_row['operands'][role]
    if declared[0] != read['tensor'] or declared[1] is not None:
        raise BuildError('%s: operand %s is declared as %r but realized from %r; the row\'s '
                         'operand names the realized tensor and carries no view of its own'
                         % (row_name, role, declared, read['tensor']))
    if set(metadata) & set(labels):
        raise BuildError('%s: a metadata name of the call is also a label of operand %s'
                         % (row_name, role))
    domains = tensor['index_domains'].split(',')
    block = [label for label, domain in zip(tensor['labels'], domains)
             if not domain.endswith(':' + MOMENTUM_DOMAIN)]
    if len(tensor['labels']) - len(block) != len(read['momenta']):
        raise BuildError('%s: %s has %d momentum axes, the realization of operand %s indexes %d'
                         % (row_name, read['tensor'], len(tensor['labels']) - len(block), role,
                            len(read['momenta'])))
    # What each axis of the parent is for this call: an index expression for a
    # momentum axis, the operand's position for a block axis.
    sources = [expression(e, labels, metadata, row_name) for e in read['momenta']]
    taken = set()
    for e in sources:
        positions(e, taken)
    left = [label for pos, label in enumerate(labels) if pos not in taken]
    if sorted(read['axes']) != sorted(left) or len(set(read['axes'])) != len(read['axes']):
        raise BuildError('%s: the realization of operand %s names the block axes of %s as %r; '
                         'they are the operand labels %s' % (row_name, role, read['tensor'],
                                                             read['axes'], left))
    sources += [labels.index(label) for label in read['axes']]
    extents = [int(by_label[label]) for label in labels]
    out = dict(tensor=read['tensor'], labels=labels, extents=extents,
               elements=int(np.prod(extents)), conj=bool(read['conj']),
               momenta=read['momenta'], axes=read['axes'])
    out['bytes'] = 16 * out['elements']
    if out['bytes'] != wanted_bytes:
        raise BuildError('%s: operand %s is %s = %d elements by the realization, %d bytes in '
                         'the selection' % (row_name, role, labels, out['elements'], wanted_bytes))
    return out, (read['tensor'], bool(read['conj']), sources, extents)


def realization_of(row_name, registry_row, rec, cases, tensors):
    """rows[].realization: what one call of the row takes from its tensors, or
    the call sites it only states; checked against the tensors and the selection."""
    case = cases[rec['case_id']]
    if case['equation'] != rec['equation'] or case['index_domains'] != rec['index_domains']:
        raise BuildError('%s: cases.csv and the selection do not give the row the same equation and '
                         'index domains' % row_name)
    by_label, _ = build_selection.extents_of(
        {'index_domains': rec['index_domains'], 'pair_extents': '', 'case_id': rec['case_id']},
        build_selection.REFERENCE[build_selection.SYSTEM.get(rec['corpus'], 'real')])
    bytes_of = {role: int(rec[role.lower()]) for role in 'AB'}
    stated = registry_row.get('plan_only')
    if stated is not None:
        out = dict(status='plan_only', metadata=list(stated['metadata']), reason=stated['reason'],
                   sites=[])
        for site in stated['sites']:
            equation = site['equation'] or rec['equation']
            entry = dict(equation=equation, metadata=list(site['metadata']))
            for role, labels in zip('AB', equation.split('->')[0].split(',')):
                entry[role], _ = operand_of(row_name, role, site[role], labels, site['metadata'],
                                            registry_row, tensors, by_label, bytes_of[role])
            out['sites'].append(entry)
        return out
    spec = registry_row['realization']
    metadata = spec['metadata']
    if len(set(metadata)) != len(metadata):
        raise BuildError('%s: the metadata names %s are not distinct' % (row_name, metadata))
    out = dict(status='realized', metadata=list(metadata), loop=spec['loop'],
               coefficient=case['coefficient'])
    maps = {}
    for role in ('A', 'B'):
        out[role], maps[role] = operand_of(row_name, role, spec[role], case[role + '_indices'],
                                           metadata, registry_row, tensors, by_label, bytes_of[role])
    out['alias'] = maps['A'] == maps['B']
    if 'kc' in spec:
        out['kc'] = spec['kc']
    return out


def check_record(record, selected):
    """The record realizes the rows the registry realizes, states the rows it
    only states, counts the calls the selection counts, and holds every realized
    row in the fixture the harness realizes again."""
    realized = sorted('%s/%s' % key for key, row in registry.ROWS.items()
                      if row.get('realization') is not None)
    stated = sorted('%s/%s' % key for key, row in registry.ROWS.items()
                    if row.get('plan_only') is not None)
    if record.get('realized') != realized or [e['row'] for e in record.get('plan_only', [])] != stated:
        raise BuildError('call_realizations.json realizes %s and states %s; the registry realizes %s '
                         'and states %s' % (record.get('realized'),
                                            [e['row'] for e in record.get('plan_only', [])],
                                            realized, stated))
    for entry in record['plan_only']:
        corpus, case = entry['row'].split('/', 1)
        spec = registry.ROWS[(corpus, case)]['plan_only']
        if {k: v for k, v in entry.items() if k != 'row'} != spec:
            raise BuildError('call_realizations.json states %s as %s; the registry says %s'
                             % (entry['row'], entry, spec))
    for name in realized:
        corpus, case = name.split('/', 1)
        counted = record['calls'][CALL_KIND[corpus]].get(case)
        if counted != int(selected[(corpus, case)]['calls']):
            raise BuildError('call_realizations.json counts %s calls of %s, the selection %s'
                             % (counted, name, selected[(corpus, case)]['calls']))
    in_fixture = {call['row'] for group in record['fixture'] for call in group['calls']}
    missing = [name for name in realized if name not in in_fixture]
    if missing:
        raise BuildError('call_realizations.json holds no call of %s in its fixture' % missing)
    for group in record['fixture']:
        for tid, tensor in group['tensors'].items():
            if tid not in registry.TENSORS or registry.TENSORS[tid]['labels'] != tensor['labels'] \
                    or registry.TENSORS[tid].get('per_site'):
                raise BuildError('call_realizations.json holds %s as %s, which is not a tensor of '
                                 'the registry with those labels' % (tid, tensor['labels']))


def momentum_of(record):
    """The reference mesh's kconserv as the manifest carries it, checked as a table of a - b + c."""
    mesh = record['reference_mesh']
    nk = int(mesh['nk'])
    if mesh['mesh'] != [3, 3, 3] or nk != build_selection.REFERENCE['periodic']['nk']:
        raise BuildError('the reference mesh of call_realizations.json is %s with %d k-points; the '
                         'selection declares nk = %d on the 3x3x3 mesh'
                         % (mesh['mesh'], nk, build_selection.REFERENCE['periodic']['nk']))
    table = np.asarray(mesh['kconserv'], dtype=np.int64)
    if table.size != nk ** 3 or table.min() < 0 or table.max() >= nk:
        raise BuildError('kconserv of the reference mesh: %d entries in [%d, %d], not %d in '
                         '[0, %d)' % (table.size, table.min(), table.max(), nk ** 3, nk))
    table = table.reshape(nk, nk, nk)
    k = np.arange(nk)
    if not np.array_equal(table[k[:, None], k[:, None], k[None, :]], np.broadcast_to(k, (nk, nk))) \
            or not np.array_equal(table[:, 0, 0], k) or mesh['gamma_index'] != 0:
        raise BuildError('kconserv of the reference mesh is not a - b + c: K(a, a, c) is not c, or '
                         'K(a, 0, 0) is not a')
    checked = record['checks'] + [record['streamed']]
    realized = [found for entry in checked for found in entry['rows'].values()]
    stated = [found for entry in checked for found in entry.get('stated_sites', [])]
    return dict(
        domain=MOMENTUM_DOMAIN, nk=nk, mesh=mesh['mesh'], gamma_index=0,
        lattice_angstrom=mesh['lattice'],
        table='kconserv[a, b, c] is the k-point of a - b + c on the reference mesh, by '
              'kpts_helper.get_kconserv; row-major over (a, b, c), nk**3 entries',
        kconserv=[int(x) for x in mesh['kconserv']],
        provenance=dict(
            file=REALIZATIONS.name, schema=record['schema'], sha256=sha256_file(REALIZATIONS),
            fork_commit=record['fork']['commit'], fork_branch=record['fork']['branch'],
            pyscf=record['pyscf'],
            checked=dict(systems=[entry['system'] for entry in checked],
                         calls_of_routes=sum(entry['calls_of_route'] for entry in checked),
                         realized_calls=sum(found['calls'] for found in realized),
                         stated_sites_checked=len(stated),
                         stated_calls=sum(found['calls'] for found in stated),
                         operands_apart=max(found['operands_apart'] for found in realized + stated),
                         hand_relative=max(found['hand_relative'] for found in realized + stated),
                         against_native=[entry['native'] for entry in checked
                                         if entry.get('native')])))


def build(root):
    ev = Recordings(root)
    block = scalar_block(ev)
    with open(build_selection.OUT, newline='', encoding='utf-8') as handle:
        selected = {(rec['corpus'], rec['case_id']): rec for rec in csv.DictReader(handle)
                    if rec['suite'] == 'c64' and rec['selected'] == 'yes'}
    if set(selected) != set(registry.ROWS):
        raise BuildError('the registry holds %d rows and the selection selects %d c64 rows; they '
                         'must name the same rows: %s' % (
                             len(registry.ROWS), len(selected),
                             sorted(set(selected) ^ set(registry.ROWS))))
    tensors = {}
    for tid, spec in registry.TENSORS.items():      # registry order: bases come before dependents
        table, provenance, recorded, storage = tensor_table(tid, spec, tensors, ev, block)
        system = tid.split(':', 1)[0]
        entry = dict(system=system, labels=spec['labels'], index_domains=spec['domains'],
                     reference_extents=extents_of(spec['domains'], system),
                     structure='exactly_real' if table['exactly_real'] else 'complex',
                     scope=table, provenance=provenance,
                     per_site=bool(spec.get('per_site')), note=spec['note'])
        if recorded is not None and recorded != entry['reference_extents']:
            entry['recorded_shape'] = recorded
        if storage is not None:
            entry['storage_dtype'] = storage
        tensors[tid] = entry
    record = realization_record()
    momentum = momentum_of(record)
    check_record(record, selected)
    cases = {}
    rows, files = [], []
    for key, registry_row in registry.ROWS.items():
        rec, row_name = selected[key], '%s/%s' % key
        if len(registry_row['sites']) > 1:
            raise BuildError('%s: %d active recording sites; one row is one call and the registry '
                             'must name the canonical site only'
                             % (row_name, len(registry_row['sites'])))
        tags = [site['tag'] for site in registry_row['sites']]
        calls = int(rec['calls'])
        if len(tags) > calls:
            raise BuildError('%s: %d recorded sites for %d calls' % (row_name, len(tags), calls))
        recorded = registry_row['sites'][0] if registry_row['sites'] else None
        kptij = None if recorded is None or not recorded.get('recording') else [
            int(k) for k in (ev.recording(recorded['recording']).get('kptij') or [])]
        if tags and tags[0].startswith('k') and \
                [int(x) for x in re.findall(r'\d+', tags[0])] != (kptij or []):
            raise BuildError('%s: the site tag %r does not name the k-point indices %s that '
                             'recording %s kept' % (row_name, tags[0], kptij,
                                                    recorded['recording']))
        try:
            call = registry.canonical_call(key[0], key[1], registry_row,
                                           build_selection.SYSTEM.get(key[0], 'real'),
                                           kptij, calls)
        except ValueError as exc:
            raise BuildError('%s: %s' % (row_name, exc))
        for site in registry_row['sites']:
            check_site(row_name, registry_row, site, tensors, ev)
        operands, kinds, bases = {}, set(), set()
        for role, spec in registry_row['operands'].items():
            if spec is None:
                operands[role] = None
                continue
            for tag in tags or [None]:
                tid = resolve(spec[0], tag)
                tensor = tensors.get(tid)
                if tensor is None:
                    raise BuildError('%s: operand %s names the undefined tensor %s' % (
                        row_name, role, tid))
                if tag is None and '{site}' in spec[0] and not tensor['per_site']:
                    raise BuildError('%s: operand %s must use a recorded site or a per-site family'
                                     % (row_name, role))
                if tags and tensor['provenance']['kind'] != 'measured_reference':
                    raise BuildError('%s: a recorded row must have measured operand tensors; '
                                     '%s is %s' % (row_name, tid, tensor['provenance']['kind']))
                kinds.add(tensor['provenance']['kind'])
                bases.add(tensor['provenance'].get('basis_kind'))
            operands[role] = dict(tensor=spec[0], view=spec[1])
        # Known only from recordings at other extents: declared scopes, but not unrecorded.
        status = ('exact_reference' if tags else
                  'other_extents_only' if bases == {'other_extents_recording'} else 'none')
        row = dict(corpus=key[0], case=key[1], equation=rec['equation'],
                   index_domains=rec['index_domains'], tier=int(rec['tier']),
                   entry_reason=rec['entry_reason'], calls=calls,
                   footprint_bytes=int(rec['footprint']), peak_bytes=int(rec['peak']),
                   operand_bytes={role: int(rec[role.lower()]) for role in ROLES},
                   gemm={name: int(rec[name]) for name in ('m', 'n', 'k', 'batch')},
                   operands=operands,
                   scope_provenance='measured_reference' if tags and kinds == {'measured_reference'}
                   else 'declared',
                   recording=dict(status=status,
                                  sites=[dict(tag=site['tag'],
                                              recording=site.get('recording'),
                                              dirac=site.get('dirac'))
                                         for site in registry_row['sites']]),
                   canonical_call=call,
                   **({'retired_sites': copy.deepcopy(registry_row['retired_sites'])}
                      if registry_row['retired_sites'] else {}),
                   away_from_reference_extents='unverified',
                   note=registry_row['note'] or None)
        retired_count = len(registry_row['retired_sites'])
        if calls > len(tags) + retired_count:
            unrecorded = registry_row['unrecorded'] or dict(tag_format='call{n}', scope_from=None)
            if unrecorded['scope_from'] is not None and unrecorded['scope_from'] not in tags:
                raise BuildError('%s: unrecorded sites take their scope from %s, which is not a '
                                 'recorded site' % (row_name, unrecorded['scope_from']))
            row['unrecorded_sites'] = dict(count=calls - len(tags) - retired_count,
                                           tag_format=unrecorded['tag_format'],
                                           scope_from=unrecorded['scope_from'],
                                           scope_provenance='declared')
        if registry_row.get('realization') is not None or registry_row.get('plan_only') is not None:
            if key[0] not in cases:
                cases[key[0]] = case_rows(key[0])
            row['realization'] = realization_of(row_name, registry_row, rec, cases[key[0]], tensors)
        if row['footprint_bytes'] <= ANCHOR_MAX_BYTES:
            here = []
            for site in registry_row['sites']:
                if site.get('recording'):
                    for role in ROLES:          # a scalar output (operand None) is recorded too
                        spec = registry_row['operands'].get(role)
                        if spec is not None or role == 'C':
                            here.append(anchor_file(
                                row_name, site['tag'], role,
                                resolve(spec[0], site['tag']) if spec else None, site['recording'],
                                role, spec[1] if spec else None, ev))
            for role, (rec_id, rec_role) in registry_row.get('real', {}).items():
                spec = registry_row['operands'][role]
                here.append(anchor_file(row_name, '', role, resolve(spec[0], None), rec_id,
                                        rec_role,
                                        spec[1], ev))
            roles = [role for role in ROLES if row['operands'][role] is not None]
            missing = [role for role in roles if not any(f['role'] == role for f in here)]
            row['anchor'] = dict(eligible=True, available=not missing,
                                 reason=None if not missing
                                 else 'operand %s has no recording at the reference extents'
                                 % ' and '.join(missing))
            files.extend(here)
        else:
            row['anchor'] = dict(eligible=False, available=False, reason='A+B+C exceed 64 MiB')
        rows.append(row)
    eligible = sum(row['anchor']['eligible'] for row in rows)
    if eligible != 13:
        raise BuildError('%d rows qualify as anchors, not 13' % eligible)
    active_recordings = ({rec['recording'] for tensor in tensors.values()
                          for rec in tensor['provenance'].get('recordings', [])
                          if 'recording' in rec}
                         | {entry['recording'] for entry in files}
                         | {site['recording'] for reg_row in registry.ROWS.values()
                            for site in reg_row['sites'] if site.get('recording')})
    retired_recordings = {site['recording'] for reg_row in registry.ROWS.values()
                          for site in reg_row.get('retired_sites', []) if site.get('recording')}
    used = sorted(active_recordings | retired_recordings)
    pyscf_recordings = {}
    for rec_id in used:
        rec = ev.recording(rec_id)
        entry = dict(
            system=rec['system'], reference_system=ev.system_of(rec_id), case=rec['case'],
            equation=rec['equation'], kptij=rec.get('kptij'),
            operands={role: dict(file=ev.operand(rec_id, role)['file'],
                                 shape=ev.operand(rec_id, role)['shape'],
                                 dtype=ev.operand(rec_id, role)['dtype'],
                                 sha256=ev.operand(rec_id, role)['sha256'])
                      for role in ROLES})
        if rec_id in retired_recordings - active_recordings:
            entry['historical_only'] = True
            entry['retired_from'] = sorted(
                '%s/%s' % key for key, reg_row in registry.ROWS.items()
                if any(site.get('recording') == rec_id
                       for site in reg_row.get('retired_sites', [])))
        pyscf_recordings[rec_id] = entry
    declared = [t['provenance'] for t in tensors.values() if t['provenance']['kind'] == 'declared']
    counter = lambda values: dict(sorted(collections.Counter(values).items()))   # noqa: E731
    coverage = dict(
        rows=len(rows),
        rows_by_provenance=counter(row['scope_provenance'] for row in rows),
        rows_by_recording=counter(row['recording']['status'] for row in rows),
        tensors=len(tensors),
        tensors_by_provenance=counter(t['provenance']['kind'] for t in tensors.values()),
        declared_by_basis_kind=counter(p['basis_kind'] for p in declared),
        declared_by_confidence=counter(p['confidence'] for p in declared),
        anchor_rows=eligible,
        anchor_rows_with_every_operand_real=sum(row['anchor']['available'] for row in rows),
        anchor_rows_without_real_operands=[
            '%s/%s' % (row['corpus'], row['case']) for row in rows
            if row['anchor']['eligible'] and not row['anchor']['available']],
        anchor_bundle_files=len(files), anchor_bundle_bytes=sum(f['bytes'] for f in files),
        anchor_footprint_bytes=sum(row['footprint_bytes'] for row in rows
                                   if row['anchor']['eligible']),
        rows_by_realization=counter(row['realization']['status'] for row in rows
                                    if 'realization' in row),
        realized_operand_tensors=len({row['realization'][role]['tensor'] for row in rows
                                      if row.get('realization', {}).get('status') == 'realized'
                                      for role in 'AB'}),
        canonical_call_selection=counter(row['canonical_call']['selection'] for row in rows),
        canonical_call_external_momentum=counter(row['canonical_call']['external_momentum']
                                                 for row in rows),
        retired_sites=sum(len(row.get('retired_sites', [])) for row in rows))
    # A reference system is recorded when a tensor of it was measured at the reference extents.
    measured_systems = {t['system'] for t in tensors.values()
                        if t['provenance']['kind'] == 'measured_reference'}
    return dict(
        schema=SCHEMA,
        policies=dict(
            seeded_values_valid_for=['non-anchor L1 rows', 'every L2 row'],
            same_generator_for_L1_and_L2='L1 passes the reference extents of this manifest, L2 the '
                                         'extents a solver produced; tensor identity and scope '
                                         'provenance do not change with the extents',
            alias='operands that are one tensor keep that: generate the tensor once and take the '
                  'conjugate as a view (view "conj" in rows[].operands)',
            structural_fidelity='the scope fill reproduces the distribution of |x| (quantiles, '
                                'maximum), the zero fraction and the real/imaginary split as the '
                                'norm ratio ||Im x|| / ||x||; it does not reproduce the phase '
                                'element by element, nor symmetry, rank or zero pattern, and no '
                                'structural control fill is defined',
            phase_model='x is the drawn modulus r times (a, g b) / |(a, g b)| for a uniform '
                        'point (a, b) of the unit disk and g = im_frac**2 / (1 - im_frac**2): '
                        '|x| is r, and ||Im x|| / ||x|| is the table\'s im_frac in expectation. '
                        'It differs from the experimental fill of make_variants.py, which scales '
                        'a uniform phase by im_frac / sqrt(1 - im_frac**2) and so moves |x| away '
                        'from the table by up to that factor',
            away_from_reference_extents='value-independent timing (plan 1.4) was measured at the '
                                        'reference extents only: seeded-versus-real timing at '
                                        'other extents is unverified',
            denormal='every drawn modulus below 2**-511 is an exact zero; every generated '
                     'component is zero or a normal number: none is denormal, inf or NaN',
            recording_status='rows[].recording.status: "exact_reference", recorded at the '
                             'reference extents; "other_extents_only", not recorded there and '
                             'every operand scope declared from recordings of the same binary '
                             'at other extents; "none", not recorded there and no such '
                             'recording behind the scopes.  The seed probe\'s inventory.py '
                             'counts one row as recorded at other extents: it matches a row by '
                             'corpus and equation string, and Rule 2A changed the equations of '
                             'the 14 pbc_rccsd and pbc_rccsd_t rows',
            canonical_call='one row is one equation and one executable binary call, at its '
                           'canonical recorded site: the lexicographically smallest recorded '
                           'tag (rows[].canonical_call.selection). rows[].retired_sites names '
                           'the other recorded sites with their recording and the reason; they '
                           'are historical evidence only, never active recording.sites, tensors, '
                           'anchor files or generation work. rows[].canonical_call.external_'
                           'momentum says what the call\'s outer momentum is, read off the '
                           'recordings: not_applicable where there is none to record (a '
                           'molecular row, a site-less row, or a periodic binary called once '
                           'over the whole array); recorded_site_tag where the tag carries the '
                           'k-point indices; recorded_kptij where the recording\'s kptij carries '
                           'them and the tag is a call number; '
                           'unknown_fixed_representative where a call made several times has '
                           'none recorded (response.static, whose recorder kept no q index, and '
                           'the GW screened.left): no value is claimed; realization_metadata '
                           'for a Rule 2A row. '
                           'rows[].calls and rows[].unrecorded_sites are the application\'s '
                           'outer-loop provenance: they count how often the route makes the call '
                           'and are never enumerated by generation, verify or run',
            realization='rows[].realization: how one call of a periodic CCSD or (T) row is made '
                        'from its tensors under Rule 2A, as the route makes it.  A parent tensor '
                        'carries every momentum axis the route indexes its quantity by (domain '
                        'nk) before its block axes and is generated over all of them with its '
                        'declared scope; a call takes a slice at its channel, a sector gathered '
                        'through kconserv of the reference mesh (momentum.kconserv), the whole '
                        'array, or one block.  The calls the route makes around it are the '
                        'call\'s metadata and rows[].calls, never an axis of a tensor.  '
                        'status "realized" was checked call by call against the route at small '
                        'extents (call_realizations.json); status "plan_only" states its call '
                        'sites in the same words, checked the same way, and is never generated'),
        generator=dict(
            id='zqcbench-philox-scope/1',
            entry_point='generate(tensor_id, extents, scope, base_seed, canonical_layout, dtype)',
            modules=dict(generated='generator.py', random_words='rng.py', tables='scope.py'),
            stream='Philox4x64-10; key = SHA-256("zqcbench-seed/1|" + base_seed + "|" + '
                   'tensor_id)[0:16] little-endian; element j at rejection attempt r is the '
                   'counter (j, r, 0, 0)',
            citation='Salmon, Moraes, Dror and Shaw, Parallel random numbers: as easy as 1, 2, 3, '
                     'SC11, doi:10.1145/2063384.2063405; constants, key schedule and round as in '
                     'the reference implementation Random123 v1.14.0 (D. E. Shaw Research), '
                     'include/Random123/philox.h, checked against its published known-answer '
                     'vectors in tests/kat_vectors',
            constants=dict(multipliers=[hex(x) for x in rng.PHILOX_M],
                           weyl=[hex(x) for x in rng.PHILOX_W], rounds=rng.PHILOX_ROUNDS,
                           stream_label=rng.STREAM_LABEL)),
        base_seed_default=20261128,
        systems={name: dict(extents=dict(sorted(base.items())), recorded=name in measured_systems)
                 for name, base in sorted(build_selection.REFERENCE.items())},
        quantile_levels=list(QLEV),
        denormal_policy=dict(floor='2**-511', floor_log2=-511, unit='drawn modulus',
                             rule='an element whose drawn modulus (which is |x|) is below the '
                                  'floor is an exact zero, both parts; a kept element may have one '
                                  'component below the floor when its direction puts the modulus '
                                  'in the other, and each component is zero or normal',
                             effective_zero_fraction='zero_frac + (1 - zero_frac) * '
                                                     'floor_zero_mass, computed by '
                                                     'scope.effective_zero_frac'),
        evidence=ev.evidence,
        recordings=dict(
            pyscf=pyscf_recordings,
            pyscf_systems={system: dict(reference_system=registry.RECORDING_SYSTEM.get(system),
                                        **info) for system, info in sorted(ev.systems.items())},
            dirac=dict(recording=registry.DIRAC_RECORDING,
                       route=ev.dirac_manifest['route'],
                       n_contractions=ev.dirac_manifest['n_contractions'],
                       dimensions=ev.dirac_manifest['dimensions'],
                       ao_block_skipped=ev.dirac_manifest['ao_block_skipped'],
                       scope_written=ev.dirac_scope['written'], scope_host=ev.dirac_scope['host'],
                       note='the DIRAC binaries are not local: their tables are the owner\'s '
                            'scope.json, taken as recorded; the tensors name each file and its '
                            'content hash')),
        momentum=momentum,
        tensors=tensors,
        rows=rows,
        anchor_bundle=dict(name='zqcbench-seed-v1',
                           rule='footprint A+B+C <= 64 MiB at the reference extents',
                           layout=LAYOUT + '; .c128 complex128, .f64 float64',
                           outside_git=True, files=files,
                           total_bytes=sum(f['bytes'] for f in files)),
        coverage=coverage)


def main(argv):
    root = None
    if '--evidence-root' in argv:
        root = argv[argv.index('--evidence-root') + 1]
    root = root or os.environ.get('ZQCBENCH_SEED_EVIDENCE')
    if root is None:
        print('usage: build_manifest.py --evidence-root DIR [--check]\n'
              'The recordings are not in git: pass the seed-probe directory with --evidence-root '
              'or set ZQCBENCH_SEED_EVIDENCE.', file=sys.stderr)
        return 2
    try:
        manifest = build(root)
    except BuildError as exc:
        print('build_manifest: %s' % exc, file=sys.stderr)
        return 1
    text = json.dumps(manifest, indent=1, ensure_ascii=False) + '\n'
    if '--check' in argv:
        current = OUT.read_text(encoding='utf-8') if OUT.exists() else None
        if current != text:
            print('%s is not what the recordings and registry build; run build_manifest.py '
                  '--evidence-root DIR to rewrite it' % OUT.name)
            return 1
        print('%s is up to date: %d rows, %d tensors' % (
            OUT.name, len(manifest['rows']), len(manifest['tensors'])))
        return 0
    OUT.write_text(text, encoding='utf-8', newline='\n')
    coverage = manifest['coverage']
    print('rows: %d; scope provenance %s; recording %s' % (
        coverage['rows'], coverage['rows_by_provenance'], coverage['rows_by_recording']))
    print('tensors: %d; provenance %s; declared by basis %s, by confidence %s' % (
        coverage['tensors'], coverage['tensors_by_provenance'], coverage['declared_by_basis_kind'],
        coverage['declared_by_confidence']))
    print('anchor rows: %d, %d with every operand real; bundle %d files, %.2f MiB; without real '
          'operands: %s' % (coverage['anchor_rows'],
                            coverage['anchor_rows_with_every_operand_real'],
                            coverage['anchor_bundle_files'],
                            coverage['anchor_bundle_bytes'] / 2 ** 20,
                            coverage['anchor_rows_without_real_operands']))
    print('realizations: %s over %d operand tensors; kconserv of the reference mesh: nk %d, %d '
          'entries' % (coverage['rows_by_realization'], coverage['realized_operand_tensors'],
                       manifest['momentum']['nk'], len(manifest['momentum']['kconserv'])))
    print('wrote %s' % OUT)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
