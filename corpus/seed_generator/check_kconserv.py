#!/usr/bin/env python3
"""Check kconserv and the derived row numbers without PySCF: the tables the meshes
give, pinned by the digests of the tables the package used to store, and every
row's numbers derived from the runtime manifest against the selection's.

usage: python3 corpus/seed_generator/check_kconserv.py

`verify_call_realizations.py` checks kconserv against `kpts_helper.get_kconserv`
on every mesh the routes build, which needs the PySCF fork; this script is the
check that runs anywhere NumPy does.  The digests below are of the tables the
record and the manifest stored before 2026-12-16: the 3x3x3 reference table
(19,683 entries, identical in `call_realizations.json` and the manifest), the
two-point table of the fixtures ccsd-nk2 (`[2,1,1]`) and he2-112 (`[1,1,2]`),
the three-point cyclic table of ccsd-nk3 and the 2x2x2 table of ccsd-222 and
t-222 (the last two taken from `kpts_helper.get_kconserv` on the same meshes).
"""

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import derive     # noqa: E402
import momentum   # noqa: E402

PINNED = {
    (3, 3, 3): '526c4d9840e4bc7c513aed48aa585f542dbfb05bddda03b209fb2c0703723e5c',
    (2, 2, 2): 'd624d2d0f41fb7b9f1d841082b1721b10f79c3a423f18f220d0444d581eb1e98',
    (2, 1, 1): '570d9df4d176b54b005541988a370cde5883b7e1abb340baff293cc0887228d3',
    (1, 1, 2): '570d9df4d176b54b005541988a370cde5883b7e1abb340baff293cc0887228d3',
    (3, 1, 1): '4d508971b40dd2adf4ebede13ef4399c4944661bed347436a4abcf51ef1235aa',
}
# The 2-point table as the corpus verifier's own momentum_table(nkpts) writes it
# and as both fixtures stored it.
CYCLIC_2 = [0, 1, 1, 0, 1, 0, 0, 1]


class Failure(Exception):
    """A check that did not hold."""


def check(condition, message):
    if not condition:
        raise Failure(message)


def table_digest(table):
    return hashlib.sha256(np.ascontiguousarray(table, dtype='<i8').tobytes()).hexdigest()


def check_tables():
    """Every pinned mesh: the derived table's digest, its first entries, and the
    algebra kconserv must satisfy on every entry (exhaustive over the mesh)."""
    checked = 0
    for mesh, digest in PINNED.items():
        table = momentum.table(mesh)
        nk = momentum.nk_of(mesh)
        check(table.shape == (nk, nk, nk), '%s: shape %s' % (mesh, table.shape))
        check(table_digest(table) == digest,
              '%s: digest %s, not the pinned %s' % (mesh, table_digest(table), digest))
        check(momentum.digest(mesh) == digest, '%s: digest() disagrees with the table' % (mesh,))
        # Exhaustively: K is the index of the point at f_a - f_b + f_c, which is
        # K(a, b, K(b, c, d)) = K(K(a, b, c), b, d)... the identities of a group law.
        for a in range(nk):
            # The Gamma point is the identity: K(a, 0, 0) = K(0, 0, a) = a, and a
            # point cancels itself: K(a, a, c) = c and K(c, b, b) = c.
            check(table[a, 0, 0] == a and table[0, 0, a] == a,
                  '%s: the Gamma point is not the identity at %d' % (mesh, a))
            for b in range(nk):
                for c in range(nk):
                    check(table[a, a, c] == c and table[c, b, b] == c,
                          '%s: a point does not cancel itself at (%d,%d,%d)' % (mesh, a, b, c))
                    k = int(table[a, b, c])
                    ax, ay, az = momentum.coords(mesh, a)
                    bx, by, bz = momentum.coords(mesh, b)
                    cx, cy, cz = momentum.coords(mesh, c)
                    kx, ky, kz = momentum.coords(mesh, k)
                    check(((ax - bx + cx) % mesh[0], (ay - by + cy) % mesh[1],
                           (az - bz + cz) % mesh[2]) == (kx, ky, kz),
                          '%s: K(%d,%d,%d) = %d is not a - b + c' % (mesh, a, b, c, k))
                    check(table[k, c, b] == a and table[a, k, c] == b,
                          '%s: K is not invertible in each argument at (%d,%d,%d)' % (mesh, a, b, c))
                    checked += 1
        if mesh == (2, 1, 1) or mesh == (1, 1, 2):
            check(table.ravel().tolist() == CYCLIC_2, '%s: not the cyclic two-point table' % (mesh,))
    return checked


def check_rows():
    """Every row of the runtime manifest: its numbers derived from its equation, index
    domains and system extents equal the selection's (corpus/selection/selection.csv),
    and the outer call count the provenance keeps is the selection's too."""
    runtime = json.loads((HERE / 'zqcbench_seed_manifest.json').read_text(encoding='utf-8'))
    provenance = json.loads((HERE / 'zqcbench_seed_provenance.json').read_text(encoding='utf-8'))
    with open(HERE.parent / 'selection' / 'selection.csv', newline='', encoding='utf-8') as handle:
        selected = {(rec['corpus'], rec['case_id']): rec for rec in csv.DictReader(handle)
                    if rec['suite'] == 'c64' and rec['selected'] == 'yes'}
    check(sorted(selected) == sorted((row['corpus'], row['case']) for row in runtime['rows']),
          'the runtime rows and the selection do not name the same rows')
    rows = 0
    for row in runtime['rows']:
        evidence = provenance['rows']['%s/%s' % (row['corpus'], row['case'])]
        rec = selected[(row['corpus'], row['case'])]
        systems = {op['tensor'].split(':', 1)[0] for op in row['operands'].values() if op}
        if row.get('realization', {}).get('status') == 'realized':
            systems |= {row['realization'][role]['tensor'].split(':', 1)[0] for role in 'AB'}
        check(len(systems) == 1, '%s: operands of several systems' % row['case'])
        base = runtime['systems'][next(iter(systems))]['extents']
        numbers = derive.row_numbers(row['equation'], row['index_domains'], base)
        wanted = dict(footprint=int(rec['footprint']), peak=int(rec['peak']), a=int(rec['a']),
                      b=int(rec['b']), c=int(rec['c']), m=int(rec['m']), n=int(rec['n']),
                      k=int(rec['k']), batch=int(rec['batch']))
        for key, value in wanted.items():
            check(numbers[key] == value, '%s: %s derived %d, the selection %d'
                  % (row['case'], key, numbers[key], value))
        check(evidence['calls'] == int(rec['calls']),
              '%s: the provenance counts %s calls, the selection %s'
              % (row['case'], evidence['calls'], rec['calls']))
        rows += 1
    check(rows == 70, '%d rows, not 70' % rows)
    return rows


def main(argv):
    try:
        entries = check_tables()
        rows = check_rows()
    except Failure as exc:
        print('check_kconserv: %s' % exc, file=sys.stderr)
        return 1
    print('kconserv: %d meshes, %d entries checked against the pinned digests and the group law'
          % (len(PINNED), entries))
    print('row numbers: %d rows derived from equation, domains and extents, equal to the '
          'selection\'s, their outer call counts too' % rows)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
