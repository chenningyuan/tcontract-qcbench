#!/usr/bin/env python3
"""The Rule 2A call realizations of registry.py against the routes.

usage:
    PYTHONPATH=<the PySCF fork, branch qcbench-pyscf-routes> \
        python3 corpus/seed_generator/verify_call_realizations.py [--check]

For every row the registry realizes -- the 12 periodic CCSD and (T) rows of
tier 1 -- the fork's route is run on small systems with every binary call
captured.  The parent tensors are formed as the route forms them, by plain
loops over the inputs and over the outputs the route recorded for other
binaries, and every captured call of the row is compared with what the
registry's realization builds for the call's metadata: both operands must be
equal to the route's, element for element.  The two rows the registry only
states (`plan_only`, tier 2: `t2.vvvv`, `wvvvv.t1`) state their call sites in
the same words; those are checked the same way, and the record lists them as
stated.  Nothing plans or generates them.

The systems, each at extents its route supports:

    ccsd-nk2, ccsd-nk3   the pbc_rccsd_corpus verifier's fixture (o = 2, v = 3)
                         on a cyclic mesh of 2 and of 3 k-points; the route's
                         residual and energy against native kccsd_rhf beside
    ccsd-222             random blocks on a Gamma-centred 2x2x2 mesh: there
                         kconserv is no index arithmetic, so an index
                         expression written with two of its arguments exchanged
                         is seen
    he2-112              He2 / gth-dzv on a 1x1x2 mesh with converged KRCCSD
                         amplitudes, the pbc_rccsd_t_corpus verifier's system;
                         the route's (T) energy against kccsd_t_rhf_slow beside
    t-222                the (T) route on random arrays of a 2x2x2 mesh, every
                         call checked as it is made and none kept (468,480)

Per call, besides the operands: the equation and the coefficient the route
recorded are the corpus row's, the output the route recorded is what the
equation gives on the operands, and SAMPLE output elements -- taken evenly
over the output -- are summed by hand, label by label, from the parents
through the realization, without numpy.einsum.  A (T) call's sextuple
conserves momentum as the registry's expression says, and T.disconnected is
called only where kk = kc.

The record also says how many calls the route makes of each realized row at
the reference mesh, as the selection counts them: from the corpus verifier's
table for CCSD, and from build_selection's formula for (T), which the route
confirms call for call on the 1x1x2 and on the 2x2x2 mesh.

The record names each system's mesh.  kconserv is not stored: momentum.py
derives it from the mesh (PySCF's make_kpts order, the Gamma point at 0), here
checked mesh by mesh against the kpts_helper.get_kconserv the routes call and,
for the 3x3x3 Gamma-centred diamond reference mesh, against the k-points' own
coordinates and a pinned digest of the table.  The record also holds the
fixture the tcontract-rs harness realizes again: the parents of ccsd-nk2 and
of he2-112, the operands and output of every realized call of ccsd-nk2 and of
the first call of each (T) row, and for every captured call the SHA-256 of
the route's two operands.  build_manifest.py reads the record's reference mesh
and refuses a record that did not pass.

The route is read from the fork that PYTHONPATH names; its commit is recorded
and it must be clean under pyscf/pbc.  The physical numbers of he2-112 move
in their last digits from one run to the next with threaded BLAS; --check
compares everything but the fixture (error statistics to 1e-9, the operand
distances exactly) and says separately whether the bytes are those of the file.
"""

import csv
import hashlib
import importlib.util
import itertools
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pyscf
from pyscf.pbc import gto as pgto
from pyscf.pbc.cc import kccsd_rhf, kccsd_t_rhf_slow, paper_kccsd_rhf, paper_kccsd_t_rhf
from pyscf.pbc.lib import kpts_helper

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'selection'))
import build_selection          # noqa: E402  (the selection's call multiplicities)
import momentum                # noqa: E402  (kconserv from the mesh)
import registry                 # noqa: E402

OUT = HERE / 'call_realizations.json'
SCHEMA = 'zqcbench-call-realizations/2'
GENERAL = HERE.parent / 'resource' / 'complex_corpus' / 'general'
SELECTION = HERE.parent / 'selection' / 'selection.csv'
CCSD, TRIPLES = 'pbc_rccsd_corpus', 'pbc_rccsd_t_corpus'
CC, TT = 'periodic:ccsd.', 'periodic:cct.'
SAMPLE = 32            # output elements each call is summed by hand for
TOLERANCE = 1e-12      # a hand-summed element against the route's, relative to max|C|
NATIVE = 1e-8          # the route against the native code, the corpus validators' bound
DIAMOND = 3.567        # Angstrom, the reference cell of corpus/selection_rules.md section 4.4
REALIZED, STATED = 12, 2
T_CALLS_222 = 468480   # calls of the (T) route on a mesh of 8 k-points
# The table of the 3x3x3 reference mesh as momentum.py derives it: the digest
# of the 19,683 entries the record and the manifest used to store, which
# kpts_helper.get_kconserv and the k-points' coordinates reproduced exactly.
REFERENCE_KCONSERV_SHA256 = '526c4d9840e4bc7c513aed48aa585f542dbfb05bddda03b209fb2c0703723e5c'


class Failure(Exception):
    """A check that did not hold; the message is the whole output."""


def check(condition, message):
    if not condition:
        raise Failure(message)


# ---------------------------------------------------------------- the language
def used(expr, names):
    """The names an index expression reads."""
    if isinstance(expr, list):
        for part in expr[1:]:
            used(part, names)
    elif expr != '0':
        names.add(expr)


def index(expr, value, kconserv):
    """An index expression: the Gamma point `0`, a name, or ['K', a, b, c], the
    k-point of a - b + c as the route's own kconserv gives it."""
    if isinstance(expr, list):
        return int(kconserv[index(expr[1], value, kconserv), index(expr[2], value, kconserv),
                            index(expr[3], value, kconserv)])
    return 0 if expr == '0' else value[expr]


def operand(read, labels, extent, value, kconserv, parents):
    """What a call takes from its parent: for every value of the operand's
    momentum labels the block the read names, its axes brought into the
    operand's order, conjugated where the route conjugates it."""
    names = set()
    for expr in read['momenta']:
        used(expr, names)
    free = [c for c in labels if c in names]
    block = [c for c in labels if c not in free]
    order = [read['axes'].index(c) for c in block]
    out = np.empty([extent(c) for c in labels], dtype=complex)
    parent = parents[read['tensor']]
    for values in itertools.product(range(kconserv.shape[0]), repeat=len(free)):
        at = dict(value, **dict(zip(free, values)))     # the call's metadata and the free labels
        got = parent[tuple(index(e, at, kconserv) for e in read['momenta'])].transpose(order)
        where = tuple(at[c] if c in free else slice(None) for c in labels)
        out[where] = np.conj(got) if read['conj'] else got
    return out


def element(read, at, kconserv, parents):
    """One operand element, at the values `at` of the operand's labels and of
    the call's metadata."""
    momenta = tuple(index(e, at, kconserv) for e in read['momenta'])
    value = parents[read['tensor']][momenta + tuple(at[c] for c in read['axes'])]
    return value.conjugate() if read['conj'] else value


def hand_summed(spec, equation, extent, meta, kconserv, parents):
    """SAMPLE output elements of the call, each summed label by label over the
    parents through the realization; (positions, values)."""
    left, rest = equation.split(',', 1)
    right, out = rest.split('->')
    summed = list(dict.fromkeys(c for c in left + right if c not in out))   # shared by the operands
    free = list(dict.fromkeys(out))                 # the output's labels, in its order
    count = int(np.prod([extent(c) for c in free])) if free else 1
    stride = max(1, count // SAMPLE)
    positions, values = [], []
    for n, outer in enumerate(itertools.product(*[range(extent(c)) for c in free])):
        if n % stride:
            continue
        total = 0j
        for inner in itertools.product(*[range(extent(c)) for c in summed]):
            at = dict(meta)
            at.update(zip(free, outer))
            at.update(zip(summed, inner))
            total = total + element(spec['A'], at, kconserv, parents) \
                * element(spec['B'], at, kconserv, parents)
        positions.append(outer)
        values.append(total)
    return positions, values


# ------------------------------------------------------------------ the routes
class Capture:
    """What the route hands binary(): every call, in memory unless `keep` is
    false, each given to `on_call` as it is made."""

    def __init__(self, keep=True, on_call=None):
        self.calls, self.keep, self.on_call, self.seen = [], keep, on_call, 0

    def record(self, case_id, equation, A, B, C, kptij, seconds):
        call = dict(case=case_id, equation=equation, meta=tuple(int(k) for k in kptij),
                    A=np.array(A, copy=True), B=np.array(B, copy=True), C=np.array(C, copy=True))
        self.seen += 1
        if self.on_call is not None:
            self.on_call(call)
        if self.keep:
            self.calls.append(call)


def verifier(corpus, name):
    """A corpus's own verify_paper_route.py: its fixtures and its dimensions."""
    spec = importlib.util.spec_from_file_location(name, GENERAL / corpus / 'verify_paper_route.py')
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def helper_table(mesh, cell=None, kpts=None):
    """kconserv as the routes' own helper gives it on a mesh PySCF builds."""
    if cell is None:
        cell = pgto.Cell()
        cell.atom, cell.basis, cell.pseudo, cell.a, cell.verbose = 'He 0 0 0', 'gth-szv', \
            'gth-pade', np.eye(3) * 4.0, 0
        cell.build()
        kpts = cell.make_kpts(list(mesh))
    return cell, kpts, np.asarray(kpts_helper.get_kconserv(cell, kpts))


def mesh_table(mesh, cell=None, kpts=None):
    """kconserv of a Gamma-centred mesh: the shared definition of momentum.py,
    checked here against the helper the routes call on the same k-points."""
    table = momentum.table(mesh)
    cell, kpts, helper = helper_table(mesh, cell, kpts)
    check(np.array_equal(table, helper),
          'kconserv of the mesh %s: momentum.py and kpts_helper.get_kconserv disagree' % (list(mesh),))
    momentum.check_mesh_of_kpts(mesh, np.round(cell.get_scaled_kpts(kpts), 10) + 0.0)
    return table


def ccsd_parents(t1, t2, eris, imd, calls, table, level_shift):
    """The parents of the realized CCSD rows, formed as paper_kccsd_rhf.py
    forms them, by plain loops: from the inputs, and for `occupied` also from
    the outputs the route recorded for t2.occupied_dress."""
    nk, nocc, nvir = t2.shape[0], t2.shape[3], t2.shape[5]
    swap = lambda block: block.transpose(0, 1, 3, 2)             # noqa: E731  c and d exchanged
    k = np.arange(nk)
    product = np.empty((nk, nk, nocc, nocc, nvir, nvir), dtype=complex)
    for r, s in itertools.product(range(nk), repeat=2):
        product[r, s] = t1[r][:, None, :, None] * t1[s][None, :, None, :]   # T1[r] (x) T1[s]
    # The route adds the output of tau.t1_outer, which numpy.einsum rounds in
    # its last bit from an elementwise product: that output is the parent's.
    recorded = next(call for call in calls if call['case'] == 'tau.t1_outer')
    check(np.array_equal(recorded['A'], t1) and np.array_equal(recorded['B'], t1)
          and np.max(np.abs(recorded['C'] - product)) <= 1e-14 * np.max(np.abs(product)),
          'tau.t1_outer: not T1 (x) T1 as formed here, element by element')
    outer = recorded['C']
    tau = np.array(t2, dtype=complex)
    tau[k[:, None], k[None, :], k[:, None]] += outer                # tau[r, s, r]
    vertex, s_vovv = np.empty_like(eris.oovv), np.empty((nk,) * 3 + eris.vovv.shape[3:], complex)
    for r, s, t in itertools.product(range(nk), repeat=3):
        vertex[r, s, t] = 2 * eris.oovv[r, s, t] - swap(eris.oovv[r, s, table[r, t, s]])
        s_vovv[r, s, t] = 2 * eris.vovv[r, s, t] - swap(eris.vovv[r, s, table[r, t, s]])
    vertex_vovv = np.empty((nk, nk) + eris.vovv.shape[3:], dtype=complex)
    theta = np.empty((nk, nk) + t2.shape[3:], dtype=complex)
    for s, r in itertools.product(range(nk), repeat=2):
        vertex_vovv[r, s] = 2 * eris.vovv[r, s, r] - swap(eris.vovv[r, s, s])
        theta[s, r] = 2 * t2[r, s, r] - t2[s, r, r].transpose(1, 0, 2, 3)
        if s == r:
            theta[s, r] += outer[r, s].transpose(0, 1, 3, 2)
    occupied = np.empty((nk,) * 3 + (nvir, nocc, nocc, nocc), dtype=complex)
    for x, y, z in itertools.product(range(nk), repeat=3):
        # ooov[kj = y, ki = x, kk] as (c, i, l, k)
        occupied[x, y, z] = np.conj(eris.ooov[y, x, table[x, z, y]]).transpose(3, 2, 1, 0)
    dressed = 0
    for call in calls:
        if call['case'] == 't2.occupied_dress':
            occupied[:, call['meta'][0], :] += call['C']
            dressed += 1
    check(dressed == nk, '%d calls of t2.occupied_dress, not %d' % (dressed, nk))
    l_vv = np.array(imd['Lvv'])
    for r in range(nk):             # the diagonal shift update_amps applies before the residual
        l_vv[r][np.diag_indices(nvir)] -= np.asarray(eris.mo_energy[r][nocc:]) + level_shift
    return {CC + 't1': np.asarray(t1), CC + 't2': np.asarray(t2), CC + 'tau': tau,
            CC + 'vertex': vertex, CC + 's_vovv': s_vovv, CC + 'vertex_vovv': vertex_vovv,
            CC + 'tau_term': theta, CC + 'occupied': occupied, CC + 'w_voov': np.asarray(imd['Wvoov']),
            CC + 'l_vv': l_vv, CC + 'f_ov': np.asarray(imd['Fov']),
            CC + 'eris_vovv': np.asarray(eris.vovv)}


def ccsd_system(name, mesh, fixture):
    """The CCSD route on the mesh `mesh`: the corpus verifier's fixture, or
    random blocks when `fixture` is false (then there is no native reference)."""
    table = mesh_table(mesh)
    nk, nocc, nvir = len(table), 2, 3
    v = verifier(CCSD, 'zqcbench_verifier_ccsd_' + name.replace('-', '_'))
    if fixture:
        v.momentum_table = lambda npts: table
        full, fock, t1, t2, mo_energy, table = v.make_fixture(nk)
        cc, eris, nt1, nt2 = v.native_inputs(full, fock, t1, t2, mo_energy, table)
    else:
        rng = np.random.default_rng(20261211)

        def random(*shape):
            return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) * .01

        nmo = nocc + nvir
        mo_energy = np.linspace(-1.1, .8, nmo)
        nt1, nt2 = random(nk, nocc, nvir), random(*(nk,) * 3, nocc, nocc, nvir, nvir)
        eris = SimpleNamespace(fock=np.array([random(nmo, nmo) for _ in range(nk)]),
                               mo_energy=np.tile(mo_energy, (nk, 1)))
        for what, shape in (('oooo', (nocc,) * 4), ('ooov', (nocc, nocc, nocc, nvir)),
                            ('oovv', (nocc, nocc, nvir, nvir)), ('ovov', (nocc, nvir, nocc, nvir)),
                            ('voov', (nvir, nocc, nocc, nvir)), ('vovv', (nvir, nocc, nvir, nvir)),
                            ('vvvv', (nvir,) * 4)):
            setattr(eris, what, random(*(nk,) * 3, *shape))
        cc = v.DummyRCC(nk, nocc, nvir, mo_energy, table)
    compared = None
    if fixture:
        cc.ccsd_route, cc.binary_backend, cc._binary_recorder, cc._paper_route_info = \
            'pyscf', None, None, {}
        ref1, ref2 = kccsd_rhf.update_amps(cc, nt1.copy(), nt2.copy(), eris)
        e_ref = kccsd_rhf.energy(cc, nt1, nt2, eris)
    capture = Capture()
    cc._binary_recorder = capture
    new1, new2 = paper_kccsd_rhf.update_amps(cc, nt1, nt2, eris)
    energy = paper_kccsd_rhf.energy_complex(cc, nt1, nt2, eris)
    cc._binary_recorder = None                       # the intermediates again, unrecorded
    imd = paper_kccsd_rhf.intermediates(cc, nt1, nt2, eris)
    if fixture:
        compared = dict(t1_update_maxdiff=float(np.max(np.abs(new1 - ref1))),
                        t2_update_maxdiff=float(np.max(np.abs(new2 - ref2))),
                        energy_real_absdiff=float(abs(energy.real - e_ref.real)))
        check(max(compared.values()) < NATIVE, 'the route against native kccsd_rhf: %s' % compared)
    parents = ccsd_parents(nt1, nt2, eris, imd, capture.calls, table, cc.level_shift)
    counts = Counter(call['case'] for call in capture.calls)
    check(dict(counts) == v.expected_call_counts(nk), 'call counts of the route: %s' % dict(counts))
    return dict(name=name, corpus=CCSD, mesh=list(mesh), nk=nk, o=nocc, v=nvir,
                kconserv=np.asarray(table),
                parents=parents,
                # read by the call sites t2.vvvv states only: not a realized parent
                stated_parents={CC + 'w_vvvv': np.asarray(imd['Wvvvv'])},
                calls=capture.calls, native=compared,
                calls_of_route=len(capture.calls))


def triples_system():
    """The (T) route on He2 / gth-dzv on a 1x1x2 mesh, on the converged KRCCSD
    amplitudes: the pbc_rccsd_t_corpus verifier's system."""
    v = verifier(TRIPLES, 'zqcbench_verifier_t_he2_112')
    cc, eris, t1, t2 = v.converged_krccsd(v.he2_cell(2), 2)
    native = kccsd_t_rhf_slow.kernel(cc, eris=eris, t1=t1, t2=t2, verbose=0)
    capture = Capture()
    cc.ccsd_t_route, cc.binary_backend, cc._binary_recorder = 'paper', None, capture
    route = complex(cc.ccsd_t(eris=eris, t1=t1, t2=t2))
    cc._binary_recorder = None
    counts = Counter(call['case'] for call in capture.calls)
    check(dict(counts) == v.EXPECTED_CALL_COUNTS, 'call counts of the (T) route: %s' % dict(counts))
    apart = float(abs(route.real - native))
    check(apart < NATIVE, 'the (T) route against kccsd_t_rhf_slow: %g' % apart)
    # The mesh is the one converged_krccsd built, make_kpts([1, 1, 2]); its table
    # is the shared definition, checked against the helper on those k-points.
    check(len(cc.kpts) == momentum.nk_of((1, 1, 2)), '%d k-points on he2-112, not a 1x1x2 mesh'
          % len(cc.kpts))
    table = mesh_table((1, 1, 2), cc._scf.cell, cc.kpts)
    return dict(name='he2-112', corpus=TRIPLES, mesh=[1, 1, 2], nk=len(cc.kpts),
                o=int(eris.oooo.shape[3]), v=int(eris.vovv.shape[3]),
                kconserv=table,
                parents={CC + 't1': np.asarray(t1), CC + 't2': np.asarray(t2),
                         TT + 'eris_vovv': np.asarray(eris.vovv),
                         TT + 'eris_ooov': np.asarray(eris.ooov),
                         TT + 'eris_oovv': np.asarray(eris.oovv)},
                calls=capture.calls, native=dict(energy=float(native), route_real=float(route.real),
                                                 energy_real_absdiff=apart),
                calls_of_route=len(capture.calls), counts=dict(sorted(counts.items())))


def streamed_triples(checker_of):
    """The (T) route on random arrays of a 2x2x2 mesh: every call checked as it
    is made and none kept; (the system, the checker that saw the calls)."""
    table = mesh_table((2, 2, 2))
    rng = np.random.default_rng(20261212)

    def random(*shape):
        return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) * .01

    nk, nocc, nvir = len(table), 2, 3
    nmo = nocc + nvir
    system = dict(name='t-222', corpus=TRIPLES, mesh=[2, 2, 2], nk=nk, o=nocc, v=nvir,
                  kconserv=table, native=None,
                  parents={CC + 't1': random(nk, nocc, nvir),
                           CC + 't2': random(*(nk,) * 3, nocc, nocc, nvir, nvir)})
    fock = random(nk, nmo, nmo)
    fock[:, :nocc, nocc:] = 0.0                 # a canonical HF reference, as the route requires
    eris = SimpleNamespace(fock=fock, mo_energy=[rng.standard_normal(nmo) for _ in range(nk)])
    for what, shape in (('ooov', (nocc, nocc, nocc, nvir)), ('oovv', (nocc, nocc, nvir, nvir)),
                        ('vovv', (nvir, nocc, nvir, nvir))):
        eris.__dict__[what] = random(*(nk,) * 3, *shape)
        system['parents'][TT + 'eris_' + what] = eris.__dict__[what]
    checker, counts = checker_of(system), Counter()

    def on_call(call):
        counts[call['case']] += 1
        checker(call)

    capture = Capture(keep=False, on_call=on_call)
    cell = pgto.Cell()
    cell.atom, cell.basis, cell.pseudo, cell.a, cell.verbose = 'He 0 0 0', 'gth-szv', 'gth-pade', \
        np.eye(3) * 4.0, 0
    cell.build()
    cc = SimpleNamespace(binary_backend=None, _binary_recorder=capture, max_memory=1e9, frozen=None,
                         _scf=SimpleNamespace(cell=cell), kpts=cell.make_kpts([2, 2, 2]))
    paper_kccsd_t_rhf.kernel_complex(cc, eris, system['parents'][CC + 't1'],
                                     system['parents'][CC + 't2'])
    system['calls_of_route'] = capture.seen
    system['counts'] = dict(sorted(counts.items()))
    check(capture.seen == T_CALLS_222,
          '%d calls of the (T) route on the 2x2x2 mesh, not %d' % (capture.seen, T_CALLS_222))
    return system, checker


# ------------------------------------------------------------------- the checks
class Checker:
    """Realizes, call by call, what the route recorded for one system: the
    realized rows, and the call sites a plan_only row states."""

    def __init__(self, system, realizations, stated, tables, routes):
        self.system, self.realizations, self.stated, self.routes = system, realizations, stated, routes
        self.cases = tables[system['corpus']]
        self.extent_of = {'nk': system['nk'], 'o': system['o'], 'v': system['v']}
        self.parents = dict(system['parents'], **system.get('stated_parents', {}))
        self.rows = {}

    def found(self, key, stated=None):
        if key not in self.rows:
            self.rows[key] = dict(calls=0, operands_apart=0.0, binary_apart=0.0, hand_relative=0.0,
                                  metadata_values=set(), stated=stated)
        return self.rows[key]

    def __call__(self, call):
        corpus, case = self.system['corpus'], call['case']
        where = '%s %s %r' % (self.system['name'], case, call['meta'])
        row = self.cases[case]
        spec = self.realizations.get((corpus, case))
        plan = None if spec is not None else self.stated.get((corpus, case))
        if spec is not None:
            check(call['equation'] == row['equation'], '%s: equation %s, not the corpus row\'s' % (
                where, call['equation']))
            site, labels = spec, {role: row[role + '_indices'] for role in 'AB'}
            found = self.found(case)
        elif plan is not None:
            matching = [n for n, stated in enumerate(plan['sites'])
                        if (stated['equation'] or row['equation']) == call['equation']]
            check(len(matching) == 1, '%s: equation %s is not one call site the row states' % (
                where, call['equation']))
            site = plan['sites'][matching[0]]
            labels = dict(zip('AB', call['equation'].split('->')[0].split(',')))
            found = self.found('%s, site %d' % (case, matching[0]), stated=call['equation'])
        else:
            return
        if call['equation'] == row['equation']:
            check(self.routes[corpus].CASES[case].coefficient == row['coefficient'],
                  '%s: coefficient differs from the corpus row' % where)
        domains = dict(part.split(':') for part in row['index_domains'].split(','))
        extent = lambda c: self.extent_of[domains[c]]       # noqa: E731
        check(len(site['metadata']) == len(call['meta']),
              '%s: %d metadata, the statement %d' % (
                  where, len(call['meta']), len(site['metadata'])))
        meta = dict(zip(site['metadata'], call['meta']))
        if 'kc' in site:
            check(index(site['kc'], meta, self.system['kconserv']) == meta['kc'],
                  '%s: the sextuple does not conserve momentum' % where)
        if case == 'T.disconnected':
            check(meta['kk'] == meta['kc'], '%s: called where kk != kc' % where)
        found['calls'] += 1
        found['metadata_values'].add(call['meta'])
        for role in 'AB':
            built = operand(site[role], labels[role], extent, meta, self.system['kconserv'],
                            self.parents)
            check(built.shape == call[role].shape, '%s: operand %s %s, the route\'s %s' % (
                where, role, built.shape, call[role].shape))
            found['operands_apart'] = max(found['operands_apart'],
                                          float(np.max(np.abs(built - call[role]))))
        replay = np.einsum(call['equation'], call['A'], call['B'])
        found['binary_apart'] = max(found['binary_apart'], float(np.max(np.abs(replay - call['C']))))
        positions, values = hand_summed(site, call['equation'], extent, meta, self.system['kconserv'],
                                        self.parents)
        scale = float(np.max(np.abs(call['C']))) or 1.0
        found['hand_relative'] = max(
            found['hand_relative'],
            max(abs(complex(value) - complex(call['C'][at])) for at, value in zip(positions, values))
            / scale)

    def summary(self):
        rows, stated_rows = {}, []
        for key, found in sorted(self.rows.items()):
            where = '%s %s' % (self.system['name'], key)
            check(found['operands_apart'] == 0.0, '%s: operands %g apart from the route\'s' % (
                where, found['operands_apart']))
            check(found['binary_apart'] < 1e-10, '%s: recorded output %g from the equation' % (
                where, found['binary_apart']))
            check(found['hand_relative'] < TOLERANCE, '%s: hand-summed output %g from the route\'s'
                  % (where, found['hand_relative']))
            entry = dict(calls=found['calls'], metadata_values=len(found['metadata_values']),
                         operands_apart=found['operands_apart'],
                         binary_apart=found['binary_apart'], hand_relative=found['hand_relative'])
            if found['stated'] is None:
                rows[key] = entry
            else:
                case, site = key.split(', site ')
                stated_rows.append(dict(row=case, site=int(site), equation=found['stated'], **entry))
        # Every call site a plan_only row states was seen in this system.
        for (corpus, case), plan in self.stated.items():
            if corpus == self.system['corpus']:
                for n in range(len(plan['sites'])):
                    check('%s, site %d' % (case, n) in self.rows,
                          '%s %s: stated call site %d never made by the route' % (
                              self.system['name'], case, n))
        return dict(system=self.system['name'], corpus=self.system['corpus'],
                    mesh=list(self.system['mesh']), nk=self.system['nk'],
                    o=self.system['o'], v=self.system['v'],
                    calls_of_route=self.system['calls_of_route'], realized_rows=sorted(rows),
                    rows=rows, stated_sites=stated_rows, native=self.system.get('native'))


def case_tables():
    """corpus -> case -> the row of its cases.csv."""
    tables = {}
    for corpus in (CCSD, TRIPLES):
        with (GENERAL / corpus / 'cases.csv').open(newline='') as handle:
            tables[corpus] = {row['case_id']: row for row in csv.DictReader(handle)}
    return tables


def selection():
    """(corpus, case) -> (tier, calls) of the c64 rows the selection carries."""
    with SELECTION.open(newline='') as handle:
        return {(row['corpus'], row['case_id']): (int(row['tier']), int(row['calls']))
                for row in csv.DictReader(handle)
                if row['record'] == 'row' and row['suite'] == 'c64' and row['selected'] == 'yes'}


def reference_mesh():
    """kconserv of the reference mesh, and the k-points it is taken on."""
    cell = pgto.Cell()
    cell.atom = 'C 0 0 0; C %.5f %.5f %.5f' % ((DIAMOND / 4,) * 3)
    cell.a = (DIAMOND / 2) * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    cell.basis, cell.pseudo, cell.verbose = 'gth-dzvp', 'gth-pade', 0
    cell.build()
    kpts = cell.make_kpts([3, 3, 3])
    frac = np.round(cell.get_scaled_kpts(kpts), 10) + 0.0
    # The table is the shared definition of momentum.py; the helper the routes
    # call and the k-points' own coordinates must give the same entries, and
    # the digest pins the 19,683 entries the record used to store.
    kconserv = mesh_table(momentum.REFERENCE_MESH, cell, kpts)
    digest = momentum.digest(momentum.REFERENCE_MESH)
    check(digest == REFERENCE_KCONSERV_SHA256,
          'kconserv of the reference mesh: digest %s, not the pinned table' % digest)
    nk = len(kpts)
    for k1, k2, k3 in itertools.product(range(nk), repeat=3):
        # By the k-points' own coordinates: the point at f1 - f2 + f3, and no other.
        want = frac[k1] - frac[k2] + frac[k3]
        off = np.abs(frac - want - np.rint(frac - want))
        near = [i for i in range(nk) if np.all(off[i] < 1e-6)]
        check(near == [int(kconserv[k1, k2, k3])], 'kconserv[%d, %d, %d] = %s; the point at '
              'f1 - f2 + f3 is %s' % (k1, k2, k3, kconserv[k1, k2, k3], near))
    check(np.all(np.abs(kpts[0]) < 1e-10), 'k-point 0 of the reference mesh is not the Gamma point')
    return dict(nk=nk, mesh=[3, 3, 3], lattice=cell.a.tolist(), gamma_index=0,
                kpts_scaled=frac.tolist(), kconserv_sha256=digest)


def fork_state():
    """The commit of the fork the routes were imported from."""
    root = Path(paper_kccsd_rhf.__file__).resolve().parents[3]

    def git(*args):
        return subprocess.run(['git', '-C', str(root), *args], capture_output=True, text=True,
                              check=True).stdout.strip()

    check(not git('status', '--porcelain', '--', 'pyscf/pbc'),
          'the fork at %s has changes under pyscf/pbc that are not committed' % root)
    return dict(commit=git('rev-parse', 'HEAD'), branch=git('rev-parse', '--abbrev-ref', 'HEAD'))


def sha256(array):
    return hashlib.sha256(np.ascontiguousarray(array, dtype='<c16').tobytes()).hexdigest()


def flat(array):
    """The elements of a complex array as [re, im, re, im, ...]."""
    out = []
    for value in np.asarray(array, dtype=complex).ravel():
        out.extend((float(value.real), float(value.imag)))
    return out


def fixture(system, cases, values):
    """What the harness realizes again: the parents, the mesh (its kconserv is
    momentum.py's, never stored), and the calls of the realized `cases` -- the
    SHA-256 of the route's operands, and the operands and output themselves
    where `values` says ('all' of a row's calls, the 'first' of each row)."""
    calls, done = [], set()
    for call in system['calls']:
        if call['case'] not in cases:
            continue
        first = call['case'] not in done
        done.add(call['case'])
        entry = dict(row='%s/%s' % (system['corpus'], call['case']), metadata=list(call['meta']),
                     equation=call['equation'], A_sha256=sha256(call['A']),
                     B_sha256=sha256(call['B']))
        if values == 'all' or (values == 'first' and first):
            for role in 'ABC':
                entry[role] = flat(call[role])
        calls.append(entry)
    return dict(name=system['name'], mesh=list(system['mesh']), nk=system['nk'], o=system['o'],
                v=system['v'],
                tensors={tid: dict(labels=registry.TENSORS[tid]['labels'],
                                   extents=[int(n) for n in np.shape(array)], values=flat(array))
                         for tid, array in sorted(system['parents'].items())},
                calls=calls)


def render(value, level=0):
    """JSON with every array of numbers on one line."""
    pad = ' ' * level
    if isinstance(value, dict) and value:
        return '{\n%s}' % ',\n'.join('%s %s: %s' % (pad, json.dumps(key), render(item, level + 1))
                                   for key, item in value.items()) + '\n' + pad
    if isinstance(value, list) and value:
        if all(not isinstance(item, (dict, list, str)) for item in value):
            return '[' + ', '.join(json.dumps(item) for item in value) + ']'
        return '[\n%s]' % ',\n'.join(pad + ' ' + render(item, level + 1) for item in value) \
            + '\n' + pad
    return json.dumps(value)


def build():
    fork = fork_state()
    chosen = selection()
    realizations, stated = {}, {}
    for key, row in registry.ROWS.items():
        name = '%s/%s' % key
        if row.get('realization') is not None:
            check(row.get('plan_only') is None, '%s is realized and plan_only' % name)
            check(chosen[key][0] == 1, '%s is realized and not of tier 1' % name)
            realizations[key] = row['realization']
        elif row.get('plan_only') is not None:
            check(chosen[key][0] == 2, '%s is plan_only and not of tier 2' % name)
            stated[key] = row['plan_only']
    check((len(realizations), len(stated)) == (REALIZED, STATED),
          '%d realized and %d plan-only rows, not %d and %d' % (
              len(realizations), len(stated), REALIZED, STATED))
    tables, routes = case_tables(), {CCSD: paper_kccsd_rhf, TRIPLES: paper_kccsd_t_rhf}

    def checker_of(system):
        return Checker(system, realizations, stated, tables, routes)

    base = verifier(CCSD, 'zqcbench_tables')
    # The corpus verifier's own cyclic momentum tables are those of the 1-D
    # meshes [n, 1, 1]: the shared definition must give the same entries.
    for n in (2, 3):
        check(np.array_equal(momentum.table((n, 1, 1)), base.momentum_table(n)),
              'the corpus verifier\'s %d-point momentum table is not kconserv of the mesh [%d,1,1]'
              % (n, n))
    systems = [ccsd_system('ccsd-nk2', (2, 1, 1), True),
               ccsd_system('ccsd-nk3', (3, 1, 1), True),
               ccsd_system('ccsd-222', (2, 2, 2), False),
               triples_system()]
    checks = []
    for system in systems:
        checker = checker_of(system)
        for call in system['calls']:
            checker(call)
        checks.append(checker.summary())
    streamed, stream_checker = streamed_triples(checker_of)
    stream = stream_checker.summary()
    cases_of = {corpus: sorted(case for c, case in realizations if c == corpus)
                for corpus in (CCSD, TRIPLES)}
    for entry in checks + [stream]:
        wanted = cases_of[entry['corpus']]
        check(entry['realized_rows'] == wanted, '%s: realized rows seen %s, the registry has %s' % (
            entry['system'], entry['realized_rows'], wanted))

    # How many calls the route makes of each realized row at the reference
    # mesh, as the selection counts them: from the corpus verifier's table and
    # from build_selection's formula for (T), which the route confirms on the
    # two meshes it ran here.
    mesh = reference_mesh()
    check(mesh['mesh'] == [3, 3, 3] and mesh['nk'] == build_selection.REFERENCE['periodic']['nk'],
          'the reference mesh is %s with %d k-points, not 3x3x3' % (mesh['mesh'], mesh['nk']))
    model = {CCSD: base.expected_call_counts(mesh['nk']),
             TRIPLES: build_selection._kccsd_t_calls(tuple(mesh['mesh']))}
    for key in sorted(realizations) + sorted(stated):
        check(model[key[0]][key[1]] == chosen[key][1], '%s/%s: %d calls by the route at the '
              'reference mesh, %s in the selection' % (key[0], key[1], model[key[0]][key[1]],
                                                       chosen[key][1]))
    check(systems[3]['counts'] == build_selection._kccsd_t_calls((1, 1, 2)),
          'the (T) route on 1x1x2: %s' % systems[3]['counts'])
    check(streamed['counts'] == build_selection._kccsd_t_calls((2, 2, 2)),
          'the (T) route on 2x2x2: %s' % streamed['counts'])
    periodic = sorted(realizations) + sorted(stated)
    calls = dict(reference_mesh=mesh['mesh'], reference_nk=mesh['nk'],
                 ccsd={case: model[CCSD][case] for corpus, case in periodic if corpus == CCSD},
                 triples={case: model[TRIPLES][case] for corpus, case in periodic
                          if corpus == TRIPLES},
                 route_on_meshes={'1x1x2': systems[3]['counts'], '2x2x2': streamed['counts']})
    return dict(
        schema=SCHEMA, fork=fork, pyscf=pyscf.__version__, sample=SAMPLE, tolerance=TOLERANCE,
        native_tolerance=NATIVE, reference_mesh=mesh, calls=calls,
        realized=sorted('%s/%s' % key for key in realizations),
        plan_only=[dict(row='%s/%s' % key, **plan) for key, plan in sorted(stated.items())],
        checks=checks, streamed=stream,
        fixture=[fixture(systems[0], cases_of[CCSD], 'all'),
                 fixture(systems[3], cases_of[TRIPLES], 'first')], passed=True)


def differences(a, b, path, out):
    """Where two records differ: structure exactly, error statistics to 1e-9,
    the distances of realized operands from the route's exactly."""
    if isinstance(a, dict) and isinstance(b, dict):
        for key in sorted(set(a) | set(b)):
            if key not in a or key not in b:
                out.append('%s/%s: only in the %s record' % (path, key, 'new' if key in a else 'file'))
            else:
                differences(a[key], b[key], path + '/' + key, out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append('%s: %d and %d entries' % (path, len(a), len(b)))
        else:
            for n, (x, y) in enumerate(zip(a, b)):
                differences(x, y, '%s[%d]' % (path, n), out)
    elif isinstance(a, float) and isinstance(b, float) and not path.endswith('/operands_apart'):
        if abs(a - b) > 1e-9:
            out.append('%s: %g and %g' % (path, a, b))
    elif a != b:
        out.append('%s: %r and %r' % (path, a, b))


def main(argv):
    try:
        record = build()
    except Failure as exc:
        print('verify_call_realizations: %s' % exc, file=sys.stderr)
        return 1
    text = render(record) + '\n'
    for entry in record['checks'] + [record['streamed']]:
        print('%-9s nk %2d  %7d calls of the route, %2d realized rows' % (
            entry['system'], entry['nk'], entry['calls_of_route'], len(entry['realized_rows'])))
        for case, found in sorted(entry['rows'].items()):
            print('   %-23s %7d calls  %2d metadata values  operands apart %g  hand %g' % (
                case, found['calls'], found['metadata_values'], found['operands_apart'],
                found['hand_relative']))
        for found in entry.get('stated_sites', []):
            print('   stated %-16s site %d %-28s %3d calls  operands apart %g  hand %g' % (
                found['row'], found['site'], found['equation'], found['calls'],
                found['operands_apart'], found['hand_relative']))
        if entry['native']:
            print('   against the native implementation: %s' % entry['native'])
    print('fork %s at %s (%s), PySCF %s' % (
        record['fork']['branch'], record['fork']['commit'], record['fork']['commit'][:12],
        record['pyscf']))
    print('reference mesh: %d k-points, kconserv as their coordinates give it' % (
        record['reference_mesh']['nk']))
    print('calls at the reference mesh as the selection counts them: %s; %s; the (T) route on '
          '1x1x2 and 2x2x2 as build_selection counts them' % (
              record['calls']['ccsd'], record['calls']['triples']))
    if '--check' in argv:
        current = json.loads(OUT.read_text()) if OUT.exists() else None
        if current is None:
            print('%s: there is no file to check against' % OUT.name)
            return 1
        out = []
        differences({k: v for k, v in record.items() if k != 'fixture'},
                    {k: v for k, v in current.items() if k != 'fixture'}, '', out)
        print('%s: checks %s, bytes %s' % (
            OUT.name, 'reproduced' if not out else 'DIFFER', 'reproduced' if current == record
            else 'differ'))
        for line in out[:40]:
            print('   ' + line)
        return 0 if not out else 1
    OUT.write_text(text, encoding='utf-8', newline='\n')
    print('wrote %s (%d bytes)' % (OUT, len(text)))
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
