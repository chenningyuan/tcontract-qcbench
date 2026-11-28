#!/usr/bin/env python3
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from build_corpus import DELEGATED

BASE = Path(__file__).resolve().parent
OWNER = BASE.parent / 'cd_x2camf_ccsd_corpus'


def read_cases(path):
    with path.open(newline='') as handle:
        return {row['case_id']: row for row in csv.DictReader(handle)}


def shape_from_csv(row, role, dimensions):
    fields = row[f'{role}_shape']
    if fields == 'scalar':
        return ()
    return tuple(dimensions[domain] for domain in fields.split(','))


def load_array(path, shape):
    return np.fromfile(path, dtype=np.complex128).reshape(shape, order='F')


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def pm_ij(x):
    return x - x.transpose(1, 0, 2, 3)


def pm_ab(x):
    return x - x.transpose(0, 1, 3, 2)


def pm_ijab(x):
    return x - x.transpose(1, 0, 2, 3) - x.transpose(0, 1, 3, 2) + x.transpose(1, 0, 3, 2)


def reference_sigma(r1, r2, g, eris, coefficients, chol_ao):
    t1, t2 = g['t1'], g['t2']
    i6 = eris['ooov'] - np.einsum('id,klcd->klic', t1, eris['oovv'])
    i7 = eris['ovvv'] - np.einsum('la,klcd->kacd', t1, eris['oovv'])
    response1 = np.einsum('kc,jkic->ij', r1, i6)
    response2 = np.einsum('kc,kabc->ab', r1, i7)
    response3 = 0.5 * np.einsum('jkab,ikab->ij', eris['oovv'], r2)
    response4 = 0.5 * np.einsum('ijbc,ijac->ab', eris['oovv'], r2)
    s0 = np.einsum('ia,ia->', r1, g['bare_fov'])
    s0 += 0.25 * np.einsum('ijab,ijab->', r2, eris['oovv'])
    s1 = np.einsum('ie,ae->ia', r1, g['fvv'])
    s1 -= np.einsum('ma,mi->ia', r1, g['foo'])
    s1 += np.einsum('maei,me->ia', g['w_mbej'], r1)
    s1 += np.einsum('imae,me->ia', r2, g['fov'])
    s1 -= 0.5 * np.einsum('jkib,jkab->ia', i6, r2)
    s1 -= 0.5 * np.einsum('jabc,ijbc->ia', i7, r2)
    s2 = -pm_ab(np.einsum('mbij,ma->ijab', g['w_mbij'], r1))
    s2 -= pm_ij(np.einsum('jcab,ic->ijab', g['i3'], r1))
    s2 += pm_ij(np.einsum('il,jlab->ijab', response1, t2))
    s2 += pm_ab(np.einsum('ad,ijbd->ijab', response2, t2))
    s2 -= pm_ij(np.einsum('mjab,mi->ijab', r2, g['foo']))
    s2 += pm_ab(np.einsum('ijac,bc->ijab', r2, g['fvv']))
    s2 += pm_ijab(np.einsum('mbej,imae->ijab', g['w_mbej'], r2))
    s2 += 0.5 * np.einsum('mnab,mnij->ijab', r2, g['w_mnij'])
    s2 += pm_ij(np.einsum('il,jlab->ijab', response3, t2))
    s2 += pm_ab(np.einsum('ad,ijbd->ijab', response4, t2))

    o = r1.shape[0]
    cv = coefficients[:, o:]
    tmp = np.einsum('ijef,se->ijsf', r2, cv)
    ao_amp = np.einsum('ijsf,rf->ijsr', tmp, cv)
    direct = np.einsum('Pus,Pvr->uvsr', chol_ao, chol_ao)
    exchange = np.einsum('Pur,Pvs->uvsr', chol_ao, chol_ao)
    response_ao = np.einsum('uvsr,ijsr->ijuv', direct - exchange, ao_amp)
    cv = cv.conj()
    co = coefficients[:, :o].conj()
    projected = 0.5 * np.einsum('ijuv,ua->ijva', response_ao, cv)
    projected = np.einsum('ijva,vb->ijab', projected, cv)
    s2 += projected
    ao_virtual = np.einsum('ijuv,ua->ijva', response_ao, cv)
    ao_am = np.einsum('ijva,vm->ijam', ao_virtual, co)
    s2 -= 0.5 * pm_ab(np.einsum('mb,ijam->ijab', t1, ao_am))
    response_oovv = np.einsum('ijef,mnef->ijmn', r2, eris['oovv'])
    s2 += 0.25 * np.einsum('mnab,ijmn->ijab', g['tau'], response_oovv)
    return s0, s1, s2


def verify(manifest_path):
    manifest_path = manifest_path.resolve()
    manifest = json.loads(manifest_path.read_text())
    cases = read_cases(BASE / 'cases.csv')
    owner_cases = read_cases(OWNER / 'cases.csv')
    assert len(cases) == 22
    dimensions = manifest['dimensions']
    all_calls = manifest['calls']
    calls = [call for call in all_calls if call.get('route') == 'eom']
    assert manifest['n_contractions'] == len(all_calls)
    assert len(calls) == 36, f'Expected 36 EOM calls, got {len(calls)}'
    own_calls = [call for call in calls if call.get('corpus_case') in cases]
    assert len(own_calls) == 22, f'Expected 22 owned EOM calls, got {len(own_calls)}'
    delegated_calls = []
    for call_site, equation, coefficient, owner in DELEGATED:
        matches = [call for call in calls if call.get('call_site') == call_site]
        assert len(matches) == 1, (call_site, len(matches))
        call = matches[0]
        assert call['corpus_case'] == owner, call_site
        assert call['equation'] == equation, call_site
        assert call['coefficient'] == coefficient, call_site
        delegated_calls.append(call)
    assert len(own_calls) + len(delegated_calls) == len(calls)

    binary_error = 0.0
    seen = set()
    for call in own_calls:
        case_id = call['corpus_case']
        assert case_id not in seen, f'Duplicate EOM case: {case_id}'
        seen.add(case_id)
    assert seen == set(cases), f'Missing cases: {sorted(set(cases) - seen)}'
    for call in calls:
        case_id = call['corpus_case']
        row = cases[case_id] if case_id in cases else owner_cases[case_id]
        if case_id in cases:
            assert call['equation'] == row['equation'], case_id
            assert call['coefficient'] == row['coefficient'], case_id
        assert call.get('component', 'full') == 'full', call.get('call_site')
        for role in 'ABC':
            metadata = call[role]
            expected_shape = shape_from_csv(row, role, dimensions)
            assert tuple(metadata['shape']) == expected_shape, (
                f'{call.get("call_site")} {role}: {metadata["shape"]} != {expected_shape}')
            assert metadata['dtype'] == 'complex128', call.get('call_site')
        arrays = [load_array(manifest_path.parent / call[role]['file'].strip(),
                             shape_from_csv(row, role, dimensions)) for role in 'ABC']
        expected = np.einsum(call['equation'], arrays[0], arrays[1])
        error = maxdiff(expected, arrays[2]) if expected.size else 0.0
        binary_error = max(binary_error, error)
        assert error < 1e-10, f'{call.get("call_site")}: binary error {error:.3e}'
    print('Passed: 22 owned and 14 delegated DIRAC EOM binaries')

    o, v, ao, naux = (dimensions[key] for key in ('o', 'v', 'ao', 'naux'))
    nmo = o + v
    directory = manifest_path.parent

    def input_array(name, shape):
        return load_array(directory / f'{name}__000000__A.c8', shape)

    r1 = input_array('input_eom_r1', (o, v))
    r2 = input_array('input_eom_r2', (o, o, v, v))
    names = ('t1', 't2', 'tau', 'bare_fov', 'fov', 'fvv', 'foo',
             'w_mnij', 'w_mbej', 'w_mbij', 'i3')
    shapes = ((o, v), (o, o, v, v), (o, o, v, v), (o, v), (o, v), (v, v),
              (o, o), (o, o, o, o), (o, v, v, o), (o, v, o, o), (o, v, v, v))
    g = {name: input_array('input_eom_' + name, shape) for name, shape in zip(names, shapes)}
    eris = {'ooov': input_array('input_eom_ooov', (o, o, o, v)),
            'oovv': input_array('input_eom_oovv', (o, o, v, v)),
            'ovvv': input_array('input_eom_ovvv', (o, v, v, v))}
    coefficients = input_array('input_coefficients', (ao, nmo))
    chol_ao = input_array('input_chol_ao', (naux, ao, ao))
    s0, s1, s2 = reference_sigma(r1, r2, g, eris, coefficients, chol_ao)
    paper0 = input_array('paper_eom_sigma0', ()).item()
    paper1 = input_array('paper_eom_sigma1', (o, v))
    paper2 = input_array('paper_eom_sigma2', (o, o, v, v))
    native1 = input_array('native_eom_sigma1', (o, v))
    native2 = input_array('native_eom_sigma2', (o, o, v, v))
    paper_errors = (abs(complex(paper0 - s0)), maxdiff(paper1, s1), maxdiff(paper2, s2))
    native_errors = (maxdiff(native1, s1), maxdiff(native2, s2))
    print(f'Paper EOM sigma0/sigma1/sigma2 errors: {paper_errors[0]:.6e}, '
          f'{paper_errors[1]:.6e}, {paper_errors[2]:.6e}')
    print(f'Native DIRAC sigma1/sigma2 differences: {native_errors[0]:.6e}, {native_errors[1]:.6e}')
    assert max(paper_errors) < 1e-9, f'Paper EOM assembly error {max(paper_errors):.3e}'
    assert max(native_errors) < 1e-8, f'Native DIRAC EOM sigma error {max(native_errors):.3e}'
    return {
        'dirac_route_eom_n_contractions': len(calls),
        'dirac_route_eom_owned_cases': len(own_calls),
        'dirac_route_eom_delegated_calls': len(delegated_calls),
        'dirac_route_eom_binary_maxdiff': binary_error,
        'dirac_route_eom_paper_sigma0_absdiff': paper_errors[0],
        'dirac_route_eom_paper_sigma1_maxdiff': paper_errors[1],
        'dirac_route_eom_paper_sigma2_maxdiff': paper_errors[2],
        'dirac_route_eom_native_sigma1_maxdiff': native_errors[0],
        'dirac_route_eom_native_sigma2_maxdiff': native_errors[1],
        'dirac_route_eom_passed': True,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('manifest', type=Path)
    args = parser.parse_args()
    result = verify(args.manifest)
    validation_path = BASE / 'validation.json'
    validation = json.loads(validation_path.read_text())
    validation.update(result)
    validation_path.write_text(json.dumps(validation, indent=2) + '\n')


if __name__ == '__main__':
    main()
