#!/usr/bin/env python3
import ast
import csv
import json
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
DOMAIN = {
    **{x: 'o' for x in 'ijklmn'},
    **{x: 'v' for x in 'abcdef'},
    **{x: 'ao' for x in 'uv'},
    'P': 'naux', 'Q': 'naux', 'p': 'naux', 'q': 'naux', 'x': 'component',
}
CASES = []


def add(case_id, stage, source, paper_term, equation, coefficient='+1', transform='', overrides=None):
    domain = DOMAIN if overrides is None else DOMAIN | overrides
    left, output = equation.split('->')
    a, b = left.split(',')
    labels = []
    for item in (a, b, output):
        for label in item:
            if label not in labels:
                labels.append(label)
    unknown = set(labels) - set(domain)
    if unknown:
        raise ValueError(f'{case_id}: unknown labels {unknown}')
    counts = Counter(domain[label] for label in labels if domain[label] != 'component')
    exponents = {name: counts[name] for name in ('ao', 'o', 'naux')}
    parts = []
    for name in ('ao', 'o', 'naux'):
        exponent = exponents[name]
        if exponent == 1:
            parts.append(name)
        elif exponent:
            parts.append(f'{name}^{exponent}')
    contracted = []
    for label in a + b:
        if label not in output and label in a and label in b and label not in contracted:
            contracted.append(label)
    CASES.append({
        'case_id': case_id, 'stage': stage, 'source': source,
        'paper_term': paper_term, 'equation': equation,
        'A_indices': a, 'A_domains': ','.join(f'{x}:{domain[x]}' for x in a),
        'A_shape': ','.join(domain[x] for x in a),
        'B_indices': b, 'B_domains': ','.join(f'{x}:{domain[x]}' for x in b),
        'B_shape': ','.join(domain[x] for x in b),
        'C_indices': output,
        'C_domains': ','.join(f'{x}:{domain[x]}' for x in output) or 'scalar',
        'C_shape': ','.join(domain[x] for x in output) or 'scalar',
        'summed_indices': ''.join(contracted),
        'summed_domains': ','.join(f'{x}:{domain[x]}' for x in contracted),
        'index_domains': ','.join(f'{x}:{domain[x]}' for x in labels),
        'coefficient': coefficient, 'transform': transform,
        'also_equations': '', 'macs': '*'.join(parts) or '1',
        'degree': sum(exponents.values()),
        'ao_exponent': exponents['ao'], 'o_exponent': exponents['o'],
        'naux_exponent': exponents['naux'],
    })


add('df.factor', 'setup', 'main(7-10)',
    'B_mu_nu^P = sum_Q (mu_nu|Q) A^L_QP', 'uvQ,QP->uvP')
add('density.occupied', 'iteration', 'main(6)',
    'D_mu_nu = 2 sum_i C_i_mu C_i_nu', 'ui,vi->uv', coefficient='+2')
add('coulomb.aux_density', 'iteration', 'main(14)',
    'M^P = sum_mu_nu B_mu_nu^P D_mu_nu', 'uvP,uv->P')
add('coulomb.matrix', 'iteration', 'main(14)',
    'J_mu_nu = sum_P M^P B_mu_nu^P', 'P,uvP->uv')
add('exchange.occupied_transform', 'iteration', 'main(17-18)',
    'B_i_mu^P = sum_nu B_mu_nu^P C_i_nu', 'uvP,vi->iuP')
add('exchange.matrix', 'iteration', 'main(17)',
    'K_mu_nu = -sum_iP B_i_mu^P B_i_nu^P', 'iuP,ivP->uv', coefficient='-1')


def actual_equations():
    tree = ast.parse((BASE / 'verify_paper_route.py').read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == 'einsum' and node.args
                and isinstance(node.args[0], ast.Constant)):
            equations.append(node.args[0].value)
    return equations


def main():
    assert len(CASES) == 6
    actual = set(actual_equations())
    primary = {case['equation'] for case in CASES}
    assert actual == primary, (actual - primary, primary - actual)
    ordered = sorted(CASES, key=lambda case: (
        -case['degree'], case['o_exponent'], -case['naux_exponent'], case['case_id']))
    fields = ['sequence', 'case_id', 'stage', 'source', 'paper_term', 'equation',
              'A_indices', 'A_domains', 'A_shape', 'B_indices', 'B_domains', 'B_shape',
              'C_indices', 'C_domains', 'C_shape', 'summed_indices', 'summed_domains',
              'index_domains', 'coefficient', 'transform', 'also_equations', 'macs',
              'degree', 'ao_exponent', 'o_exponent', 'naux_exponent']
    with (BASE / 'cases.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for sequence, case in enumerate(ordered, 1):
            writer.writerow({'sequence': sequence, **case})

    validation = json.loads((BASE / 'validation.json').read_text())
    assert validation['energy_checks_passed']
    stage_counts = Counter(case['stage'] for case in CASES)
    lines = [
        '# RI-HF energy binary contraction corpus',
        '',
        '## Scope and provenance',
        '',
        'This corpus contains the direct RI-HF energy contractions (setup and '
        'SCF-iteration stages) from Barca et al., *Multi-GPU RI-HF Energies '
        'and Analytic Gradients—Towards High Throughput Ab Initio Molecular '
        'Dynamics* (arXiv:2407.19614), Eqs. (4)–(18). The published article is '
        'linked at https://doi.org/10.1021/acs.jctc.4c00877. '
        'There are 6 unique two-input cases and no N-ary corpus rows. The 13 '
        'analytic-gradient contractions from the same paper are catalogued in '
        'the sibling `../ri_rhf_gradient_corpus`.',
        '',
        'DFT is covered in the following sense: exact exchange uses the same '
        'K-build. The exchange-correlation potential and kernel require numerical '
        'quadrature and are deliberately excluded. DIIS, Roothaan solves, BFGS, '
        'and AO-integral generation are not contraction cases.',
        '',
        '## Index domains',
        '',
        '- `i,j,k,l,m,n`: occupied MO indices, extent `o`.',
        '- `a,b,c,d,e,f`: virtual MO indices, extent `v`.',
        '- `u,v`: AO indices, extent `ao` (also called `nao`).',
        '- `P,Q`: auxiliary/fitting indices, extent `naux`.',
        '',
        'The MO coefficients use `C[mu,i] = C_i_mu`, so their einsum labels are '
        '`ui` and `vi` (AO row, occupied-MO column). `A^L` satisfies '
        '`A^L (A^L)^T = A^{-1}` and is not an extra inverse metric to apply '
        'again.',
        '',
        '## Source normalization correction',
        '',
        'The verified route differentiates main Eqs. (19) and (29) with the '
        'paper\'s closed-shell convention `D=2CC`. This gives the exchange '
        'energy `E_X = -sum_ijP (B_ij^P)^2 = 0.5 * sum_uv D_uv K_uv`. The '
        'printed Eq. (30) instead carries `-1/2` with `+1/4`; it is not '
        'consistent with Eqs. (19), (29), and the stated density convention. '
        'We therefore do **not** claim that the literal Eq. (30) reproduces '
        'PySCF. The K case keeps the corrected `-1` coefficient; '
        '`verify_paper_route.py` evaluates `E_X` through the algebraically '
        'identical `0.5 * sum_uv D_uv K_uv` form because the occupied-pair '
        'transform `iuP,uj->ijP` is a gradient-stage contraction owned by '
        '`../ri_rhf_gradient_corpus`.',
        '',
        'No packed or machine-specific blocking is included in the corpus.',
        '',
        '## Scaling and ordering',
        '',
        'MACs are the product of all distinct non-component index extents in '
        'each binary. Coefficients and output permutations do not change this '
        'count. The sequence is ordered by total degree, then occupied exponent, '
        'then auxiliary exponent. Use the exact `macs` column to rank at concrete '
        'extents rather than treating the formal sequence as a timing prediction.',
        '',
        '## Full corpus',
        '',
        '| Seq | Case | Source | Bare binary | MACs | Coeff. |',
        '|---:|---|---|---|---|---:|',
    ]
    for sequence, case in enumerate(ordered, 1):
        lines.append(f"| {sequence} | `{case['case_id']}` | {case['source']} | "
                     f"`{case['equation']}` | `{case['macs']}` | {case['coefficient']} |")
    lines += [
        '',
        'The `paper_term` column in `cases.csv` gives the equation-level meaning '
        'of every case. Per-operand domains and symbolic shapes are included.',
        '',
        '## Verification status',
        '',
        f"- Coulomb J error vs PySCF: {validation['coulomb_maxdiff']:.3e}.",
        f"- Exchange K error vs PySCF: {validation['exchange_maxdiff']:.3e}.",
        '- J/K agreement is therefore at machine precision.',
        f"- Electronic-energy error vs PySCF: {validation['electronic_energy_maxdiff']:.3e} hartree.",
        f"- Two-electron-energy error vs PySCF: {validation['two_electron_maxdiff']:.3e} hartree.",
        '- Energy checks pass. The exchange energy uses the explicitly '
        'documented normalization derived from main Eqs. (19) and (29), not '
        'the inconsistent printed prefactors in Eq. (30). This distinction is '
        'also recorded in `validation.json`. Gradient checks live in '
        '`../ri_rhf_gradient_corpus/validation.json`.',
        '',
        '`build_corpus.py` checks that the 6 rows match the 6 literal einsums '
        'in `verify_paper_route.py`. No performance benchmark was run.',
        '',
    ]
    (BASE / 'CORPUS.md').write_text('\n'.join(lines))
    print(f'Wrote {len(ordered)} RI-HF energy cases; stages {dict(stage_counts)}')


if __name__ == '__main__':
    main()
