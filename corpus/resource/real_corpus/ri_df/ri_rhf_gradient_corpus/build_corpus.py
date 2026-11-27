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

# The gradient route consumes four energy-stage contractions whose corpus
# rows live in ../ri_rhf_corpus. density.occupied shares the bare binary
# `ui,vi->uv` with gradient.weighted_density, but the gradient case uses the
# energy-weighted coefficient epsilon_i C_i_mu, so they are distinct physical
# quantities, not duplicates.
PREREQUISITE_EQUATIONS = {
    'uvQ,QP->uvP', 'uvP,uv->P', 'uvP,vi->iuP', 'ui,vi->uv',
}


def add(case_id, stage, source, paper_term, equation, coefficient='+1',
        transform='', notes='', overrides=None):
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
        'coefficient': coefficient, 'transform': transform, 'notes': notes,
        'macs': '*'.join(parts) or '1',
        'degree': sum(exponents.values()),
        'ao_exponent': exponents['ao'], 'o_exponent': exponents['o'],
        'naux_exponent': exponents['naux'],
    })


add('gradient.weighted_density', 'gradient', 'main(20)',
    'W_mu_nu = 2 sum_i C_i_mu C_i_nu epsilon_i', 'ui,vi->uv',
    coefficient='+2')
add('gradient.L', 'gradient', 'main(26-27)',
    'L^P = sum_Q A^L_PQ M^Q', 'Q,PQ->P')
add('gradient.pair_factor', 'gradient', 'main(31-32)',
    'B_ij^P = sum_nu B_i_nu^P C_j_nu', 'iuP,uj->ijP')
add('gradient.X', 'gradient', 'main(31-32)',
    'X_ij^P = sum_Q A^L_PQ B_ij^Q', 'PQ,ijQ->ijP',
    notes='A^L is lower triangular in the implementation; this row is the full '
          'dense naux^2 contraction. Packing the auxiliary index costs more '
          'than it saves.')
add('gradient.Y_outer', 'gradient', 'main(34)',
    'Y_mu_nu^P outer contribution D_mu_nu L^P', 'uv,P->uvP')
add('gradient.Y_transform1', 'gradient', 'main(34)',
    'Z_i_nu^P = sum_j X_ij^P C_j_nu', 'ijP,vj->ivP')
add('gradient.Y_transform2', 'gradient', 'main(34);normalization corrected',
    'Y exchange contribution -2 sum_i C_i_mu Z_i_nu^P', 'ui,ivP->uvP',
    coefficient='-2',
    transform='Eq. (34) prints -1/2; the closed-shell D=2CC normalization '
              'requires -2. The contraction is Eq. (34), not Eq. (19).')
add('gradient.Z_outer', 'gradient', 'main(35)',
    'Z_PQ outer contribution L^P L^Q', 'P,Q->PQ')
add('gradient.Z_pair', 'gradient', 'main(35);normalization corrected',
    'Z exchange contribution -2 sum_ij X_ij^P X_ij^Q', 'ijP,ijQ->PQ',
    coefficient='-2',
    transform='Eq. (35) prints -1/2; the closed-shell D=2CC normalization '
              'requires -2. The contraction is Eq. (35), not Eq. (19).')
add('gradient.Y_derivative', 'gradient', 'main(33)',
    'E_Y^xi = sum_mu_nuP Y_mu_nu^P (mu_nu|P)^xi', 'xpij,ijp->x',
    overrides={'i': 'ao', 'j': 'ao'})
add('gradient.Z_derivative', 'gradient', 'main(33)',
    'E_Z^xi = -(1/2) sum_PQ Z_PQ A_PQ^xi', 'xpq,pq->x', coefficient='-1/2')
add('gradient.hcore', 'gradient', 'main(33)',
    'E_h^xi = sum_mu_nu D_mu_nu h_mu_nu^xi', 'xuv,uv->x')
add('gradient.overlap', 'gradient', 'main(33)',
    'E_S^xi = -sum_mu_nu W_mu_nu S_mu_nu^xi', 'xuv,uv->x', coefficient='-1')


def actual_equations():
    tree = ast.parse((BASE / 'verify_paper_route.py').read_text())
    functions = {'ao_df_factors', 'gradient_tensors', 'paper_gradient'}
    equations = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in functions:
            for sub in ast.walk(node):
                if (isinstance(sub, ast.Call)
                        and isinstance(sub.func, ast.Attribute)
                        and sub.func.attr == 'einsum' and sub.args
                        and isinstance(sub.args[0], ast.Constant)):
                    equations.append(sub.args[0].value)
    return equations


def main():
    assert len(CASES) == 13
    actual = set(actual_equations())
    expected = {case['equation'] for case in CASES} | PREREQUISITE_EQUATIONS
    assert actual == expected, (actual - expected, expected - actual)
    ordered = sorted(CASES, key=lambda case: (
        -case['degree'], case['o_exponent'], -case['naux_exponent'],
        case['case_id']))
    fields = ['sequence', 'case_id', 'stage', 'source', 'paper_term', 'equation',
              'A_indices', 'A_domains', 'A_shape', 'B_indices', 'B_domains',
              'B_shape', 'C_indices', 'C_domains', 'C_shape',
              'summed_indices', 'summed_domains', 'index_domains',
              'coefficient', 'transform', 'notes', 'macs', 'degree',
              'ao_exponent', 'o_exponent', 'naux_exponent']
    with (BASE / 'cases.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for sequence, case in enumerate(ordered, 1):
            writer.writerow({'sequence': sequence, **case})

    validation = json.loads((BASE / 'validation.json').read_text())
    assert validation['gradient_checks_passed']
    stage_counts = Counter(case['stage'] for case in CASES)
    lines = [
        '# RI-HF-gradient binary contraction corpus',
        '',
        '## Scope and provenance',
        '',
        'This corpus contains the direct RI-HF analytic-gradient contractions '
        'from Barca et al., *Multi-GPU RI-HF Energies and Analytic '
        'Gradients—Towards High Throughput Ab Initio Molecular Dynamics* '
        '(arXiv:2407.19614), Eqs. (20), (26)–(27), and (31)–(35). '
        'The published article is linked at https://doi.org/10.1021/acs.jctc.4c00877. '
        'There are 13 full-index two-input cases and no N-ary corpus rows. '
        'The energy contractions (setup and SCF-iteration stages) from the '
        'same paper are catalogued in the sibling `../ri_rhf_corpus`.',
        '',
        'DIIS, Roothaan solves, BFGS, and AO-integral generation are not '
        'contraction cases.',
        '',
        '## Prerequisites',
        '',
        'The gradient route consumes four energy-stage contractions whose '
        'corpus rows live in `../ri_rhf_corpus`: `df.factor` (`uvQ,QP->uvP`), '
        '`density.occupied` (bare binary `ui,vi->uv`, the same equation string '
        'as `gradient.weighted_density` but unweighted; the gradient case uses '
        '`epsilon_i C_i_mu`, so they are distinct quantities, not duplicates), '
        '`coulomb.aux_density` (`uvP,uv->P`), and '
        '`exchange.occupied_transform` (`uvP,vi->iuP`). They appear in '
        '`verify_paper_route.py` only as prerequisites; `build_corpus.py` '
        'asserts they are the only einsums beyond the 13 corpus rows.',
        '',
        '## Index domains',
        '',
        '- `i,j,k,l,m,n`: occupied MO indices, extent `o`.',
        '- `a,b,c,d,e,f`: virtual MO indices, extent `v`.',
        '- `u,v`: AO indices, extent `ao` (also called `nao`).',
        '- `P,Q`: auxiliary/fitting indices, extent `naux`.',
        '- `x`: Cartesian derivative component; it does not contribute to the '
        'per-component MAC scaling. Full gradients carry multiplicity `3*natm`.',
        '',
        'The MO coefficients use `C[mu,i] = C_i_mu`, so their einsum labels are '
        '`ui` and `vi` (AO row, occupied-MO column). The occupied-pair transform '
        'uses the remaining AO index: `iuP,uj->ijP`. `A^L` satisfies '
        '`A^L (A^L)^T = A^{-1}` and is not an extra inverse metric to apply again.',
        '',
        '## Source normalization correction',
        '',
        'The factorized contractions are printed in Eqs. (34) and (35). '
        'Eqs. (19) and (29) are the general gradient and exchange expressions '
        'used to derive the normalization; Eq. (19) does not itself print the '
        '`C*X*C` or `X*X` contractions. '
        'The verified route differentiates main Eqs. (19) and (29) with the '
        'paper\'s closed-shell convention `D=2CC`. This gives '
        '`Y = D*L - 2*C*X*C` and `Z = L*L - 2*X*X`. The printed exchange '
        'contributions in Eqs. (34) and (35) instead carry `-1/2` and `-1/2`; '
        'they are not consistent with Eqs. (19), (29), and the stated density '
        'convention. Algorithm 2 also writes `L=sum_i X_ii`, which requires a '
        'different normalization from Eq. (26). We therefore do **not** claim '
        'that the literal later equations reproduce PySCF. The CSV marks the '
        'two corrected exchange contractions explicitly; all other equations '
        'retain their printed forms. The corresponding exchange-energy '
        'normalization of Eq. (30) is documented in `../ri_rhf_corpus`.',
        '',
        'For the numerical route, `int3c2e_ip1` and `int2c2e_ip1` are '
        'one-sided negative derivatives. AO-center slicing, auxiliary-center '
        'slicing, and symmetric-partner factors are assembly details, not '
        'extra logical contractions. The numerical verifier is full-index.',
        '',
        '## Scaling and ordering',
        '',
        'MACs are full-index products of the distinct non-component index '
        'extents. The lower-triangular `A^L` is an implementation sparsity, '
        'not a packed corpus index: `gradient.X` and `gradient.L` are counted '
        'as dense `naux^2` contractions. Packing the auxiliary index costs '
        'more than it saves here. Coefficients and output permutations do not '
        'change the count. The sequence is ordered by total degree, then '
        'occupied exponent, then auxiliary exponent.',
        '',
        '## Full corpus',
        '',
        '| Seq | Case | Source | Bare binary | MACs | Coeff. |',
        '|---:|---|---|---|---|---:|',
    ]
    for sequence, case in enumerate(ordered, 1):
        lines.append(f"| {sequence} | `{case['case_id']}` | {case['source']} | "
                     f"`{case['equation']}` | `{case['macs']}` | "
                     f"{case['coefficient']} |")
    lines += [
        '',
        'The `paper_term` column in `cases.csv` gives the equation-level meaning '
        'of every case. Per-operand domains and symbolic shapes are included.',
        '',
        '## Verification status',
        '',
        f"- Electronic-gradient error vs PySCF: {validation['gradient_maxdiff']:.3e}.",
        '- Gradient checks pass. The contractions themselves are Eqs. (34) '
        'and (35); the gradient uses the explicitly documented normalization '
        'derived from main Eqs. (19) and (29), not the inconsistent printed '
        'exchange prefactors in Eqs. (34) and (35). This distinction is also '
        'recorded in `validation.json`. Energy checks for the prerequisite '
        'route live in `../ri_rhf_corpus/validation.json`.',
        '',
        '`build_corpus.py` checks that the 13 full equations plus the four '
        'prerequisites are exactly the einsums in the paper-route functions. '
        'No performance benchmark was run.',
        '',
    ]
    (BASE / 'CORPUS.md').write_text('\n'.join(lines))
    print(f'Wrote {len(ordered)} full-index RI-HF-gradient cases; '
          f'stages {dict(stage_counts)}')


if __name__ == '__main__':
    main()
