#!/usr/bin/env python3
import ast
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
VALIDATION = json.loads((BASE / 'validation.json').read_text())
REF = VALIDATION['dimensions']

# s3root is the packed root of the three compound pairs (i,a),(j,b),(k,c):
# P >= Q >= R.  Its extent is N(N+1)(N+2)/6 with N=o*v.
PACKED = {'s3root': {'o': 3, 'v': 3}}
DOMAIN = {
    **{x: 'o' for x in 'ijklmn'},
    **{x: 'v' for x in 'abcdef'},
    **{x: 'o+v' for x in 'pqrstu'},
    'Q': 'naux',
    'P': 's3root',
}
CASES = []


def _ref_extent(domain, count):
    if domain == 'o':
        value = REF['o']
    elif domain == 'v':
        value = REF['v']
    elif domain == 'naux':
        value = REF.get('naux', 0)
    elif domain == 'o+v':
        value = REF['o'] + REF['v']
    elif domain == 's3root':
        n = REF['o'] * REF['v']
        value = n * (n + 1) * (n + 2) // 6
    else:
        return None
    return value ** count


def _exact_symbol(domain):
    if domain == 's3root':
        return 'ov(ov+1)(ov+2)/6'
    return domain


def add(case_id, stage, source, paper_term, equation, coefficient='+1',
        transform='', permutation='', packed='', packed_equation='',
        pair_extents='', also_equations=''):
    left, output = equation.split('->')
    a, b = left.split(',')
    labels = []
    for item in (a, b, output):
        for label in item:
            if label not in labels:
                labels.append(label)
    unknown = set(labels) - set(DOMAIN)
    if unknown:
        raise ValueError(f'{case_id}: unknown index labels {unknown}')

    domain_order = []
    counts = Counter()
    exponents = {'o': 0, 'v': 0, 'naux': 0, 'o+v': 0}
    for label in labels:
        domain = DOMAIN[label]
        if domain not in domain_order:
            domain_order.append(domain)
        counts[domain] += 1
        if domain in PACKED:
            for name, exponent in PACKED[domain].items():
                exponents[name] += exponent
        else:
            exponents[domain] += 1

    ordered_domains = [d for d in ('o', 'v', 'naux', 'o+v') if counts.get(d)]
    ordered_domains += [d for d in domain_order if d not in ordered_domains]

    macs_parts = []
    exact_parts = []
    ref_product = 1
    for domain in ordered_domains:
        count = counts[domain]
        macs_parts.append(domain if count == 1 else f'{domain}^{count}')
        symbol = _exact_symbol(domain)
        if count == 1:
            exact_parts.append(symbol)
        elif symbol.isidentifier():
            exact_parts.append(f'{symbol}^{count}')
        else:
            exact_parts.append(f'({symbol})^{count}')
        value = _ref_extent(domain, count)
        if value is not None:
            ref_product *= value
    macs = '*'.join(macs_parts) or '1'
    macs_exact = '*'.join(exact_parts) or '1'
    macs_ref = str(ref_product)

    if packed and not pair_extents:
        pair_extents = ', '.join(
            f'{label}={_exact_symbol(DOMAIN[label])}'
            for label in labels if DOMAIN[label] in PACKED)

    contracted = []
    for label in a + b:
        if label not in output and label in a and label in b and label not in contracted:
            contracted.append(label)
    CASES.append({
        'case_id': case_id,
        'stage': stage,
        'source': source,
        'paper_term': paper_term,
        'equation': equation,
        'A_indices': a,
        'A_domains': ','.join(f'{x}:{DOMAIN[x]}' for x in a),
        'A_shape': ','.join(DOMAIN[x] for x in a),
        'B_indices': b,
        'B_domains': ','.join(f'{x}:{DOMAIN[x]}' for x in b),
        'B_shape': ','.join(DOMAIN[x] for x in b),
        'C_indices': output,
        'C_domains': ','.join(f'{x}:{DOMAIN[x]}' for x in output) or 'scalar',
        'C_shape': ','.join(DOMAIN[x] for x in output) or 'scalar',
        'summed_indices': ''.join(contracted),
        'summed_domains': ','.join(f'{x}:{DOMAIN[x]}' for x in contracted),
        'index_domains': ','.join(f'{x}:{DOMAIN[x]}' for x in labels),
        'coefficient': coefficient,
        'transform': transform,
        'permutation': permutation,
        'packed': packed,
        'packed_equation': packed_equation,
        'pair_extents': pair_extents,
        'also_equations': also_equations,
        'macs': macs,
        'macs_exact': macs_exact,
        'macs_ref': macs_ref,
        'degree': sum(exponents.values()),
        'o_exponent': exponents['o'],
        'v_exponent': exponents['v'],
        'naux_exponent': exponents['naux'],
        'general_exponent': exponents['o+v'],
    })


PERMUTATION = 'Apply P_ijk^abc of Eq. (5); divide by D_ijk^abc of Eq. (6).'
add('T.connected.virtual', 'connected', 'Scuseria1991 Eq. (2), virtual term',
    'sum_f (ia,bf) t_kj^cf', 'iabf,kjcf->ijkabc', permutation=PERMUTATION)
add('T.connected.occupied', 'connected', 'Scuseria1991 Eq. (2), occupied term',
    '-sum_m (ia,jm) t_mk^bc', 'iajm,mkbc->ijkabc', coefficient='-1',
    permutation=PERMUTATION)
add('T.disconnected', 'disconnected', 'Scuseria1991 Eq. (3)',
    '(ia,jb) t_k^c', 'iajb,kc->ijkabc', coefficient='+1/2',
    permutation=PERMUTATION)
add('T.energy.root', 'optimized', 'Scuseria1991 Eq. (1), PySCF-corrected roots',
    '2 sum_P w_P (W+V)[P] R[W][P] D[P]; '
    'P=[ia]>=[jb]>=[kc]',
    'P,P->', coefficient='+2',
    transform='Packed root dot product; the root weights are folded into the '
              'second operand B[P] = R[W][P] * D[P] * w_P. Uses PySCF’s '
              'corrected compound roots.',
    permutation='Roots [ia]>=[jb]>=[kc]; P is one packed compound-root index.',
    packed='P=S3 root of compound pairs (i,a)>=(j,b)>=(k,c)',
    packed_equation='A[P], B[P] -> E',
    pair_extents='P=ov(ov+1)(ov+2)/6',
    also_equations='ijkabc,ijkabc->')


def paper_equations():
    tree = ast.parse((BASE / 'verify_paper_route.py').read_text())
    function = next(node for node in tree.body
                    if isinstance(node, ast.FunctionDef)
                    and node.name == 'scuseria_1991_triples_energy')
    equations = []
    for node in ast.walk(function):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == 'einsum' and node.args
                and isinstance(node.args[0], ast.Constant)):
            equations.append(node.args[0].value)
    return equations


def main():
    assert len(CASES) == 4
    assert len({case['case_id'] for case in CASES}) == len(CASES)
    actual = paper_equations()
    expected = Counter()
    for case in CASES:
        if case['stage'] == 'optimized':
            for alias in case['also_equations'].split('|'):
                if '->' in alias:
                    expected[alias] += 1
        else:
            expected[case['equation']] += 1
    assert Counter(actual) == expected, (Counter(actual) - expected,
                                         expected - Counter(actual))
    packed = [case['equation'] for case in CASES if case['stage'] == 'optimized']
    assert Counter(packed) == Counter(['P,P->'])
    assert len(actual) == len(set(actual)) == 4
    assert all(case['naux_exponent'] == 0 for case in CASES)

    validation = json.loads((BASE / 'validation.json').read_text())
    assert validation['passed']
    assert validation['paper_route'] == 'Scuseria1991 Eqs. (1)-(6), closed-shell RHF CCSD(T)'
    assert validation['verification_fixture_uses_df'] is False
    assert validation['eq1_root_order'].startswith('[ia] >= [jb] >= [kc]')
    paper_hash = hashlib.sha256((BASE / 'papers' / 'scuseria1991.pdf').read_bytes()).hexdigest()
    assert validation['paper_pdf_sha256'] == paper_hash

    ordered = sorted(CASES, key=lambda case: (
        -case['degree'], case['o_exponent'], -case['naux_exponent'],
        -case['v_exponent'], case['case_id']))
    fields = ['sequence', 'case_id', 'stage', 'source', 'paper_term', 'equation',
              'A_indices', 'A_domains', 'A_shape', 'B_indices', 'B_domains', 'B_shape',
              'C_indices', 'C_domains', 'C_shape', 'summed_indices', 'summed_domains',
              'index_domains', 'coefficient', 'transform', 'permutation',
              'packed', 'packed_equation', 'pair_extents',
              'also_equations', 'macs', 'macs_exact', 'macs_ref', 'degree',
              'o_exponent', 'v_exponent', 'naux_exponent', 'general_exponent']
    with (BASE / 'cases.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for sequence, case in enumerate(ordered, 1):
            writer.writerow({'sequence': sequence, **case})

    stage_counts = Counter(case['stage'] for case in CASES)
    random = validation['random_amplitudes']
    converged = validation['converged']
    dimensions = validation['dimensions']
    lines = [
        '# Conventional closed-shell RCCSD(T) energy binary contraction corpus',
        '',
        '## Scope and provenance',
        '',
        'This corpus transcribes the four literal binary contractions in the '
        'closed-shell CCSD(T) energy route of Gustavo E. Scuseria, *Analytic '
        'evaluation of energy gradients for the singles and doubles coupled '
        'cluster method including perturbative triple excitations: Theory and '
        'applications to FOOF and Cr2*, J. Chem. Phys. **94**, 442–447 (1991), '
        'DOI `10.1063/1.460359`. The extraction source is '
        '`papers/scuseria1991.pdf`, printed page 443 (PDF page 3). Any other '
        'PDF in `papers/` is a survey reference, not a source of these cases. '
        'The final Eq. (1) energy is represented by one packed compound-root '
        'row using PySCF’s corrected `[ia]>=[jb]>=[kc]` roots; its dense '
        'literal equation is recorded in `also_equations`.',
        '',
        'Scuseria explicitly presents the closed-shell restricted-HF case of '
        'Raghavachari’s CCSD(T). This is a different formulation route from '
        'Watts–Gauss–Bartlett’s later general-single-determinant spin-orbital '
        'equations. No equations, operand layouts, or coefficients are imported '
        'from that paper or from the DF-RCCSD(T) corpus.',
        '',
        '### Direct transcription',
        '',
        '```text',
        'W_ijk^abc = P_ijk^abc [sum_f (ia,bf) t_kj^cf',
        '                         - sum_m (ia,jm) t_mk^bc] / D_ijk^abc       (2)',
        '',
        'V_ijk^abc = (1/2) P_ijk^abc (ia,jb) t_k^c / D_ijk^abc               (3)',
        '',
        'R[W]_ijk^abc = 4W_ijk^abc + W_kij^abc + W_jki^abc',
        '               - 2W_kji^abc - 2W_ikj^abc - 2W_jik^abc               (4)',
        '',
        'E(T) = 2 sum_ijk sum_{a>=b>=c} (W_ijk^abc + V_ijk^abc)',
        '                         R[W]_ijk^abc D_ijk^abc                      (1)',
        '```',
        '',
        'Equation (5) defines six positive, simultaneous occupied/virtual '
        'permutations: `(ijk,abc)`, `(jki,bca)`, `(kij,cab)`, `(ikj,acb)`, '
        '`(kji,cba)`, and `(jik,bac)`. They are tensor views, not additional '
        'binary contractions. Equation (6) defines '
        '`D_ijk^abc=f_ii+f_jj+f_kk-f_aa-f_bb-f_cc`.',
        '',
        '### Eq. (1) correction',
        '',
        'The paper prints `sum_ijk sum_(a>=b>=c)`. PySCF’s `ccsd_t_slow.py` '
        'explicitly identifies this as an error and states that the domain '
        'should be `[ia] >= [jb] >= [kc]`. The verifier uses that corrected '
        'compound-root domain. One repeated compound pair has weight `1/2`, '
        'three equal compound roots have weight `1/6`, and all other roots '
        'have weight one.',
        '',
        'The paper also prints a separate `a=b` or `b=c` factor-of-three '
        'sentence. That virtual-index rule is recorded in `validation.json`, '
        'but is not applied to the corrected compound-root loop. The corrected '
        'compound multiplicities above are the ones that agree with PySCF’s '
        'reference implementation; applying the printed virtual-index rule '
        'to the corrected roots does not.',
        '',
        '### Packed compound-root energy',
        '',
        'The literal `T.energy` contraction is `o^3*v^3`. The paper’s printed '
        'Eq. (1) root rule (`sum_ijk sum_{a>=b>=c}` with a factor 3) is not '
        'used; PySCF’s reference implementation corrects the domain to the '
        'compound roots `[ia]>=[jb]>=[kc]`. With `N=o*v`, the number of such '
        'roots is `N(N+1)(N+2)/6`. At `o=5,v=19`, `N=95` and the packed '
        'contraction has `95*96*97/6 = 147440` MACs instead of `857375`.',
        '',
        'The packed row is `A[P], B[P] -> E`, where `P` is one packed '
        'compound-root index, `A=W+V`, and `B=R[W]*D*w` (the root weights are '
        'folded into `B`). It is the only energy row; its `also_equations` '
        'field records the dense literal `ijkabc,ijkabc->` that it lowers. '
        'The `Pair extents` column is `P=ov(ov+1)(ov+2)/6`.',
        '',
        'The connected and disconnected rows are the leading '
        '`o^3*v^4`, `o^4*v^3`, and `o^3*v^3` contractions. They are not '
        'reduced by the S3 output symmetry of `W`/`V`: computing the '
        'symmetrized `W`/`V` at all roots still requires the full base arrays. '
        'The symmetry reduces the final `W`/`V` storage and the Eq. (1) energy '
        'loop, which is the packed `T.energy.root` row. The paper’s FPO count '
        '`o^3*v^4 + o^4*v^3` is consistent with this.',
        '',
        '### Relation to PySCF optimized ccsd_t.py',
        '',
        'PySCF’s optimized `ccsd_t.py` does not evaluate the corpus’s three base '
        '6-index contractions separately. It loops over virtual triples '
        '`a>=b>=c` (`prange_tril`, `_ccsd_t_gen_jobs`) and point-group irrep '
        'blocks, and `contract6`/`get_wv` build the connected and disconnected '
        '`o^3` arrays for each triple. `add_and_permute` and '
        '`_ccsd_t_get_energy` then form `R[W]` and the energy. So the '
        'connected/disconnected work is fused and packed over virtual indices '
        'and irreps, not over the corpus’s `iabf,kjcf->ijkabc` equations. The '
        'paper does not describe this packing, so the corpus keeps the '
        'literal base rows and does not import the C kernel’s virtual-triple '
        'schedule.',
        '',
        '### Revision note (2026-11-09)',
        '',
        'The final energy was previously declared only as the full '
        '`ijkabc,ijkabc->` contraction, with the corrected root domain in '
        'metadata. It is now represented only by the packed `P,P->` row '
        '(`T.energy.root`); the dense literal `ijkabc,ijkabc->` is recorded '
        'in `also_equations`. The table also carries explicit `Pair extents`, '
        '`Exact MACs`, and `Ref. MACs` columns.',
        '',
        '### Revision note (2026-11-08)',
        '',
        'The earlier inferred six-case route and the subsequently attempted '
        'Watts spin-orbital route have been removed from the generated corpus. '
        'Scuseria supplies one disconnected binary with coefficient `1/2`, '
        'not three independently selected disconnected cases.',
        '',
        '## Indices and conventions',
        '',
        '- `i,j,k,m`: occupied spatial orbitals, extent `o`.',
        '- `a,b,c,f`: virtual spatial orbitals, extent `v`.',
        '- `(ia,bf)` is stored as `iabf`; `(ia,jm)` as `iajm`; `(ia,jb)` as `iajb`.',
        '- `t1[i,a]=t_i^a`; `t2[i,j,a,b]=t_ij^ab`.',
        '- These are ordinary four-index chemists’ ERIs. No auxiliary index, '
        'DF factor, RI metric, or `naux` row occurs.',
        '- `P` (packed energy row): one corrected compound root '
        '`[ia]>=[jb]>=[kc]`, extent `ov(ov+1)(ov+2)/6`.',
        '- `A_domains`, `B_domains`, and `C_domains` specify every index class; '
        'the shapes are symbolic extents. The energy output is scalar.',
        '',
        '## Scaling and ordering',
        '',
        'MACs are the product of all distinct index extents in each literal '
        'einsum, counting one MAC per free/summed index tuple. Coefficients, '
        'permutations, root weights, and denominator operations do not change '
        'that count. The connected terms scale as `o^3*v^4` and `o^4*v^3`; '
        'the disconnected base contraction scales as `o^3*v^3`. The packed '
        'energy row uses the exact corrected-root count '
        '`ov(ov+1)(ov+2)/6`; `Exact MACs` and `Ref. MACs` give the explicit '
        'formula and the integer at `o=5,v=19`.',
        '',
        'The sequence uses total degree descending, occupied exponent ascending, '
        'auxiliary exponent descending, virtual exponent descending, then case '
        'id. It is a formal scaling order, not a timing ranking.',
        '',
        f'Case census by stage: {dict(stage_counts)}.',
        '',
        '## Full corpus, largest formal scaling to smallest',
        '',
        '| Seq | Case | Stage | Printed source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |',
        '|---:|---|---|---|---|---|---|---:|---:|',
    ]
    for sequence, case in enumerate(ordered, 1):
        bare = case['packed_equation'] or case['equation']
        pair_extents = case['pair_extents'] or '—'
        lines.append(f"| {sequence} | `{case['case_id']}` | {case['stage']} | "
                     f"{case['source']} | `{bare}` | {pair_extents} | "
                     f"`{case['macs_exact']}` | `{case['macs_ref']}` | "
                     f"{case['coefficient']} |")
    lines += [
        '',
        'The `paper_term` column records the expression transcribed for each '
        'row. `transform` and `permutation` record non-binary operations and '
        'the corrected Eq. (1) evaluation domain. `Pair extents`, '
        '`Exact MACs`, and `Ref. MACs` give the explicit formulas and the '
        'integer count at `o=5,v=19`.',
        '',
        '## Verification',
        '',
        '`verify_paper_route.py` evaluates the four literal calls above plus '
        'the packed corrected-root energy reduction with conventional '
        'four-index ERIs and compares against both '
        '`pyscf.cc.ccsd_t_slow` and optimized `pyscf.cc.ccsd_t`. PySCF supplies '
        'only the reference energies and the documented Eq. (1) correction; it '
        'does not select corpus contractions. No density-fitted objects are used.',
        '',
        f"The test is H2O/cc-pVDZ with `o={dimensions['o']}`, `v={dimensions['v']}` "
        f"and PySCF {validation['pyscf']}, using canonical closed-shell RHF.",
        '',
        f"- Random-amplitude errors versus slow/fast PySCF: "
        f"{random['paper_vs_slow_absdiff']:.3e} / {random['paper_vs_fast_absdiff']:.3e} hartree.",
        f"- Converged-amplitude errors versus slow/fast PySCF: "
        f"{converged['paper_vs_slow_absdiff']:.3e} / {converged['paper_vs_fast_absdiff']:.3e} hartree.",
        f"- Converged total energy difference: {converged['total_energy_absdiff']:.3e} hartree.",
        f"- CCSD converged: {converged['pyscf_ccsd_converged']}.",
        f"- Corrected-root energy check (verifier-only): random "
        f"{validation['corrected_root_energy']['random_vs_full_absdiff']:.3e} / "
        f"converged {validation['corrected_root_energy']['converged_vs_full_absdiff']:.3e} hartree.",
        f"- Corrected root count: {validation['corrected_root_energy']['root_count']} "
        f"(dense `o^3*v^3` = {validation['dimensions']['o']**3 * validation['dimensions']['v']**3}).",
        '',
        'Reproduce verification and corpus generation through Slurm:',
        '',
        '```bash',
        'sbatch --wait --job-name=scuseria_t --partition=pyscf \\',
        '  --nodes=1 --ntasks=1 --cpus-per-task=1 --time=00:20:00 \\',
        '  --wrap="env -u PYTHONPATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \\',
        '  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\',
        '  VECLIB_MAXIMUM_THREADS=1 \\',
        '  /home/smalloperator/miniconda3/envs/chem-bench/bin/python \\',
        f'  {BASE / "verify_paper_route.py"} && \\',
        '  env -u PYTHONPATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \\',
        '  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\',
        '  VECLIB_MAXIMUM_THREADS=1 \\',
        '  /home/smalloperator/miniconda3/envs/chem-bench/bin/python \\',
        f'  {BASE / "build_corpus.py"}"',
        '```',
        '',
        '`build_corpus.py` AST-parses the verified paper function and requires '
        'exact coverage of its four literal einsums, and separately declares '
        'the packed `P,P->` row. It also checks the supplied Scuseria PDF hash, '
        'corrected-root metadata, non-DF validation status, and absence of '
        'auxiliary indices. No performance benchmark was run.',
        '',
    ]
    (BASE / 'CORPUS.md').write_text('\n'.join(lines))
    print(f'Wrote {len(ordered)} cases covering {len(actual)} literal paper contractions')
    print('Stages:', dict(stage_counts))


if __name__ == '__main__':
    main()
