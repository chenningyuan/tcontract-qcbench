#!/usr/bin/env python3
import ast
import csv
import json
from collections import Counter
from pathlib import Path

# Packed pair-index kinds.  A label whose domain is one of these stands for a
# packed pair of the base index, not a single orbital.
#   oroot:   occupied pair u>v   extent o(o-1)/2
#   osym:    occupied pair u>=v  extent o(o+1)/2
#   vroot:   virtual pair x>y    extent v(v-1)/2
#   vsym:    virtual pair a>=b   extent v(v+1)/2
#   ao_root: AO pair mu>nu       extent ao(ao-1)/2
PACKED = {
    'oroot': ('o', 2, 'root'),
    'osym': ('o', 2, 'sym'),
    'vroot': ('v', 2, 'root'),
    'vsym': ('v', 2, 'sym'),
    'ao_root': ('ao', 2, 'root'),
}

# Affine domains (spec §3): named multiples of a base extent, not extent-block
# columns.  A label of an affine domain counts as its base domain to the base
# power in degree/*_exponent; `macs` keeps the affine name.
#   nso: spinor-AO basis  extent 2*ao  counts as ao^1
AFFINE = {
    'nso': ('ao', 1, '2*ao'),
}


def _extent_expr(domain):
    # Explicit pair formulas: the +1/-1 depends on the symmetry.
    if domain == 'oroot':
        return '(o(o-1)/2)'
    if domain == 'osym':
        return '(o(o+1)/2)'
    if domain == 'vroot':
        return '(v(v-1)/2)'
    if domain == 'vsym':
        return '(v(v+1)/2)'
    if domain == 'ao_root':
        return '(ao(ao-1)/2)'
    if domain in AFFINE:
        return f'({AFFINE[domain][2]})'
    return domain


def reference_dims(validation):
    """Reference extents from a validation.json dict (or its path): apply the
    verifier aliases (`nocc`/`nao`) and drop call metadata (`nk`, `nw`)."""
    if not isinstance(validation, dict):
        validation = json.loads(Path(validation).read_text())
    alias = {'nocc': 'o', 'nao': 'ao'}
    drop = {'nk', 'nw'}
    dims = validation.get('dimensions') or {}
    return {alias.get(k, k): v for k, v in dims.items() if k not in drop}


class Corpus:
    def __init__(self, domains, extents=('ao', 'o', 'v', 'naux'),
                 reference=None):
        self.domains = domains
        self.extents = extents
        self.reference = reference or {}
        self.cases = []

    def _ref_value(self, domain):
        if domain in PACKED:
            base, _, kind = PACKED[domain]
            n = self.reference.get(base)
            if n is None:
                return None
            return n * (n - 1) // 2 if kind == 'root' else n * (n + 1) // 2
        if domain in AFFINE:
            if self.reference.get(domain) is not None:
                return self.reference[domain]
            base = self.reference.get(AFFINE[domain][0])
            return None if base is None else 2 * base
        return self.reference.get(domain)

    def add(self, case_id, stage, source, paper_term, equation,
            coefficient='+1', transform='', overrides=None, aliases='',
            source_detail='', domain='',
            packed='', packed_equation='', macs_exact=None, macs_ref=None):
        domain_map = self.domains if overrides is None else self.domains | overrides
        left, output = equation.split('->')
        operands = left.split(',')
        if len(operands) != 2:
            raise ValueError(f'{case_id}: not a two-input contraction')
        a, b = operands
        labels = []
        for item in (a, b, output):
            for label in item:
                if label not in labels:
                    labels.append(label)
        unknown = set(labels) - set(domain_map)
        if unknown:
            raise ValueError(f'{case_id}: unknown labels {unknown}')

        domain_order = []
        counts = Counter()
        exponents = {name: 0 for name in self.extents}
        for label in labels:
            d = domain_map[label]
            if d == 'component':
                continue
            if d not in domain_order:
                domain_order.append(d)
            counts[d] += 1
            if d in PACKED:
                base, exponent, _ = PACKED[d]
                exponents[base] += exponent
            elif d in AFFINE:
                base, exponent, _ = AFFINE[d]
                exponents[base] += exponent
            else:
                exponents[d] += 1
        unmapped = [d for d in counts
                    if d not in self.extents and d not in PACKED
                    and d not in AFFINE]
        if unmapped:
            raise ValueError(f'{case_id}: domains outside the extent block, '
                             f'packed map, and affine map: {sorted(unmapped)}')

        # Dense domains keep the extent-block order; packed and affine domains
        # follow in first-appearance order.
        ordered_domains = [d for d in self.extents if counts.get(d)]
        ordered_domains += [d for d in domain_order if d not in self.extents]

        def _powers(domains, fn):
            parts = []
            for d in domains:
                n = counts[d]
                symbol = fn(d)
                if n == 1:
                    parts.append(symbol)
                elif symbol.isidentifier():
                    parts.append(f'{symbol}^{n}')
                elif symbol.startswith('(') and symbol.endswith(')'):
                    parts.append(f'{symbol}^{n}')
                else:
                    parts.append(f'({symbol})^{n}')
            return '*'.join(parts) or '1'

        macs = _powers(ordered_domains, lambda d: d)
        if macs_exact is None:
            macs_exact = _powers(ordered_domains, _extent_expr)
        if macs_ref is None:
            product = 1
            missing = False
            for d in ordered_domains:
                value = self._ref_value(d)
                if value is None:
                    missing = True
                    break
                product *= value ** counts[d]
            macs_ref = '' if missing else str(product)
        packed_labels = [(label, domain_map[label]) for label in labels
                         if domain_map[label] in PACKED]
        pair_extents = ', '.join(
            f"{label}={_extent_expr(d)[1:-1]}" for label, d in packed_labels)

        contracted = []
        for label in a + b:
            if label not in output and label in a and label in b and label not in contracted:
                contracted.append(label)
        self.cases.append({
            'case_id': case_id, 'stage': stage, 'source': source,
            'source_detail': source_detail, 'paper_term': paper_term,
            'equation': equation,
            'A_indices': a, 'A_domains': ','.join(f'{x}:{domain_map[x]}' for x in a),
            'A_shape': ','.join(domain_map[x] for x in a),
            'B_indices': b, 'B_domains': ','.join(f'{x}:{domain_map[x]}' for x in b),
            'B_shape': ','.join(domain_map[x] for x in b),
            'C_indices': output,
            'C_domains': ','.join(f'{x}:{domain_map[x]}' for x in output) or 'scalar',
            'C_shape': ','.join(domain_map[x] for x in output) or 'scalar',
            'summed_indices': ''.join(contracted),
            'summed_domains': ','.join(f'{x}:{domain_map[x]}' for x in contracted),
            'index_domains': ','.join(f'{x}:{domain_map[x]}' for x in labels),
            'coefficient': coefficient, 'transform': transform,
            'domain': domain,
            'packed': packed, 'packed_equation': packed_equation,
            'pair_extents': pair_extents,
            'also_equations': aliases, 'macs': macs,
            'macs_exact': macs_exact, 'macs_ref': macs_ref,
            'degree': sum(exponents.values()),
            **{f'{name}_exponent': exponents[name] for name in self.extents},
        })

    def ordered(self):
        return sorted(self.cases, key=lambda case: (
            -case['degree'], case.get('o_exponent', 0),
            -case.get('naux_exponent', 0), -case.get('ao_exponent', 0),
            case['case_id']))

    def write_csv(self, path):
        path = Path(path)
        fields = ['sequence', 'case_id', 'stage', 'source', 'source_detail',
                  'paper_term', 'equation',
                  'A_indices', 'A_domains', 'A_shape', 'B_indices', 'B_domains',
                  'B_shape', 'C_indices', 'C_domains', 'C_shape', 'summed_indices',
                  'summed_domains', 'index_domains', 'coefficient', 'transform',
                  'domain', 'packed', 'packed_equation', 'pair_extents',
                  'also_equations', 'macs', 'macs_exact', 'macs_ref',
                  'degree',
                  *[f'{name}_exponent' for name in self.extents]]
        with path.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for sequence, case in enumerate(self.ordered(), 1):
                writer.writerow({'sequence': sequence, **case})

    def markdown_table(self):
        lines = ['| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |',
                 '|---:|---|---|---|---|---|---|---:|---:|']
        for sequence, case in enumerate(self.ordered(), 1):
            source = case['source']
            if case['source_detail']:
                source = f"{source}<br>*{case['source_detail']}*"
            bare = case['packed_equation'] or case['equation']
            pair_extents = case['pair_extents'] or '—'
            lines.append(f"| {sequence} | `{case['case_id']}` | {case['stage']} | "
                         f"{source} | `{bare}` | {pair_extents} | "
                         f"`{case['macs_exact']}` | "
                         f"`{case['macs_ref'] or '—'}` | {case['coefficient']} |")
        return '\n'.join(lines)


def literal_equations(path, functions=None):
    tree = ast.parse(Path(path).read_text())
    if functions is not None:
        nodes = [node for node in tree.body
                 if isinstance(node, ast.FunctionDef) and node.name in functions]
    else:
        nodes = [tree]
    equations = []
    for root in nodes:
        for node in ast.walk(root):
            if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                    and node.func.attr == 'einsum' and node.args
                    and isinstance(node.args[0], ast.Constant)):
                equations.append(node.args[0].value)
    return equations


def assert_exact_coverage(cases, equations, extra_equations=()):
    """The literal route must be covered exactly.

    ``extra_equations`` are the packed S/A equations of Eqs. (30) and (32);
    they are not part of the literal AST route but are declared explicitly.
    """
    expected = Counter()
    extras = Counter()
    for case in cases:
        if case['stage'] == 'optimized':
            extras[case['equation']] += 1
            alias_bucket = expected
        else:
            expected[case['equation']] += 1
            alias_bucket = expected
        for alias in case.get('also_equations', '').split('|'):
            if '->' in alias:
                alias_bucket[alias] += 1
    actual = Counter(equations)
    if expected != actual:
        raise AssertionError(('literal route mismatch', actual - expected,
                              expected - actual))
    declared = Counter(extra_equations)
    if extras != declared:
        raise AssertionError(('optimized route mismatch', extras - declared,
                              declared - extras))
