#!/usr/bin/env python3
import ast
import csv
from collections import Counter
from pathlib import Path


class Corpus:
    def __init__(self, domains, extents=('ao', 'o', 'v', 'naux')):
        self.domains = domains
        self.extents = extents
        self.cases = []

    def add(self, case_id, stage, source, paper_term, equation,
            coefficient='+1', transform='', overrides=None, aliases=''):
        domain = self.domains if overrides is None else self.domains | overrides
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
        unknown = set(labels) - set(domain)
        if unknown:
            raise ValueError(f'{case_id}: unknown labels {unknown}')
        counts = Counter(domain[label] for label in labels
                         if domain[label] != 'component')
        exponents = {name: counts[name] for name in self.extents}
        parts = []
        for name in self.extents:
            exponent = exponents[name]
            if exponent == 1:
                parts.append(name)
            elif exponent:
                parts.append(f'{name}^{exponent}')
        contracted = []
        for label in a + b:
            if label not in output and label in a and label in b and label not in contracted:
                contracted.append(label)
        self.cases.append({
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
            'also_equations': aliases, 'macs': '*'.join(parts) or '1',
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
        fields = ['sequence', 'case_id', 'stage', 'source', 'paper_term', 'equation',
                  'A_indices', 'A_domains', 'A_shape', 'B_indices', 'B_domains',
                  'B_shape', 'C_indices', 'C_domains', 'C_shape', 'summed_indices',
                  'summed_domains', 'index_domains', 'coefficient', 'transform',
                  'also_equations', 'macs', 'degree',
                  *[f'{name}_exponent' for name in self.extents]]
        with path.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for sequence, case in enumerate(self.ordered(), 1):
                writer.writerow({'sequence': sequence, **case})

    def markdown_table(self):
        lines = ['| Seq | Case | Source | Bare binary | MACs | Coeff. |',
                 '|---:|---|---|---|---|---:|']
        for sequence, case in enumerate(self.ordered(), 1):
            lines.append(f"| {sequence} | `{case['case_id']}` | {case['source']} | "
                         f"`{case['equation']}` | `{case['macs']}` | {case['coefficient']} |")
        return '\n'.join(lines)


def literal_equations(path):
    tree = ast.parse(Path(path).read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == 'einsum' and node.args
                and isinstance(node.args[0], ast.Constant)):
            equations.append(node.args[0].value)
    return equations


def assert_exact_coverage(cases, equations):
    expected = Counter()
    for case in cases:
        expected[case['equation']] += 1
        for alias in case.get('also_equations', '').split('|'):
            if '->' in alias:
                expected[alias] += 1
    actual = Counter(equations)
    if expected != actual:
        raise AssertionError((actual - expected, expected - actual))
