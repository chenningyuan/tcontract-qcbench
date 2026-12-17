"""A row's numbers, derived from its equation, index domains and system extents.

The selection (corpus/selection/build_selection.py, `cost_row`) computes a
row's operand bytes, footprint, peak and GEMM sides the same way from the
row's cases.csv line.  build_manifest.py derives them here from the runtime
manifest's own fields and refuses to build unless they equal the selection's,
so neither artifact carries them: every check that states a row's numbers
derives them here from the runtime manifest and compares them with the
selection (corpus/selection/selection.csv), and the harness derives what it
reports the same way (its `mnk` and footprint) rather than reading them.

Roles of a label (corpus/selection_rules.md section 3.1): `M` in A and C only,
`N` in B and C only, `K` in A and B (contracted), `B` in all three (a batch
index), `S` in one operand only (summed inside it).  A scalar output is the
empty index string and has one element.

Peak counts the output's storage twice, as the selection defines it: the
operands, and the output once more as the engine's own buffer beside the
caller's (`peak = footprint + c`).
"""

import math

BYTES_PER_ELEMENT = 16          # complex128: the suite's canonical storage


def sides(equation):
    """(A, B, C) index strings of `A,B->C`; C is '' for a scalar output."""
    left, right = equation.split('->')
    a, b = left.split(',')
    return a, b, right


def extents_by_label(index_domains, base):
    """label -> extent, from `label:domain` parts and the system's extents."""
    out = {}
    for part in index_domains.split(','):
        label, domain = part.split(':', 1)
        if domain not in base:
            raise ValueError('domain %r of label %s has no extent in the reference system'
                             % (domain, label))
        out[label] = int(base[domain])
    return out


def roles(a, b, c):
    """label -> role letter, labels in first-occurrence order of A + B + C."""
    out = {}
    for label in dict.fromkeys(a + b + c):
        in_a, in_b, in_c = label in a, label in b, label in c
        count = in_a + in_b + in_c
        out[label] = ('S' if count == 1 else 'B' if count == 3
                      else 'K' if in_a and in_b else 'M' if in_a else 'N')
    return out


def row_numbers(equation, index_domains, base, bytes_per_element=BYTES_PER_ELEMENT):
    """The selection's numbers of one row, from its equation, domains and extents."""
    a, b, c = sides(equation)
    extents = extents_by_label(index_domains, base)
    role = roles(a, b, c)
    if any(label not in extents for label in role):
        raise ValueError('a label of %s has no index domain' % equation)

    def elements(indices):
        return math.prod(extents[label] for label in dict.fromkeys(indices)) if indices else 1

    def side(letter):
        return math.prod(extents[label] for label in role if role[label] == letter)

    bytes_of = {name: elements(indices) * bytes_per_element
                for name, indices in zip('abc', (a, b, c))}
    footprint = sum(bytes_of.values())
    numbers = dict(a=bytes_of['a'], b=bytes_of['b'], c=bytes_of['c'],
                   footprint=footprint, peak=footprint + bytes_of['c'],
                   m=side('M'), n=side('N'), k=side('K'), batch=side('B'),
                   macs=math.prod(extents[label] for label in role))
    if not any(letter == 'S' for letter in role.values()):
        if numbers['macs'] != numbers['m'] * numbers['n'] * numbers['k'] * numbers['batch']:
            raise ValueError('%s: %d macs are not m*n*k*batch' % (equation, numbers['macs']))
    return numbers
