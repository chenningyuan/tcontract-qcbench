"""The generator's normative constants, read from generator_contract.json.

One owner: the corpus keeps `generator_contract.json` beside this module and
Python reads it here (`rng.py` takes the Philox constants and the stream
label, `scope.py` the quantile levels and the denormal floor); the tcontract-rs
harness vendors the same file and reads the same bytes, so no constant is
kept in two places.  Nothing in the contract is derived from the manifest, so
the manifest can be built while the contract is read.  The citation and the
prose that go with the constants are not here: they are in the provenance
artifact (`zqcbench_seed_provenance.json`).
"""

import json
from pathlib import Path

SCHEMA = 'zqcbench-generator-contract/1'
CONTRACT = Path(__file__).resolve().parent / 'generator_contract.json'


def load(path=CONTRACT):
    """The contract a file states, refused unless it is of this schema and complete."""
    with open(path, encoding='utf-8') as handle:
        contract = json.load(handle)
    if contract.get('schema') != SCHEMA:
        raise ValueError('%s states schema %r, not %s' % (path, contract.get('schema'), SCHEMA))
    for key in ('id', 'stream_label', 'philox'):
        if key not in contract['generator']:
            raise ValueError('%s: the generator states no %s' % (path, key))
    philox = contract['generator']['philox']
    if sorted(philox) != ['multipliers', 'rounds', 'weyl'] or len(philox['multipliers']) != 2 \
            or len(philox['weyl']) != 2:
        raise ValueError('%s: the Philox constants are not two multipliers, two Weyl constants '
                         'and the round count' % path)
    levels = contract['quantile_levels']
    if levels != sorted(levels) or levels[0] != 0.0 or levels[-1] != 1.0:
        raise ValueError('%s: the quantile levels are not a rising list from 0 to 1' % path)
    if int(contract['denormal']['floor_log2']) != contract['denormal']['floor_log2']:
        raise ValueError('%s: the denormal floor exponent is not an integer' % path)
    return contract


CONTRACT_DATA = load()
