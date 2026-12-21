#!/usr/bin/env python3
"""Counter-based random words for the ZQCBench seed generator.

A seeded operand must be computable slab by slab, on any thread count, by any
engine, and still be the same array bit for bit.  That rules out sequential
generators, whose output depends on where the stream was split: the probe-tag
streams of make_variants.py changed values with the thread count.  This module
provides Philox4x64-10 instead, a counter-based generator in which every
element is a pure function of its own index:

    Salmon, Moraes, Dror and Shaw, "Parallel random numbers: as easy as 1, 2,
    3", Proceedings of the International Conference for High Performance
    Computing, Networking, Storage and Analysis, 2011, doi:10.1145/2063384.2063405.

The normative algorithm is the reference implementation `philox_reference`
below, written in integer arithmetic only, so that a port to another language
can follow it line by line.  The multipliers, the Weyl constants and the round
are those of the reference implementation Random123 v1.14.0 (D. E. Shaw
Research, include/Random123/philox.h, which carries the paper's values; the
key is advanced before every round but the first).  They are not taken from
this text alone: verify_generator.py checks `philox_reference`, a separate
big-integer implementation of the definition and NumPy's own Philox against
the known-answer vectors that Random123 publishes (tests/kat_vectors), and
then against each other on sampled keys and indices; `words` asserts NumPy
against `philox_reference` on a probe of every key and index range before the
fast path is used.

One element is one counter.  Element `j` at rejection attempt `r` uses the
counter (j, r, 0, 0) and gets the four output words w0..w3.  The key is the
first 128 bits of SHA-256 of a versioned label:

    key(base_seed, tensor_id) = SHA-256("zqcbench-seed/1|" + str(base_seed)
                                         + "|" + tensor_id)[0:16], little-endian

so a tensor's stream depends on nothing but the base seed and its stable id:
not on its extents, layout, dtype, the corpus row that uses it, or the order
and size of the slabs it is generated in.

`exp2` is a libm-free 2**y for the generator: it uses only +, -, *, / and exact
exponent scaling, because libm's exp2/log2 may differ in the last bit between
platforms, which would make the "same" seed differ between engines.
"""

import hashlib
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from contract import CONTRACT_DATA   # noqa: E402  (the one owner of the constants)

# The stream label and the Philox constants are the contract's
# (generator_contract.json), read here and by the Rust port from the same bytes.
STREAM_LABEL = CONTRACT_DATA['generator']['stream_label']
PHILOX_M = tuple(int(x, 16) for x in CONTRACT_DATA['generator']['philox']['multipliers'])
PHILOX_W = tuple(int(x, 16) for x in CONTRACT_DATA['generator']['philox']['weyl'])
PHILOX_ROUNDS = int(CONTRACT_DATA['generator']['philox']['rounds'])

_U64 = np.uint64
_MASK32 = _U64(0xFFFFFFFF)
_SHIFT32 = _U64(32)
_M0, _M1 = (_U64(x) for x in PHILOX_M)
_LN2 = float.fromhex('0x1.62e42fefa39efp-1')             # ln 2, correctly rounded
_EXP2_TERMS = 12                                          # e^z = sum_{k<12} z^k/k!, |z| <= ln2/4
_EXP2_COEF = np.array([1.0 / math.factorial(k) for k in range(_EXP2_TERMS)])


def _mulhilo(a, b):
    """(high, low) 64-bit halves of the 128-bit product of two uint64 arrays."""
    a_lo, a_hi = a & _MASK32, a >> _SHIFT32
    b_lo, b_hi = b & _MASK32, b >> _SHIFT32
    ll, lh, hl, hh = a_lo * b_lo, a_lo * b_hi, a_hi * b_lo, a_hi * b_hi
    mid = (ll >> _SHIFT32) + (lh & _MASK32) + (hl & _MASK32)
    high = hh + (lh >> _SHIFT32) + (hl >> _SHIFT32) + (mid >> _SHIFT32)
    low = ((mid & _MASK32) << _SHIFT32) | (ll & _MASK32)
    return high, low


def philox_reference(counter, key):
    """Philox4x64-10 in integer arithmetic: the definition of the stream.

    `counter` is four uint64 arrays (or scalars) c0..c3 of one shape and `key`
    two uint64 scalars k0, k1.  Returns the four output arrays.  One round is
        hi0, lo0 = mulhilo(M0, c0);  hi1, lo1 = mulhilo(M1, c2)
        out = (hi1 ^ c1 ^ k0, lo1, hi0 ^ c3 ^ k1, lo0)
    with the key advanced by the Weyl constants before every round but the
    first.
    """
    ctr = [np.asarray(c, dtype=_U64) + np.zeros(1, dtype=_U64) for c in counter]
    k0, k1 = _U64(key[0]) + np.zeros(1, dtype=_U64), _U64(key[1]) + np.zeros(1, dtype=_U64)
    for rnd in range(PHILOX_ROUNDS):
        if rnd:
            k0 = k0 + _U64(PHILOX_W[0])
            k1 = k1 + _U64(PHILOX_W[1])
        hi0, lo0 = _mulhilo(ctr[0], _M0)
        hi1, lo1 = _mulhilo(ctr[2], _M1)
        ctr = [hi1 ^ ctr[1] ^ k0, lo1, hi0 ^ ctr[3] ^ k1, lo0]
    return ctr


def tensor_key(base_seed, tensor_id):
    """The 128-bit Philox key of a tensor as a (2,) uint64 array, little-endian."""
    label = '%s|%s|%s' % (STREAM_LABEL, base_seed, tensor_id)
    return np.frombuffer(hashlib.sha256(label.encode('utf-8')).digest()[:16], dtype='<u8').copy()


def _indices(j0, count):
    """uint64 indices j0 .. j0+count-1, wrapping at 2**64 like the counter."""
    return np.arange(count, dtype=np.uint64) + np.uint64(j0)


def _reference_words(key, j0, count, attempt):
    zeros = np.zeros(count, dtype=_U64)
    return np.stack(philox_reference([_indices(j0, count), np.full(count, attempt, dtype=_U64),
                                      zeros, zeros], [int(key[0]), int(key[1])]), axis=1)


def _numpy_words(key, j0, count, attempt):
    # NumPy's Philox advances its 256-bit counter by one before the first
    # block, so a state set to the counter (j0, attempt, 0, 0) minus one starts
    # with the words of (j0, attempt, 0, 0).  Key and counter go in as uint64
    # arrays: a list would be read as signed integers.
    start = (j0 + (attempt << 64) - 1) % 2 ** 256
    counter = np.array([(start >> (64 * word)) & 0xFFFFFFFFFFFFFFFF for word in range(4)],
                       dtype=_U64)
    bitgen = np.random.Philox(key=key, counter=counter)
    return bitgen.random_raw(4 * count).reshape(count, 4)


def words(key, j0, count, attempt=0):
    """The four Philox words of the contiguous canonical indices j0 .. j0+count-1.

    Returns a (count, 4) uint64 array: row i holds w0..w3 of index j0+i at
    rejection attempt `attempt`.  It is the fast path when NumPy's Philox is
    available, and asserts against the reference implementation on a probe
    before it is trusted.  A range that crosses 2**64 is defined by the
    reference implementation alone, as the counter wraps.
    """
    if count <= 0:
        return np.zeros((0, 4), dtype=_U64)
    if not hasattr(np.random, 'Philox') or j0 + count > 2 ** 64:
        return _reference_words(key, j0, count, attempt)
    positions = (0,) if count == 1 else (0, 1, count - 1)
    probe = np.array(positions, dtype=np.uint64) + np.uint64(j0)
    zeros = np.zeros(len(positions), dtype=_U64)
    expect = np.stack(philox_reference([probe, np.full(len(positions), attempt, dtype=_U64),
                                        zeros, zeros], [int(key[0]), int(key[1])]), axis=1)
    got = _numpy_words(key, int(j0), count, int(attempt))
    if np.array_equal(got[list(positions)], expect):
        return got
    raise AssertionError('NumPy Philox disagrees with the reference Philox implementation '
                         'for key %s at index %d, attempt %d; compare against Random123 '
                         'before using the seed generator' % (key.tolist(), j0, attempt))


def words_at(key, indices, attempt=0):
    """The four Philox words of the scattered uint64 `indices` at one attempt.

    The reference implementation on an arbitrary index array; it agrees with
    `words` index for index, which verify_generator.py checks.
    """
    indices = np.asarray(indices, dtype=np.uint64)
    zeros = np.zeros(indices.shape, dtype=_U64)
    return np.stack(philox_reference([indices, zeros + _U64(attempt), zeros, zeros],
                                     [int(key[0]), int(key[1])]), axis=1)


def exp2(y):
    """2**y for float64 y in [-1022, 1024), without libm, to a few ulp.

    y = n + f with n = floor(y) and f in [0, 1).  2**f is exp(f ln 2): the
    argument is divided by 4 so that it is at most ln 2 / 4, the exponential
    is the degree-11 Taylor polynomial in Horner form (truncation error below
    2^-58 there, below 2^-56 after the two squarings), and two squarings
    restore 2**f.  With the rounding of the evaluation the result is within
    6 ulp of a libm exp2 (largest relative deviation 8.9e-16 on [-511, 6];
    check_exp2 in verify_generator.py measures it).  The final scaling by
    2**n is exact because the results stay normal.
    """
    y = np.asarray(y, dtype=np.float64)
    n = np.floor(y)
    z = (y - n) * (_LN2 / 4.0)
    out = np.full(y.shape, _EXP2_COEF[-1], dtype=np.float64)
    for coef in _EXP2_COEF[-2::-1]:
        out = out * z + coef
    out = out * out
    out = out * out
    return np.ldexp(out, n.astype(np.int64))


if __name__ == '__main__':
    key = tensor_key(20261128, 'example')
    print('key', key.tolist())
    print(words(key, 0, 4))
