#!/usr/bin/env python3
"""The ZQCBench seed generator: one entry point for the L1 and L2 data paths.

    generate(tensor_id, extents, scope, base_seed, canonical_layout, dtype)

returns an array of `extents` whose every element is a pure function of the
base seed, the tensor id and the element's own index, distributed according to
the scope table `scope` (scope.scope_table / the seed manifest).  L1 calls it
with the reference extents of the manifest for the tensors that have no real
recording, L2 with the extents a solver produced; both get the same tensor,
the same stream and the same scope provenance, only the shape differs.

Element mapping (the definition a port implements; words are rng.words):

    u  = (w0 >> 11) 2**-53                        uniform in [0, 1)
    x  = 0                                         if u < zero_frac
    p  = (u - zero_frac) / (1 - zero_frac)
    y  = log2|x| on the piecewise-linear inverse CDF of the table:
         on [QLEV[i], QLEV[i+1]], y = q[i] + slope[i] (p - QLEV[i]) with
         q = abs_quantiles_log2 and slope[i] = (q[i+1] - q[i]) /
         (QLEV[i+1] - QLEV[i]), each slope formed once
    x  = 0                                         if y < -511 (FLOOR_EXP)
    m  = 2**y                                     (rng.exp2, in its stated order)
    exactly-real scope:    x = (-1)**(w1 & 1) m   (the sign is exactly +1 or -1)
    complex scope:         (a, b) = (2 u1 - 1, 2 u2 - 1), u1, u2 from w1 and
                           w2 as u from w0, drawn again from the words of
                           attempt 1, 2, ... while a*a + b*b is 0 or above 1
                           (a uniform point of the unit disk);
                           g = im_frac**2 / (1 - im_frac**2)
                           x = (m (a / n), m (g b / n)),  n = sqrt(a*a + (g b)*(g b))

Every expression is evaluated in float64 in the order it is written, each
operation rounded to nearest, and no fused multiply-add.  A port that groups
the operations differently -- (q[i+1] - q[i]) (p - QLEV[i]) as one product
before the division, m a as one product before the division by n, or g*g b*b
for (g b)*(g b) -- differs from this implementation in the last bit on a
fraction of the elements.  golden_generator.json is the acceptance test and
tells the two apart.

m is |x|: the table describes |x| (its quantiles, its maximum), so the drawn
modulus is the modulus of the element.  (The experimental fill of
make_variants.py scales a uniform phase by im_frac / sqrt(1 - im_frac**2)
instead, which moves |x| away from the table by up to that factor.)  Over the
disk the mean of (Im x / |x|)**2 is g / (1 + g) = im_frac**2, so a tensor's
||Im x|| / ||x|| is the table's im_frac in expectation; at im_frac 1/sqrt(2)
the direction is the uniform phase.  The phase of the recording is not
reproduced element by element: a mostly-real recording (small im_frac) gets
its imaginary norm from a few nearly imaginary elements among elements with
much smaller imaginary parts, and an exactly-real subset is not reproduced.

Denormal policy: the floor is on the drawn modulus.  An element whose modulus
falls below 2**-511 is an exact zero, both parts, so no product of two
generated moduli is denormal; a kept element may have one component below the
floor when its direction puts the modulus in the other component, and every
generated component is zero or a normal number (never denormal, inf or NaN).
scope.effective_zero_frac gives the zero fraction the floor adds to the
table's.

dtype: complex128 is the canonical storage.  float64 of an exactly-real scope
is bitwise the real part of the complex128 tensor.  float64 of a complex scope
is a declared lossy view: the same moduli and zeros with the sign rule of the
real case, no phase.

canonical_layout lists the logical axes slowest first in memory, as a
permutation of range(ndim); None is row-major in canonical axis order.  The
stream runs over the canonical axes, so the value at a logical index does not
depend on the layout, and the layout is applied by writing strided views.

Memory: the output array plus a few arrays of `chunk_elems` elements; slabs
are generated one at a time in place, in any order (threads may take disjoint
slabs), and nothing is written to disk.
"""

import numpy as np

try:
    from . import rng
    from .scope import FLOOR_EXP, ScopeSpec, effective_zero_frac
except ImportError:                       # run as a script: python3 corpus/seed_generator/...
    import rng
    from scope import FLOOR_EXP, ScopeSpec, effective_zero_frac

__all__ = ['generate', 'generate_range', 'generate_operands', 'allocate', 'ScopeSpec',
           'effective_zero_frac']

DTYPES = {'complex128': np.dtype('complex128'), 'c64': np.dtype('complex128'),
          'float64': np.dtype('float64'), 'f64': np.dtype('float64')}
DEFAULT_CHUNK_ELEMS = 1 << 18
_MAX_PHASE_ATTEMPTS = 256            # probability of reaching it: (1 - pi/4)**256 < 1e-169


def _dtype(dtype):
    try:
        name = np.dtype(dtype).name
    except TypeError:
        name = str(dtype)
    if name not in DTYPES:
        raise NotImplementedError(
            'dtype %r is not part of the seed contract; use complex128 (canonical) or float64 '
            '(exact for exactly-real scopes, a declared real view otherwise). A reduced-precision '
            'dtype needs its own rounding rule in the manifest first.' % (dtype,))
    return DTYPES[name]


def _layout(canonical_layout, ndim):
    if canonical_layout is None:
        return tuple(range(ndim))
    perm = tuple(int(axis) for axis in canonical_layout)
    if sorted(perm) != list(range(ndim)):
        raise ValueError('canonical_layout %r is not a permutation of the %d logical axes; '
                         'list the axes slowest first in memory, or pass None for row-major '
                         'canonical order.' % (canonical_layout, ndim))
    return perm


def allocate(shape, canonical_layout=None, dtype=np.complex128):
    """An array of `shape` stored with its logical axes in the order `canonical_layout`."""
    perm = _layout(canonical_layout, len(shape))
    stored = np.empty(tuple(shape[axis] for axis in perm), dtype=_dtype(dtype), order='C')
    return stored.transpose(np.argsort(perm))


def _target(shape, canonical_layout, dtype, out):
    if out is None:
        return allocate(shape, canonical_layout, dtype)
    if tuple(out.shape) != tuple(shape):
        raise ValueError('out has shape %s but the tensor has extents %s; allocate with '
                         'allocate(extents, canonical_layout, dtype) or pass out=None.'
                         % (tuple(out.shape), tuple(shape)))
    if out.dtype != dtype:
        raise ValueError('out has dtype %s but %s was requested; generate into an array of '
                         'the requested dtype.' % (out.dtype, dtype))
    if canonical_layout is not None and \
            out.strides != allocate(shape, canonical_layout, dtype).strides:
        raise ValueError('out is not stored in canonical_layout %r; allocate it with '
                         'allocate(extents, canonical_layout, dtype), or pass '
                         'canonical_layout=None to fill it in its own layout (the values do '
                         'not depend on the layout).' % (canonical_layout,))
    return out


def _slabs(shape, chunk_elems):
    """(view index, flat start, view shape) of C-order slabs of at most chunk_elems elements."""
    ndim = len(shape)
    suffix = [1] * (ndim + 1)
    for axis in range(ndim - 1, -1, -1):
        suffix[axis] = suffix[axis + 1] * shape[axis]
    if suffix[0] == 0:
        return
    if suffix[0] <= chunk_elems:
        yield (slice(None),) * ndim, 0, tuple(shape)
        return
    depth = min(axis for axis in range(1, ndim + 1) if suffix[axis] <= chunk_elems)
    split = depth - 1
    inner = suffix[depth]
    step = max(1, min(shape[split], chunk_elems // inner))
    lead = shape[:split]
    for lead_index in np.ndindex(lead):
        offset = sum(lead_index[axis] * suffix[axis + 1] for axis in range(split))
        for start in range(0, shape[split], step):
            take = min(step, shape[split] - start)
            index = lead_index + (slice(start, start + take),) + (slice(None),) * (ndim - split - 1)
            yield index, offset + start * inner, (take,) + shape[split + 1:]


def _uniform(word):
    return (word >> 11).astype(np.float64) * (2.0 ** -53)


def _modulus(words, spec):
    """The drawn modulus (0 where the element is zero) and its zero mask."""
    u = _uniform(words[:, 0])
    zero = u < spec.zero_frac
    p = (u - spec.zero_frac) / (1.0 - spec.zero_frac)
    seg = np.searchsorted(spec.qlev, p, side='right') - 1
    np.clip(seg, 0, spec.slope.size - 1, out=seg)
    y = spec.quantile_log2[seg] + spec.slope[seg] * (p - spec.qlev[seg])
    zero |= y < FLOOR_EXP
    return rng.exp2(y), zero


def _disk(key, j0, words):
    """(a, b): a uniform point of the open unit disk, by rejection from the square."""
    count = words.shape[0]
    a = 2.0 * _uniform(words[:, 1]) - 1.0
    b = 2.0 * _uniform(words[:, 2]) - 1.0
    radius2 = a * a + b * b
    point_a = np.empty(count, dtype=np.float64)
    point_b = np.empty(count, dtype=np.float64)
    keep = (radius2 > 0.0) & (radius2 <= 1.0)
    point_a[keep], point_b[keep] = a[keep], b[keep]
    retry = np.nonzero(~keep)[0]
    attempt = 1
    while retry.size:
        if attempt > _MAX_PHASE_ATTEMPTS:
            raise RuntimeError('the phase of %d elements was still rejected after %d draws; '
                               'this cannot happen under Philox (probability below 1e-169), '
                               'so the words are corrupted: check the Philox port against '
                               'rng.philox_reference.' % (retry.size, _MAX_PHASE_ATTEMPTS))
        again = rng.words_at(key, j0 + retry, attempt)
        a = 2.0 * _uniform(again[:, 1]) - 1.0
        b = 2.0 * _uniform(again[:, 2]) - 1.0
        radius2 = a * a + b * b
        keep = (radius2 > 0.0) & (radius2 <= 1.0)
        point_a[retry[keep]], point_b[retry[keep]] = a[keep], b[keep]
        retry = retry[~keep]
        attempt += 1
    return point_a, point_b


def _slab(key, j0, count, spec, dtype):
    if spec.all_zero:
        return np.zeros(count, dtype=dtype)
    words = rng.words(key, j0, count)
    modulus, zero = _modulus(words, spec)
    if spec.real_only or dtype == np.dtype('float64'):
        sign = 1.0 - 2.0 * (words[:, 1] & 1).astype(np.float64)
        values = modulus * sign
        if dtype == np.dtype('complex128'):
            values = values + 0j
    else:
        a, b = _disk(key, j0, words)
        scaled = spec.imag_weight * b
        norm = np.sqrt(a * a + scaled * scaled)
        values = modulus * (a / norm) + 1j * (modulus * (scaled / norm))
    values[zero] = 0
    return values


def generate_range(tensor_id, scope, base_seed, j0, count, dtype=np.complex128):
    """The values of the canonical index range j0 .. j0+count-1, as a flat array.

    This is the unit of work an engine may hand to a thread: ranges are
    independent, so disjoint ranges generated in any order, by any number of
    threads, concatenate to the same tensor as `generate` returns.
    """
    if count < 0 or j0 < 0:
        raise ValueError('generate_range takes a non-negative start %r and count %r.' % (j0, count))
    spec = scope if isinstance(scope, ScopeSpec) else ScopeSpec(scope)
    dtype = _dtype(dtype)
    if count == 0:
        return np.zeros(0, dtype=dtype)
    return _slab(rng.tensor_key(base_seed, tensor_id), int(j0), int(count), spec, dtype)


def generate(tensor_id, extents, scope, base_seed, canonical_layout=None,
             dtype=np.complex128, *, chunk_elems=DEFAULT_CHUNK_ELEMS, out=None):
    """A seeded tensor; see the module docstring for the definition.

    tensor_id         the stable id of the tensor, as in the manifest (a
                      k-point or call-site tensor carries its site in its id)
    extents           the extents in canonical axis order
    scope             the scope table (dict from the manifest) or a ScopeSpec
    base_seed         the base seed of the run; the stream is derived from it
                      and the tensor id, never from the extents
    canonical_layout  memory order of the logical axes, slowest first, or None
    dtype             complex128 (canonical) or float64
    chunk_elems       slab size; bounds the temporaries, not the values
    out               an array from allocate() to fill in place
    """
    if not isinstance(tensor_id, str) or not tensor_id:
        raise ValueError('tensor_id must be the non-empty stable id string of the manifest')
    shape = tuple(int(n) for n in extents)
    if not shape or any(n < 0 for n in shape):
        raise ValueError('extents %r are not a non-empty tuple of non-negative extents; pass '
                         'the extents in canonical axis order.' % (extents,))
    spec = scope if isinstance(scope, ScopeSpec) else ScopeSpec(scope)
    dtype = _dtype(dtype)
    _layout(canonical_layout, len(shape))
    if chunk_elems < 1:
        raise ValueError('chunk_elems must be at least 1; it is the slab size in elements.')
    target = _target(shape, canonical_layout, dtype, out)
    key = rng.tensor_key(base_seed, tensor_id)
    for index, j0, block in _slabs(shape, chunk_elems):
        count = int(np.prod(block, dtype=np.int64))
        target[index] = _slab(key, j0, count, spec, dtype).reshape(block)
    return target


def generate_operands(operands, base_seed, *, dtype=np.complex128,
                      chunk_elems=DEFAULT_CHUNK_ELEMS):
    """The arrays of a list of (tensor_id, extents, scope[, canonical_layout]).

    Operands that name the same tensor, extents and layout are generated once
    and share one array, which is what an alias row needs: the two operands of
    `ao.eri_direct` are the same Cholesky tensor, and `exchange.matrix` uses
    one array and its conjugate (a view the caller takes with .conj()).
    """
    arrays, cache = [], {}
    for operand in operands:
        tensor_id, extents, scope = operand[:3]
        layout = operand[3] if len(operand) > 3 else None
        token = (tensor_id, tuple(int(n) for n in extents), _layout(layout, len(extents)))
        if token not in cache:
            cache[token] = generate(tensor_id, extents, scope, base_seed, layout, dtype,
                                    chunk_elems=chunk_elems)
        arrays.append(cache[token])
    return arrays
