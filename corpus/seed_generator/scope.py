#!/usr/bin/env python3
"""Scope tables: the few numbers of a recorded tensor that the seed reproduces.

A scope table describes a tensor's values without the tensor.  It is the
owner's characterization of a recording (scope_from_recording.py,
characterize.py in the seed-probe evidence), in one form for every tensor:

    elements        number of elements
    zero_frac       fraction of elements that are exactly zero (both parts)
    denormal_frac   fraction with 0 < |x| < 2**-1022
    nonfinite       number of elements with a NaN or Inf in either part
    max_abs, rms    of |x| over all elements (rms is null if nonfinite > 0)
    im_frac         ||Im x|| / ||x|| over the finite elements
    exactly_real    every imaginary part is exactly zero
    abs_quantiles   |x| at QLEV over the nonzero, finite, normal elements
    abs_quantiles_log2   their base-2 logarithms, stored so that no
                    transcendental function is evaluated at generation time

|x| is taken with hypot, so that elements below 2**-537 are not lost, and the
quantile of level p is the value at rank p (count - 1), linearly interpolated
between the two neighbours as the owner's script does it.  A table of a pooled
sample (several call sites, several recordings) is the table of the values of
all of them together.

The tables keep what was measured, tiny tail included: the AO Cholesky vectors
of the reference recording reach down to 2**-1021.96.  The generator does not
reproduce that tail.  It writes an exact zero for every drawn magnitude below
FLOOR, the one denormal rule of the seed (make_variants.py): no product of two
generated values is denormal.  `floor_zero_mass` says how much of a table that
rule turns into zeros.

im_frac is the one number the tables hold about the real/imaginary structure:
||Im x|| / ||x|| over the finite elements.  The generator reproduces it as that
norm ratio, in expectation (see ScopeSpec.imag_weight); it does not reproduce
the phase of the recording element by element.
"""

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from contract import CONTRACT_DATA   # noqa: E402  (the one owner of the constants)

# The quantile levels and the denormal floor are the contract's
# (generator_contract.json), read here and by the Rust port from the same bytes.
QLEV = tuple(float(x) for x in CONTRACT_DATA['quantile_levels'])
TINY = np.finfo(np.float64).tiny
FLOOR_EXP = int(CONTRACT_DATA['denormal']['floor_log2'])
FLOOR = math.ldexp(1.0, FLOOR_EXP)
TABLE_KEYS = ('elements', 'zero_frac', 'denormal_frac', 'nonfinite', 'max_abs', 'rms', 'im_frac',
              'exactly_real', 'abs_quantiles', 'abs_quantiles_log2')


def scope_table(arrays):
    """The scope table of one array or of the pooled values of several."""
    if not isinstance(arrays, (list, tuple)):
        arrays = [arrays]
    n = zero = denorm = nonfin = 0
    s2 = sim = 0.0
    imag_nonzero = 0
    max_abs = 0.0
    parts = []
    for arr in arrays:
        for chunk in _chunks(arr):
            re = np.ascontiguousarray(chunk.real)
            im = np.ascontiguousarray(chunk.imag)
            a2 = re * re + im * im
            ax = np.hypot(re, im)
            isz = (re == 0) & (im == 0)
            fin = np.isfinite(re) & np.isfinite(im)
            n += chunk.size
            zero += int(np.count_nonzero(isz))
            nonfin += int(chunk.size - np.count_nonzero(fin))
            imag_nonzero += int(np.count_nonzero(im))
            s2 += float(a2[fin].sum())
            sim += float((im * im)[fin].sum())
            live = ~isz & fin
            if live.any():
                denorm += int(np.count_nonzero(live & (ax < TINY)))
                max_abs = max(max_abs, float(ax[live].max()))
            normal = live & (ax >= TINY)
            if normal.any():
                parts.append(ax[normal])
    empty = [None] * len(QLEV)
    if not parts:
        qabs = qlog2 = empty
    else:
        qabs = _quantiles(np.sort(np.concatenate(parts)), QLEV)
        qlog2 = list(np.log2(np.array(qabs, dtype=np.float64)))
    return dict(
        elements=n, zero_frac=zero / n if n else 0.0, denormal_frac=denorm / n if n else 0.0,
        nonfinite=nonfin, max_abs=max_abs,
        rms=math.sqrt(s2 / n) if n and nonfin == 0 else None,
        im_frac=math.sqrt(sim / s2) if s2 else 0.0, exactly_real=imag_nonzero == 0,
        abs_quantiles=qabs, abs_quantiles_log2=qlog2)


def _chunks(arr, chunk_elems=1 << 21):
    """Flat blocks of an array in its contiguous storage order."""
    flat = arr.reshape(-1, order='F' if arr.flags.f_contiguous and not arr.flags.c_contiguous
                       else 'C')
    for start in range(0, flat.size, chunk_elems):
        yield flat[start:start + chunk_elems]


def _quantiles(sorted_vals, levels):
    """|x| at every level: value at rank p (count - 1), linearly interpolated."""
    count = sorted_vals.size
    out = []
    for p in levels:
        if count == 0:
            out.append(0.0)
            continue
        k = p * (count - 1)
        r = int(np.floor(k))
        w = k - r if r + 1 < count else 0.0
        lo = float(sorted_vals[r])
        out.append(lo + w * (float(sorted_vals[r + 1]) - lo) if w > 0 else lo)
    return out


class ScopeSpec:
    """A scope table checked and prepared for generation.

    quantile_log2 and slope are the piecewise-linear map from the uniform
    coordinate p in [0, 1] to log2|x|: on [QLEV[i], QLEV[i+1]] the log2 modulus
    runs linearly from quantile_log2[i] to quantile_log2[i+1].

    A complex element is the drawn modulus r times the unit vector
    (a, imag_weight * b) / |(a, imag_weight * b)|, (a, b) a uniform point of the
    unit disk.  Its modulus is r, and over the disk the mean of (Im x / |x|)**2
    is g / (1 + g) for g = imag_weight, so with imag_weight = im_frac**2 /
    (1 - im_frac**2) the tensor's ||Im x|| / ||x|| is the table's im_frac in
    expectation.  At im_frac 1/sqrt(2) the direction is the uniform phase.  The
    phase structure of the recording is not modelled: a mostly-real recording
    gets its imaginary norm from a few nearly imaginary elements among elements
    with much smaller imaginary parts, and an exactly-real subset is not
    reproduced.

    real_only scopes (exactly_real, or im_frac 0) take the sign rule instead of
    a phase.  An im_frac between 0 and 2**-200 is refused: below it the
    imaginary parts are round-off, and a component r * g * b / |...| could be
    denormal, which the denormal policy excludes (r >= 2**-511, |b| >= 2**-53,
    g >= im_frac**2 >= 2**-400 keeps it above 2**-964).
    """

    def __init__(self, scope):
        missing = [key for key in ('zero_frac', 'im_frac', 'exactly_real', 'abs_quantiles_log2')
                   if key not in scope]
        if missing:
            raise ValueError('scope table is missing %s; take the generator inputs from the seed '
                             'manifest, or build a table with scope.scope_table()' % missing)
        self.zero_frac = float(scope['zero_frac'])
        self.im_frac = float(scope['im_frac'])
        self.exactly_real = bool(scope['exactly_real'])
        self.qlev = np.array(QLEV, dtype=np.float64)
        if not 0.0 <= self.zero_frac <= 1.0:
            raise ValueError('zero_frac %r is outside [0, 1]; it is a fraction' % self.zero_frac)
        if not 0.0 <= self.im_frac < 1.0:
            raise ValueError('im_frac %r is outside [0, 1); it is ||Im x|| / ||x||, and a purely '
                             'imaginary tensor is not a supported scope' % self.im_frac)
        if self.exactly_real and self.im_frac != 0.0:
            raise ValueError('an exactly-real scope has im_frac 0, not %r' % self.im_frac)
        if not self.exactly_real and 0.0 < self.im_frac < 2.0 ** -200:
            raise ValueError('im_frac %r is below 2**-200 while exactly_real is false: the '
                             'imaginary parts of such a tensor are round-off. Set exactly_real '
                             '(with im_frac 0) in its table, or rebuild the table with '
                             'scope.scope_table().'
                             % self.im_frac)
        self.real_only = self.exactly_real or self.im_frac == 0.0
        self.all_zero = self.zero_frac == 1.0
        if self.all_zero:
            self.quantile_log2 = self.slope = None
            self.imag_weight = 0.0
            self.floor_zero_mass = 0.0
            return
        qlog2 = scope['abs_quantiles_log2']
        if qlog2 is None:
            raise ValueError('the scope has zero_frac %r but no abs_quantiles_log2; a table with '
                             'quantiles has a zero_frac below 1' % self.zero_frac)
        qlog2 = np.array(qlog2, dtype=np.float64)
        if qlog2.shape != (len(QLEV),):
            raise ValueError('abs_quantiles_log2 must hold one value per level of QLEV (%d), '
                             'not %d; rebuild the table with scope.scope_table()'
                             % (len(QLEV), qlog2.size))
        if not np.all(np.isfinite(qlog2)) or np.any(qlog2[1:] < qlog2[:-1]):
            raise ValueError('abs_quantiles_log2 must be finite and nondecreasing; a scope table '
                             'describes nonzero moduli in increasing order')
        self.quantile_log2 = qlog2
        self.slope = (qlog2[1:] - qlog2[:-1]) / (self.qlev[1:] - self.qlev[:-1])
        self.imag_weight = self.im_frac ** 2 / (1.0 - self.im_frac ** 2)
        self.floor_zero_mass = self.mass_below(FLOOR_EXP)

    def mass_below(self, log2_level):
        """Probability that a nonzero draw lands below 2**log2_level."""
        q = self.quantile_log2
        if log2_level < q[0]:
            return 0.0
        if log2_level >= q[-1]:
            return 1.0
        seg = int(np.searchsorted(q, log2_level, side='right') - 1)
        seg = min(seg, len(self.slope) - 1)
        return float(self.qlev[seg] + (log2_level - q[seg]) / self.slope[seg])


def effective_zero_frac(spec):
    """Zero fraction of a generated tensor: the table's zeros plus the floor's."""
    if spec.all_zero:
        return 1.0
    return spec.zero_frac + (1.0 - spec.zero_frac) * spec.floor_zero_mass
