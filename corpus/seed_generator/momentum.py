"""kconserv of a Gamma-centred k-point mesh, from the mesh itself.

`kconserv[a, b, c]` is the index of the k-point at k_a - k_b + k_c on a mesh
`mesh = [nx, ny, nz]` of Gamma-centred points in PySCF's `make_kpts` order: the
last axis is the fastest, so the point `x*ny*nz + y*nz + z` sits at the
fractional coordinates `(x/nx, y/ny, z/nz)`, zero-based, and the Gamma point is
index 0.  The point at `f_a - f_b + f_c` is therefore the one whose coordinates
are `(coords(a) - coords(b) + coords(c)) mod n`, component by component.

Nothing is stored.  The selection's reference mesh (3x3x3, 27 points), the
Rule 2A verifier's meshes, the manifest and the harness's Rust port all use
this one definition (`kpoint_of`, `table`); the verifiers check it against the
k-points' own coordinates and against `kpts_helper.get_kconserv` wherever PySCF
builds the mesh, and `digest` pins a mesh's table by hash without keeping it.
"""

import hashlib

import numpy as np

REFERENCE_MESH = (3, 3, 3)


def nk_of(mesh):
    """The number of k-points of a mesh."""
    return int(mesh[0]) * int(mesh[1]) * int(mesh[2])


def coords(mesh, k):
    """The zero-based coordinates (x, y, z) of point `k`; the last axis is fastest."""
    nx, ny, nz = (int(n) for n in mesh)
    k = int(k)
    if not 0 <= k < nx * ny * nz:
        raise ValueError('k-point %d is not on the mesh %s' % (k, list(mesh)))
    return k // (ny * nz), (k // nz) % ny, k % nz


def index(mesh, x, y, z):
    """The point at zero-based coordinates; each is taken modulo the axis."""
    nx, ny, nz = (int(n) for n in mesh)
    return ((int(x) % nx) * ny * nz) + (int(y) % ny) * nz + (int(z) % nz)


def kpoint_of(mesh, a, b, c):
    """The k-point of k_a - k_b + k_c: one entry of kconserv."""
    ax, ay, az = coords(mesh, a)
    bx, by, bz = coords(mesh, b)
    cx, cy, cz = coords(mesh, c)
    return index(mesh, ax - bx + cx, ay - by + cy, az - bz + cz)


def table(mesh):
    """The whole table as an (nk, nk, nk) int64 array, `table[a, b, c]`."""
    nk = nk_of(mesh)
    out = np.empty((nk, nk, nk), dtype=np.int64)
    for a in range(nk):
        for b in range(nk):
            for c in range(nk):
                out[a, b, c] = kpoint_of(mesh, a, b, c)
    return out


def digest(mesh):
    """SHA-256 over the table's entries as little-endian int64, row-major.

    A mesh's table is reproducible from the mesh alone, so a test pins this
    digest instead of keeping the entries.
    """
    return hashlib.sha256(table(mesh).astype('<i8').tobytes()).hexdigest()


def check_mesh_of_kpts(mesh, frac, gamma_index=0, tol=1e-6):
    """Whether the scaled k-points `frac` are the mesh's points, in its order:
    point `k` at `coords(k) / n` component by component, and the Gamma point at
    `gamma_index`.  Returns the largest coordinate deviation modulo 1."""
    nk = nk_of(mesh)
    frac = np.asarray(frac, dtype=float)
    if frac.shape != (nk, 3):
        raise ValueError('%s scaled k-points for the mesh %s, which has %d points'
                         % (frac.shape, list(mesh), nk))
    if np.max(np.abs(frac[gamma_index])) > tol:
        raise ValueError('k-point %d is not the Gamma point' % gamma_index)
    worst = 0.0
    for k in range(nk):
        want = np.array(coords(mesh, k), dtype=float) / np.array(mesh, dtype=float)
        off = frac[k] - want
        worst = max(worst, float(np.max(np.abs(off - np.rint(off)))))
    if worst > tol:
        raise ValueError('the k-points are not the points of the mesh %s in make_kpts '
                         'order (largest deviation %g)' % (list(mesh), worst))
    return worst
