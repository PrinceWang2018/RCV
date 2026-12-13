"""The global search: every orientation of the protein, every position, by FFT correlation.

The method is the one rigid-body docking settled on (Katchalski-Katzir 1992, and FTDock/ZDOCK after it).
Both molecules are drawn on the same grid. The RNA gets a **surface layer** worth +1 and an **interior**
worth a large negative number; the protein gets 1 wherever it is. The correlation of the two grids, over
every translation at once, is then a number that is large when the protein covers the RNA's surface and
small as soon as it goes inside it - and a correlation over a grid is a product of Fourier transforms, so
one FFT pair gives the score of every translation of that orientation.

Two things here are not standard, and both come from the RNA:

* **The interior penalty is not the same everywhere.** A nucleotide in a helix is rigid: a protein cannot
  press into it, and the penalty is the full one. A nucleotide in a loop, a bulge or a free end can swing
  out of the way, so its interior penalty is a fraction of that (`LOOP_PENALTY`). The search is then
  allowed to propose poses that overlap a loop, and the refinement that follows is the step that moves the
  loop (`flexloop.py`). This is the soft-core way of admitting flexibility, with the softness put exactly
  where the RNA is flexible.
* **Electrostatics are in the first pass, not only in the rescoring.** An RNA is a line of charge, and a
  protein that binds it has a positive face. The Coulomb potential of the RNA is put on a second grid and
  correlated with the protein's charges in the same transform, which is what keeps the positive face of
  the protein towards the backbone in the poses that survive.

What comes out is a list of placements with their grid score. None of them is a final answer: every kept
placement is scored again from the atoms (`score.py`), because a grid of 1 A cannot tell a hydrogen bond
from a near miss.
"""
from __future__ import annotations

import numpy as np

SPACING = 1.0                 # A, the grid step
SURFACE_LAYER = 1.8           # A, how thick the receptor's surface shell is
CORE_PENALTY = -15.0          # what a protein atom pays for being inside a helix
LOOP_PENALTY = -3.5           # ... and inside a loop or a free end, which can move
ELEC_WEIGHT = 0.45            # how much the electrostatic correlation counts next to the shape one
ELEC_CLIP = 2.0               # the Coulomb grid is clipped: a point on top of a phosphate is not 100 kT
MAX_POINTS = 150 ** 3         # the largest grid before the step is made coarser (about 0.3 GB per array)
DIELECTRIC = 4.0              # distance-dependent, eps = 4r


def rotations(n):
    """`n` rotation matrices spread over SO(3) (super-Fibonacci spirals; deterministic)."""
    n = int(max(1, n))
    phi = np.sqrt(2.0)
    psi = 1.533751168755204288118041
    i = np.arange(n) + 0.5
    s = i / n
    t = s * 2 * np.pi
    d = np.cos(np.arcsin(np.clip(2 * s - 1, -1, 1)))
    r = np.sqrt(np.clip(s, 0, 1))
    R = np.sqrt(np.clip(1 - s, 0, 1))
    alpha = 2 * np.pi * i / phi
    beta = 2 * np.pi * i / psi
    q = np.stack([r * np.sin(alpha), r * np.cos(alpha), R * np.sin(beta), R * np.cos(beta)], axis=1)
    return _quat_matrices(q)


def _quat_matrices(q):
    q = q / np.linalg.norm(q, axis=1, keepdims=True)
    x, y, z, w = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    M = np.empty((len(q), 3, 3))
    M[:, 0, 0] = 1 - 2 * (y * y + z * z); M[:, 0, 1] = 2 * (x * y - z * w); M[:, 0, 2] = 2 * (x * z + y * w)
    M[:, 1, 0] = 2 * (x * y + z * w); M[:, 1, 1] = 1 - 2 * (x * x + z * z); M[:, 1, 2] = 2 * (y * z - x * w)
    M[:, 2, 0] = 2 * (x * z - y * w); M[:, 2, 1] = 2 * (y * z + x * w); M[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return M


def _good_size(n):
    """The next size of the form 2^a 3^b 5^c, which is what the FFT is fast at."""
    n = int(np.ceil(n))
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0:
                m //= p
        if m == 1:
            return n
        n += 1


class DockingGrid:
    """The RNA drawn on a grid, with its surface, its two kinds of interior and its Coulomb potential."""

    def __init__(self, target, protein_extent, spacing=SPACING, loop_penalty=LOOP_PENALTY,
                 core_penalty=CORE_PENALTY, margin=4.0, max_points=MAX_POINTS):
        rec = target.receptor
        self.target = target
        lo = rec.xyz.min(0) - (protein_extent + margin)
        hi = rec.xyz.max(0) + (protein_extent + margin)
        span = hi - lo
        # a big protein against a big RNA would ask for a grid of several gigabytes; the step grows
        # instead, which costs resolution and not memory (the poses are rescored from the atoms anyway)
        self.spacing = float(spacing)
        while True:
            shape = tuple(_good_size(s / self.spacing + 1) for s in span)
            if shape[0] * shape[1] * shape[2] <= max_points or self.spacing >= 2.4:
                break
            self.spacing = round(self.spacing * 1.2, 2)
        self.shape = shape
        self.coarse = self.spacing > spacing + 1e-9
        self.origin = lo
        self._build()

    def _build(self):
        rec = self.target.receptor
        nx, ny, nz = self.shape
        interior = np.zeros(self.shape, bool)
        shell_any = np.zeros(self.shape, bool)
        core = np.zeros(self.shape, np.float32)
        idx = np.round((rec.xyz - self.origin) / self.spacing).astype(int)
        ok = np.all((idx >= 0) & (idx < np.array(self.shape)), axis=1)
        idx = idx[ok]
        radii = rec.radius[ok]
        stem = self.target.atom_stem[ok]
        # stamp a sphere per atom: the interior is within the van der Waals radius, the surface shell is
        # the layer outside it
        rmax = float(radii.max() + SURFACE_LAYER) if len(radii) else 0.0
        off = int(np.ceil(rmax / self.spacing))
        rng = np.arange(-off, off + 1) * self.spacing
        dx, dy, dz = np.meshgrid(rng, rng, rng, indexing='ij')
        dist = np.sqrt(dx * dx + dy * dy + dz * dz)
        for a in range(len(idx)):
            i, j, k = idx[a]
            i0, i1 = max(0, i - off), min(nx, i + off + 1)
            j0, j1 = max(0, j - off), min(ny, j + off + 1)
            k0, k1 = max(0, k - off), min(nz, k + off + 1)
            if i0 >= i1 or j0 >= j1 or k0 >= k1:
                continue
            sub = dist[i0 - (i - off):i1 - (i - off), j0 - (j - off):j1 - (j - off), k0 - (k - off):k1 - (k - off)]
            inside = sub <= radii[a]
            shell = (sub > radii[a]) & (sub <= radii[a] + SURFACE_LAYER)
            interior[i0:i1, j0:j1, k0:k1] |= inside
            shell_any[i0:i1, j0:j1, k0:k1] |= shell
            cblock = core[i0:i1, j0:j1, k0:k1]
            pen = CORE_PENALTY if stem[a] else LOOP_PENALTY
            np.minimum(cblock, np.where(inside, pen, 0.0), out=cblock)
        # a point inside the RNA pays the penalty of the nearest kind of nucleotide; the shell is worth +1
        self.shape_grid = np.where(interior, core, np.where(shell_any, 1.0, 0.0)).astype(np.float32)
        self.elec_grid = self._coulomb()
        self.f_shape = np.fft.rfftn(self.shape_grid)
        self.f_elec = np.fft.rfftn(self.elec_grid)

    def _coulomb(self):
        """The RNA's electrostatic potential on the grid (distance-dependent dielectric, clipped)."""
        rec = self.target.receptor
        grid = np.zeros(self.shape, np.float32)
        q = rec.charge
        keep = np.abs(q) > 0.15
        xyz = rec.xyz[keep]
        q = q[keep]
        if not len(q):
            return grid
        cut = 12.0
        off = int(np.ceil(cut / self.spacing))
        rng = np.arange(-off, off + 1) * self.spacing
        dx, dy, dz = np.meshgrid(rng, rng, rng, indexing='ij')
        dist = np.maximum(np.sqrt(dx * dx + dy * dy + dz * dz), 2.0)
        kernel = 332.0 / (DIELECTRIC * dist * dist)
        kernel[dist > cut] = 0.0
        nx, ny, nz = self.shape
        idx = np.round((xyz - self.origin) / self.spacing).astype(int)
        ok = np.all((idx >= 0) & (idx < np.array(self.shape)), axis=1)
        for a in np.nonzero(ok)[0]:
            i, j, k = idx[a]
            i0, i1 = max(0, i - off), min(nx, i + off + 1)
            j0, j1 = max(0, j - off), min(ny, j + off + 1)
            k0, k1 = max(0, k - off), min(nz, k + off + 1)
            sub = kernel[i0 - (i - off):i1 - (i - off), j0 - (j - off):j1 - (j - off), k0 - (k - off):k1 - (k - off)]
            grid[i0:i1, j0:j1, k0:k1] += q[a] * sub
        return np.clip(grid, -ELEC_CLIP, ELEC_CLIP).astype(np.float32)

    # --------------------------------------------------------------------------------- the ligand
    def protein_grids(self, prot, rotation):
        """The protein's occupancy and charge grids for one orientation, centred on the box."""
        occ = np.zeros(self.shape, np.float32)
        chg = np.zeros(self.shape, np.float32)
        c = prot.centre()
        xyz = (prot.xyz - c) @ np.asarray(rotation, float).T        # centred on the origin of coordinates
        idx = np.round(xyz / self.spacing).astype(int) + np.array(self.shape) // 2
        ok = np.all((idx >= 0) & (idx < np.array(self.shape)), axis=1)
        for a in np.nonzero(ok)[0]:
            i, j, k = idx[a]
            occ[i, j, k] = 1.0
            chg[i, j, k] += prot.charge[a]
        return occ, chg

    def scan_rotation(self, prot, rotation, keep=8, elec_weight=ELEC_WEIGHT, min_separation=6.0):
        """The best translations of one orientation: [(score, translation vector)], best (lowest) first.

        S(t) = sum_x A(x) B(x - t) is the correlation of the receptor grid A with the protein grid B, which
        is irfftn(F[A] * conj(F[B])). The shape part is good when it is large (surface on surface, nothing
        inside); the electrostatic part is good when it is negative (a positive protein face on the RNA's
        negative potential), so it is subtracted. The number returned is the negative of that sum, so that
        a lower score is a better pose here as everywhere else in this package.
        """
        occ, chg = self.protein_grids(prot, rotation)
        f = self.f_shape * np.conj(np.fft.rfftn(occ))
        if elec_weight:
            f = f - elec_weight * self.f_elec * np.conj(np.fft.rfftn(chg))
        corr = -np.fft.irfftn(f, s=self.shape, axes=(0, 1, 2))
        return self._peaks(corr, keep=keep, min_separation=min_separation)

    def _peaks(self, corr, keep, min_separation):
        """The lowest (best) values of the correlation, at least `min_separation` A apart."""
        flat = corr.ravel()
        n_look = min(len(flat), max(keep * 50, 200))
        cand = np.argpartition(flat, n_look - 1)[:n_look]
        cand = cand[np.argsort(flat[cand])]
        shape = np.array(self.shape)
        out, taken = [], []
        sep2 = (min_separation / self.spacing) ** 2
        for c in cand:
            p = np.array(np.unravel_index(c, self.shape), float)
            if any(((p - t) ** 2).sum() < sep2 for t in taken):
                continue
            taken.append(p)
            shift = np.where(p > shape / 2, p - shape, p)           # the FFT wraps: negative shifts are at the end
            out.append((float(flat[c]), shift * self.spacing))
            if len(out) >= keep:
                break
        return out

    def translation_of(self, shift):
        """The translation (A) that puts a protein centred on the box at the grid shift."""
        return np.asarray(shift, float) + self.origin + (np.array(self.shape) // 2) * self.spacing


def scan(target, prot, n_rotations=1500, spacing=SPACING, keep_per_rotation=4, elec_weight=ELEC_WEIGHT,
         workers=1, progress=None, rots=None):
    """Every orientation against the RNA: returns [(grid score, rotation matrix, translation)] sorted."""
    rots = rotations(n_rotations) if rots is None else np.asarray(rots, float)
    extent = 0.5 * float(np.linalg.norm(prot.xyz.max(0) - prot.xyz.min(0))) if len(prot.xyz) else 10.0
    grid = DockingGrid(target, protein_extent=extent, spacing=spacing)
    out = []
    for k, R in enumerate(rots):
        for s, shift in grid.scan_rotation(prot, R, keep=keep_per_rotation, elec_weight=elec_weight):
            out.append((s, R, grid.translation_of(shift)))
        if progress is not None and (k + 1) % 25 == 0:
            progress(k + 1, len(rots))
    out.sort(key=lambda r: r[0])
    return out, grid
