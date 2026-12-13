"""The flexible half of the docking: loops move, stems do not.

An RNA is not one rigid body. Its helices are: the pairs stack, the sugar puckers are fixed, and the same
helix comes out of every prediction and every conformation of an ensemble with nearly the same shape. Its
loops, bulges, junction linkers and free ends are the opposite, and they are exactly where a protein binds
a base and reads a sequence. A rigid-body docking therefore asks a question that is too hard on one side
and too easy on the other: it demands that an unbound loop already be in its bound shape, and it lets a
helix deform not at all, which is right.

After a pose is found, this module rotates backbone bonds in the flexible segments at the
interface. For a segment followed by fixed RNA, the downstream phosphate and sugar anchors
travel with the trial move. The unfrozen torsions then bring those atoms back to their input
positions. Each anchor must be within 0.05 Å before the fixed coordinates are restored.
The 3′ end has no downstream anchor.
"""
from __future__ import annotations

import numpy as np

from . import score as S

# the atoms a rotation about each bond carries with it, inside the residue the bond belongs to
AFTER_P = None          # everything except the phosphate group
PHOSPHATE = ("P", 'OP1', 'OP2', 'OP3', 'O1P', 'O2P')
ANCHOR_TOL = 0.01       # A, target RMS displacement of the downstream anchor
MAX_ANCHOR_ERROR = 0.05  # A, largest displacement allowed when pinning an individual anchor atom
MAX_SEGMENT = 14        # nucleotides; a longer flexible run is sampled at its ends only
CLASH = 2.6             # A, between heavy atoms of nucleotides that are not neighbours
STRAIN_WEIGHT = 0.02    # per degree, summed over the torsions moved: keeps the search local


class Mover:
    """The movable torsions of one flexible segment, and what each of them carries.

    `atoms` is the (n, 3) array of the whole RNA; the mover works on a copy and returns a new array.
    """

    def __init__(self, target, segment, direction='forward'):
        self.target = target
        self.segment = segment
        self.direction = direction
        rec = target.receptor
        res = np.asarray(rec.residue, int)
        names = [str(a).strip() for a in rec.name]
        self.res_atoms = {}
        for a in range(len(res)):
            self.res_atoms.setdefault(int(res[a]), []).append(a)
        self.names = names
        self.torsions = []
        lo, hi = segment['start'], segment['end']
        n = target.n
        for i in range(lo, hi + 1):
            at = {names[a]: a for a in self.res_atoms.get(i, [])}
            prev = {names[a]: a for a in self.res_atoms.get(i - 1, [])} if i > 0 else {}
            # About O3'-P the nonbridging oxygens rotate with the phosphate.
            # About P-O5' they stay on the fixed side of the bond.
            if "O3'" in prev and 'P' in at:
                self.torsions.append(('zeta', prev["O3'"], at['P'], self._after_residue(i)))
            if 'P' in at and "O5'" in at:
                self.torsions.append(('alpha', at['P'], at["O5'"], self._after_residue(i, keep_phosphate=False)))
            if "O5'" in at and "C5'" in at:
                self.torsions.append(('beta', at["O5'"], at["C5'"], self._after_residue(i, keep_phosphate=False,
                                                                                         drop=("O5'",))))
            if "C3'" in at and "O3'" in at and i < hi:
                self.torsions.append(('epsilon', at["C3'"], at["O3'"], self._downstream(i + 1)))
        self.free = list(range(len(self.torsions)))

    def _residue_atoms(self, i, keep_phosphate=True, drop=()):
        out = []
        for a in self.res_atoms.get(i, []):
            nm = self.names[a]
            if not keep_phosphate and nm in PHOSPHATE:
                continue
            if nm in drop:
                continue
            out.append(a)
        return out

    def _downstream(self, start):
        """Every atom from `start` to the end of the segment, plus the anchor atoms of the residue after it.

        The anchor atoms (the phosphate and the first two carbons of the next residue) travel with the loop
        so that the closure has something to drive back: the rest of the RNA never moves, and after the
        closure those atoms are put back where they were.
        """
        out = []
        for i in range(start, self.segment['end'] + 1):
            out += self.res_atoms.get(i, [])
        out += list(self._anchor_atoms())
        return np.array(sorted(set(out)), int)

    def _anchor_atoms(self):
        nxt = self.segment['end'] + 1
        if nxt >= self.target.n:
            return []
        at = {self.names[a]: a for a in self.res_atoms.get(nxt, [])}
        return [at[k] for k in ('P', 'OP1', 'OP2', "O5'", "C5'") if k in at]

    def _after_residue(self, i, keep_phosphate=True, drop=()):
        out = self._residue_atoms(i, keep_phosphate=keep_phosphate, drop=drop)
        out += list(self._downstream(i + 1))
        return np.array(sorted(out), int)

    # ------------------------------------------------------------------------------- moving
    def apply(self, xyz, angles):
        """Rotate by `angles` (radians, one per torsion) and return a new coordinate array."""
        out = np.array(xyz, float, copy=True)
        for (name, a, b, moved), ang in zip(self.torsions, angles):
            if abs(ang) < 1e-9 or not len(moved):
                continue
            origin = out[a]
            axis = out[b] - origin
            L = np.linalg.norm(axis)
            if L < 1e-9:
                continue
            u = axis / L
            v = out[moved] - origin
            out[moved] = (origin + v * np.cos(ang) + np.cross(u, v) * np.sin(ang)
                          + np.outer(v @ u, u) * (1 - np.cos(ang)))
        return out

    def closure_atoms(self):
        """The atoms that must come back where they were: the first residue after the segment.

        They are carried by every torsion of the segment (see `_downstream`), so a move breaks the chain
        there and the closure is what mends it. A segment at the 3' end of the RNA has none and is free.
        """
        return np.array(self._anchor_atoms(), int)


def close_loop(mover, xyz, reference, atoms, sweeps=40, tol=ANCHOR_TOL, frozen=()):
    """Close the downstream anchor by damped least squares over the unfrozen backbone torsions.

    A rotation about a bond with unit direction u moves an anchor at x with instantaneous
    velocity u × (x - origin). Fit all the anchor displacements together, cap the angular
    step, and accept it only when applying the actual rotations reduces the residual.
    """
    if not len(atoms):
        return xyz, 0.0
    atoms = np.asarray(atoms, int)
    out = np.array(xyz, float, copy=True)
    frozen = set(frozen)
    free = [i for i in range(len(mover.torsions)) if i not in frozen]
    residual = reference - out[atoms]
    root_n = np.sqrt(len(atoms))
    gap = float(np.linalg.norm(residual) / root_n)
    if not free or gap <= tol:
        return out, gap
    origins = [mover.torsions[i][1] for i in free]
    ends = [mover.torsions[i][2] for i in free]
    carried = np.array([np.isin(atoms, mover.torsions[i][3]) for i in free])
    angles = np.zeros(len(mover.torsions))
    damping = 0.1
    identity = np.eye(residual.size)
    for _ in range(sweeps):
        origin = out[origins]
        axes = out[ends] - origin
        axes /= np.maximum(np.linalg.norm(axes, axis=1, keepdims=True), 1e-12)
        velocities = np.cross(axes[:, None, :], out[atoms] - origin[:, None, :])
        jac = (velocities * carried[:, :, None]).reshape(len(free), -1).T
        # The anchor is small (usually five atoms), even for a long loop.
        normal = jac @ jac.T + damping ** 2 * identity
        step = jac.T @ np.linalg.solve(normal, residual.ravel())
        largest = np.max(np.abs(step))
        if largest < 1e-9:
            break
        angles[free] = step * min(1.0, np.radians(15) / largest)
        trial = mover.apply(out, angles)
        delta = reference - trial[atoms]
        trial_gap = float(np.linalg.norm(delta) / root_n)
        if trial_gap < gap:
            out, gap, residual = trial, trial_gap, delta
            if gap <= tol:
                break
            damping = max(0.01, damping * 0.5)
        else:
            damping *= 4
            if damping > 1e4:
                break
    return out, gap


def internal_strain(target, xyz, moved_atoms):
    """How much the moved part now clashes with the rest of the RNA (a count of close heavy-atom pairs)."""
    from scipy.spatial import cKDTree
    rec = target.receptor
    res = np.asarray(rec.residue, int)
    other = np.setdiff1d(np.arange(len(xyz)), moved_atoms)
    if not len(moved_atoms) or not len(other):
        return 0.0
    tree = cKDTree(xyz[other])
    bad = 0.0
    for a in moved_atoms:
        for b in tree.query_ball_point(xyz[a], CLASH):
            if abs(res[a] - res[other[b]]) > 1:
                bad += 1.0
    return bad


def relax_interface(prot, target, scored, weights=None, table=None, steps=120, seed=0, max_segments=3):
    """Move the flexible nucleotides the protein touches; keep the stems fixed.

    `scored` is the full score of the pose (it says which nucleotides are at the interface). Returns
    `(new target or None, note)`, where the new target carries the moved coordinates.
    """
    rng = np.random.default_rng(seed)
    touched = set(int(x) for x in scored.get('loop_nucleotides') or [])
    if not touched:
        return None, {'moved': 0, 'reason': 'the protein touches no flexible nucleotide'}
    segs = [s for s in target.segments if touched & set(s['residues'])]
    segs = [s for s in segs if len(s['residues']) <= MAX_SEGMENT]
    segs.sort(key=lambda s: -len(touched & set(s['residues'])))
    segs = segs[:max_segments]
    if not segs:
        return None, {'moved': 0, 'reason': 'the flexible parts it touches are too long to re-sample'}
    xyz = np.array(target.receptor.xyz, float, copy=True)
    base_score = float(scored['score'])
    best_score = base_score
    notes = []
    for seg in segs:
        mover = Mover(target, seg)
        if not mover.torsions:
            continue
        anchors = mover.closure_atoms()
        reference = xyz[anchors].copy() if len(anchors) else np.zeros((0, 3))
        moved_atoms = np.unique(np.concatenate([t[3] for t in mover.torsions])) if mover.torsions else np.zeros(0, int)
        current = xyz.copy()
        cur_strain = internal_strain(target, current, moved_atoms)
        cur_score = best_score
        accepted = 0
        total_turn = 0.0
        for step in range(steps):
            k = int(rng.integers(1, min(3, len(mover.torsions)) + 1))
            angles = np.zeros(len(mover.torsions))
            turned = list(rng.choice(len(mover.torsions), size=k, replace=False))
            for idx in turned:
                angles[idx] = np.radians(rng.normal(0, 12.0))
            if len(turned) >= len(mover.torsions):      # nothing would be left to close with
                continue
            trial = mover.apply(current, angles)
            if len(anchors):
                trial, _ = close_loop(mover, trial, reference, anchors, frozen=turned)
                if np.any(np.linalg.norm(trial[anchors] - reference, axis=1) > MAX_ANCHOR_ERROR):
                    continue
                # Score the RNA as exported, with the stem fixed. Continue twisting the
                # unsnapped chain so that small junction errors cannot accumulate.
                pinned = trial.copy()
                pinned[anchors] = reference
            else:
                pinned = trial
            strain = internal_strain(target, pinned, moved_atoms)
            if strain > cur_strain:
                continue
            cand = target.with_coordinates(pinned)
            v = S.score(prot, cand, weights=weights, table=table, descriptors=False)['score']
            turn = float(np.degrees(np.abs(angles).sum()))
            v += STRAIN_WEIGHT * turn
            if v < cur_score - 1e-6:
                current, cur_score, cur_strain = trial, v, strain
                accepted += 1
                total_turn += turn
        if cur_score < best_score - 1e-6:
            current[anchors] = reference
            shift = float(np.sqrt(((current[moved_atoms] - xyz[moved_atoms]) ** 2).sum(axis=1).mean()))
            xyz = current
            best_score = cur_score
            notes.append({'segment': seg['kind'], 'residues': [seg['start'], seg['end']],
                          'accepted': accepted, 'rmsd': round(shift, 2)})
    if not notes:
        return None, {'moved': 0, 'reason': 'no move improved the complex'}
    return target.with_coordinates(xyz), {'moved': len(notes), 'segments': notes,
                                          'gain': round(base_score - best_score, 2)}
