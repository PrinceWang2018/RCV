"""All-atom loop closure by cyclic coordinate descent (Canutescu & Dunbrack 2003) in
RNA backbone torsion space.

A closure linker runs from residue a (fixed, in one rigid body) through the unpaired
residues to residue b (fixed, possibly in another body). The free torsions are
epsilon/zeta of a, alpha/beta/gamma/epsilon/zeta of every loop residue and
alpha/beta/gamma of b. CCD moves a *copy* of b's C5'/C4'/C3' onto the fixed atoms;
bond lengths and angles stay exact everywhere, and the remaining gap at the
O5'(b)-C5'(b) junction is reported.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from .fold import TOR, LIB_COLS
from .geomutil import place, dihedral


class TorsionPrior:
    """-ln p(torsion) from a von Mises kernel density of calibrated loop residues (kT units)."""

    def __init__(self, geom, kappa=12.0, cap=6.0):
        lib = geom.loop_library
        grid = np.radians(np.arange(-180, 180))
        self.table = {}
        for name in ('alpha', 'beta', 'gamma', 'epsilon', 'zeta', 'chi'):
            vals = np.radians(lib[:, LIB_COLS.index(name)])
            dens = np.exp(kappa * np.cos(grid[:, None] - vals[None, :])).sum(axis=1)
            e = -np.log(dens / dens.max() + 1e-12)
            self.table[name] = np.minimum(e, cap)

    def __call__(self, name, deg):
        k = (np.asarray(deg, float) + 180.0).astype(int) % 360
        return self.table[name][k]

    def chi_table(self, mode, pref_kT, kappa=4.0, cap=6.0):
        """-ln p(chi) of a modified nucleotide (rnafold3d.modifications.sampling_preferences): 'syn' adds a syn well
        (minimum 0 at +62 degrees) and raises the library (anti) prior by pref_kT; 'anti' raises the syn region by
        pref_kT."""
        key = ('chi', mode, round(float(pref_kT), 3))
        cache = self.__dict__.setdefault('_mod_tables', {})
        if key not in cache:
            from .modifications import SYN_CHI
            grid = np.radians(np.arange(-180, 180))
            lib = self.table['chi']
            syn_shape = 0.5 * (1.0 + np.cos(grid - math.radians(SYN_CHI)))      # 1 at syn, 0 at anti
            if mode == 'syn':
                well = kappa * (1.0 - np.cos(grid - math.radians(SYN_CHI)))
                cache[key] = np.minimum(np.minimum(lib + pref_kT, well), cap)
            else:
                cache[key] = np.minimum(lib + pref_kT * syn_shape, cap)
        return cache[key]

    def chi_for(self, model, r, deg):
        """chi prior of residue r of a model: its modification's own table when it has a syn/anti preference."""
        pref = getattr(model, 'pref_chi', {}).get(r)
        if pref is None:
            return self('chi', deg)
        k = (np.asarray(deg, float) + 180.0).astype(int) % 360
        return self.chi_table(pref[0], pref[2])[k]


def _nerf(a, b, c, bond, ca, sa, ct, st):
    """Tuple NeRF: d from a, b, c with |cd| = bond, cos/sin of angle(b,c,d) and of the dihedral."""
    ux, uy, uz = c[0] - b[0], c[1] - b[1], c[2] - b[2]
    lu = math.sqrt(ux * ux + uy * uy + uz * uz)
    ux, uy, uz = ux / lu, uy / lu, uz / lu
    vx, vy, vz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
    nx, ny, nz = vy * uz - vz * uy, vz * ux - vx * uz, vx * uy - vy * ux
    ln = math.sqrt(nx * nx + ny * ny + nz * nz)
    nx, ny, nz = nx / ln, ny / ln, nz / ln
    mx, my, mz = ny * uz - nz * uy, nz * ux - nx * uz, nx * uy - ny * ux
    d0 = -bond * ca
    d1 = bond * sa * ct
    d2 = bond * sa * st
    return (c[0] + d0 * ux + d1 * mx + d2 * nx, c[1] + d0 * uy + d1 * my + d2 * ny, c[2] + d0 * uz + d1 * mz + d2 * nz)


def _consts(rb):
    k = getattr(rb, '_ccd_consts', None)
    if k is None:
        r = math.radians
        k = {'O3P': (rb.b_O3P, math.cos(r(rb.a_C3O3P)), math.sin(r(rb.a_C3O3P))),
             'PO5': (rb.b_PO5, math.cos(r(rb.a_O3PO5)), math.sin(r(rb.a_O3PO5))),
             'O5C5': (rb.b_O5C5, math.cos(r(rb.a_PO5C5)), math.sin(r(rb.a_PO5C5))),
             'puck': {}}
        for p, sp in rb.sug.items():
            k['puck'][p] = {'C5C4': (sp['b_C5C4'], math.cos(r(rb.a_O5C5C4)), math.sin(r(rb.a_O5C5C4))),
                            'C4C3': (sp['b_C4C3'], math.cos(r(sp['a_C5C4C3'])), math.sin(r(sp['a_C5C4C3']))),
                            'C3O3': (sp['b_C3O3'], math.cos(r(sp['a_C4C3O3'])), math.sin(r(sp['a_C4C3O3'])),
                                     math.cos(r(sp['delta'])), math.sin(r(sp['delta'])))}
        rb._ccd_consts = k
    return k


def _mainchain(model, L, tor, puck, close_at='p'):
    """Main-chain coordinates (list of tuples) and DOF axes for a forward closure linker.

    close_at='p' : targets are P, O5', C5' of residue b (b's beta/gamma fixed); the chain
                   is closed at the O3'(b-1)-P(b) bond (DOFs: eps/zeta of a, loop torsions, alpha of b).
    close_at='c5': targets are C5', C4', C3' of b (alpha/beta/gamma of b free) - used for 0-nt linkers.
    """
    K = _consts(model.rb)
    I = model.idx
    x = model.xyz
    a = L.a
    c4p, c3p, o3p = (tuple(x[I[(a, n)]].tolist()) for n in ("C4'", "C3'", "O3'"))
    chain = [c4p, c3p, o3p]
    dofs = [(a, 'epsilon', 1, 2), (a, 'zeta', 2, 3)]
    prev_r = a
    rad = math.radians
    for m in list(L.loop) + [L.b]:
        e, z = rad(tor[prev_r, 3]), rad(tor[prev_r, 4])
        al, be, ga = rad(tor[m, 0]), rad(tor[m, 1]), rad(tor[m, 2])
        kp = K['puck'][puck[m]]
        P = _nerf(c4p, c3p, o3p, *K['O3P'], math.cos(e), math.sin(e))
        O5 = _nerf(c3p, o3p, P, *K['PO5'], math.cos(z), math.sin(z))
        C5 = _nerf(o3p, P, O5, *K['O5C5'], math.cos(al), math.sin(al))
        o = len(chain)
        if m == L.b and close_at == 'p':
            chain += [P, O5, C5]
            dofs.append((m, 'alpha', o, o + 1))
            break
        C4 = _nerf(P, O5, C5, *kp['C5C4'], math.cos(be), math.sin(be))
        C3 = _nerf(O5, C5, C4, *kp['C4C3'], math.cos(ga), math.sin(ga))
        chain += [P, O5, C5, C4, C3]
        dofs += [(m, 'alpha', o, o + 1), (m, 'beta', o + 1, o + 2), (m, 'gamma', o + 2, o + 3)]
        if m == L.b:
            break
        b3, ca3, sa3, cd, sd = kp['C3O3']
        O3 = _nerf(C5, C4, C3, b3, ca3, sa3, cd, sd)
        chain.append(O3)
        dofs += [(m, 'epsilon', o + 4, o + 5), (m, 'zeta', o + 5, o + 6)]
        c4p, c3p, o3p = C4, C3, O3
        prev_r = m
    return chain, dofs


def _targets(model, L, tor, close_at):
    I = model.idx
    rb = model.rb
    resb = {n: model.xyz[I[(L.b, n)]] for n in ("C3'", "C4'", "C5'")}
    if close_at == 'p':
        O5, P = rb.phosphate_from_sugar(resb, tor[L.b, 2], tor[L.b, 1])
        return np.array([P, O5, resb["C5'"]])
    return np.array([resb["C5'"], resb["C4'"], resb["C3'"]])


def ccd_close(model, L, tor, puck, max_sweeps=150, tol=0.03, close_at='p', frozen=()):
    """CCD on a copy of torsions; returns (converged, rmsd, tor).

    Backward sweeps (end effector -> start): rotations applied earlier in a sweep only move
    atoms downstream of later axes, so each step needs just the three end-effector atoms;
    the chain is rebuilt from torsions (NeRF) once per sweep.
    """
    tor = tor.copy()
    target = _targets(model, L, tor, close_at)
    T = target.tolist()
    rmsd = float('inf')
    for sweep in range(max_sweeps + 1):
        chain, dofs = _mainchain(model, L, tor, puck, close_at)
        if frozen:
            dofs = [d for d in dofs if (d[0], d[1]) not in frozen]
        E = [list(p) for p in chain[-3:]]
        rmsd = math.sqrt(sum((E[q][0] - T[q][0]) ** 2 + (E[q][1] - T[q][1]) ** 2 + (E[q][2] - T[q][2]) ** 2
                             for q in range(3)) / 3.0)
        if rmsd <= tol or sweep == max_sweeps:
            break
        pts = chain
        for res, name, u, v in reversed(dofs):
            ox, oy, oz = pts[v]
            ax, ay, az = ox - pts[u][0], oy - pts[u][1], oz - pts[u][2]
            la = math.sqrt(ax * ax + ay * ay + az * az)
            ax, ay, az = ax / la, ay / la, az / la
            num = den = 0.0
            for q in range(3):
                rx, ry, rz = E[q][0] - ox, E[q][1] - oy, E[q][2] - oz
                pr = rx * ax + ry * ay + rz * az
                px, py, pz = rx - pr * ax, ry - pr * ay, rz - pr * az
                fx, fy, fz = T[q][0] - ox, T[q][1] - oy, T[q][2] - oz
                num += fx * (ay * pz - az * py) + fy * (az * px - ax * pz) + fz * (ax * py - ay * px)
                den += fx * px + fy * py + fz * pz
            theta = math.atan2(num, den)
            if abs(theta) < 1e-7:
                continue
            c, sn = math.cos(theta), math.sin(theta)
            for q in range(3):
                rx, ry, rz = E[q][0] - ox, E[q][1] - oy, E[q][2] - oz
                dot = rx * ax + ry * ay + rz * az
                cx_, cy_, cz_ = ay * rz - az * ry, az * rx - ax * rz, ax * ry - ay * rx
                E[q] = [ox + rx * c + cx_ * sn + ax * dot * (1 - c),
                        oy + ry * c + cy_ * sn + ay * dot * (1 - c),
                        oz + rz * c + cz_ * sn + az * dot * (1 - c)]
            k = TOR[name]
            tor[res, k] = (tor[res, k] + math.degrees(theta) + 180.0) % 360.0 - 180.0
    return rmsd <= tol, rmsd, tor


def restrained_close(model, L, tor, puck, dr, close_at='p', frozen=(), iters=60, tol=0.03,
                     w_close=10.0, w_ref=0.5):
    """Close loop L by Levenberg-Marquardt in loop torsion space while keeping its C4' atoms on the distance
    restraints `dr` (Scorer.dr, e.g. from a template) and its torsions near the starting ones.

    CCD alone closes a template loop by large changes of a few torsions, which loses the template shape;
    here the closure gap, the restraint violations and the torsion changes are minimised together.
    Returns (converged, rmsd, tor) like ccd_close (finished with a short CCD polish)."""
    tor = tor.copy()
    ref = tor.copy()
    target = _targets(model, L, tor, close_at)
    loop = list(L.loop)
    c4_chain = {m: 3 + 6 * k + 3 for k, m in enumerate(loop)}
    I = model.idx
    rows = []
    if dr is not None:
        atom_res = {I[(m, "C4'")]: m for m in loop}
        for q, (a, b) in enumerate(zip(dr['ia'], dr['ib'])):
            ma, mb = atom_res.get(int(a)), atom_res.get(int(b))
            if ma is None and mb is None:
                continue
            if (ma is None and not model.present[a]) or (mb is None and not model.present[b]):
                continue
            rows.append((ma, mb, int(a), int(b), float(dr['d'][q]), float(dr['tol'][q])))

    def residuals(tor_):
        chain, dofs = _mainchain(model, L, tor_, puck, close_at)
        if frozen:
            dofs = [d for d in dofs if (d[0], d[1]) not in frozen]
        P = np.asarray(chain)
        res = [w_close * (P[-3:] - target).ravel()]
        geo = []
        for ma, mb, a, b, d0, tl in rows:
            pa = P[c4_chain[ma]] if ma is not None else model.xyz[a]
            pb = P[c4_chain[mb]] if mb is not None else model.xyz[b]
            diff = pa - pb
            d = float(np.linalg.norm(diff)) + 1e-9
            dev = d - d0
            v = math.copysign(max(0.0, abs(dev) - tl), dev)
            geo.append((v, diff / d, ma, mb))
        res.append(np.array([g[0] for g in geo]))
        dtheta = np.array([((tor_[r, TOR[nm]] - ref[r, TOR[nm]] + 180.0) % 360.0 - 180.0) for r, nm, _, _ in dofs])
        res.append(w_ref * np.radians(dtheta))
        return np.concatenate(res), P, dofs, geo

    ia_pt = np.array([c4_chain[ma] if ma is not None else -1 for ma, _, _, _, _, _ in rows], int)
    ib_pt = np.array([c4_chain[mb] if mb is not None else -1 for _, mb, _, _, _, _ in rows], int)

    def jacobian(P, dofs, geo):
        nd = len(dofs)
        u_idx = np.array([d[2] for d in dofs])
        v_idx = np.array([d[3] for d in dofs])
        axes = P[v_idx] - P[u_idx]
        axes /= np.linalg.norm(axes, axis=1)[:, None]
        piv = P[v_idx]
        E = P[-3:]
        J_close = w_close * np.cross(axes[:, None, :], E[None, :, :] - piv[:, None, :]).reshape(nd, 9).T
        if not geo:
            return np.vstack([J_close, w_ref * np.eye(nd)])
        unit = np.array([g[1] for g in geo])
        act = np.array([g[0] != 0.0 for g in geo])
        J_geo = np.zeros((len(geo), nd))
        for pts, sign in ((ia_pt, 1.0), (ib_pt, -1.0)):
            has = pts >= 0
            if not has.any():
                continue
            X = P[pts[has]]
            C = np.cross(axes[None, :, :], X[:, None, :] - piv[None, :, :])          # q x nd x 3
            G = np.einsum('qdk,qk->qd', C, unit[has]) * (pts[has][:, None] > v_idx[None, :])
            J_geo[has] += sign * G
        J_geo[~act] = 0.0
        return np.vstack([J_close, J_geo, w_ref * np.eye(nd)])

    r, P, dofs, geo = residuals(tor)
    cost = float(r @ r)
    lam = 1e-2
    for it in range(iters):
        J = jacobian(P, dofs, geo)
        JtJ = J.T @ J
        g = J.T @ r
        improved = False
        for _ in range(8):
            step = -np.linalg.solve(JtJ + lam * (np.diag(np.diag(JtJ)) + 1e-6 * np.eye(len(dofs))), g)
            step = np.degrees(step)
            mx = float(np.max(np.abs(step)))
            if mx > 30.0:
                step *= 30.0 / mx
            trial = tor.copy()
            for (res_, nm, _, _), s_ in zip(dofs, step):
                k = TOR[nm]
                trial[res_, k] = (trial[res_, k] + s_ + 180.0) % 360.0 - 180.0
            r2, P2, dofs2, geo2 = residuals(trial)
            c2 = float(r2 @ r2)
            if c2 < cost:
                tor, r, P, dofs, geo, cost = trial, r2, P2, dofs2, geo2, c2
                lam = max(lam / 3.0, 1e-6)
                improved = True
                break
            lam *= 5.0
        if not improved or float(np.sqrt(np.mean((P[-3:] - target) ** 2) * 3.0 / 3.0)) < tol * 0.5 and it > 10:
            break
    return ccd_close(model, L, tor, puck, max_sweeps=60, tol=tol, close_at=close_at, frozen=frozen)


def loop_torsion_residues(L):
    out = [(L.a, 'epsilon'), (L.a, 'zeta')]
    for m in L.loop:
        out += [(m, nm) for nm in ('alpha', 'beta', 'gamma', 'epsilon', 'zeta', 'chi')]
    out += [(L.b, 'alpha'), (L.b, 'beta'), (L.b, 'gamma')]
    return out


def _loop_clashes(model, L, cutoff=2.8):
    """Non-bonded heavy-atom overlaps involving the linker's atoms (bond-graph aware)."""
    subset = np.zeros(model.n_atoms, bool)
    subset[L.atoms] = True
    i, j, ov = model.atom_clashes(cutoff=cutoff, subset=subset)
    return int(len(ov)), float(np.sum(ov ** 2))


def _residue_ids(model, m):
    from .build import atom_order
    return np.array([model.idx[(m, nm)] for nm in atom_order(model.seq[m]) if not (m == 0 and nm in ('P', 'OP1', 'OP2'))])


def grow_loop(model, L, rng, tor, puck, reach, tries=25, cutoff=2.8):
    """Sequentially place loop residues from library conformers, avoiding clashes and keeping
    the far anchor reachable. Modifies tor/puck copies in place; leaves model atoms of the
    linker absent. Returns number of residues placed without a clash."""
    from scipy.spatial import cKDTree
    rb = model.rb
    I = model.idx
    lib = model.geom.loop_library
    model.present[L.atoms] = False
    stat = np.where(model.present)[0]
    tree = cKDTree(model.xyz[stat]) if len(stat) else None
    aform = model.geom.aform
    tor[L.b, 1] = aform['beta']
    tor[L.b, 2] = aform['gamma']
    resb = {n: model.xyz[I[(L.b, n)]] for n in ("C3'", "C4'", "C5'")}
    _, P_b = rb.phosphate_from_sugar(resb, tor[L.b, 2], tor[L.b, 1])
    prev_r = L.a
    prev = {n: model.xyz[I[(L.a, n)]] for n in ("C4'", "C3'", "O3'")}
    grown = []
    clean = 0
    nloop = len(L.loop)
    for k, m in enumerate(L.loop):
        remaining = nloop - k - 1          # residues still to place after m
        lim = reach['p995'][min(remaining, len(reach['p995']) - 1)] + 1.5
        best = None
        for t in range(tries):
            row = model.draw_row(rng, m)
            e_prev, z_prev = (row[4], row[5]) if t else (tor[prev_r, 3], tor[prev_r, 4])
            prow = lib[rng.integers(len(lib))]
            e_prev, z_prev = prow[4], prow[5]
            pk = model.pucker_of_row(m, row)
            P, O5, C5, C4, C3 = rb.forward_link(prev, e_prev, z_prev, row[0], row[1], row[2], pk)
            unit = rb.place_unit_forward(model.seq[m], pk, row[6], C5, C4, C3)
            op = rb.phosphate_oxygens(prev["O3'"], P, O5)
            atoms = dict(unit)
            atoms.update({'P': P, "O5'": O5, 'OP1': op[0], 'OP2': op[1]})
            ids = np.array([I[(m, nm)] for nm in atoms])
            pts = np.array(list(atoms.values()))
            # distance from this residue's O3' to the next P target region
            d_reach = float(np.linalg.norm(atoms["O3'"] - P_b))
            bad = max(0.0, d_reach - lim)
            n_cl = 0
            if tree is not None:
                hits = tree.query_ball_point(pts, cutoff)
                ii, jj = [], []
                for q, h in enumerate(hits):
                    for hh in h:
                        ii.append(ids[q])
                        jj.append(stat[hh])
                if ii:
                    ii, jj = np.array(ii), np.array(jj)
                    keep = model.nonbonded_mask(ii, jj)
                    n_cl += int(keep.sum())
            if grown:
                gids = np.concatenate(grown)
                d = np.linalg.norm(pts[:, None, :] - model.xyz[gids][None, :, :], axis=2)
                qi, qj = np.where(d < cutoff)
                if len(qi):
                    keep = model.nonbonded_mask(ids[qi], gids[qj])
                    n_cl += int(keep.sum())
            score = n_cl + 3.0 * bad
            if best is None or score < best[0]:
                best = (score, row, e_prev, z_prev, pk, atoms, ids)
            if score == 0:
                break
        score, row, e_prev, z_prev, pk, atoms, ids = best
        clean += score == 0
        tor[prev_r, 3], tor[prev_r, 4] = e_prev, z_prev
        tor[m, 0], tor[m, 1], tor[m, 2], tor[m, 3], tor[m, 4], tor[m, 5] = row[0], row[1], row[2], row[4], row[5], row[6]
        puck[m] = pk
        for nm, v in atoms.items():
            model.xyz[I[(m, nm)]] = v
        grown.append(ids)
        prev, prev_r = atoms, m
    model.present[L.atoms] = False
    return clean


def _apply(model, L, tor, puck):
    """Build the linker from torsions; return the junction error (A): RMS deviation of the
    O5'(b)-C5'(b) bond length and of the two junction angles expressed as distances."""
    model.tor[:] = tor
    model.puck[:] = puck
    model._build_linker(L)
    model.present[model.never] = False
    I = model.idx
    rb = model.rb
    o5 = model.xyz[I[(L.b, "O5'")]]
    p = model.xyz[I[(L.b, 'P')]]
    c5 = model.xyz[I[(L.b, "C5'")]]
    c4 = model.xyz[I[(L.b, "C4'")]]
    d_bond = np.linalg.norm(o5 - c5) - rb.b_O5C5
    # angle deviations converted to displacement at bond length ~1.5 A
    from .geomutil import angle as _ang
    da1 = math.radians(_ang(p, o5, c5) - rb.a_PO5C5) * 1.5
    da2 = math.radians(_ang(o5, c5, c4) - rb.a_O5C5C4) * 1.5
    return float(math.sqrt((d_bond ** 2 + da1 ** 2 + da2 ** 2) / 3.0))


def _loop_score(model, L, prior):
    subset = np.zeros(model.n_atoms, bool)
    subset[L.atoms] = True
    i, j, ov = model.atom_clashes(cutoff=2.8, subset=subset)
    d = np.linalg.norm(model.xyz[i] - model.xyz[j], axis=1) if len(i) else np.zeros(0)
    severe = int(np.sum(d < 2.3))
    e_tor = float(sum(prior.chi_for(model, r, model.tor[r, TOR[nm]]) if nm == 'chi' else prior(nm, model.tor[r, TOR[nm]])
                      for r, nm in loop_torsion_residues(L)))
    return 30.0 * float(np.sum(ov ** 2)) + 2.0 * len(ov) + 40.0 * severe, e_tor, int(len(ov))


def relax_loop(model, L, rng, prior, steps=150, sigma=20.0, tol=0.03, close_at='p', extra=None):
    """Monte Carlo in loop torsion space with CCD re-closure after every move.

    extra: optional callable giving a score of the whole model that the moves must respect as well (the template
    restraints of a template model: without it the loop is relaxed by its clashes and torsions alone and leaves
    the shape the template gave it)."""
    frozen = {(L.b, 'beta'), (L.b, 'gamma')} if close_at == 'p' else set()
    free = [(r, nm) for r, nm in loop_torsion_residues(L) if (r, nm) not in frozen and nm != 'chi'
            and not (close_at == 'p' and r == L.b and nm != 'alpha')]
    tor0, puck0 = model.tor.copy(), model.puck.copy()
    cl, et, n_cl = _loop_score(model, L, prior)
    cur = cl + et + (float(extra()) if extra is not None else 0.0)
    best = (cur, tor0.copy(), n_cl)
    for step in range(steps):
        T = 3.0 * (0.2 / 3.0) ** (step / max(1, steps - 1))
        tor = model.tor.copy()
        r, nm = free[rng.integers(len(free))]
        tor[r, TOR[nm]] = (tor[r, TOR[nm]] + rng.normal(0, sigma) + 180) % 360 - 180
        ok, rmsd, tor = ccd_close(model, L, tor, model.puck, max_sweeps=40, tol=tol, close_at=close_at, frozen=frozen)
        if not ok:
            continue
        saved = model.tor.copy()
        gap = _apply(model, L, tor, model.puck)
        cl, et, n_cl = _loop_score(model, L, prior)
        new = cl + et + 100.0 * gap + (float(extra()) if extra is not None else 0.0)
        if new <= cur or rng.random() < math.exp(-(new - cur) / T):
            cur = new
            if new < best[0]:
                best = (new, model.tor.copy(), n_cl)
            if n_cl == 0 and step >= 30:
                break
        else:
            _apply(model, L, saved, model.puck)
    _apply(model, L, best[1], model.puck)
    return best[2]


def close_linker(model, L, rng, prior: TorsionPrior, attempts=24, keep=4, tol=0.03, relax_steps=150,
                 from_current=0, extra=None, restraints=None):
    """Close linker L in place (writes model.tor/puck/xyz/present). Returns a report dict.

    from_current: the first attempts start from the current torsions (e.g. taken from a template) with
    increasing Gaussian noise instead of regrowing the loop from library conformers.
    extra: optional callable adding a score for the closed candidate (e.g. template distance restraints).
    restraints: Scorer.dr; attempts from the current torsions then close by restrained_close."""
    reach = model.geom.raw['loop_reach']
    close_at = getattr(L, 'close_at', 'p' if L.n >= 1 else 'c5')
    frozen = {(L.b, 'beta'), (L.b, 'gamma')} if close_at == 'p' else set()
    free = [(r, nm) for r, nm in loop_torsion_residues(L) if (r, nm) not in frozen and nm != 'chi']
    best = None
    tried = converged = 0
    for attempt in range(attempts):
        tried += 1
        tor = model.tor.copy()
        puck = model.puck.copy()
        if attempt < from_current:
            sigma = 12.0 * attempt / max(1, from_current - 1)
            for r, nm in free:
                tor[r, TOR[nm]] = (tor[r, TOR[nm]] + rng.normal(0, sigma) + 180) % 360 - 180
        elif L.n >= 1:
            grow_loop(model, L, rng, tor, puck, reach)
        else:
            lib = model.geom.loop_library
            row = lib[rng.integers(len(lib))]
            for r, nm in ((L.a, 'epsilon'), (L.a, 'zeta'), (L.b, 'alpha'), (L.b, 'beta'), (L.b, 'gamma')):
                tor[r, TOR[nm]] = row[LIB_COLS.index(nm)]
        if attempt < from_current and L.n >= 1:
            ok, rmsd, tor = restrained_close(model, L, tor, puck, restraints, close_at=close_at, frozen=frozen, tol=tol)
        else:
            ok, rmsd, tor = ccd_close(model, L, tor, puck, tol=tol, close_at=close_at, frozen=frozen)
        if not ok:
            continue
        converged += 1
        saved = (model.tor.copy(), model.puck.copy())
        gap = _apply(model, L, tor, puck)
        clash_score, e_tor, n_cl = _loop_score(model, L, prior)
        score = clash_score + e_tor + 100.0 * gap + (float(extra()) if extra is not None else 0.0)
        cand = {'score': score, 'clashes': n_cl, 'torsion_energy': e_tor, 'gap_rmsd': gap,
                'tor': model.tor.copy(), 'puck': model.puck.copy()}
        model.tor[:], model.puck[:] = saved
        cand['template'] = attempt < from_current
        if best is None or score < best['score']:
            best = cand
        if converged >= keep and best['clashes'] == 0 and attempt >= from_current - 1:
            break
        if best is not None and best.get('template') and attempt >= from_current - 1:
            break           # template-shaped closure found: keep it (clashes are relieved later with restraints)
    report = {'a': L.a + 1, 'b': L.b + 1, 'n': L.n, 'kind': L.kind, 'attempts': tried,
              'converged_attempts': converged, 'closure_point': "O3'-P" if close_at == 'p' else "O5'-C5'"}
    if best is None:
        model.present[L.atoms] = False
        report['closed'] = False
        return report
    gap = _apply(model, L, best['tor'], best['puck'])
    relaxed = False
    if best['clashes'] and relax_steps and not best.get('template'):
        relax_loop(model, L, rng, prior, steps=relax_steps, tol=tol, close_at=close_at)
        relaxed = True
    gap = _apply(model, L, model.tor, model.puck)
    _, e_tor, n_cl = _loop_score(model, L, prior)
    report.update({'closed': True, 'gap_rmsd': round(gap, 4), 'clashes': n_cl,
                   'torsion_energy': round(e_tor, 2), 'relaxed': relaxed})
    if best.get('template'):
        report['method'] = 'template'
    return report


def refine_chi(model, L, prior, choices=(-160.0, -120.0, -75.0, 60.0)):
    """Greedy glycosidic-angle choice for loop residues to reduce atom overlaps."""
    from .build import BASE_ATOMS, GLY
    changed = 0
    for m in L.loop:
        k = next((i for i, d in enumerate(model.dofs) if d.res == m and d.name == 'chi'), None)
        b = model.seq[m]
        base_ids = np.array([model.idx[(m, nm)] for nm in BASE_ATOMS[b]])
        subset = np.zeros(model.n_atoms, bool)
        subset[base_ids] = True

        def score():
            _, _, ov = model.atom_clashes(subset=subset)
            return 30.0 * float(np.sum(ov ** 2)) + float(prior.chi_for(model, m, model.tor[m, TOR['chi']]))
        best_val = model.tor[m, TOR['chi']]
        best_score = score()
        for target in choices:
            delta = ((target - model.tor[m, TOR['chi']]) + 180) % 360 - 180
            _rotate_base(model, m, base_ids, k, delta)
            sc = score()
            if sc < best_score - 1e-9:
                best_score, best_val = sc, model.tor[m, TOR['chi']]
        back = ((best_val - model.tor[m, TOR['chi']]) + 180) % 360 - 180
        _rotate_base(model, m, base_ids, k, back)
        changed += 1
    return changed


def _rotate_base(model, m, base_ids, k, delta):
    from .fold import TOR as _T
    from .geomutil import rotation_about_axis
    if k is not None:
        model.rotate(k, delta)
        return
    from .build import GLY
    b = model.seq[m]
    u = model.xyz[model.idx[(m, "C1'")]]
    v = model.xyz[model.idx[(m, GLY[b])]]
    R = rotation_about_axis(v - u, math.radians(delta))
    model.xyz[base_ids] = (model.xyz[base_ids] - v) @ R.T + v
    model.tor[m, _T['chi']] = (model.tor[m, _T['chi']] + delta + 180) % 360 - 180


def final_relief(model, rng, prior, relax_steps=120, extra=None):
    """Post-closure clash relief with every atom present.

    Only moves that cannot break other loops are used: closure loops are relaxed with CCD
    re-closure, tail torsions are rotated (tails are chain ends), and loop glycosidic angles
    are re-chosen. Tree-linker backbone torsions are not touched here (they carry stems).

    extra: optional callable, a score of the whole model added to the score of the loop and tail moves (the
    template restraints of a template model, so that the relief does not undo the fit to the template).
    """
    report = {'relaxed_loops': 0, 'tail_steps': 0}
    for L in model.linkers:
        if L.kind not in ('closure', 'hairpin'):
            continue
        n_cl, _ = _loop_clashes(model, L)
        if n_cl:
            close_at = getattr(L, 'close_at', 'p' if L.n >= 1 else 'c5')
            relax_loop(model, L, rng, prior, steps=relax_steps, close_at=close_at, extra=extra)
            report['relaxed_loops'] += 1
    tails = [L for L in model.linkers if L.kind in ('tail5', 'tail3')]
    for L in tails:
        ks = [k for k, d in enumerate(model.dofs) if d.linker == L.id]
        if not ks:
            continue
        sub = np.zeros(model.n_atoms, bool)
        sub[L.atoms] = True

        def tail_score():
            _, _, ov = model.atom_clashes(subset=sub)
            e = sum(float(prior(model.dofs[k].name, model.tor[model.dofs[k].res, TOR[model.dofs[k].name]])) for k in ks)
            return 30.0 * float(np.sum(ov ** 2)) + 2.0 * len(ov) + e + (float(extra()) if extra is not None else 0.0)
        cur = tail_score()
        for step in range(200):
            k = ks[rng.integers(len(ks))]
            delta = float(rng.normal(0, 25.0))
            old_xyz, old_tor = model.xyz.copy(), model.tor.copy()
            model.rotate(k, delta)
            new = tail_score()
            if new <= cur:
                cur = new
            else:
                model.xyz[:], model.tor[:] = old_xyz, old_tor
            report['tail_steps'] += 1
    for L in model.linkers:
        if L.loop:
            refine_chi(model, L, prior)
    return report


def finish_closure(model, L, rng, prior, tol=0.03, keep_closed=False, **fallback):
    """Close an explicit (already sampled) loop exactly with CCD from its current torsions;
    fall back to regrowth (close_linker, with `fallback` as its keyword arguments: e.g. a restrained closure that
    starts from the current torsions for a loop holding a pseudoknot strand or a fragment) if CCD does not
    converge or leaves severe clashes. `relax_extra` among them is not for close_linker: it is the extra score
    of the relaxation tried before (relax_loop).

    keep_closed: when CCD closes the loop but close contacts stay, and growing it again fails (a loop that only
    just spans its two ends has no other conformation), keep the closed loop with its contacts; the later steps
    (relief, Cartesian refinement, validation) deal with them or reject the model."""
    close_at = getattr(L, 'close_at', 'p')
    frozen = {(L.b, 'beta'), (L.b, 'gamma')} if close_at == 'p' else set()
    start_cb = model.chainbreak(L)
    strained = None
    ok, rmsd, tor = ccd_close(model, L, model.tor, model.puck, tol=tol, close_at=close_at, frozen=frozen)
    report = {'a': L.a + 1, 'b': L.b + 1, 'n': L.n, 'kind': L.kind,
              'closure_point': "O3'-P" if close_at == 'p' else "O5'-C5'",
              'chainbreak_before_A': round(math.sqrt(start_cb / 3.0), 3)}
    if ok:
        saved = (model.tor.copy(), model.puck.copy())
        gap = _apply(model, L, tor, model.puck)
        _, e_tor, n_cl = _loop_score(model, L, prior)
        subset = np.zeros(model.n_atoms, bool)
        subset[L.atoms] = True
        i, j, ov = model.atom_clashes(cutoff=2.2, polar_cutoff=2.2, subset=subset)
        if len(ov) == 0:
            report.update({'closed': True, 'method': 'ccd_from_search', 'gap_rmsd': round(gap, 4), 'clashes': n_cl,
                           'torsion_energy': round(e_tor, 2), 'relaxed': False})
            return report
        relax_loop(model, L, rng, prior, steps=120, tol=tol, close_at=close_at, extra=fallback.get('relax_extra'))
        gap = _apply(model, L, model.tor, model.puck)
        i, j, ov = model.atom_clashes(cutoff=2.2, polar_cutoff=2.2, subset=subset)
        if len(ov) == 0:
            _, e_tor, n_cl = _loop_score(model, L, prior)
            report.update({'closed': True, 'method': 'ccd_from_search+relax', 'gap_rmsd': round(gap, 4),
                           'clashes': n_cl, 'torsion_energy': round(e_tor, 2), 'relaxed': True})
            return report
        if keep_closed:
            strained = (model.tor.copy(), model.puck.copy(), int(len(ov)))
        model.tor[:], model.puck[:] = saved
        _apply(model, L, model.tor, model.puck)
    rep = close_linker(model, L, rng, prior, **{k: v for k, v in fallback.items() if k != 'relax_extra'})
    rep['method'] = 'restrained' if rep.get('method') == 'template' else 'regrow'
    rep['chainbreak_before_A'] = report['chainbreak_before_A']
    if not rep.get('closed') and strained is not None:
        gap = _apply(model, L, strained[0], strained[1])
        model.present[model.never] = False
        _, e_tor, n_cl = _loop_score(model, L, prior)
        report.update({'closed': True, 'method': 'ccd_from_search+contacts', 'gap_rmsd': round(gap, 4),
                       'clashes': n_cl, 'close_contacts': strained[2], 'torsion_energy': round(e_tor, 2),
                       'relaxed': True})
        return report
    return rep


_METRIC_ATOMS = ('P', "C4'", "C1'")
_METRIC_CELLS = 4_000_000           # torsions x atoms of the displacement metric of joint_close (about 100 MB)


def loop_gap(model, L):
    """By how much the explicit loop L misses closure: (gap, end, target). `end` are the three atoms at the end of
    the chain built from residue a through the loop, `target` the positions that residue b asks for (3 x 3 each);
    gap = (end - target) as 9 numbers (A)."""
    close_at = getattr(L, 'close_at', 'p')
    chain, _ = _mainchain(model, L, model.tor, model.puck, close_at)
    end = np.asarray(chain[-3:], float)
    target = np.asarray(_targets(model, L, model.tor, close_at), float)
    return (end - target).ravel(), end, target


def _superposed_rms(a, b):
    a, b = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    rot = u @ np.diag([1.0, 1.0, float(np.sign(np.linalg.det(u @ vt)))]) @ vt
    return float(np.sqrt(np.mean(np.sum((a @ rot - b) ** 2, axis=1))))


def joint_close(model, loops=None, tol=0.02, open_above=0.03, max_iter=40, max_turn=20.0, max_shift=0.5,
                shift_unit=0.3, turn_unit=15.0):
    """Close the explicit loops that their own torsions cannot close, by the smallest motion of the rest of the chain.

    A template can ask for two helix ends at a distance that the loop between them only just spans, or does not
    span. The search then leaves that loop with a gap, and neither CCD on the loop nor growing it again closes it.
    Here every torsion that moves one end of such a loop against the other takes part (the loop's own torsions and
    the torsions elsewhere along the chain), together with the own torsions of every other loop that these open in
    turn. The conditions are the 9 gap coordinates of each of those loops. Each Gauss-Newton step is the one of
    least cost; the cost is the mean squared displacement of the atoms P, C4' and C1' (rigid motion of the whole
    molecule removed) in units of `shift_unit` (A), plus the squared turns in units of `turn_unit` (degrees).

    loops: the loops known not to close (default: every explicit loop with a gap above `open_above`). A loop that
    was never built (its growth failed) first gets what its own torsions can do (CCD from the current torsions).
    All loops must be explicit. Returns a report; if the loops do not all close, the model is put back as it was."""
    active = [L for L in model.loop_linkers if L.id in model.active_loops]
    before = (model.xyz.copy(), model.tor.copy(), model.present.copy())
    for L in active:                              # a failed regrowth marks the atoms of its loop absent
        if loops is not None and any(L.id == x.id for x in loops) and not model.present[L.atoms].all():
            close_at = getattr(L, 'close_at', 'p')
            frozen = {(L.b, 'beta'), (L.b, 'gamma')} if close_at == 'p' else set()
            model.tor[:] = ccd_close(model, L, model.tor, model.puck, close_at=close_at, frozen=frozen)[2]
        model._build_linker(L)
    model.present[model.never] = False

    def size(g):
        return math.sqrt(float(g @ g) / 3.0)
    gaps = {L.id: size(loop_gap(model, L)[0]) for L in active}
    bad = {L.id for L in loops} if loops is not None else {lid for lid, g in gaps.items() if g > open_above}
    bad &= set(gaps)
    report = {'open_loops': len(bad), 'gap_before_A': round(max([gaps[lid] for lid in bad] or [0.0]), 3),
              'iterations': 0}
    if not bad:
        report['closed'] = True
        return report
    cand = [k for k in model.active_dofs if model.dofs[k].name != 'chi']
    ks = {k for k in cand if any(x.id in bad for x in model.dof_loops.get(k, ()))}
    cons = {x.id: x for k in ks for x in model.dof_loops[k]}
    if not any(model.dofs[k].linker not in cons for k in ks):
        report['closed'] = False                  # only the own torsions of the loop: nothing else can give way
        model.xyz[:], model.tor[:], model.present[:] = before
        return report
    ks = sorted(ks | {k for k in cand if model.dofs[k].linker in cons})
    dofs = [model.dofs[k] for k in ks]
    K = len(ks)
    order = sorted(cons)
    row = {lid: 9 * c for c, lid in enumerate(order)}
    # which end of a loop a torsion carries: +1 the built end (the loop's own torsion, or the side of residue a),
    # -1 the target (the side of residue b)
    carries = []
    for c, k in enumerate(ks):
        ms = model._moved_sets[k]
        for x in model.dof_loops.get(k, ()):
            own = dofs[c].linker == x.id
            carries.append((c, x.id, 1.0 if own or model.idx[(x.a, "C4'")] in ms else -1.0))
    iu = np.array([d.u for d in dofs])
    iv = np.array([d.v for d in dofs])
    sel = np.where(model.present & np.isin(np.asarray(model.atom_name), _METRIC_ATOMS))[0]
    sel = sel[::max(1, -(-K * len(sel) // _METRIC_CELLS))]      # a very long chain: fewer atoms, bounded memory
    n = len(sel)
    col = np.full(model.n_atoms, -1)
    col[sel] = np.arange(n)
    moved = []                                    # per torsion: which of the metric atoms it moves
    for d in dofs:
        m = col[d.moved] if len(d.moved) else np.zeros(0, int)
        moved.append(m[m >= 0])
    report.update(loops=len(order), torsions=K)

    def state():
        g, e, t = zip(*(loop_gap(model, cons[lid]) for lid in order))
        return np.concatenate(g), dict(zip(order, e)), dict(zip(order, t))

    def worst(r):
        return float(np.sqrt(np.max(np.sum(r.reshape(-1, 9) ** 2, axis=1)) / 3.0))
    start = (model.xyz.copy(), model.tor.copy())
    R, E, T = state()
    turned = np.zeros(K)
    rad = math.radians(1.0)
    for it in range(max_iter):
        if worst(R) <= tol:
            break
        x = model.xyz
        ax = x[iv] - x[iu]
        ax /= np.linalg.norm(ax, axis=1)[:, None]
        piv = x[iv]
        J = np.zeros((len(R), K))
        for c, lid, sign in carries:
            pts = E[lid] if sign > 0 else T[lid]
            J[row[lid]:row[lid] + 9, c] = sign * rad * np.cross(ax[c], pts - piv[c]).ravel()
        X = x[sel]
        G = np.zeros((K, n, 3))
        for c, m in enumerate(moved):
            if len(m):
                G[c, m] = rad * np.cross(ax[c], X[m] - piv[c])
        G = G.reshape(K, 3 * n)
        Xc = X - X.mean(0)
        rigid = np.zeros((n, 3, 6))
        for q in range(3):
            unit = np.zeros(3)
            unit[q] = 1.0
            rigid[:, q, q] = 1.0
            rigid[:, :, 3 + q] = np.cross(unit, Xc)
        Q, _ = np.linalg.qr(rigid.reshape(3 * n, 6))
        G -= (G @ Q) @ Q.T
        M = G @ G.T
        W = np.linalg.solve(M / (n * shift_unit ** 2) + np.eye(K) / turn_unit ** 2, J.T)
        A = J @ W
        A += 1e-8 * (np.trace(A) / len(A) + 1e-12) * np.eye(len(A))
        try:
            step = -W @ np.linalg.solve(A, R)
        except np.linalg.LinAlgError:
            step = -W @ np.linalg.lstsq(A, R, rcond=None)[0]
        shift = math.sqrt(max(0.0, float(step @ M @ step)) / n)
        step *= min(1.0, max_turn / (float(np.max(np.abs(step))) + 1e-12), max_shift / (shift + 1e-12))
        old = (model.xyz.copy(), model.tor.copy())
        for _ in range(5):
            for c, k in enumerate(ks):
                if abs(step[c]) > 1e-7:
                    model.rotate(k, float(step[c]))
            R2, E2, T2 = state()
            if float(R2 @ R2) < float(R @ R):
                R, E, T = R2, E2, T2
                turned += step
                break
            model.xyz[:], model.tor[:] = old
            step *= 0.5
        else:
            break
        report['iterations'] = it + 1
    model.present[model.never] = False
    report['gap_after_A'] = round(worst(R), 4)
    report['closed'] = bool(worst(R) <= tol)
    if not report['closed']:
        model.xyz[:], model.tor[:], model.present[:] = before
        return report
    report['largest_turn_deg'] = round(float(np.max(np.abs(turned))), 1)
    report['moved_rms_A'] = round(_superposed_rms(start[0][sel], model.xyz[sel]), 3)
    return report
