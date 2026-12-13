"""Coarse scoring and simulated-annealing search over fold-tree torsions (v2 engine).

Score terms (dimensionless, kT-like model units; NOT free energies):
  clash        soft overlap between coarse sites (P, C4', C1', base centroid) of residues
               in different rigid groups, |i-j| > 1
  feasibility  closure linkers whose anchors are farther apart than the calibrated
               99.5th-percentile reach of an n-nt loop
  compaction   one-sided harmonic restraint Rg > Rg0 = 5.5 N^(1/3) A (empirical scaling of
               folded RNAs, Hyeon, Dima & Thirumalai 2006) - a mean-field stand-in for
               unknown tertiary contacts
  stacking     reward for coaxially stacked helix ends (distance and facing geometry)
  hairpin      excluded volume of not-yet-built hairpin loops (pseudo-site)
  electro      screened Debye-Hueckel phosphate repulsion (lambda = 10 A, reduced charge)
  torsion      -ln p(torsion) of calibrated loop residues for every free torsion
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import math

import numpy as np
from scipy.spatial import cKDTree

from .build import BASE_ATOMS
from .fold import FoldModel, TOR, LIB_COLS
from .loops import TorsionPrior

SITE_P, SITE_C4, SITE_C1, SITE_B = range(4)
THR = np.array([[4.5, 3.6, 3.6, 3.6],
                [3.6, 3.6, 3.6, 3.4],
                [3.6, 3.6, 3.6, 3.4],
                [3.6, 3.4, 3.4, 3.0]])


@dataclass(frozen=True)
class ScoreWeights:
    clash: float = 3.0
    atom_clash: float = 3.0
    feasibility: float = 3.0
    chainbreak: float = 3.0
    compaction: float = 0.3
    rg_coefficient: float = 5.5
    compaction_branched_only: bool = True   # apply Rg prior only to branched 2D (multiloop or >1 root stem)
    stacking: float = 4.0
    hairpin: float = 1.0
    electro: float = 1.5
    debye_length: float = 10.0
    torsion: float = 1.0
    restraint: float = 0.5                  # crossing (pseudoknot) / tertiary base-pair restraints
    pull: float = 2.0                       # interactive pull restraints (bias; removed before relaxation)
    template: float = 1.0                   # C4'-C4' distance restraints from a template or junction motif
    modification: float = 1.0               # interactions made by modified nucleotides (modinteract.py)


def is_branched(pairs):
    """True if the nested 2D has a multiloop (a pair enclosing >= 2 helices) or >= 2 root helices."""
    from .fold import stems_from_pairs
    stems = stems_from_pairs(sorted(pairs))
    if not stems:
        return False
    outer = [(s[0][0], s[0][1]) for s in stems]
    inner = [(s[-1][0], s[-1][1]) for s in stems]

    def children(lo, hi):
        kids = [o for o in outer if lo < o[0] and o[1] < hi]
        return [k for k in kids if not any(o != k and o[0] < k[0] and k[1] < o[1] and lo < o[0] and o[1] < hi
                                               for o in outer)]
    if len(children(-1, 10 ** 9)) >= 2:
        return True
    return any(len(children(i, j)) >= 2 for i, j in inner)


CENTRAL_HBOND = {('G', 'C'): ('N1', 'N3'), ('C', 'G'): ('N3', 'N1'), ('A', 'U'): ('N1', 'N3'),
                 ('U', 'A'): ('N3', 'N1'), ('G', 'U'): ('N1', 'O2'), ('U', 'G'): ('O2', 'N1')}


# Two nucleotides "in contact": C1'-C1' at most 12 A, the definition under which the CASP17 winner (Nucleo) feeds
# base pairs, pseudoknots included, to its network. A Watson-Crick pair has 10.5 A.
CONTACT_MAX = 12.0


class Scorer:
    def __init__(self, model: FoldModel, weights: ScoreWeights = ScoreWeights(), prior: TorsionPrior | None = None,
                 restraints=(), pull_restraints=(), distance_restraints=None, restraint_mode='pair'):
        self.m = model
        # 'pair': a restrained pair must have base-pair geometry (C1'-C1' 10.5 A and its central hydrogen bond);
        # 'contact': the two nucleotides must only be near each other (C1'-C1' <= CONTACT_MAX, one-sided)
        self.restraint_contact = restraint_mode == 'contact'
        self.w = weights
        self.prior = prior or TorsionPrior(model.geom)
        I = model.idx
        n = model.n
        self.p_idx = np.array([I[(r, 'P')] for r in range(n)])
        self.c4_idx = np.array([I[(r, "C4'")] for r in range(n)])
        self.c1_idx = np.array([I[(r, "C1'")] for r in range(n)])
        flat, offs = [], []
        for r, b in enumerate(model.seq):
            offs.append(len(flat))
            flat += [I[(r, nm)] for nm in BASE_ATOMS[b] if nm not in ('N6', 'O6', 'N2', 'N4', 'O4', 'O2')]
        self.base_flat = np.array(flat)
        self.base_offs = np.array(offs)
        self.base_cnt = np.diff(np.append(self.base_offs, len(flat)))
        # residue group: body for stem residues, linker id otherwise
        group = np.array(model.res_body, dtype=int)
        for L in model.linkers:
            for r in L.loop:
                group[r] = 1000 + L.id
        self.group = group
        self.stem_body = np.array([model.bodies[g].kind == 'stem' if g >= 0 and g < 1000 else False for g in group])
        # closure feasibility
        reach = model.geom.raw['loop_reach']
        self.closures = []
        for L in model.linkers:
            if L.kind == 'closure':
                nn = min(L.n, len(reach['p995']) - 1)
                hi = reach['p995'][nn] + 1.0 + max(0, L.n - nn) * 5.5
                self.closures.append((I[(L.a, "O3'")], I[(L.b, "C5'")], hi, 2.5 if L.n == 0 else 0.0, L.id))
        # helix ends
        self.ends = []      # (body, (i, j) end pair, (i2, j2) neighbour pair or None)
        for body in model.bodies:
            if body.kind != 'stem':
                continue
            p = body.pairs
            self.ends.append((body.id, p[0], p[1] if len(p) > 1 else None, -1))
            self.ends.append((body.id, p[-1], p[-2] if len(p) > 1 else None, +1))
        self.hairpins = []
        self.loop_linkers = [L for L in model.linkers if L.kind in ('closure', 'hairpin')]
        for L in model.linkers:
            if L.kind == 'hairpin':
                end = next(k for k, e in enumerate(self.ends) if e[1] == (L.a, L.b))
                self.hairpins.append((end, 4.5 + 0.35 * max(0, L.n - 4), 4.0 + 0.5 * max(0, L.n - 4), 1000 + L.id, L.id))
        self.rg0 = weights.rg_coefficient * n ** (1.0 / 3.0)
        # base-pair restraints (pairs that cannot be part of the nested fold tree)
        loop_of = {}
        for L in model.linkers:
            if L.kind in ('closure', 'hairpin'):
                for r in L.loop:
                    loop_of[r] = L
        self.restraints = []
        for i, j in restraints:
            i, j = min(i, j), max(i, j)
            hb = CENTRAL_HBOND.get((model.seq[i], model.seq[j]))
            item = {'i': i, 'j': j, 'c1': (I[(i, "C1'")], I[(j, "C1'")]),
                    'hb': None if hb is None else (I[(i, hb[0])], I[(j, hb[1])])}
            for key, r in (('pi', i), ('pj', j)):
                L = loop_of.get(r)
                item[key] = None if L is None else (I[(L.a, "C4'")], I[(L.b, "C4'")], L.id,
                                                      min(6.0 * min(r - L.a, L.b - r), 6.0 + 1.0 * L.n))
            self.restraints.append(item)
        # pull restraints: target distances between atoms taken from an interactively deformed structure.
        # Atoms in loops that are not built yet are represented by the midpoint of the loop's flanking C4'
        # atoms, with the loop's reach added to the tolerance.
        self.pull = []
        self.pull_scale = 1.0
        for p in pull_restraints:
            ends = []
            for r, atom in ((p['i'], p.get('a', "C4'")), (p['j'], p.get('b', "C4'"))):
                L = loop_of.get(r)
                proxy = None if L is None else (I[(L.a, "C4'")], I[(L.b, "C4'")],
                                                min(6.0 * min(r - L.a, L.b - r), 6.0 + 1.0 * L.n))
                ends.append((I[(r, atom)], proxy))
            self.pull.append((ends[0], ends[1], float(p['target']), float(p.get('tol', 1.5))))
        self._init_distance_restraints(distance_restraints, loop_of)
        self.branched = is_branched(model.pairs)
        self.compaction_on = (not weights.compaction_branched_only) or self.branched
        self.clash_scale = 1.0
        self.dr_scale = 1.0             # distance restraints on (1) or off (0)
        self.atom_clash_from = 1.0      # all-atom sterics only once the steric ramp reaches this scale
        self.dof_names = [d.name for d in model.dofs]
        self.dof_res = np.array([d.res for d in model.dofs], dtype=int)
        self.dof_col = np.array([TOR[d.name] for d in model.dofs], dtype=int)
        self.modint = None
        if getattr(model, 'modifications', None):
            from .modinteract import ModInteractions
            mi = ModInteractions(model)
            self.modint = mi if mi.active else None

    def _init_distance_restraints(self, dr, loop_of):
        """C4'-C4' flat-bottom distance restraints {'i','j','d','tol'} (template or junction motif).

        Residues of loops that are not built yet are represented by the midpoint of the loop's flanking C4'
        atoms, with the loop's reach added to the tolerance."""
        self.dr = None
        if not dr or not len(dr.get('i', ())):
            return
        I = self.m.idx
        i = np.asarray(dr['i'], int)
        j = np.asarray(dr['j'], int)
        prox = np.zeros((self.m.n, 3))
        for r in range(self.m.n):
            L = loop_of.get(r)
            c4 = I[(r, "C4'")]
            prox[r] = (c4, c4, 0.0) if L is None else (I[(L.a, "C4'")], I[(L.b, "C4'")],
                                                       min(6.0 * min(r - L.a, L.b - r), 6.0 + 1.0 * L.n))
        self.dr = {'ia': self.c4_idx[i], 'ib': self.c4_idx[j], 'd': np.asarray(dr['d'], float),
                   'tol': np.asarray(dr['tol'], float), 'w': np.asarray(dr.get('w', np.ones(len(i))), float),
                   'pa': prox[i].astype(int)[:, :2], 'pb': prox[j].astype(int)[:, :2], 'aa': prox[i, 2], 'ab': prox[j, 2],
                   'norm': self.m.n / max(1.0, float(np.sum(dr.get('w', np.ones(len(i))))))}

    def distance_restraint_energy(self):
        """Weighted mean squared violation (A^2) of the distance restraints, scaled by the chain length."""
        dr = self.dr
        if dr is None:
            return 0.0
        x, pres = self.m.xyz, self.m.present
        pa_ok = pres[dr['ia']]
        pb_ok = pres[dr['ib']]
        A = np.where(pa_ok[:, None], x[dr['ia']], 0.5 * (x[dr['pa'][:, 0]] + x[dr['pa'][:, 1]]))
        B = np.where(pb_ok[:, None], x[dr['ib']], 0.5 * (x[dr['pb'][:, 0]] + x[dr['pb'][:, 1]]))
        allow = np.where(pa_ok, 0.0, dr['aa']) + np.where(pb_ok, 0.0, dr['ab'])
        d = np.sqrt(np.sum((A - B) ** 2, axis=1))
        v = np.maximum(0.0, np.abs(d - dr['d']) - dr['tol'] - allow)
        return float(np.sum(dr['w'] * v * v) * dr['norm'])

    def distance_restraint_stats(self):
        """Fraction of restraints satisfied within tolerance and RMS deviation (built residues only)."""
        dr = self.dr
        if dr is None:
            return None
        x, pres = self.m.xyz, self.m.present
        ok = pres[dr['ia']] & pres[dr['ib']]
        if not ok.any():
            return None
        d = np.linalg.norm(x[dr['ia'][ok]] - x[dr['ib'][ok]], axis=1)
        dev = d - dr['d'][ok]
        return {'n': int(ok.sum()), 'satisfied': round(float(np.mean(np.abs(dev) <= dr['tol'][ok])), 3),
                'rms_deviation_A': round(float(np.sqrt(np.mean(dev ** 2))), 2)}

    # ------------------------------------------------------------------ sites
    def base_centroids(self):
        x = self.m.xyz[self.base_flat]
        return np.add.reduceat(x, self.base_offs, axis=0) / self.base_cnt[:, None]

    def _end_geometry(self, bc):
        """centres, outward unit vectors and validity of helix ends."""
        m = self.m
        x = m.xyz
        cen = np.zeros((len(self.ends), 3))
        out = np.zeros((len(self.ends), 3))
        for k, (body, (i, j), nb, sign) in enumerate(self.ends):
            c = 0.5 * (bc[i] + bc[j])
            cen[k] = c
            if nb is not None:
                v = c - 0.5 * (bc[nb[0]] + bc[nb[1]])
            else:
                a = x[self.c1_idx[j]] - x[self.c1_idx[i]]
                g = c - 0.5 * (x[self.c1_idx[i]] + x[self.c1_idx[j]])
                v = np.cross(a, g) * sign
            nv = np.linalg.norm(v)
            out[k] = v / nv if nv > 1e-6 else 0.0
        return cen, out

    # ------------------------------------------------------------------ energy
    def __call__(self, detail=False):
        m = self.m
        w = self.w
        x = m.xyz
        pres = m.present
        bc = self.base_centroids()
        res_ok = pres[self.c4_idx]
        rids = np.where(res_ok)[0]
        # coarse sites
        pts = [x[self.c4_idx[rids]], x[self.c1_idx[rids]], bc[rids]]
        typ = [np.full(len(rids), SITE_C4), np.full(len(rids), SITE_C1), np.full(len(rids), SITE_B)]
        rr = [rids, rids, rids]
        p_ok = rids[pres[self.p_idx[rids]]]
        pts.append(x[self.p_idx[p_ok]])
        typ.append(np.full(len(p_ok), SITE_P))
        rr.append(p_ok)
        S = np.vstack(pts)
        T = np.concatenate(typ)
        R = np.concatenate(rr)
        G = self.group[R]
        tree = cKDTree(S)
        pairs = tree.query_pairs(4.5, output_type='ndarray')
        e_clash = 0.0
        if len(pairs):
            i, j = pairs[:, 0], pairs[:, 1]
            keep = (np.abs(R[i] - R[j]) > 1) & ~((G[i] == G[j]) & (G[i] < 1000))
            i, j = i[keep], j[keep]
            if len(i):
                d = np.linalg.norm(S[i] - S[j], axis=1)
                ov = THR[T[i], T[j]] - d
                ov = ov[ov > 0]
                e_clash = float(np.sum(ov ** 2))
        # electrostatics on phosphates
        e_el = 0.0
        if w.electro and len(p_ok) > 1:
            P = x[self.p_idx[p_ok]]
            gp = self.group[p_ok]
            pp = cKDTree(P).query_pairs(2.0 * w.debye_length, output_type='ndarray')
            if len(pp):
                a, b = pp[:, 0], pp[:, 1]
                keep = ~((gp[a] == gp[b]) & (gp[a] < 1000)) & (np.abs(p_ok[a] - p_ok[b]) > 1)
                a, b = a[keep], b[keep]
                d = np.maximum(np.linalg.norm(P[a] - P[b], axis=1), 3.0)
                e_el = float(np.sum(1.8 * np.exp(-d / w.debye_length) / d))
        # compaction (C4' sites of present residues)
        c4 = x[self.c4_idx[rids]]
        rg = float(np.sqrt(np.mean(np.sum((c4 - c4.mean(axis=0)) ** 2, axis=1))))
        e_rg = max(0.0, rg - self.rg0) ** 2 if self.compaction_on else 0.0
        # feasibility of closure linkers
        e_f = 0.0
        for ia, ib, hi, lo, lid in self.closures:
            if lid in m.active_loops:
                continue
            d = float(np.linalg.norm(x[ia] - x[ib]))
            if d > hi:
                e_f += (d - hi) ** 2
            elif d < lo:
                e_f += (lo - d) ** 2
        # helix-end stacking
        e_st = 0.0
        e_hp = 0.0
        n_stacks = 0
        if self.ends:
            cen, out = self._end_geometry(bc)
            if len(self.ends) > 1:
                ends_body = np.array([e[0] for e in self.ends])
                diff = cen[None, :, :] - cen[:, None, :]
                dist = np.linalg.norm(diff, axis=2)
                iu, ju = np.where(np.triu(dist < 7.5, 1))
                for a, b in zip(iu, ju):
                    if ends_body[a] == ends_body[b]:
                        continue
                    d = dist[a, b]
                    v = diff[a, b] / d
                    f1 = float(np.dot(v, out[a]))
                    f2 = float(-np.dot(v, out[b]))
                    if f1 <= 0.3 or f2 <= 0.3:
                        continue
                    s = math.exp(-0.5 * ((d - 3.9) / 1.0) ** 2) * min(1.0, f1 / 0.8) * min(1.0, f2 / 0.8)
                    e_st -= s
                    n_stacks += s > 0.5
            # hairpin loop pseudo-sites
            hps = [h for h in self.hairpins if h[4] not in m.active_loops]
            if hps:
                hp = np.array([cen[k] + out[k] * off for k, off, rad, _, _ in hps])
                rad = np.array([r for _, _, r, _, _ in hps])
                hp_body = [self.ends[k][0] for k, _, _, _, _ in hps]
                hp_loop = [g for _, _, _, g, _ in hps]
                hits = cKDTree(S).query_ball_point(hp, rad.max() + 1.0)
                for h, (pt, rr_, body, own) in enumerate(zip(hp, rad, hp_body, hp_loop)):
                    if not hits[h]:
                        continue
                    idx = np.array(hits[h])
                    idx = idx[(G[idx] != body) & (G[idx] != own)]
                    if len(idx):
                        d = np.linalg.norm(S[idx] - pt, axis=1)
                        ov = rr_ - d
                        e_hp += float(np.sum(ov[ov > 0] ** 2))
        # torsion prior on free torsions
        e_t = 0.0
        act = m.active_dofs
        if act:
            key = len(act)
            if getattr(self, '_tor_key', None) != key:
                self._tor_key = key
                self._tor_sel = {name: np.array([k for k in act if self.dof_names[k] == name], int)
                                 for name in ('alpha', 'beta', 'gamma', 'epsilon', 'zeta', 'chi')}
                # modified nucleotides with a syn/anti preference: their own chi prior instead of the library one
                self._chi_mod = []
                if m.pref_chi:
                    for k in self._tor_sel['chi']:
                        r = int(self.dof_res[k])
                        if r in m.pref_chi:
                            mode, _p, kt = m.pref_chi[r]
                            self._chi_mod.append((r, self.prior.chi_table(mode, kt)))
            for name, sel in self._tor_sel.items():
                if len(sel):
                    e_t += float(np.sum(self.prior(name, m.tor[self.dof_res[sel], self.dof_col[sel]])))
            for r, table in self._chi_mod:
                c = m.tor[r, TOR['chi']]
                e_t += float(table[int(c + 180.0) % 360] - self.prior('chi', c))
        e_ac = 0.0
        if w.atom_clash and self.clash_scale >= self.atom_clash_from:
            e_ac = m.atom_overlap_energy()
        e_rs = 0.0
        for rs in self.restraints:
            ia, ib = rs['c1']
            if pres[ia] and pres[ib]:
                d = float(np.linalg.norm(x[ia] - x[ib]))
                if self.restraint_contact:
                    e_rs += max(0.0, d - CONTACT_MAX) ** 2
                    continue
                e_rs += max(0.0, abs(d - 10.5) - 0.7) ** 2
                if rs['hb'] is not None:
                    d = float(np.linalg.norm(x[rs['hb'][0]] - x[rs['hb'][1]]))
                    e_rs += max(0.0, abs(d - 2.95) - 0.3) ** 2
            else:
                # proxies for residues in loops not yet built: closing-pair midpoint + reach allowance
                pts, allow = [], 0.0
                for key, k in (('pi', ia), ('pj', ib)):
                    if pres[k]:
                        pts.append(x[k])
                    else:
                        pa, pb, _, al = rs[key]
                        pts.append(0.5 * (x[pa] + x[pb]))
                        allow += al
                d = float(np.linalg.norm(pts[0] - pts[1]))
                e_rs += 0.25 * max(0.0, d - (CONTACT_MAX if self.restraint_contact else 10.5) - allow) ** 2
        e_pull = 0.0
        if self.pull and self.pull_scale:
            e_pull = self.pull_energy()
        e_cb = 0.0
        for L in self.loop_linkers:
            if L.id in m.active_loops:
                e_cb += m.chainbreak(L)
        e_dr = self.distance_restraint_energy() if self.dr is not None and w.template else 0.0
        e_mod = self.modint.energy(bc) if self.modint is not None and w.modification else 0.0
        cs = self.clash_scale
        total = (cs * w.clash * e_clash + cs * w.atom_clash * e_ac + cs * w.chainbreak * e_cb
                 + w.restraint * e_rs + w.feasibility * e_f + w.compaction * e_rg + w.stacking * e_st
                 + w.hairpin * e_hp + w.electro * e_el + w.torsion * e_t + self.dr_scale * w.template * e_dr
                 + w.modification * e_mod)
        pull_bias = self.pull_scale * w.pull * e_pull
        total += pull_bias
        if not detail:
            return total
        return {'total': total, 'clash': cs * w.clash * e_clash, 'atom_clash': cs * w.atom_clash * e_ac,
                'clash_scale': cs, 'restraint': w.restraint * e_rs, 'chainbreak': cs * w.chainbreak * e_cb, 'chainbreak_sq_A2': e_cb, 'feasibility': w.feasibility * e_f,
                'compaction': w.compaction * e_rg, 'stacking': w.stacking * e_st, 'hairpin': w.hairpin * e_hp,
                'electro': w.electro * e_el, 'torsion': w.torsion * e_t, 'rg': rg, 'rg0': self.rg0,
                'compaction_applied': self.compaction_on,
                'n_stacked_helix_ends': int(n_stacks), 'pull_bias': pull_bias,
                'template': self.dr_scale * w.template * e_dr, 'modification': w.modification * e_mod}

    def pull_energy(self):
        """Flat-bottom harmonic energy of the pull restraints (A^2)."""
        x, pres = self.m.xyz, self.m.present
        e = 0.0
        for (ia, pa), (ib, pb), target, tol in self.pull:
            allow = 0.0
            pts = []
            for idx, proxy in ((ia, pa), (ib, pb)):
                if pres[idx]:
                    pts.append(x[idx])
                elif proxy is not None and pres[proxy[0]] and pres[proxy[1]]:
                    pts.append(0.5 * (x[proxy[0]] + x[proxy[1]]))
                    allow += proxy[2]
                else:
                    pts = None
                    break
            if pts is None:
                continue
            d = float(np.linalg.norm(pts[0] - pts[1]))
            e += max(0.0, abs(d - target) - tol - allow) ** 2
        return e

    def pull_deviation(self):
        """RMS deviation (A) of built pull-restraint distances from their targets."""
        x, pres = self.m.xyz, self.m.present
        dev = [float(np.linalg.norm(x[ia] - x[ib])) - t for (ia, _), (ib, _), t, _ in self.pull if pres[ia] and pres[ib]]
        return float(np.sqrt(np.mean(np.square(dev)))) if dev else None


@dataclass(frozen=True)
class AnnealConfig:
    steps: int = 0                 # 0 -> automatic (3000 + 40 * n_dofs, capped)
    t_start: float = 6.0
    t_end: float = 0.15
    sigma_start: float = 35.0
    sigma_end: float = 6.0
    p_residue_jump: float = 0.2
    p_junction_aform: float = 0.05
    max_steps: int = 10000
    reclose_sweeps: int = 10         # CCD sweeps to re-close explicit loops after every move (0 = off)
    clash_scale_start: float = 0.3   # soft sterics early (chains may pass through each other)
    clash_scale_end: float = 25.0    # hard sterics at the end
    quench_fraction: float = 0.2     # final fraction at t_end and full clash weight


def reclose(model: FoldModel, ks, sweeps=10, tol=0.05):
    """Re-close the explicit loops perturbed by DOFs ks with a few CCD sweeps (in place)."""
    if not sweeps:
        return
    from .loops import ccd_close
    seen = set()
    for k in ks:
        for L in model.dof_loops.get(k, ()):
            if L.id in seen:
                continue
            seen.add(L.id)
            close_at = getattr(L, 'close_at', 'p')
            frozen = {(L.b, 'beta'), (L.b, 'gamma')} if close_at == 'p' else set()
            ok, rmsd, tor = ccd_close(model, L, model.tor, model.puck, max_sweeps=sweeps, tol=tol,
                                      close_at=close_at, frozen=frozen)
            model.tor[:] = tor
            model._build_linker(L)
    model.present[model.never] = False


def anneal(model: FoldModel, scorer: Scorer, rng, cfg: AnnealConfig = AnnealConfig()):
    """Simulated annealing with a soft-to-hard steric ramp and a final quench.

    The returned state is the lowest-scoring state seen during the quench (full clash weight).
    """
    act = model.active_dofs
    nd = len(act)
    steps = cfg.steps or min(cfg.max_steps, 3000 + 40 * nd)
    ramp = max(1, int(steps * (1.0 - cfg.quench_fraction)))
    scorer.clash_scale = cfg.clash_scale_start
    e = scorer()
    stats = {'steps': steps, 'accepted': 0, 'initial_score': e}
    if nd == 0:
        scorer.clash_scale = cfg.clash_scale_end
        e = scorer()
        stats.update(final_score=e, best_score=e)
        return stats
    lib = model.geom.loop_library
    free_res = sorted(model.active_dof_by_res)
    junction_linkers = [L for L in model.tree_order if L.n == 0]
    aform = model.geom.aform
    best = None
    for step in range(steps):
        if step < ramp:
            f = step / ramp
            T = cfg.t_start * (cfg.t_end / cfg.t_start) ** f
            sigma = cfg.sigma_start * (cfg.sigma_end / cfg.sigma_start) ** f
            cs = cfg.clash_scale_start * (cfg.clash_scale_end / cfg.clash_scale_start) ** f
        else:
            T, sigma, cs = cfg.t_end, cfg.sigma_end, cfg.clash_scale_end
        if step % 25 == 0 or step == ramp:
            scorer.clash_scale = cs
            e = scorer()
            if step == ramp:
                best = (e, model.tor.copy(), model.xyz.copy())
        old_xyz = model.xyz.copy()
        old_tor = model.tor.copy()
        u = rng.random()
        touched = []
        if u < cfg.p_residue_jump:
            r = free_res[rng.integers(len(free_res))]
            row = model.draw_row(rng, r)
            for k in model.active_dof_by_res[r]:
                nm = model.dofs[k].name
                target = row[LIB_COLS.index(nm)]
                model.rotate(k, ((target - model.tor[r, TOR[nm]]) + 180) % 360 - 180)
                touched.append(k)
        elif u < cfg.p_residue_jump + cfg.p_junction_aform and junction_linkers:
            L = junction_linkers[rng.integers(len(junction_linkers))]
            for k, d in enumerate(model.dofs):
                if d.linker == L.id and d.name != 'chi':
                    model.rotate(k, ((aform[d.name] - model.tor[d.res, TOR[d.name]]) + 180) % 360 - 180)
                    touched.append(k)
        else:
            k = act[int(rng.integers(nd))]
            model.rotate(k, float(rng.normal(0.0, sigma)))
            touched.append(k)
        if model.dof_loops:
            reclose(model, touched, cfg.reclose_sweeps)
        e_new = scorer()
        if e_new <= e or rng.random() < math.exp(-(e_new - e) / T):
            e = e_new
            stats['accepted'] += 1
            if best is not None and e < best[0]:
                best = (e, model.tor.copy(), model.xyz.copy())
        else:
            model.xyz[:] = old_xyz
            model.tor[:] = old_tor
    if best is not None:
        model.tor[:] = best[1]
        model.xyz[:] = best[2]
    scorer.clash_scale = cfg.clash_scale_end
    stats.update(final_score=e, best_score=best[0] if best else e)
    return stats



def fit_restraints(model: FoldModel, scorer: Scorer, iters=40, lam=1.0, max_step_deg=25.0):
    """Levenberg-Marquardt fit of the backbone torsions to the distance restraints (template / junction motif).

    Residuals are the flat-bottom violations of restraints between built atoms; the Jacobian of a distance with
    respect to a torsion is analytic (rotation of the moved atoms about the bond axis). A step is kept only if the
    full score (restraints, clashes, torsion prior, ...) decreases, and explicit loops are re-closed after it.
    Returns {'iterations', 'accepted', 'start', 'end'} (full scores)."""
    dr = scorer.dr
    if dr is None:
        return None
    dofs = [k for k in model.active_dofs if model.dofs[k].name != 'chi' and len(model.dofs[k].moved)]
    if not dofs:
        return None
    ia, ib, d0, tol, w = dr['ia'], dr['ib'], dr['d'], dr['tol'], np.sqrt(dr['w'] * dr['norm'])
    atoms = np.unique(np.concatenate([ia, ib]))
    col = {int(a): c for c, a in enumerate(atoms)}
    ca = np.array([col[int(a)] for a in ia])
    cb = np.array([col[int(b)] for b in ib])
    moved = np.zeros((len(dofs), len(atoms)), bool)
    for r, k in enumerate(dofs):
        ms = model._moved_sets[k]
        moved[r] = [int(a) in ms for a in atoms]
    e = scorer()
    stats = {'iterations': 0, 'accepted': 0, 'start': e}
    for it in range(iters):
        x, pres = model.xyz, model.present
        ok = pres[ia] & pres[ib]
        if not ok.any():
            break
        A, B = x[ia], x[ib]
        diff = A - B
        d = np.linalg.norm(diff, axis=1) + 1e-9
        dev = d - d0
        viol = np.sign(dev) * np.maximum(0.0, np.abs(dev) - tol)
        act = ok & (viol != 0)
        if not act.any():
            break
        u = diff[act] / d[act, None]
        # d x(atom) / d theta_k = axis_k x (x - v_k) for moved atoms
        axes = np.array([x[model.dofs[k].v] - x[model.dofs[k].u] for k in dofs])
        axes /= np.linalg.norm(axes, axis=1)[:, None]
        piv = np.array([x[model.dofs[k].v] for k in dofs])
        X = x[atoms]
        G = np.cross(axes[:, None, :], X[None, :, :] - piv[:, None, :]) * moved[:, :, None]      # K x atoms x 3
        J = (np.einsum('kaj,aj->ak', G[:, ca[act]], u) - np.einsum('kaj,aj->ak', G[:, cb[act]], u)) * w[act, None]
        r = viol[act] * w[act]
        JtJ = J.T @ J
        g = J.T @ r
        improved = False
        for _ in range(6):
            try:
                step = -np.linalg.solve(JtJ + lam * (np.diag(np.diag(JtJ)) + 1e-3 * np.eye(len(dofs))), g)
            except np.linalg.LinAlgError:
                lam *= 10
                continue
            step = np.degrees(step)
            mx = np.max(np.abs(step))
            if mx > max_step_deg:
                step *= max_step_deg / mx
            old_xyz, old_tor = model.xyz.copy(), model.tor.copy()
            for k, s in zip(dofs, step):
                if abs(s) > 1e-3:
                    model.rotate(k, float(s))
            if model.dof_loops:
                reclose(model, [k for k, s in zip(dofs, step) if abs(s) > 1e-3])
            e_new = scorer()
            if e_new < e:
                e = e_new
                lam = max(lam / 3.0, 1e-4)
                improved = True
                stats['accepted'] += 1
                break
            model.xyz[:] = old_xyz
            model.tor[:] = old_tor
            lam *= 4.0
        stats['iterations'] = it + 1
        if not improved:
            break
    stats['end'] = e
    return stats


def _fit_linkers(model: FoldModel, scorer: Scorer, dofs, mask, iters=40, max_step_deg=20.0):
    """Levenberg-Marquardt on the torsions `dofs` for the distance restraints selected by `mask`, by the restraint
    violations alone (no clashes, no torsion prior). Returns the RMS violation in A before and after."""
    dr = scorer.dr
    ia, ib, d0, tol = dr['ia'][mask], dr['ib'][mask], dr['d'][mask], dr['tol'][mask]
    atoms = np.unique(np.concatenate([ia, ib]))
    col = {int(a): c for c, a in enumerate(atoms)}
    ca = np.array([col[int(a)] for a in ia])
    cb = np.array([col[int(b)] for b in ib])
    moved = np.zeros((len(dofs), len(atoms)), bool)
    for r, k in enumerate(dofs):
        ms = model._moved_sets[k]
        moved[r] = [int(a) in ms for a in atoms]

    def violations():
        x = model.xyz
        diff = x[ia] - x[ib]
        d = np.linalg.norm(diff, axis=1) + 1e-9
        dev = d - d0
        return np.sign(dev) * np.maximum(0.0, np.abs(dev) - tol), diff / d[:, None]
    viol, u = violations()
    first = float(np.sqrt(np.mean(viol ** 2)))
    e = float(np.sum(viol ** 2))
    lam = 1.0
    for _ in range(iters):
        if e < 1e-6:
            break
        x = model.xyz
        axes = np.array([x[model.dofs[k].v] - x[model.dofs[k].u] for k in dofs])
        axes /= np.linalg.norm(axes, axis=1)[:, None]
        piv = np.array([x[model.dofs[k].v] for k in dofs])
        G = np.cross(axes[:, None, :], x[atoms][None, :, :] - piv[:, None, :]) * moved[:, :, None]
        J = np.einsum('kaj,aj->ak', G[:, ca], u) - np.einsum('kaj,aj->ak', G[:, cb], u)
        JtJ, g = J.T @ J, J.T @ viol
        improved = False
        for _try in range(6):
            try:
                step = -np.linalg.solve(JtJ + lam * (np.diag(np.diag(JtJ)) + 1e-3 * np.eye(len(dofs))), g)
            except np.linalg.LinAlgError:
                lam *= 10
                continue
            step = np.degrees(step)
            mx = np.max(np.abs(step))
            if mx > max_step_deg:
                step *= max_step_deg / mx
            old_xyz, old_tor = model.xyz.copy(), model.tor.copy()
            for k, s in zip(dofs, step):
                if abs(s) > 1e-3:
                    model.rotate(k, float(s))
            v2, u2 = violations()
            e2 = float(np.sum(v2 ** 2))
            if e2 < e:
                e, viol, u = e2, v2, u2
                lam = max(lam / 3.0, 1e-4)
                improved = True
                break
            model.xyz[:] = old_xyz
            model.tor[:] = old_tor
            lam *= 4.0
        if not improved:
            break
    return first, float(np.sqrt(e / max(len(viol), 1)))


def place_on_template(model: FoldModel, scorer: Scorer, rng, known, restarts=6, good=2.0):
    """Place the helices of a template one after the other, in the order of the kinematic tree.

    fit_restraints moves every torsion at once from wherever the template torsions and the drawn torsions of the
    residues without a template have put the helices. In a large RNA that start can be tens of angstrom away, and
    the fit then ends far from the template (a 378-nucleotide rRNA: 50 A before, 25 A after). Here each body is
    placed by itself: the torsions of the linker that carries it (and of linkers above it that nothing has fixed
    yet) are fitted to the restraints between this body and the part already placed, a problem of a few torsions
    with a clear answer. When that leaves more than `good` A, the residues of the linker that have no template
    (all of them, if the template covers the linker) are drawn again from the conformer library, up to `restarts`
    times, and the best is kept. The global fit follows as before.
    Returns {'bodies', 'above', 'redrawn', 'rms_before_A', 'rms_after_A'}."""
    dr = scorer.dr
    if dr is None or not getattr(model, 'tree_order', None):
        return None
    known = {int(r) for r in known or ()}
    ra, rb = model.atom_res[dr['ia']], model.atom_res[dr['ib']]
    pres = model.present[dr['ia']] & model.present[dr['ib']]
    before = (scorer.distance_restraint_stats() or {}).get('rms_deviation_A')
    done = np.zeros(model.n, bool)
    done[list(model.bodies[model.root].residues)] = True
    pending = {}                       # body -> linkers above it that no restraint has fixed yet
    touched, n_bodies, n_above, n_redrawn = [], 0, 0, 0
    for L in model.tree_order:
        new = np.zeros(model.n, bool)
        new[list(model.bodies[L.child].residues)] = True
        new[list(L.loop)] = True
        mask = pres & ((new[ra] & done[rb]) | (new[rb] & done[ra]))
        path = pending.get(L.parent, []) + [L]
        done |= new
        if int(mask.sum()) < 6:        # nothing says where this body belongs: its linker stays open for what follows
            pending[L.child] = path
            continue
        ids = {x.id for x in path}
        dofs = [k for k in model.active_dofs
                if model.dofs[k].linker in ids and model.dofs[k].name != 'chi' and len(model.dofs[k].moved)]
        if not dofs:
            continue
        _first, last = _fit_linkers(model, scorer, dofs, mask)
        best = (last, model.xyz.copy(), model.tor.copy())
        on_path = sorted({r for x in path for r in (*x.loop, x.a, x.b) if r is not None and r in model.active_dof_by_res})
        free = [r for r in on_path if r not in known] or on_path       # redraw what has no template; else the linker
        tries = 0
        while best[0] > good and free and tries < restarts:
            tries += 1
            for r in free:             # another conformation of the residues without a template
                row = model.draw_row(rng, r)
                for k in model.active_dof_by_res[r]:
                    if model.dofs[k].linker in ids and model.dofs[k].name != 'chi':
                        nm = model.dofs[k].name
                        model.rotate(k, ((row[LIB_COLS.index(nm)] - model.tor[r, TOR[nm]]) + 180) % 360 - 180)
            _f, last = _fit_linkers(model, scorer, dofs, mask)
            if last < best[0]:
                best = (last, model.xyz.copy(), model.tor.copy())
        model.xyz[:], model.tor[:] = best[1], best[2]
        touched += dofs
        pending[L.parent] = []
        n_bodies += 1
        n_above += best[0] > good
        n_redrawn += tries
    if model.dof_loops and touched:
        reclose(model, sorted(set(touched)))
    after = (scorer.distance_restraint_stats() or {}).get('rms_deviation_A')
    return {'bodies': n_bodies, 'above': int(n_above), 'redrawn': int(n_redrawn), 'rms_before_A': before, 'rms_after_A': after}


def relax_modified(model: FoldModel, scorer: Scorer, rng, radius=5.0, max_moved=150):
    """Short local relaxation around the modified nucleotides once their atoms are in the model: annealing at full
    steric weight restricted to the torsions of the modified residues, their sequence neighbours and the residues
    within `radius` of a modification atom (loop and tail torsions, or backbone torsions that move at most
    `max_moved` atoms; rigid helices stay where they are). Explicit loops are kept closed by the usual CCD re-closure.
    Returns a report: residues relaxed, contacts of the modification atoms before and after."""
    sites = list(model.modified_residues)
    if not sites:
        return None
    from scipy.spatial import cKDTree
    n0, ov0 = model.rider_contacts()
    near = {r + d for r in sites for d in (-1, 0, 1) if 0 <= r + d < model.n}
    rk = np.where(model.present & model.is_rider)[0]
    if len(rk):
        ids = np.where(model.present & ~model.is_rider)[0]
        tree = cKDTree(model.xyz[ids])
        for hit in tree.query_ball_point(model.xyz[rk], radius):
            near.update(int(model.atom_res[ids[h]]) for h in hit)
    loop_ids = {L.id for L in model.linkers if L.kind in ('closure', 'hairpin', 'tail5', 'tail3')}
    sel = [k for k in model.active_dofs if model.dofs[k].res in near
           and (model.dofs[k].linker in loop_ids or len(model.dofs[k].moved) <= max_moved)]
    report = {'residues': sorted(r + 1 for r in near), 'dofs': len(sel),
              'contacts_before': n0, 'overlap_before_A2': round(ov0, 3)}
    if not sel:
        report.update(contacts_after=n0, overlap_after_A2=round(ov0, 3))
        return report
    saved = (model.active_dofs, model.active_dof_by_res, model.dof_loops)
    by_res = {}
    for k in sel:
        by_res.setdefault(model.dofs[k].res, []).append(k)
    model.active_dofs = sel
    model.active_dof_by_res = by_res
    model.dof_loops = {k: v for k, v in saved[2].items() if k in set(sel)}
    scorer._tor_key = None
    try:
        steps = min(800, 200 + 30 * len(sel)) if n0 else 300      # contacts left: longer; else a short settle
        st = anneal(model, scorer, rng, AnnealConfig(steps=steps, t_start=0.4, t_end=0.05,
                                                     sigma_start=8.0, sigma_end=2.0, p_residue_jump=0.05,
                                                     p_junction_aform=0.0, clash_scale_start=25.0,
                                                     clash_scale_end=25.0))
    finally:
        model.active_dofs, model.active_dof_by_res, model.dof_loops = saved
        scorer._tor_key = None
    n1, ov1 = model.rider_contacts()
    report.update(contacts_after=n1, overlap_after_A2=round(ov1, 3), steps=st['steps'],
                  score_before=round(st['initial_score'], 3), score_after=round(st['best_score'], 3))
    return report
