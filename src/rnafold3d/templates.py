"""Template-based modelling from a compact library of experimental RNA structures (no deep learning).

The library (data/pdb_rna_v1.npz, built by tools/build_template_library.py) holds one chain per
non-redundant RNA class of the PDB (BGSU RNA 3D Hub list) with its release date, sequence, canonical base
pairs, backbone torsions and a few atoms per residue.

search()          Smith-Waterman local alignment of the query against every library chain (vectorised
                  over the library, affine gaps), Karlin-Altschul E-values, one hit per class. Hits can be
                  limited to structures released before a date (blind benchmarks) or exclude PDB entries.
hypothesis()      turns a hit into a secondary structure (template pairs that are complementary in the
                  query, nested part as the fold tree, crossing pairs as restraints; unaligned regions
                  folded by ViennaRNA with the template pairs enforced), C4'-C4' distance restraints
                  between aligned residues and starting torsions for aligned unpaired residues.
"""
from __future__ import annotations

import json
import os
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / 'data'
LIBRARY_FILE = DATA / 'pdb_rna_v2.npz'
CODE = np.full(256, 4, np.int8)
for _k, _c in enumerate('ACGU'):
    CODE[ord(_c)] = _k
SEP = 5
# scoring as BLASTN (reward 2, penalty -3, gap open 5, extend 2; cost of a gap of length L = 5 + 2 L)
MATCH, MISMATCH, GAP_OPEN, GAP_EXT = 2, -3, 5, 2
LAMBDA, K_KA = 0.625, 0.41
CANON = {'AU', 'UA', 'GC', 'CG', 'GU', 'UG'}


class Library:
    def __init__(self, path=LIBRARY_FILE):
        z = np.load(path)
        self.path = Path(path)
        self.info = json.loads(bytes(z['info']).decode())
        self.meta = self.info['chains']
        self.seq = bytes(z['seq']).decode()
        self.off = z['offsets']
        self.compact = 'c4' in z.files                  # schema 2: C4' int16, other atoms int8 offsets
        if self.compact:
            self.c4_q, self.rel_q, self.tor_q = z['c4'], z['rel'], z['tor8']
            self.rel_scale = float(self.info['rel_scale_per_angstrom'])
            self.tor_scale = float(self.info['tor_scale_per_degree'])
        else:
            self.xyz_q, self.tor_q = z['xyz'], z['tor']
        self.origin = z['origin']
        self.scale = float(self.info['scale_per_angstrom'])
        self.missing = int(self.info['missing'])
        self.atoms = self.info['atoms']
        p = z['pairs']
        self.pair_chain = np.searchsorted(self.off, p[:, 0], side='right') - 1 if len(p) else np.zeros(0, int)
        self.pairs_global = p
        self.codes = CODE[np.frombuffer(self.seq.encode(), np.uint8)]
        self.n_chains = len(self.meta)
        self.class_of = [m['class'] for m in self.meta]
        self.supplement = None                          # name and number of chains of a dated supplement
        self.supplement_path = None
        self.n_db = int(self.off[-1])                   # residues that count in the E-value of a hit: a supplement
                                                        # holds further copies of molecules already counted

    @property
    def version(self):
        v = f"{self.path.name} ({self.info.get('created')}, {self.n_chains} chains)"
        if self.supplement:
            v = (f"{self.path.name} ({self.info.get('created')}, {self.n_chains - self.supplement[1]} chains) + "
                 f"{self.supplement[0]} ({self.supplement[1]} earlier class members, used under a cutoff date)")
        return v

    def extend(self, other):
        """Append the chains of a dated supplement (tools/build_template_library.py --dated-supplement): earlier
        structures of molecules whose library chain was released later. They are marked 'dated' and allowed()
        admits them only under a cutoff date, so a search without a cutoff sees the library as before."""
        if not (self.compact and other.compact) or other.atoms != self.atoms or other.scale != self.scale:
            raise ValueError('template supplement: not the storage format of the library')
        n_res = int(self.off[-1])
        self.meta += [{**m, 'dated': True} for m in other.meta]   # self.info['chains'] is the same list
        self.seq += other.seq
        self.off = np.concatenate([self.off, other.off[1:] + n_res])
        self.c4_q = np.concatenate([self.c4_q, other.c4_q])
        self.rel_q = np.concatenate([self.rel_q, other.rel_q])
        self.tor_q = np.concatenate([self.tor_q, other.tor_q])
        self.origin = np.concatenate([self.origin, other.origin])
        self.pairs_global = np.concatenate([self.pairs_global, other.pairs_global + n_res])
        self.pair_chain = np.concatenate([self.pair_chain, other.pair_chain + self.n_chains])
        self.codes = np.concatenate([self.codes, other.codes])
        self.class_of += other.class_of
        self.supplement = (other.path.name, other.n_chains)
        self.supplement_path = other.path             # profiles.py looks for the family maps of its chains beside it
        self.n_chains = len(self.meta)
        return self

    def chain_seq(self, k):
        return self.seq[self.off[k]:self.off[k + 1]]

    def chain_xyz(self, k, atom="C4'"):
        a = self.atoms.index(atom)
        s = slice(self.off[k], self.off[k + 1])
        if not self.compact:
            q = self.xyz_q[s, a].astype(np.float64)
            bad = q[:, 0] == self.missing
            x = q / self.scale + self.origin[k]
            x[bad] = np.nan
            return x
        c = self.c4_q[s].astype(np.float64)
        bad = c[:, 0] == self.missing
        x = c / self.scale + self.origin[k]
        if a != 1:
            r = self.rel_q[s, a if a < 1 else a - 1].astype(np.float64)
            bad = bad | (r[:, 0] == -128)
            x = x + r / self.rel_scale
        x[bad] = np.nan
        return x

    def chain_tor(self, k):
        t = self.tor_q[self.off[k]:self.off[k + 1]].astype(np.float64)
        if self.compact:
            bad = t == -128
            t = t / self.tor_scale
        else:
            bad = t == self.missing
            t = t / 100.0
        t[bad] = np.nan
        return t

    def chain_pairs(self, k):
        a, b = np.searchsorted(self.pair_chain, [k, k + 1])
        o = int(self.off[k])
        return [(int(i) - o, int(j) - o) for i, j in self.pairs_global[a:b]]

    def allowed(self, cutoff=None, exclude=()):
        """Chains usable as templates: released before `cutoff` (YYYY-MM-DD) and not in `exclude` (PDB ids).

        Chains of a dated supplement (extend) stand in for a library chain of the same class that the cutoff
        removes: they are allowed only under a cutoff, and only when no better-ranked chain of their class is."""
        ex = {e.upper()[:4] for e in exclude}
        ok = np.ones(self.n_chains, bool)
        for k, m in enumerate(self.meta):
            if ex and m['pdb'].upper() in ex:
                ok[k] = False
            elif cutoff and (not m['release'] or m['release'] >= cutoff):
                ok[k] = False
        if self.supplement:
            best = {}                                   # class -> best rank among the allowed chains
            for k, m in enumerate(self.meta):
                if ok[k] and (cutoff or not m.get('dated')):
                    best[m['class']] = min(best.get(m['class'], 10 ** 9), m['rank'])
            for k, m in enumerate(self.meta):
                if m.get('dated') and ok[k]:
                    ok[k] = bool(cutoff) and m['rank'] <= best[m['class']]
        return ok


# Benchmarks that restrict templates to a date name here a file of earlier-released class members
# (tools/build_template_library.py --dated-supplement). It is not part of the installed program.
SUPPLEMENT_ENV = 'RNAFOLD3D_TEMPLATE_SUPPLEMENT'


@lru_cache(maxsize=2)
def load_library(path=None):
    p = Path(path) if path else LIBRARY_FILE
    if not p.exists():
        return None
    lib = Library(p)
    extra = os.environ.get(SUPPLEMENT_ENV, '') if path is None else ''
    if extra:
        if not Path(extra).exists():
            raise FileNotFoundError(f'{SUPPLEMENT_ENV}: {extra} does not exist')
        lib.extend(Library(extra))
    return lib


# ----------------------------------------------------------------------------------------- alignment
def _score_rows(q):
    """Substitution scores for each query letter against codes 0..5 (A C G U N separator)."""
    m = np.full((5, 6), MISMATCH, np.int64)
    for k in range(4):
        m[k, k] = MATCH
    m[4, :5] = -1
    m[:, 4] = -1
    m[:, SEP] = -10 ** 6
    return m[q]


def sw_scan(query, lib: Library, allowed=None):
    """Best local alignment score of the query against every library chain (int array, -1 = not allowed)."""
    q = CODE[np.frombuffer(query.encode(), np.uint8)]
    n_ch = lib.n_chains
    # database: chains separated by one separator cell; segment index for gap resets
    lens = np.diff(lib.off)
    db = np.full(int(lib.off[-1]) + n_ch, SEP, np.int8)
    seg = np.zeros(len(db), np.int64)
    pos = lib.off[:-1] + np.arange(n_ch)            # start of each chain in db (after its separator)
    for k in range(n_ch):
        db[pos[k] + 1:pos[k] + 1 + lens[k]] = lib.codes[lib.off[k]:lib.off[k + 1]]
        seg[pos[k]:pos[k] + 1 + lens[k]] = k
    M = len(db)
    rows = _score_rows(q)
    H = np.zeros(M + 1, np.int64)
    F = np.full(M + 1, -10 ** 9, np.int64)
    best = np.zeros(M + 1, np.int64)
    ar = np.arange(M + 1, dtype=np.int64) * GAP_EXT
    big = np.concatenate([[0], seg]) * np.int64(10 ** 10)
    for i in range(len(q)):
        s = rows[i][db]
        diag = H[:-1] + s
        F = np.maximum(H - GAP_OPEN - GAP_EXT, F - GAP_EXT)
        H0 = np.zeros(M + 1, np.int64)
        H0[1:] = np.maximum(diag, F[1:])
        np.maximum(H0, 0, out=H0)
        A = H0 + ar + big
        Pm = np.maximum.accumulate(A)
        E = np.full(M + 1, -10 ** 9, np.int64)
        E[1:] = Pm[:-1] - big[1:] - ar[1:] - GAP_OPEN
        H = np.maximum(H0, E)
        H[1:][db == SEP] = 0
        np.maximum(best, H, out=best)
    per = np.maximum.reduceat(best[1:], pos)
    if allowed is not None:
        per = np.where(allowed, per, -1)
    return per


def align(query, target):
    """Smith-Waterman (Gotoh) alignment with traceback. Returns (score, [(qi, ti), ...] aligned positions)."""
    q = CODE[np.frombuffer(query.encode(), np.uint8)]
    t = CODE[np.frombuffer(target.encode(), np.uint8)]
    return _sw_matrix(_score_rows(q)[:, t])


def _sw_matrix(S):
    """Local alignment (affine gaps, traceback) for an integer score matrix S (query x target)."""
    n, m = S.shape
    NEG = -10 ** 9
    H = np.zeros((n + 1, m + 1), np.int64)
    E = np.full((n + 1, m + 1), NEG, np.int64)       # gap in query (consume target)
    F = np.full((n + 1, m + 1), NEG, np.int64)       # gap in target (consume query)
    ar = np.arange(m + 1, dtype=np.int64) * GAP_EXT
    for i in range(1, n + 1):
        F[i] = np.maximum(H[i - 1] - GAP_OPEN - GAP_EXT, F[i - 1] - GAP_EXT)
        H0 = np.zeros(m + 1, np.int64)
        H0[1:] = np.maximum(H[i - 1, :-1] + S[i - 1], F[i, 1:])
        np.maximum(H0, 0, out=H0)
        Pm = np.maximum.accumulate(H0 + ar)
        E[i, 1:] = Pm[:-1] - ar[1:] - GAP_OPEN
        H[i] = np.maximum(H0, E[i])
    i, j = np.unravel_index(int(np.argmax(H)), H.shape)
    score = int(H[i, j])
    out = []
    state = 'H'
    while i > 0 and j > 0:
        if state == 'H':
            h = H[i, j]
            if h == 0:
                break
            if h == H[i - 1, j - 1] + S[i - 1, j - 1]:
                out.append((i - 1, j - 1))
                i, j = i - 1, j - 1
            elif h == E[i, j]:
                state = 'E'
            elif h == F[i, j]:
                state = 'F'
            else:
                break
        elif state == 'E':                           # E[i, j] = max_k H[i, k] - open - ext (j - k)
            e = E[i, j]
            if e == H[i, j - 1] - GAP_OPEN - GAP_EXT:
                state = 'H'
            j -= 1
        else:
            f = F[i, j]
            if f == H[i - 1, j] - GAP_OPEN - GAP_EXT:
                state = 'H'
            i -= 1
    return score, out[::-1]


def align_segments(query, target, min_score=24, depth=3):
    """Collinear local alignments (like BLAST's several HSPs): the best local alignment plus further alignments
    of the remaining query/target regions before and after it (e.g. both halves of a scaffold around an insert).
    Returns (best score, aligned positions sorted by query index)."""
    score, aln = align(query, target)
    if not aln or depth <= 0:
        return score, aln
    (q0, t0), (q1, t1) = aln[0], aln[-1]
    out = list(aln)
    if q0 >= 8 and t0 >= 8:
        s, left = align_segments(query[:q0], target[:t0], min_score, depth - 1)
        if s >= min_score:
            out = left + out
    if len(query) - q1 - 1 >= 8 and len(target) - t1 - 1 >= 8:
        s, right = align_segments(query[q1 + 1:], target[t1 + 1:], min_score, depth - 1)
        if s >= min_score:
            out += [(a + q1 + 1, b + t1 + 1) for a, b in right]
    return score, out


# A part of the query that the collinear alignment leaves out may be the same template in another order: a
# circularly permuted construct, a domain moved to another place of the chain. Such a block is taken only on
# strong local evidence, the rule the CASP17 template-based groups converged on (Nucleo, post-CASP: identity
# >= 0.9 over >= 25 aligned nucleotides); a looser rule adds wrong parts more often than right ones.
REARRANGED_MIN_ALIGNED = 25
REARRANGED_MIN_IDENTITY = 0.9


def rearranged_blocks(query, target, aln, min_aligned=REARRANGED_MIN_ALIGNED, min_identity=REARRANGED_MIN_IDENTITY,
                      rounds=4):
    """Alignment `aln` extended by blocks in any order along the template: every query stretch of >= min_aligned
    residues that `aln` does not cover is aligned to the template residues `aln` does not use, and the block is
    added when it has >= min_aligned aligned residues of which >= min_identity are identical.
    Returns (aligned positions sorted by query index, number of blocks added)."""
    aln = [(int(a), int(b)) for a, b in aln]
    if not aln:
        return aln, 0
    t = CODE[np.frombuffer(target.encode(), np.uint8)]
    added = 0
    for _ in range(rounds):
        used = np.zeros(len(target), bool)
        used[[b for _, b in aln]] = True
        if (~used).sum() < min_aligned:
            break
        new = []
        for s0, e0 in uncovered_segments(len(query), aln, min_aligned, max_gap=0):
            q = CODE[np.frombuffer(query[s0:e0].encode(), np.uint8)]
            S = _score_rows(q)[:, t]
            S[:, used] = -10 ** 6
            _score, block = _sw_matrix(S)
            if len(block) < min_aligned:
                continue
            if sum(query[s0 + a] == target[b] for a, b in block) < min_identity * len(block):
                continue
            block = [(a + s0, b) for a, b in block]
            used[[b for _, b in block]] = True
            new += block
            added += 1
        if not new:
            break
        aln = sorted(aln + new)
    return aln, added


def evalue(score, m, n_db):
    return K_KA * m * n_db * math.exp(-LAMBDA * score)


def bits(score):
    return (LAMBDA * score - math.log(K_KA)) / math.log(2)


def homologs(query, lib: Library, scan=None, max_evalue=1e-2):
    """Boolean mask of library chains with a significant local sequence match to the query."""
    per = sw_scan(query, lib) if scan is None else scan
    n_db = lib.n_db
    smin = (math.log(K_KA * len(query) * n_db) - math.log(max_evalue)) / LAMBDA
    return per >= smin


FULL_LENGTH_EVALUE, FULL_LENGTH_COVERAGE = 10.0, 0.6
# structure-confirmed (remote) homologs: weak sequence hits kept when the template's base pairs fit the query
TWILIGHT_EVALUE = 10.0          # sequence E-value up to which a chain is tested
TWILIGHT_MAX = 60               # chains tested per query
STRUCT_WEIGHT, UNPAIRED_WEIGHT = 3, 1
STRUCT_MIN_COVERAGE, STRUCT_MIN_PAIRS, STRUCT_MIN_COMPAT, STRUCT_MIN_IDENTITY = 0.6, 10, 0.9, 0.45
STRUCT_LENGTH_RATIO = (0.6, 1.6)
# 2.6.0, both measured with benchmark/template_selection.py before they were switched on (CHANGELOG 0.7.7):
STRUCT_SEGMENTS = False         # structure-aware alignment in several collinear segments (_sw_segments)
STRUCT_SEGMENT_SCORE = 40       # score a further segment needs
SNAP_HELICES = False            # template helices moved to the register the query can pair in (snap_helices)
RELEASE_ORPHANS = False         # residues whose template pair did not transfer fold by the query's own energy
COMPLETE_HELICES = False        # holes and ends of template helices paired when the query can and the template is near
PAIR_C4 = (11.5, 18.5)          # C4'-C4' distance (A) of two paired nucleotides: 14.5-15.5 in an A-form helix


def pair_profile(query, temperature=37.0):
    """Per residue: probability of pairing with a downstream residue, an upstream residue, or of being unpaired
    (ViennaRNA partition function). None without ViennaRNA."""
    try:
        import RNA
    except Exception:
        return None
    md = RNA.md()
    md.temperature = temperature
    fc = RNA.fold_compound(query, md)
    _s, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    fc.pf()
    n = len(query)
    P = np.array(fc.bpp())[1:n + 1, 1:n + 1]        # upper triangle: P[i, j], i < j
    down, up = P.sum(axis=1), P.sum(axis=0)
    return np.clip(np.stack([down, up, 1.0 - down - up], axis=1), 0.0, 1.0)


def chain_states(lib, k):
    """0 = paired with a downstream residue, 1 = with an upstream residue, 2 = unpaired, per template residue."""
    st = np.full(int(lib.off[k + 1] - lib.off[k]), 2, np.int64)
    for a, b in lib.chain_pairs(k):
        st[min(a, b)], st[max(a, b)] = 0, 1
    return st


def align_structure(query, profile, tseq, states, segments=None):
    """Local alignment scored by sequence and by secondary structure: the pairing direction of every template
    residue against the query's pairing probabilities (finds homologs whose sequences have diverged)."""
    q = CODE[np.frombuffer(query.encode(), np.uint8)]
    t = CODE[np.frombuffer(tseq.encode(), np.uint8)]
    S = _score_rows(q)[:, t].copy()
    w = np.where(states == 2, UNPAIRED_WEIGHT, STRUCT_WEIGHT)
    S += np.rint(w[None, :] * (2.0 * profile[:, states] - 1.0)).astype(np.int64)
    S[:, t == SEP] = -10 ** 6
    if not (STRUCT_SEGMENTS if segments is None else segments):
        return _sw_matrix(S)
    return _sw_segments(S, STRUCT_SEGMENT_SCORE, 3)


def _sw_segments(S, min_score, depth):
    """Collinear local alignments of a score matrix: the best one, then the regions before and after it (as
    align_segments does for sequences). A relative whose two domains are joined by a linker of another length or
    sequence is aligned in both domains instead of in the better one only."""
    score, aln = _sw_matrix(S)
    if not aln or depth <= 0:
        return score, aln
    (q0, t0), (q1, t1) = aln[0], aln[-1]
    out = list(aln)
    if q0 >= 8 and t0 >= 8:
        s, left = _sw_segments(S[:q0, :t0], min_score, depth - 1)
        if s >= min_score:
            out = left + out
    if S.shape[0] - q1 - 1 >= 8 and S.shape[1] - t1 - 1 >= 8:
        s, right = _sw_segments(S[q1 + 1:, t1 + 1:], min_score, depth - 1)
        if s >= min_score:
            out += [(a + q1 + 1, b + t1 + 1) for a, b in right]
    return score, out


# Helix registers. A sequence alignment of two relatives with 60-85% identical residues is often shifted by one
# to three positions on one strand of a helix (an insertion in a loop moves everything after it). The template's
# base pairs then fall on query residues that cannot pair: the pairs are lost, and with them the helix. Helices
# are what relatives conserve (compensating changes keep the pairs), so each template helix is moved, as a
# block, to the nearby register in which the query can form it.
SNAP_WINDOW = 3                 # positions a strand may move from where the alignment puts it
SNAP_PAIR = {'GC': 3, 'CG': 3, 'AU': 2, 'UA': 2, 'GU': 1, 'UG': 1}
SNAP_MISMATCH = -3
SNAP_SHIFT_COST = 1.0           # per position moved: the alignment is right unless the pairs say otherwise
# The correction is for remote homologs (structure_hits), whose alignment rests on weak sequence evidence. For a
# template that sequence alone proves the alignment is the better witness: there the correction changed as many
# first templates for the worse as for the better (116 library chains, docs/CASP17.md section 5.2).
SNAP_SEQUENCE_HITS = False


def template_helices(tpairs, min_len=3):
    """Helices of a template: runs of consecutive pairs [(a, b), (a + 1, b - 1), ...] with a < b, >= min_len pairs."""
    ps = sorted((min(int(a), int(b)), max(int(a), int(b))) for a, b in tpairs)
    have, seen, out = set(ps), set(), []
    for a, b in ps:
        if (a, b) in seen:
            continue
        h = [(a, b)]
        while (h[-1][0] + 1, h[-1][1] - 1) in have:
            h.append((h[-1][0] + 1, h[-1][1] - 1))
        seen.update(h)
        if len(h) >= min_len:
            out.append(h)
    return out


def snap_helices(query, tseq, tpairs, aln, window=SNAP_WINDOW):
    """Alignment with the template's helices moved to registers the query can pair in.

    For every template helix (longest first) the two strands are placed as blocks at the offsets the alignment
    gives near them, shifted by up to `window` positions each; the placement with the best pairing score in the
    query (G-C 3, A-U 2, G-U 1, mismatch -3, minus 1 per position shifted) is taken when it pairs more of the
    helix than the alignment did and at least 80% of it. Other aligned positions are kept where they do not
    contradict the moved helices. Returns (aligned positions sorted by query index, number of helices moved)."""
    aln = [(int(a), int(b)) for a, b in aln]
    if len(aln) < 2:
        return aln, 0
    n, m = len(query), len(tseq)
    t2q = {b: a for a, b in aln}
    ts = np.array(sorted(t2q))
    offs = np.array([t2q[t] - t for t in ts])

    def offsets(lo, hi):
        """Offsets (query - template) the alignment has within 12 template positions of [lo, hi], nearest first."""
        near = (ts >= lo - 12) & (ts <= hi + 12)
        if not near.any():
            return []
        d = np.maximum(0, np.maximum(lo - ts[near], ts[near] - hi))
        seen, out = set(), []
        for k in np.argsort(d, kind='stable'):
            o = int(offs[near][k])
            if o not in seen:
                seen.add(o)
                out.append(o)
        return out[:3]

    def paired(qa, qb):
        return sum(query[a] + query[b] in SNAP_PAIR for a, b in zip(qa, qb))

    fixed = {}                       # template residue -> query residue, for the helices moved or confirmed
    used_q = set()
    moved = 0

    def consistent(pairs):
        for t, q in pairs:
            if q in used_q:
                return False
            for t2, q2 in fixed.items():
                if (t < t2) != (q < q2):
                    return False
        return True

    for h in sorted(template_helices(tpairs), key=len, reverse=True):
        ta = [a for a, _ in h]                       # 5' strand, ascending
        tb = [b for _, b in h]                       # 3' strand, descending
        cur_a = [t2q.get(t) for t in ta]
        cur_b = [t2q.get(t) for t in tb]
        now = sum(1 for a, b in zip(cur_a, cur_b)
                  if a is not None and b is not None and query[a] + query[b] in SNAP_PAIR)
        if now == len(h):
            pairs = list(zip(ta, cur_a)) + list(zip(tb, cur_b))
            if consistent(pairs):                    # already right: keep it in place
                fixed.update(pairs)
                used_q.update(q for _, q in pairs)
            continue
        best = None
        for oa in offsets(ta[0], ta[-1]):
            for ob in offsets(tb[-1], tb[0]):
                for sa in range(-window, window + 1):
                    for sb in range(-window, window + 1):
                        qa = [t + oa + sa for t in ta]
                        qb = [t + ob + sb for t in tb]
                        if qa[0] < 0 or qb[0] >= n or qb[-1] - qa[-1] < 4:
                            continue
                        sc = sum(SNAP_PAIR.get(query[a] + query[b], SNAP_MISMATCH) for a, b in zip(qa, qb)) \
                            - SNAP_SHIFT_COST * (abs(sa) + abs(sb))
                        if best is None or sc > best[0]:
                            best = (sc, qa, qb)
        if best is None:
            continue
        _sc, qa, qb = best
        if paired(qa, qb) <= now or paired(qa, qb) < 0.8 * len(h):
            continue
        pairs = list(zip(ta, qa)) + list(zip(tb, qb))
        if len({q for _, q in pairs}) < len(pairs) or not consistent(pairs):
            continue
        if any(t2q.get(t) != q for t, q in pairs):
            moved += 1
        fixed.update(pairs)
        used_q.update(q for _, q in pairs)
    if not moved:
        return sorted(aln), 0
    out = {t: q for t, q in fixed.items()}
    ft = np.array(sorted(fixed))
    fq = np.array([fixed[t] for t in ft])
    for q, t in aln:
        if t in out or q in used_q:
            continue
        k = int(np.searchsorted(ft, t))              # between the fixed neighbours in the template and in the query
        if (k > 0 and q <= fq[k - 1]) or (k < len(ft) and q >= fq[k]):
            continue
        out[t] = q
    return sorted((q, t) for t, q in out.items()), moved


def _hit(query, lib, k, score, aln, e, how='sequence'):
    """Hit record for an alignment (positions without template coordinates removed)."""
    xyz = lib.chain_xyz(k)
    aln = [(int(qi), int(ti)) for qi, ti in aln if not np.isnan(xyz[ti, 0])]
    tseq = lib.chain_seq(k)
    tpairs = lib.chain_pairs(k)
    tmap = {ti: qi for qi, ti in aln}
    mapped = [(tmap[a], tmap[b]) for a, b in tpairs if a in tmap and b in tmap]
    meta = lib.meta[k]
    return {'chain_index': k, 'pdb': meta['pdb'], 'chain': meta['chain'], 'model': meta['model'],
            'class': lib.class_of[k], 'release': meta['release'], 'method': meta['method'],
            'resolution': meta['resolution'], 'title': meta['title'], 'template_length': meta['length'],
            'score': int(score), 'bits': round(bits(score), 1), 'evalue': float(f'{e:.3g}'),
            'identity': round(sum(query[qi] == tseq[ti] for qi, ti in aln) / max(1, len(aln)), 3),
            'coverage': round(len(aln) / len(query), 3), 'aligned': aln, 'pairs_mapped': len(mapped),
            'pairs_compatible': sum(query[i] + query[j] in CANON for i, j in mapped),
            'template_pairs': len(tpairs), 'found_by': how}


REFINE_STEPS = ('segments', 'snap', 'complete', 'release')


def refine_steps(value):
    """Steps of the handling of related templates that a setting switches on (PredictConfig.template_refine).

    None: the module switches decide (STRUCT_SEGMENTS, SNAP_HELICES, COMPLETE_HELICES, RELEASE_ORPHANS).
    False, '', 'off': none (engine 2.5.0). True, 'all': all four. Otherwise names joined by '+':
    'segments' (alignment of a relative in several segments), 'snap' (helix registers), 'complete' (helix
    completion), 'release' (residues that lost their template pair fold by the query's energy)."""
    if value is None:
        return None
    if value is True:
        return frozenset(REFINE_STEPS)
    if not value:
        return frozenset()
    v = str(value).strip().lower()
    if v in ('all', 'true', 'on'):
        return frozenset(REFINE_STEPS)
    if v in ('off', 'none', 'false'):
        return frozenset()
    steps = frozenset(x for x in v.replace(',', '+').split('+') if x)
    unknown = steps - set(REFINE_STEPS)
    if unknown:
        raise ValueError(f"template_refine: unknown step(s) {sorted(unknown)}; known: {', '.join(REFINE_STEPS)}")
    return steps


def structure_hits(query, lib, per, allowed_classes_seen, profile, max_hits=8, refine=None):
    """Remote homologs: chains with a weak sequence match (E <= 10) whose secondary structure fits the query.

    Each candidate is aligned by sequence and structure together (align_structure); it is kept when the
    alignment covers >= 60% of the query, >= 10 template base pairs map onto query residues, >= 90% of them
    can pair in the query, and >= 45% of the aligned residues are identical. A family member that sequence
    alone cannot prove (a tRNA of another species, a riboswitch of another organism) passes; an unrelated RNA
    with a similar shape does not."""
    n_db = lib.n_db
    m = len(query)
    lens = np.diff(lib.off)
    out, seen = [], set(allowed_classes_seen)
    tested = 0
    for k in np.argsort(-per, kind='stable'):
        k = int(k)
        if per[k] <= 0 or tested >= TWILIGHT_MAX:
            break
        e = evalue(int(per[k]), m, n_db)
        if e > TWILIGHT_EVALUE:
            break
        if lib.class_of[k] in seen or not (STRUCT_LENGTH_RATIO[0] * m <= lens[k] <= STRUCT_LENGTH_RATIO[1] * m):
            continue
        tested += 1
        steps = refine_steps(refine)
        score, aln = align_structure(query, profile, lib.chain_seq(k), chain_states(lib, k),
                                     segments=None if steps is None else 'segments' in steps)
        if not aln:
            continue
        if SNAP_HELICES if steps is None else 'snap' in steps:
            aln, _moved = snap_helices(query, lib.chain_seq(k), lib.chain_pairs(k), aln)
        h = _hit(query, lib, k, per[k], aln, e, 'sequence + structure')
        h['structure_score'] = int(score)
        if (h['coverage'] < STRUCT_MIN_COVERAGE or h['pairs_mapped'] < STRUCT_MIN_PAIRS
                or h['pairs_compatible'] < STRUCT_MIN_COMPAT * h['pairs_mapped']
                or h['identity'] < STRUCT_MIN_IDENTITY):
            continue
        seen.add(lib.class_of[k])
        out.append(h)
        if len(out) >= max_hits:
            break
    return out


def search(query, lib: Library | None = None, cutoff=None, exclude=(), max_hits=5, max_evalue=1e-3,
           min_coverage=0.45, scan=None, structure=False, profile=None, rearranged=True, refine=None):
    """Significant template hits (best first), one per non-redundant class.

    A hit needs E <= max_evalue, or E <= 10 x max_evalue when it covers >= 60% of the query (a full-length
    homolog with scattered differences, e.g. a tRNA of another species), and must cover >= 45% of the query
    (a template that covers less does not define the fold; parts are added by segment_hits).
    structure=True also returns remote homologs confirmed by their secondary structure (structure_hits).
    rearranged=True adds the parts of the same template that follow in another order (rearranged_blocks);
    the hit then has 'rearranged' = number of such blocks.
    refine: the structure-aware alignment in several segments ('segments') and helix registers of remote homologs
    corrected ('snap'), see refine_steps; None takes the module switches (STRUCT_SEGMENTS, SNAP_HELICES), False
    is engine 2.5.0."""
    steps = refine_steps(refine)
    snap = SNAP_HELICES if steps is None else 'snap' in steps
    segments = None if steps is None else 'segments' in steps
    lib = lib or load_library()
    if lib is None:
        return []
    allowed = lib.allowed(cutoff, exclude)
    per = np.where(allowed, sw_scan(query, lib) if scan is None else scan, -1)
    n_db = lib.n_db
    m = len(query)
    order = np.argsort(-per)
    hits, seen = [], set()
    for k in order[:200]:
        k = int(k)
        if per[k] <= 0:
            break
        e = evalue(int(per[k]), m, n_db)
        if e > FULL_LENGTH_EVALUE * max_evalue:
            break
        cls = lib.class_of[k]
        if cls in seen:
            continue
        seen.add(cls)
        score, aln = align_segments(query, lib.chain_seq(k))
        if not aln:
            continue
        blocks = 0
        if rearranged:
            aln, blocks = rearranged_blocks(query, lib.chain_seq(k), aln)
        if snap and SNAP_SEQUENCE_HITS and not blocks:
            aln, _moved = snap_helices(query, lib.chain_seq(k), lib.chain_pairs(k), aln)
        h = _hit(query, lib, k, score, aln, evalue(score, m, n_db))
        h['rearranged'] = blocks
        if h['coverage'] < min_coverage or (e > max_evalue and h['coverage'] < FULL_LENGTH_COVERAGE):
            if structure:
                seen.discard(cls)           # the structure-aware alignment may still confirm it
            continue
        hits.append(h)
        if len(hits) >= max_hits:
            break
    hits.sort(key=lambda h: (h['evalue'], -h['coverage']))
    if structure:
        profile = pair_profile(query) if profile is None else profile
        if profile is not None:
            # a sequence alignment often stops where the sequences diverge: extend it with the structure-aware
            # alignment when that maps more residues and more base pairs that can form in the query
            for x, h in enumerate(hits):
                k = h['chain_index']
                qs = sorted(a for a, _ in h['aligned'])
                if any(s > qs[0] and e <= qs[-1] for s, e in uncovered_segments(m, h['aligned'], 20)):
                    continue            # a different RNA inserted in a shared scaffold: segment_hits covers it
                if h.get('rearranged'):
                    continue            # the structure-aware alignment is collinear and would lose the blocks
                score, aln = align_structure(query, profile, lib.chain_seq(k), chain_states(lib, k), segments=segments)
                if snap and SNAP_SEQUENCE_HITS:
                    aln, _moved = snap_helices(query, lib.chain_seq(k), lib.chain_pairs(k), aln)
                g = _hit(query, lib, k, h['score'], aln, h['evalue'], 'sequence, aligned with structure')
                if (g['coverage'] > h['coverage'] and g['pairs_compatible'] > h['pairs_compatible']
                        and g['pairs_compatible'] >= STRUCT_MIN_COMPAT * g['pairs_mapped']):
                    hits[x] = g
            hits += structure_hits(query, lib, per, {h['class'] for h in hits}, profile, max_hits=max_hits,
                                   refine=refine)
    return hits


def _similarity(lib, h1, h2, L):
    """TM-score-like agreement (0-1) of two hits on the query residues both align (C4' atoms), or None."""
    X1, X2 = lib.chain_xyz(h1['chain_index']), lib.chain_xyz(h2['chain_index'])
    m1, m2 = dict(h1['aligned']), dict(h2['aligned'])
    com = [q for q in m1 if q in m2 and not np.isnan(X1[m1[q], 0]) and not np.isnan(X2[m2[q], 0])]
    if len(com) < 15:
        return None
    A = np.array([X1[m1[q]] for q in com])
    B = np.array([X2[m2[q]] for q in com])
    d0 = max(0.5, 1.24 * (max(L, 19) - 15) ** (1 / 3) - 1.8)
    w = np.ones(len(com))
    for _ in range(8):                      # weighted superposition, weights as in the TM-score
        a0 = (A * w[:, None]).sum(0) / w.sum()
        b0 = (B * w[:, None]).sum(0) / w.sum()
        u, _s, vt = np.linalg.svd(((A - a0) * w[:, None]).T @ (B - b0))
        R = u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt
        d = np.linalg.norm((A - a0) @ R - (B - b0), axis=1)
        w = 1.0 / (1.0 + (d / d0) ** 2)
    return float(w.mean())


def rank_templates(query, hits, lib, n=3):
    """Order hits by identity x coverage x agreement with the other hits (3D consensus) and keep n.

    A template in an unusual conformation (e.g. a tRNA bent by a bound enzyme) disagrees with the other
    hits of the same family and moves down; with a single hit the agreement is 1."""
    L = len(query)
    for h in hits:
        sims = [x for x in (_similarity(lib, h, o, L) for o in hits if o is not h) if x is not None]
        h['consensus'] = round(float(np.mean(sims)), 3) if sims else 1.0
        h['rank_score'] = round(h['identity'] * h['coverage'] * (0.5 + 0.5 * h['consensus']), 3)
    return sorted(hits, key=lambda h: -h['rank_score'])[:n]


# ------------------------------------------------------------------------------- template -> model
def _drop_short_hairpins(pairs, min_loop=3):
    pairs = sorted(pairs)
    out = []
    for i, j in pairs:
        inner = [p for p in pairs if i < p[0] and p[1] < j]
        if not inner and j - i - 1 < min_loop:
            continue
        out.append((i, j))
    return out


def complete_helices(query, pairs, xyz_of):
    """Template pairs plus the pairs that continue them: (i + 1, j - 1) or (i - 1, j + 1) next to a pair is added
    when the two query residues are free and can pair, and either the template has them at pairing distance
    (PAIR_C4) or the pair fills a hole of one position in a helix. xyz_of: query residue -> template C4'.

    The base pairs of a template come from its coordinates. In a model built into a 5-8 A map, or where a base is
    disordered, every second pair of a helix can be missing; without this step the residues in the holes would be
    forced to stay unpaired."""
    have = set(pairs)
    used = {x for p in have for x in p}
    n = len(query)
    frontier = list(have)
    while frontier:
        i, j = frontier.pop()
        for a, b in ((i + 1, j - 1), (i - 1, j + 1)):
            if a < 0 or b >= n or b - a <= 3 or a in used or b in used or query[a] + query[b] not in CANON:
                continue
            hole = (2 * a - i, 2 * b - j) in have
            near = False
            if a in xyz_of and b in xyz_of:
                d = float(np.linalg.norm(xyz_of[a] - xyz_of[b]))
                near = PAIR_C4[0] <= d <= PAIR_C4[1]
                if not near and not hole:
                    continue
                if hole and d > PAIR_C4[1] + 3.0:
                    continue
            elif not hole:
                continue
            have.add((a, b))
            used.update((a, b))
            frontier.append((a, b))
    return sorted(have)


def hypothesis(query, hit, lib: Library | None = None, temperature=37.0, dmax=30.0, extra=(), release=None,
               complete=None):
    """Secondary structure, crossing-pair restraints, distance restraints and torsions from one hit.

    release (default: RELEASE_ORPHANS): a query residue aligned to a template residue that is paired in the
    template, but whose pair did not come across (its partner is not aligned, or the two query residues cannot
    pair, or the pair is the lone remnant of a template helix), is an "orphan": the alignment is wrong or the RNA
    differs there. Without release such residues are forced to be unpaired and follow the template in 3D, which
    destroys helices the query forms by itself. With release they fold by the query's own energy and take no
    restraints, torsions or atoms from the template; the template still shapes everything it explains.

    extra: further hits for parts of the query the first hit does not cover (alignments already in query
    numbering, see segment_hits). Each part contributes its own base pairs, restraints, torsions and atoms;
    parts are not restrained to each other (their relative placement is left to the physics model)."""
    from .annotate import nested_subset, pairs_to_dotbracket
    lib = lib or load_library()
    parts = []
    covered = set()
    for h in (hit, *extra):
        aln = [(int(a), int(b)) for a, b in h['aligned'] if int(a) not in covered]
        covered.update(a for a, _ in aln)
        if aln:
            parts.append((int(h['chain_index']), aln))
    pairs = []
    used = set()
    for k, aln in parts:
        tmap = {ti: qi for qi, ti in aln}
        for a, b in lib.chain_pairs(k):
            a, b = int(a), int(b)
            if a in tmap and b in tmap:
                i, j = sorted((tmap[a], tmap[b]))
                if query[i] + query[j] in CANON and i not in used and j not in used and j - i > 3:
                    pairs.append((i, j))
                    used.update((i, j))
    release = RELEASE_ORPHANS if release is None else release
    if COMPLETE_HELICES if complete is None else complete:
        xyz_of = {}
        for k, aln in parts:
            X = lib.chain_xyz(k)
            xyz_of.update({a: X[b] for a, b in aln if not np.isnan(X[b, 0])})
        pairs = complete_helices(query, pairs, xyz_of)
    orphans = set()
    if release:
        # the lone remnant of a template helix is not a helix: its residues are orphans too
        tp_sets = [{(min(int(a), int(b)), max(int(a), int(b))) for a, b in lib.chain_pairs(k)} for k, _ in parts]
        have = set(pairs)
        keep = []
        for i, j in pairs:
            stacked = (i - 1, j + 1) in have or (i + 1, j - 1) in have
            lone_in_template = False
            for (k, aln), tp in zip(parts, tp_sets):
                q2t = dict(aln)
                if i in q2t and j in q2t:
                    a, b = sorted((q2t[i], q2t[j]))
                    lone_in_template = (a - 1, b + 1) not in tp and (a + 1, b - 1) not in tp
                    break
            if stacked or lone_in_template:
                keep.append((i, j))
        pairs = keep
    nested, crossing = nested_subset(pairs)
    nested = _drop_short_hairpins(nested)
    n = len(query)
    if release:
        paired_q = {x for p in nested for x in p} | {x for p in crossing for x in p}
        for k, aln in parts:
            paired_t = {int(x) for p in lib.chain_pairs(k) for x in p}
            orphans |= {a for a, b in aln if b in paired_t and a not in paired_q}
        parts = [(k, [(a, b) for a, b in aln if a not in orphans]) for k, aln in parts]
        parts = [(k, aln) for k, aln in parts if aln]
        covered -= orphans
    energy = None
    try:                                   # fold the residues the templates do not cover, template pairs enforced
        import RNA
        md = RNA.md()
        md.temperature = temperature
        md.noLP = 0
        fc = RNA.fold_compound(query, md)
        for i, j in nested:
            fc.hc_add_bp(i + 1, j + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS | RNA.CONSTRAINT_CONTEXT_ENFORCE)
        for qi in covered - {x for p in nested for x in p}:
            fc.hc_add_up(qi + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)
        s, e = fc.mfe()
        from .annotate import dotbracket_to_pairs
        folded = [(i - 1, j - 1) for i, j in dotbracket_to_pairs(s)]
        if set(nested) <= set(folded):
            nested = _drop_short_hairpins(sorted(folded))
            energy = round(e, 2)
    except Exception:
        pass
    taken = {x for p in nested for x in p}
    crossing = [(i, j) for i, j in crossing if i not in taken and j not in taken]
    restraints = {'i': [], 'j': [], 'd': [], 'tol': []}
    torsions, atoms, group = {}, {}, {}
    base_atoms = {'NG', 'C2', 'C4', 'C6'}
    for g, (k, aln) in enumerate(parts):
        # distance restraints between aligned residues of this part (C4' atoms)
        xyz = lib.chain_xyz(k)
        qi = np.array([a for a, _ in aln])
        ti = np.array([b for _, b in aln])
        X = xyz[ti]
        D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
        a_idx, b_idx = np.triu_indices(len(qi), 1)
        sep = np.abs(qi[b_idx] - qi[a_idx])
        keep = (sep >= 3) & (D[a_idx, b_idx] <= dmax)
        a_idx, b_idx = a_idx[keep], b_idx[keep]
        d = D[a_idx, b_idx]
        restraints['i'] += qi[a_idx].tolist()
        restraints['j'] += qi[b_idx].tolist()
        restraints['d'] += np.round(d, 2).tolist()
        restraints['tol'] += np.round(0.6 + 0.04 * d, 2).tolist()
        tor = lib.chain_tor(k)
        for a, b in aln:
            torsions[a] = [None if np.isnan(v) else round(float(v), 1) for v in tor[b]]
        # template atom positions for the Cartesian refinement (base atoms only if purine/pyrimidine match)
        tseq = lib.chain_seq(k)
        allx = {nm: lib.chain_xyz(k, nm) for nm in lib.atoms}
        for a, b in aln:
            same_class = (query[a] in 'AG') == (tseq[b] in 'AG') and tseq[b] in 'ACGU'
            vals = []
            for nm in lib.atoms:
                v = allx[nm][b]
                ok = not np.isnan(v[0]) and (same_class or nm not in base_atoms)
                vals.append([round(float(c), 3) for c in v] if ok else None)
            if any(v is not None for v in vals):
                atoms[a] = vals
                group[a] = g
    dbn = pairs_to_dotbracket(n, nested, offset=0)
    return {'dbn': dbn, 'pairs': nested, 'restraints': crossing, 'energy_kcal_mol': energy,
            'released': sorted(orphans),
            'distance_restraints': restraints, 'torsions': torsions,
            'template_atoms': {'names': list(lib.atoms), 'atoms': atoms, 'group': group}}


def uncovered_segments(n, aligned, min_len=20, max_gap=3):
    """Maximal runs of query residues (0-based [start, end)) not covered by an alignment; runs separated by
    at most max_gap covered residues are merged."""
    cov = np.zeros(n, bool)
    for a, _ in aligned:
        cov[int(a)] = True
    segs, k = [], 0
    while k < n:
        if cov[k]:
            k += 1
            continue
        s = k
        while k < n and not cov[k]:
            k += 1
        segs.append([s, k])
    merged = []
    for s, e in segs:
        if merged and s - merged[-1][1] <= max_gap:
            merged[-1][1] = e
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged if e - s >= min_len]


def segment_hits(query, hit, lib, cutoff=None, exclude=(), min_len=20, max_evalue=0.05, min_identity=0.85,
                 min_aligned=20, rearranged=True, refine=None):
    """Templates for the parts of the query that `hit` leaves uncovered (e.g. an insert in a scaffold):
    one ranked hit per uncovered segment of >= min_len nt, alignments shifted to query numbering.

    A short segment cannot reach a strict E-value against the whole library, so a segment hit needs
    E <= 0.05 together with >= 85% identity over >= 20 aligned residues."""
    out = []
    for s, e in uncovered_segments(len(query), hit['aligned'], min_len):
        sub = query[s:e]
        found = search(sub, lib, cutoff=cutoff, exclude=exclude, max_hits=8, max_evalue=max_evalue, min_coverage=0.4,
                       rearranged=rearranged, refine=refine)
        found = [h for h in found if h['class'] != hit['class'] and h['identity'] >= min_identity
                 and len(h['aligned']) >= min_aligned]
        if not found:
            continue
        best = rank_templates(sub, found, lib, 1)[0]
        best = {**best, 'aligned': [(int(a) + s, int(b)) for a, b in best['aligned']], 'segment': (s + 1, e)}
        out.append(best)
    return out
