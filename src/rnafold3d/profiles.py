"""Family profiles: templates of remote relatives without any other program (2.7.0; on by default,
`PredictConfig.family = 'profiles'`: used where the built-in search finds no template).

family.py finds the relatives of a query through the covariance models of Rfam, which needs Infernal on the
computer (there is no Windows build). This module carries a lighter form of the same knowledge inside RCV. For
every Rfam family that has a solved member in the template library the data file holds

  the profile        for each consensus column of the family's seed alignment the log-odds of A, C, G and U, and
                     what a deletion of the column and an insertion after it cost (from how often the seed
                     sequences have them);
  the structure      the consensus secondary structure of the family, per column: pairs with a later column,
                     with an earlier one, or unpaired;
  the library chains the consensus column of every residue of each library chain of the family.

A query is scored against all profiles at once (`scan`; a local alignment of sequence against profile, as
HMMER's, in bits). The best families are then aligned with the structure taken into account (`align`: the
profile scores and, per column, how well the query's own pairing probabilities fit the consensus state; the
aligner is the multi-segment local aligner of templates.py). A family is accepted when its score is high
enough, stays high against the same nucleotides in random order (a repeat or a homopolymer scores by its
composition alone) and the family's base pairs can form in the query where the alignment puts them (`assign`). Two
residues on the same consensus column are aligned to each other (`alignments`), and the result goes to the
template step as family.py's does (predict.given_alignments, used when the built-in search found no template
or only a remote one).

Against Infernal on the same task (benchmark/template_selection.py, docs/NUCLEO.md section 5.4): a profile
knows the sequence of a family and the positions of its pairs, a covariance model also scores the pairs
themselves. Families whose members share a fold and little sequence (group I introns, some tRNAs) are found
and aligned less well here; fragments of a family, which fall below the full-length threshold of Rfam, are
found here and not there. With `family='auto'` the engine uses Infernal when it is installed and these
profiles otherwise.

The data file is made by tools/build_family_profiles.py from the seed alignments of Rfam (Ontiveros-Palacios
et al. 2025; CC0), which need not be on the computer that runs RCV.
"""
from __future__ import annotations

import json
import os
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA_FILE = Path(__file__).resolve().parent / 'data' / 'rfam_profiles_v1.npz'
CANON = {'AU', 'UA', 'GC', 'CG', 'GU', 'UG'}
CODE = {'A': 0, 'C': 1, 'G': 2, 'U': 3}
NEG = -1.0e9

# scan (bits)
D_OPEN = 1.0                # opening a run of deleted columns; each column then costs what the profile says
BUCKET_CELLS = 48_000       # profiles of similar length are scored together in arrays of about this size
# acceptance of a family for a sequence
MIN_BITS = 30.0             # profile score; the best wrong family of 4,216 reaches about 24 bits
MIN_Z = 8.0                 # the score against the same sequence in random order (SHUFFLES of them): a score that
SHUFFLES = 20               # comes from the composition alone stays; families of the library have 12 to 300
MIN_COMPLEXITY = 0.5        # distinct trinucleotides / the number possible: repeats and homopolymers are left out
MIN_COLUMNS = 15            # aligned consensus columns
MIN_PAIRS = 6               # consensus pairs with both sides aligned (fewer when the family has fewer)
MIN_FORMABLE = 0.75         # share of those pairs that can form in the sequence
CANDIDATES = 3              # families aligned in full per sequence
# structure-aware alignment (integer scores, the scale of templates.py)
SEQ_SCALE = 1.5             # per bit of the profile
W_PAIRED, W_UNPAIRED = 3.0, 1.0
SEGMENT_SCORE = 30          # a further collinear segment needs this score
SHIFT_WINDOW, SHIFT_COST, SHIFT_GAIN = 3, 0.75, 2
KEEP = 8                    # alignments handed on per query, one per class of the library


# ------------------------------------------------------------------------------------------- building blocks
def profile_from_alignment(A, inserts, n_eff_cap=30.0, pseudo=2.0):
    """Profile of one family. A: [sequences, columns] characters of the seed rows at the consensus columns
    (anything but A, C, G, U counts as a deletion); inserts: [sequences, columns + 1] number of residues each
    row has before the first column and after each column. Returns {'S' [columns, 4] bits, 'Dc', 'Io', 'Ie'
    [columns] bits}. Sequences are weighted by position (Henikoff & Henikoff 1994), at most n_eff_cap in sum."""
    A = np.asarray(A)
    n, C = A.shape
    code = np.full(A.shape, -1, int)
    for ch, k in CODE.items():
        code[A == ch] = k
    code[A == 'T'] = 3
    w = np.zeros(n)
    for c in range(C):
        col = code[:, c]
        present = col >= 0
        if present.any():
            counts = np.bincount(col[present], minlength=4)
            w[present] += 1.0 / ((counts > 0).sum() * counts[col[present]])
    w = w / w.sum() * min(n, n_eff_cap) if w.sum() > 0 else np.ones(n)
    W = w.sum()
    f = np.stack([(w[:, None] * (code == k)).sum(axis=0) for k in range(4)], axis=1)
    occ = f.sum(axis=1)
    S = np.log2((f + pseudo * 0.25) / (occ[:, None] + pseudo) / 0.25)
    Dc = np.clip(-np.log2((W - occ + 0.5) / (W + 1.0)), 0.3, 5.0)
    inserts = np.asarray(inserts)
    has = (w[:, None] * (inserts > 0)).sum(axis=0)
    Io = np.clip(-np.log2((has + 0.3) / (W + 1.0)), 1.0, 6.0)
    mean_len = np.where(has > 0, (w[:, None] * inserts).sum(axis=0) / np.maximum(has, 1e-9), 1.0)
    Ie = np.clip(-np.log2(mean_len / (mean_len + 1.0)), 0.15, 1.5)
    return {'S': S, 'Dc': Dc, 'Io': Io[1:], 'Ie': Ie[1:]}


def sequence_checksum(seq):
    """CRC-32 of a sequence: ties the stored map of a library chain to the sequence it was made for."""
    import zlib
    return zlib.crc32(seq.encode())


def complexity(seq):
    """Distinct trinucleotides of a sequence as a share of the number it could have (1 = all different or all 64)."""
    n = len(seq) - 2
    return len({seq[k:k + 3] for k in range(n)}) / min(64, n) if n > 0 else 0.0


def helices_of(pairs):
    """Runs of stacked pairs (i + 1, j - 1) of a list of column pairs."""
    todo = {tuple(p) for p in pairs}
    out = []
    for a, b in sorted(todo):
        if (a - 1, b + 1) in todo:
            continue
        h = [(a, b)]
        while (h[-1][0] + 1, h[-1][1] - 1) in todo:
            h.append((h[-1][0] + 1, h[-1][1] - 1))
        out.append(h)
    return out


def shift_helices(seq, mp, pairs, window=SHIFT_WINDOW, cost=SHIFT_COST, gain=SHIFT_GAIN):
    """The map {column: residue} with the two strands of a consensus helix moved along the sequence (each by up
    to `window` residues) where that lets at least `gain` more of its pairs form; the map stays in order."""
    mp = dict(mp)
    n = len(seq)
    for h in helices_of(pairs):
        both = [(a, b) for a, b in h if a in mp and b in mp]
        if len(both) < 3:
            continue

        def count(sa, sb):
            k = 0
            for a, b in both:
                i, j = mp[a] + sa, mp[b] + sb
                if 0 <= i < n and 0 <= j < n and j - i > 3 and seq[i] + seq[j] in CANON:
                    k += 1
            return k
        base = count(0, 0)
        best = (float(base), 0, 0)
        for sa in range(-window, window + 1):
            for sb in range(-window, window + 1):
                if sa or sb:
                    v = count(sa, sb) - cost * (abs(sa) + abs(sb))
                    if v > best[0] + 1e-9:
                        best = (v, sa, sb)
        _v, sa, sb = best
        if (sa or sb) and count(sa, sb) >= base + gain:
            trial = dict(mp)
            for a, _b in h:
                if a in mp:
                    trial[a] = mp[a] + sa
            for _a, b in h:
                if b in mp:
                    trial[b] = mp[b] + sb
            vals = [trial[c] for c in sorted(trial)]
            if all(0 <= v < n for v in vals) and all(x < y for x, y in zip(vals, vals[1:])):
                mp = trial
    return mp


class _Bucket:
    """Profiles of similar length in one padded array: the local alignment score of a sequence against each."""

    def __init__(self, members, P):
        self.members = members
        F, Cm = len(members), max(P.length[f] for f in members)
        self.S = np.full((5, F, Cm), NEG, np.float32)
        self.Io = np.full((F, Cm), 6.0, np.float32)
        self.Ie = np.full((F, Cm), 1.5, np.float32)
        Dc = np.full((F, Cm), 5.0, np.float32)
        for k, f in enumerate(members):
            sl = slice(P.off[f], P.off[f + 1])
            C = P.length[f]
            self.S[:4, k, :C] = P.S[sl].T
            self.S[4, k, :C] = 0.0
            self.Io[k, :C], self.Ie[k, :C], Dc[k, :C] = P.Io[sl], P.Ie[sl], P.Dc[sl]
        self.cum = np.cumsum(Dc, axis=1, dtype=np.float32)

    def scan(self, x):
        F, Cm = self.cum.shape
        M = np.full((F, Cm), NEG, np.float32)
        I, D = M.copy(), M.copy()
        best = np.zeros(F, np.float32)
        bp = np.empty((F, Cm), np.float32)
        for xi in x:
            np.maximum(M, I, out=bp)
            np.maximum(bp, D, out=bp)
            bp[:, 1:] = bp[:, :-1]
            bp[:, 0] = NEG
            np.maximum(bp, 0.0, out=bp)
            Mn = self.S[xi] + bp
            In = np.maximum(M - self.Io, I - self.Ie)
            run = np.maximum.accumulate(Mn + self.cum, axis=1)
            D[:, 1:] = run[:, :-1] - D_OPEN - self.cum[:, 1:]
            D[:, 0] = NEG
            M, I = Mn, In
            np.maximum(best, M.max(axis=1), out=best)
        return best


# ------------------------------------------------------------------------------------------- the profile set
class Profiles:
    """The families of one data file (or of arrays made by the build tool)."""

    def __init__(self, path=None, arrays=None):
        z = arrays if arrays is not None else np.load(path, allow_pickle=False)
        self.info = json.loads(str(z['meta']))
        fams = self.info['families']
        self.accession = [f['accession'] for f in fams]
        self.name = [f['name'] for f in fams]
        self.length = np.array([f['columns'] for f in fams], int)
        self.off = np.concatenate([[0], np.cumsum(self.length)])
        self.S = np.asarray(z['S'], np.float32)
        self.Dc, self.Io, self.Ie = (np.asarray(z[k], np.float32) for k in ('Dc', 'Io', 'Ie'))
        self.state = np.asarray(z['state'], np.int64)
        self.pairs = [[] for _ in fams]
        for f, i, j in np.asarray(z['pairs']).reshape(-1, 3):
            self.pairs[int(f)].append((int(i), int(j)))
        self.chain_ids = list(self.info.get('chains', []))
        names = set(z.files) if hasattr(z, 'files') else set(z)
        self.chain_family = np.asarray(z['chain_family']) if 'chain_family' in names else np.zeros(0, int)
        self.chain_off = np.asarray(z['chain_off']) if 'chain_off' in names else np.zeros(1, int)
        self.chain_cols = np.asarray(z['chain_cols']) if 'chain_cols' in names else np.zeros(0, int)
        self.chain_res = np.asarray(z['chain_res']) if 'chain_res' in names else np.zeros(0, int)
        self.chain_crc = np.asarray(z['chain_crc']) if 'chain_crc' in names else None      # checksum of each sequence
        self._buckets = None
        self._single = {}
        self._lib_maps = {}

    @property
    def version(self):
        return f"{self.info.get('source', 'profiles')} ({self.info.get('created', '?')}, {len(self.accession)} families)"

    def buckets(self):
        if self._buckets is None:
            order = sorted(range(len(self.length)), key=lambda f: self.length[f])
            out, cur = [], []
            for f in order:
                if cur and (len(cur) + 1) * self.length[f] > BUCKET_CELLS:
                    out.append(_Bucket(cur, self))
                    cur = []
                cur.append(f)
            if cur:
                out.append(_Bucket(cur, self))
            self._buckets = out
        return self._buckets

    def scan(self, seq):
        """Local alignment score (bits) of the sequence against the profile of every family."""
        x = [CODE.get(ch, 4) for ch in seq]
        out = np.zeros(len(self.length), np.float32)
        for b in self.buckets():
            out[b.members] = b.scan(x)
        return out

    def zscore(self, seq, f, bits):
        """How many standard deviations the score of family f lies above the scores of the same nucleotides in
        random order (the same shuffles every time for one sequence)."""
        import hashlib
        rng = np.random.default_rng(int.from_bytes(hashlib.sha1(seq.encode()).digest()[:8], 'little'))
        if f not in self._single:
            self._single[f] = _Bucket([f], self)
        x = np.array([CODE.get(ch, 4) for ch in seq])
        got = np.array([float(self._single[f].scan(rng.permutation(x))[0]) for _ in range(SHUFFLES)])
        return float((bits - got.mean()) / max(got.std(), 1.0))

    def align(self, seq, f, prof=None):
        """(score, {consensus column: residue}) of the sequence against family f: profile scores and, when the
        pairing probabilities of the sequence are given (templates.pair_profile), the fit of every residue to
        the consensus state of the column; helices are then moved to where their pairs can form."""
        from .templates import _sw_matrix, _sw_segments
        sl = slice(self.off[f], self.off[f + 1])
        x = np.array([CODE.get(ch, -1) for ch in seq])
        S = np.where(x[:, None] >= 0, self.S[sl][:, np.clip(x, 0, 3)].T, 0.0) * SEQ_SCALE
        if prof is not None:
            st = self.state[sl]
            w = np.where(st == 2, W_UNPAIRED, W_PAIRED)
            S = S + w[None, :] * (2.0 * prof[:, st] - 1.0)
        S = np.rint(S).astype(np.int64)
        score, aln = _sw_segments(S, SEGMENT_SCORE, 3) if prof is not None else _sw_matrix(S)
        mp = {int(c): int(q) for q, c in aln}
        return int(score), shift_helices(seq, mp, self.pairs[f])

    def formable(self, seq, f, mp):
        """(consensus pairs of family f that can form in the sequence under the map, pairs with both sides mapped)."""
        prs = [(mp[i], mp[j]) for i, j in self.pairs[f] if i in mp and j in mp]
        return sum(seq[i] + seq[j] in CANON for i, j in prs), len(prs)

    def assign(self, seq, prof=None, bits=None):
        """The family of a sequence: {'family' (index), 'bits', 'map' {column: residue}, 'pairs' (formable,
        mapped)} or None. `prof`: pairing probabilities of the sequence, computed when not given and ViennaRNA is
        there; `bits`: scan scores when already known."""
        if complexity(seq) < MIN_COMPLEXITY:
            return None
        bits = self.scan(seq) if bits is None else bits
        if not len(bits) or bits.max() < MIN_BITS:
            return None
        for f in np.argsort(-bits)[:CANDIDATES]:
            if bits[f] < MIN_BITS:
                break
            z = self.zscore(seq, int(f), float(bits[f]))
            if z < MIN_Z:
                continue
            if prof is None:
                from .templates import pair_profile
                prof = pair_profile(seq)
            _score, mp = self.align(seq, int(f), prof)
            ok, n = self.formable(seq, int(f), mp)
            if len(mp) >= MIN_COLUMNS and n >= min(MIN_PAIRS, len(self.pairs[f])) and ok >= MIN_FORMABLE * n:
                return {'family': int(f), 'bits': float(bits[f]), 'z': round(z, 1), 'map': mp, 'pairs': (ok, n)}
        return None

    def library_maps(self, lib):
        """{library chain index: (family index, {column: residue})} for the chains of `lib` named in the data
        file and in the file beside a dated supplement (<supplement>.profiles.json). A chain whose sequence is
        not the one the maps were made for (the library was rebuilt, the profiles were not) is left out."""
        key = lib.version
        if key not in self._lib_maps:
            index = {}
            for k, m in enumerate(lib.meta):
                index.setdefault(f"{m['pdb']}_{m['chain']}", k)
            same = lambda k, crc: crc is None or sequence_checksum(lib.chain_seq(k)) == int(crc)
            out = {}
            for c, cid in enumerate(self.chain_ids):
                k = index.get(cid)
                if k is not None and same(k, None if self.chain_crc is None else self.chain_crc[c]):
                    sl = slice(self.chain_off[c], self.chain_off[c + 1])
                    out[k] = (int(self.chain_family[c]), dict(zip(self.chain_cols[sl].tolist(), self.chain_res[sl].tolist())))
            side = getattr(lib, 'supplement_path', None)
            side = Path(side).with_suffix('.profiles.json') if side else None
            if side is not None and side.exists():
                acc_index = {a: f for f, a in enumerate(self.accession)}
                for cid, entry in json.loads(side.read_text())['chains'].items():
                    acc, cols, res = entry[:3]
                    k = index.get(cid)
                    if k is not None and acc in acc_index and k not in out and same(k, entry[3] if len(entry) > 3 else None):
                        out[k] = (acc_index[acc], dict(zip(cols, res)))
            self._lib_maps[key] = out
        return self._lib_maps[key]

    def alignments(self, seq, lib, cutoff=None, exclude=(), prof=None):
        """(alignments, families): the query aligned to the library chains of its family, best first (identity x
        coverage), one per class of the library, at most KEEP; the fields of PredictConfig.template_alignments
        and of family.Bridge.alignments."""
        a = self.assign(seq, prof)
        if a is None:
            return [], []
        f, qmap = a['family'], a['map']
        allowed = lib.allowed(cutoff, exclude)
        out = []
        for k, (fam, tmap) in self.library_maps(lib).items():
            if fam != f or k >= lib.n_chains or not allowed[k]:
                continue
            aln = sorted((qmap[c], tmap[c]) for c in qmap if c in tmap)
            if len(aln) < MIN_COLUMNS:
                continue
            m = lib.meta[k]
            tseq = lib.chain_seq(k)
            ident = sum(seq[q] == tseq[t] for q, t in aln) / len(aln)
            out.append({'pdb': m['pdb'], 'chain': m['chain'], 'class': m['class'], 'release': m['release'],
                        'source': f"family profile {self.accession[f]} {self.name[f]}", 'evalue': float(2.0 ** -a['bits']),
                        'aligned': aln, 'coverage': round(len(aln) / len(seq), 3), 'identity': round(ident, 3)})
        out.sort(key=lambda x: -x['identity'] * x['coverage'])
        best, seen = [], set()
        for x in out:
            if x['class'] not in seen:
                seen.add(x['class'])
                best.append(x)
        fam = {'family': self.name[f], 'accession': self.accession[f], 'bits': round(a['bits'], 1), 'z': a['z'],
               'columns': len(qmap), 'pairs_formable': a['pairs'][0], 'pairs_mapped': a['pairs'][1]}
        return best[:KEEP], [fam]


PROFILES_ENV = 'RNAFOLD3D_FAMILY_PROFILES'     # another data file than the installed one (tests of a new build)


def data_file():
    return Path(os.environ.get(PROFILES_ENV) or DATA_FILE)


@lru_cache(maxsize=2)
def _load(path):
    return Profiles(Path(path)) if Path(path).exists() else None


def load(path=None):
    """The profile set of the installed data file (or of `path`, or of the file named by PROFILES_ENV), or None
    when it is not there."""
    return _load(str(Path(path) if path else data_file()))


def available():
    return data_file().exists()
