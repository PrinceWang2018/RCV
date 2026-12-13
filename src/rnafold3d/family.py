"""Templates of remote relatives through the covariance models of Rfam (2.7.0; an option, `--family infernal`
or `auto`; the default is the family profiles of profiles.py).

Two RNAs of one family can share a fold while only 40-60% of their nucleotides agree: group I introns of two
species, a riboswitch class in two bacteria. The built-in search (templates.search) aligns such a pair by
sequence and predicted secondary structure and often stops after a few helices, or does not find the relative
at all. A covariance model of the family knows which positions are homologous. When Infernal and Rfam are
installed, this module

  1. finds the family of the query (`cmscan` against Rfam, the family's own gathering threshold),
  2. finds the library chains of that family (`cmsearch` of the family model against the library sequences;
     once per family, the result is kept in the cache folder),
  3. aligns the query and those chains to the model (`cmalign`); two residues on the same consensus position
     are aligned to each other,

and hands the alignments to the template step (predict.given_alignments), which uses them when its own search
found no template or only a remote one. The 3D model is then built from the template as from any other.

Infernal (Nawrocki & Eddy 2013; BSD licence) and Rfam (Ontiveros-Palacios et al. 2025; CC0) are not part of
RCV. Install:  conda install -c bioconda infernal ;  download Rfam.cm.gz and Rfam.clanin from
https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/ into one folder, `gunzip Rfam.cm.gz`, `cmpress Rfam.cm`.
The programs are looked for in RNAFOLD3D_INFERNAL (a folder) and then on PATH; Rfam in RNAFOLD3D_RFAM and then
in ~/.rcv/rfam. Infernal has no Windows build.

What it cannot do: a family without a solved member has no template, and a query that belongs to no Rfam family
(designed RNAs, new families) is not helped.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

PROGRAMS = ('cmscan', 'cmsearch', 'cmalign', 'cmfetch')
INFERNAL_ENV, RFAM_ENV = 'RNAFOLD3D_INFERNAL', 'RNAFOLD3D_RFAM'
MAX_CHAIN = 1500            # library chains longer than this are not searched (ribosomal RNAs)
MIN_ALIGNED = 15            # an alignment of fewer residues says nothing
KEEP = 8                    # alignments handed on per query, one per class of the library
TIMEOUT = 1800


class FamilyError(RuntimeError):
    pass


def locate(infernal=None, rfam=None):
    """({program: path}, folder of Rfam.cm) or raises FamilyError naming what is missing."""
    folder = infernal or os.environ.get(INFERNAL_ENV, '')
    progs = {}
    for name in PROGRAMS:
        p = Path(folder).expanduser() / name if folder else None
        exe = str(p) if p is not None and p.exists() else shutil.which(name)
        if not exe:
            raise FamilyError(f'Infernal program {name} not found (set {INFERNAL_ENV} to its folder, or install: '
                              'conda install -c bioconda infernal)')
        progs[name] = exe
    rdir = Path(rfam or os.environ.get(RFAM_ENV, '') or Path.home() / '.rcv' / 'rfam').expanduser()
    if not (rdir / 'Rfam.cm').exists() or not (rdir / 'Rfam.cm.i1m').exists():
        raise FamilyError(f'{rdir}/Rfam.cm (pressed with cmpress) not found (set {RFAM_ENV} to its folder)')
    if not (rdir / 'Rfam.clanin').exists():
        raise FamilyError(f'{rdir}/Rfam.clanin not found')
    return progs, rdir


def available(infernal=None, rfam=None):
    try:
        locate(infernal, rfam)
        return True
    except FamilyError:
        return False


def _run(cmd):
    try:
        p = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        raise FamilyError(f'{Path(str(cmd[0])).name} did not finish in {TIMEOUT} s')
    if p.returncode:
        raise FamilyError(f"{Path(str(cmd[0])).name} failed: {(p.stderr or p.stdout).strip()[-400:]}")
    return p.stdout


def _rna(seq):
    return ''.join(c if c in 'ACGU' else 'N' for c in seq)


# ------------------------------------------------------------------------------------------- parsers
def parse_scan_table(text):
    """Rows of a `cmscan --fmt 2 --tblout` table."""
    rows = []
    for line in text.splitlines():
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        rows.append({'family': f[1], 'accession': f[2], 'query': f[3], 'clan': f[5], 'seq_from': int(f[9]),
                     'seq_to': int(f[10]), 'strand': f[11], 'score': float(f[16]), 'evalue': float(f[17]), 'olp': f[19]})
    return rows


def parse_search_table(text):
    """Rows of a `cmsearch --tblout` table (its default format)."""
    rows = []
    for line in text.splitlines():
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        rows.append({'target': f[0], 'seq_from': int(f[7]), 'seq_to': int(f[8]), 'strand': f[9], 'score': float(f[14]),
                     'evalue': float(f[15])})
    return rows


def stockholm_rows(text):
    """({name: aligned row}, RF row) of a Stockholm alignment (one or several blocks)."""
    rows, rf = {}, ''
    for line in text.splitlines():
        if line.startswith('#=GC RF'):
            rf += line.split()[-1]
        elif line and not line.startswith(('#', '//')):
            name, row = line.split()[:2]
            rows[name] = rows.get(name, '') + row
    return rows, rf


def consensus_map(row, rf, first):
    """{consensus position of the model: residue index} of one aligned row; `first` is the 0-based position of
    the row's first residue in its full sequence. Insert columns (RF '.') and the columns of local ends
    (RF '~', their number differs from run to run) belong to no consensus position."""
    out, r, c = {}, first, 0
    for ch, cr in zip(row, rf):
        is_res = ch not in '-.~'
        if cr not in '.~':
            if is_res:
                out[c] = r
            c += 1
        r += is_res
    return out


def join(qmap, tmap):
    """[(query index, template index)] of two consensus maps, in the order of the query."""
    return sorted((qmap[c], tmap[c]) for c in qmap if c in tmap)


def stockholm_gc(text, tag):
    """The `#=GC <tag>` row of a Stockholm alignment (one or several blocks), '' when absent."""
    out = ''
    for line in text.splitlines():
        if line.startswith('#=GC ' + tag + ' '):
            out += line.split()[-1]
    return out


def structure_columns(ss):
    """(nested, crossing) pairs of alignment columns of a structure row in WUSS notation: the bracket symbols
    <> () [] {} are the nested structure, the letters Aa, Bb, ... are pseudoknots."""
    close = {'>': '<', ')': '(', ']': '[', '}': '{'}
    stacks, nested, crossing = {}, [], []
    for c, ch in enumerate(ss):
        if ch in '<([{' or ('A' <= ch <= 'Z'):
            stacks.setdefault(ch, []).append(c)
        elif ch in close and stacks.get(close[ch]):
            nested.append((stacks[close[ch]].pop(), c))
        elif 'a' <= ch <= 'z' and stacks.get(ch.upper()):
            crossing.append((stacks[ch.upper()].pop(), c))
    return sorted(nested), sorted(crossing)


def seed_alignment(folder, acc):
    """The seed alignment of a family (Stockholm text) from Rfam.seed or Rfam.seed.gz in the Rfam folder, or
    None when the file or the family is not there. Only the pseudoknot annotation needs it."""
    import gzip
    for name, opener in (('Rfam.seed', open), ('Rfam.seed.gz', gzip.open)):
        f = Path(folder) / name
        if not f.exists():
            continue
        block, hit = [], False
        with opener(f, 'rt', encoding='latin-1') as fh:
            for line in fh:
                block.append(line)
                if line.startswith('#=GF AC') and line.split()[2].split('.')[0] == acc:
                    hit = True
                elif line.startswith('//'):
                    if hit:
                        return ''.join(block)
                    block = []
        return None
    return None


def model_built(cm_text):
    """The day a covariance model was built (its DATE line) as YYYY-MM-DD, '' when unreadable."""
    import datetime
    for line in cm_text.splitlines():
        if line.startswith('DATE'):
            try:
                return datetime.datetime.strptime(' '.join(line.split()[1:]), '%a %b %d %H:%M:%S %Y').date().isoformat()
            except ValueError:
                return ''
    return ''


def complete_structure(seq, pairs, temperature=37.0, unpaired=()):
    """Nested pairs (0-based) of the most stable structure that contains the given nested pairs (ViennaRNA with
    the pairs enforced); the given pairs alone when the folding rejects them. unpaired: residues that stay free
    of nested pairs (the two sides of a pseudoknot, which pair with each other across the structure)."""
    import RNA
    from .annotate import dotbracket_to_pairs
    cons = ['.'] * len(seq)
    for k in unpaired:
        cons[k] = 'x'
    for i, j in pairs:
        cons[i], cons[j] = '(', ')'
    md = RNA.md()
    md.temperature = float(temperature)
    fc = RNA.fold_compound(_rna(seq), md)
    try:
        fc.hc_add_from_db(''.join(cons), RNA.CONSTRAINT_DB_DEFAULT | RNA.CONSTRAINT_DB_ENFORCE_BP)
        s, _e = fc.mfe()
    except Exception:                             # noqa: BLE001 - a rejected constraint must not stop the caller
        return sorted(pairs)
    return sorted((i - 1, j - 1) for i, j in dotbracket_to_pairs(s))


# ------------------------------------------------------------------------------------------- steps
class Bridge:
    """The three steps for one library; `cache` keeps the per-family results (folder, created when needed)."""

    def __init__(self, lib, infernal=None, rfam=None, cache=None, cpu=1):
        self.lib = lib
        self.progs, self.rfam = locate(infernal, rfam)
        self.cpu = str(cpu)
        cm = self.rfam / 'Rfam.cm'
        version = lib.version if lib is not None else 'no library'
        tag = hashlib.sha1(f'{version}|{cm.stat().st_size}|{int(cm.stat().st_mtime)}|{MAX_CHAIN}'.encode()).hexdigest()[:12]
        self.cache = Path(cache or Path.home() / '.rcv' / 'cache' / 'family').expanduser() / tag
        self.cache.mkdir(parents=True, exist_ok=True)
        self._maps = {}

    def scan(self, seq):
        """Families of a sequence: non-overlapping cmscan hits above each family's gathering threshold."""
        with tempfile.TemporaryDirectory() as tmp:
            fa, tbl = Path(tmp) / 'q.fa', Path(tmp) / 'q.tbl'
            fa.write_text(f'>q\n{_rna(seq)}\n')
            _run([self.progs['cmscan'], '--cut_ga', '--rfam', '--nohmmonly', '--fmt', '2', '--oclan', '--oskip', '--clanin',
                  self.rfam / 'Rfam.clanin', '--cpu', self.cpu, '--tblout', tbl, self.rfam / 'Rfam.cm', fa])
            return [r for r in parse_scan_table(tbl.read_text()) if r['strand'] == '+' and r['olp'] != '=']

    def model(self, acc):
        cm = self.cache / f'{acc}.cm'
        if not cm.exists():
            cm.write_text(_run([self.progs['cmfetch'], self.rfam / 'Rfam.cm', acc]))
        return cm

    def align(self, acc, seqs):
        """{name: consensus map} for [(name, sequence, start, end)] (0-based part of each sequence), one cmalign."""
        if not seqs:
            return {}
        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / 's.fa'
            fa.write_text(''.join(f'>{name}\n{_rna(seq[lo:hi])}\n' for name, seq, lo, hi in seqs))
            rows, rf = stockholm_rows(_run([self.progs['cmalign'], '--outformat', 'Pfam', '--cpu', self.cpu,
                                            self.model(acc), fa]))
        return {name: consensus_map(rows[name], rf, lo) for name, _seq, lo, _hi in seqs}

    def consensus(self, seq, hits=None):
        """The consensus structure of the query's families laid onto the query, or None when it is in no family:
        {'family', 'accession', 'evalue', 'built' (day the model was built), 'families': [...], 'nested',
        'crossing' (0-based pairs that are canonical in the query; crossing: the pseudoknots the seed alignment
        annotates, [] without Rfam.seed), 'coverage' (share of the query inside the families' hits)}. The first
        family names the result; pairs of every family found on the query are merged (the hits do not overlap)."""
        hits = self.scan(seq) if hits is None else hits
        if not hits:
            return None
        can = {'AU', 'UA', 'GC', 'CG', 'GU', 'UG'}
        nested, crossing, fams, covered = [], [], [], 0
        for r in hits:
            acc = r['accession']
            lo, hi = r['seq_from'] - 1, r['seq_to']
            seed = seed_alignment(self.rfam, acc)
            with tempfile.TemporaryDirectory() as tmp:
                fa = Path(tmp) / 'q.fa'
                fa.write_text(f'>rcvquery\n{_rna(seq[lo:hi])}\n')
                cmd = [self.progs['cmalign'], '--outformat', 'Pfam', '--cpu', self.cpu]
                text = None
                if seed is not None:
                    sto = Path(tmp) / 'seed.sto'
                    sto.write_text(seed)
                    try:
                        text = _run(cmd + ['--mapali', sto, '--mapstr', self.model(acc), fa])
                    except FamilyError:               # seed of another Rfam release than the model
                        seed = None
                if text is None:
                    text = _run(cmd + [self.model(acc), fa])
            rows, _rf = stockholm_rows(text)
            row = rows['rcvquery']
            col, k = {}, lo
            for c, ch in enumerate(row):
                if ch not in '-.~':
                    col[c] = k
                    k += 1
            ncol, ccol = structure_columns(stockholm_gc(text, 'SS_cons'))
            keep = lambda ps: [(col[a], col[b]) for a, b in ps if a in col and b in col and col[b] - col[a] > 3
                               and seq[col[a]] + seq[col[b]] in can]
            nested += keep(ncol)
            crossing += keep(ccol)
            covered += hi - lo
            fams.append({'family': r['family'], 'accession': acc, 'evalue': r['evalue'], 'residues': (lo + 1, hi),
                         'built': model_built(self.model(acc).read_text()), 'pseudoknots_from_seed': seed is not None})
        return {'family': fams[0]['family'], 'accession': fams[0]['accession'], 'evalue': fams[0]['evalue'],
                'built': max(f['built'] for f in fams), 'families': fams, 'nested': sorted(nested),
                'crossing': sorted(crossing), 'coverage': round(covered / len(seq), 3)}

    def library_fasta(self):
        fa = self.cache / 'library.fa'
        if not fa.exists():
            lib = self.lib
            tmp = fa.with_suffix('.part')
            with tmp.open('w') as f:
                for k in range(lib.n_chains):
                    seq = lib.chain_seq(k)
                    if 20 <= len(seq) <= MAX_CHAIN:
                        f.write(f'>{k}\n{_rna(seq)}\n')
            tmp.replace(fa)
        return fa

    def chains(self, acc):
        """{library chain index: consensus map} of the library chains of a family (cached)."""
        if acc in self._maps:
            return self._maps[acc]
        cache = self.cache / f'{acc}.chains.json'
        if cache.exists():
            maps = {int(k): {int(c): r for c, r in v.items()} for k, v in json.loads(cache.read_text()).items()}
        else:
            with tempfile.TemporaryDirectory() as tmp:
                tbl = Path(tmp) / 'lib.tbl'
                _run([self.progs['cmsearch'], '--cut_ga', '--rfam', '--nohmmonly', '--cpu', self.cpu, '--tblout', tbl,
                      self.model(acc), self.library_fasta()])
                best = {}
                for h in parse_search_table(tbl.read_text()):
                    if h['strand'] == '+' and (h['target'] not in best or h['score'] > best[h['target']]['score']):
                        best[h['target']] = h
            seqs = [(name, self.lib.chain_seq(int(name)), h['seq_from'] - 1, h['seq_to']) for name, h in best.items()]
            maps = {int(name): m for name, m in self.align(acc, seqs).items()}
            cache.write_text(json.dumps(maps))
        self._maps[acc] = maps
        return maps

    def alignments(self, seq, cutoff=None, exclude=(), hits=None):
        """(alignments, families): the query aligned to the library chains of its families, best first
        (identity x coverage), one per class of the library, at most KEEP. Items have the fields of
        PredictConfig.template_alignments ('pdb', 'chain', 'aligned', 'source', 'evalue': the E-value of the
        query in its family) and 'identity', 'coverage', 'release'. cutoff, exclude: as templates.Library.allowed;
        hits: cmscan rows when already known."""
        lib = self.lib
        hits = self.scan(seq) if hits is None else hits
        allowed = lib.allowed(cutoff, exclude)
        out = []
        for r in hits:
            acc = r['accession']
            qmap = self.align(acc, [('q', seq, r['seq_from'] - 1, r['seq_to'])])['q']
            for k, tmap in self.chains(acc).items():
                if k >= lib.n_chains or not allowed[k]:
                    continue
                aln = join(qmap, tmap)
                if len(aln) < MIN_ALIGNED:
                    continue
                m = lib.meta[k]
                tseq = lib.chain_seq(k)
                ident = sum(seq[q] == tseq[t] for q, t in aln) / len(aln)
                out.append({'pdb': m['pdb'], 'chain': m['chain'], 'class': m['class'], 'release': m['release'],
                            'source': f"Rfam {acc} {r['family']}", 'evalue': r['evalue'], 'aligned': aln,
                            'coverage': round(len(aln) / len(seq), 3), 'identity': round(ident, 3)})
        out.sort(key=lambda x: -x['identity'] * x['coverage'])
        best, seen = [], set()
        for x in out:
            if x['class'] not in seen:
                seen.add(x['class'])
                best.append(x)
        families = [{'family': r['family'], 'accession': r['accession'], 'evalue': r['evalue'],
                     'residues': (r['seq_from'], r['seq_to'])} for r in hits]
        return best[:KEEP], families
