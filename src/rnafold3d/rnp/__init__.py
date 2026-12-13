"""RNA-protein docking against a conformational ensemble.

    protein.py    the protein as the score needs it: typed heavy atoms, charges, stacking groups, metals
    rnaside.py    the RNA as the score needs it, plus what RCV knows and a docking program does not:
                  which nucleotides are in a helix (stem) and which are in a loop or a free end
    potential.py  the knowledge-based contact potential, counted from protein-RNA complexes of the PDB
    score.py      the interface score and the descriptors every docking paper reports (buried area,
                  contacts, hydrogen bonds, salt bridges), kept apart for stems and for loops
    fftdock.py    the global search: shape and electrostatic complementarity by FFT correlation over a
                  grid, for every orientation of the protein
    flexloop.py   the refinement that treats the two parts of an RNA differently: stems stay rigid, loop
                  and single-stranded residues are re-sampled in torsion space against the bound protein
    dock.py       the pipeline over a whole ensemble, and the answer to "which conformation binds"
    report.py     the reading of a run: mapping score against an expected site, stem/loop split, and what
                  the complex does to the stability and the reliability of the RNA

**None of this predicts an affinity.** The score ranks poses and conformations; it is not in kcal/mol. The
measured limits are in `docs/RNP_DOCKING.md`, and the interface repeats them next to every number.
"""
from .protein import Protein, chains_in, read_protein

__all__ = ['Protein', 'read_protein', 'chains_in', 'rnaside', 'potential', 'score', 'fftdock', 'flexloop',
           'dock', 'report']
