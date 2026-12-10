""" Test helpers for the side-chain stages (groups, sidechains, protonation): processing an entry
with a stand-in for Reduce that gives back the hydrogens the file was deposited with, so that the
code paths for Reduce's hydrogens run without Reduce. """

from pathlib import Path

import gemmi

from reboxitory import structure
from reboxitory.hydrogens import Flip

DATA = Path(__file__).parent / 'data'
FB9 = DATA / 'di-sidechains' / '1FB9.cif.gz'


def deposited_as_reduce(path: Path, flips: dict = None, move=None):
    """ A replacement for structure.add_reduce_hydrogens: adds the file's own hydrogens to every model.
    flips: returned as Reduce's decisions. move(structure): called afterwards, to move heavy atoms
    as Reduce's flips do. """

    def add(target: gemmi.Structure, *args, **kwargs) -> dict:
        source = gemmi.read_structure(str(path))
        source.setup_entities()
        source.remove_alternative_conformations()
        for model, source_model in zip(target, source):
            residues = {(c.name, r.seqid.num, r.seqid.icode): r for c in model for r in c}
            for chain in source_model:
                for residue in chain:
                    into = residues.get((chain.name, residue.seqid.num, residue.seqid.icode))
                    if into is not None:
                        for atom in residue:
                            if atom.is_hydrogen():
                                into.add_atom(atom)
        if move is not None:
            move(target)
        return dict(flips or {})
    return add


def process(monkeypatch, path: Path, stage, reduce: bool = False, **fake) -> dict:
    """ Every table for an entry with only `stage` enabled: without Reduce (built), or with the
    deposited hydrogens standing in for Reduce's. """

    settings = None
    if reduce:
        monkeypatch.setattr(structure, 'add_reduce_hydrogens', deposited_as_reduce(path, **fake))
        settings = structure.ReduceSettings('reduce', None, 60)
    monkeypatch.setattr(structure, 'entry_stages', lambda: [stage])
    return structure.process_entry(path.name[:4].upper(), path, None, None, settings)


__all__ = ['DATA', 'FB9', 'Flip', 'deposited_as_reduce', 'process']
