""" The stage framework (reboxitory/stages/): every stage's tables are well formed, and an enabled
stage's rows reach the work cache and the release. """

from pathlib import Path

import gemmi
import pyarrow as pa
import pytest

from reboxitory import stages, structure
from reboxitory.columns import S
from reboxitory.schema import CORE_TABLES

DATA = Path(__file__).parent / 'data'


@pytest.mark.parametrize('stage', stages.entry_stages(include_disabled=True) + stages.release_steps(include_disabled=True),
                         ids=lambda s: s.name)
def test_table_definitions(stage):
    assert stage.tables, 'a stage defines at least one table'
    for name, table in stage.tables.items():
        assert name not in CORE_TABLES, '%s clashes with a core table' % name
        assert table['description']
        names = [column[0] for column in table['columns']]
        assert len(names) == len(set(names)), 'duplicate columns in %s' % name
        for column, kind, description in table['columns']:
            assert isinstance(kind, pa.DataType) and description, column
        for column in (table.get('order') or '').split(','):
            assert not column.strip() or column.strip() in names, 'order column %s not in %s' % (column, name)
        pa.schema([pa.field(c[0], c[1]) for c in table['columns']])


def test_table_names_unique():
    seen = {}
    for stage in stages.entry_stages(include_disabled=True) + stages.release_steps(include_disabled=True):
        for name in stage.tables:
            assert name not in seen, '%s is defined by %s and %s' % (name, seen[name], stage.name)
            seen[name] = stage.name


def test_entry_data_and_stage_rows(monkeypatch):
    """ An enabled stage sees the entry's data and its rows come back with the core's. """

    seen = {}

    def run(data):
        seen['data'] = data
        return {'probe': [{'pdb_id': data.pdb_id, 'n_hetero_chains': len(data.file.hetero[0]) if len(data.file.hetero) else 0}]}

    probe = stages.EntryStage(name='probe', run=run, enabled=True, tables={
        'probe': {'description': 'test', 'columns': [('pdb_id', S, 'PDB ID.'), ('n_hetero_chains', pa.int32(), 'n')]}})
    monkeypatch.setattr(structure, 'entry_stages', lambda: [probe])
    rows = structure.process_entry('1L2Y', DATA / '1L2Y.cif.gz', None, None)
    assert rows['probe'] == [{'pdb_id': '1L2Y', 'n_hetero_chains': 0}]

    data = seen['data']
    assert data.n_models == 38 and data.built
    chain = data.protein_chains[0]
    # Per-atom solvent accessibility lines up with the chain's heavy atoms
    assert len(data.atom_sasa_chain[chain.subchain]) == len(chain.atom_names) == len(chain.coords)
    assert len(data.atom_sasa_assembly[chain.subchain]) == len(chain.coords)
    assert data.atom_sasa_chain[chain.subchain].sum() > 0
    # 1L2Y is an NMR structure deposited with hydrogens: the file's hydrogens are recorded per model
    assert 'HA' in data.file.deposited_hydrogens[(1, chain.subchain, 1)]
    assert {model for model, _, _ in data.file.deposited_hydrogens} == set(range(1, 39))
    # Other models' chains, cached
    assert data.model_chains(2)[0].residues[0].name == chain.residues[0].name
    assert data.model_chains(2) is data.model_chains(2)


def test_stage_must_return_its_tables(monkeypatch):
    broken = stages.EntryStage(name='broken', run=lambda data: {}, enabled=True, tables={
        'broken': {'description': 'test', 'columns': [('pdb_id', S, 'PDB ID.')]}})
    monkeypatch.setattr(structure, 'entry_stages', lambda: [broken])
    with pytest.raises(ValueError, match='broken'):
        structure.process_entry('1L2Y', DATA / '1L2Y.cif.gz', None, None)


def test_calpha_only_models_are_skipped(tmp_path):
    """ Backbone traces (Cα only: low-resolution EM, early X-ray and NMR) have nothing for Reduce or
    the measurements, and are skipped rather than failed. """

    st = gemmi.read_structure(str(DATA / '1L2Y.cif.gz'))
    for model in st:
        for chain in model:
            for residue in chain:
                for i in reversed(range(len(residue))):
                    if residue[i].name != 'CA':
                        del residue[i]
    path = tmp_path / 'calpha.cif'
    st.make_mmcif_document().write_file(str(path))
    with pytest.raises(structure.NothingToProcess, match='Only Cα'):
        structure.process_entry('1L2Y', path, None, None)
