import pytest
from rdkit import Chem

from stereomolgraph import CondensedReactionGraph, StereoMolGraph
from stereomolgraph.algorithms import canon
from stereomolgraph.stereodescriptors import PlanarBond, Tetrahedral


def _signature(graph, prune=True):
    mapping = canon.canon_atom_num(graph, prune_automorphisms=prune)
    assert set(mapping.values()) == set(range(1, len(graph) + 1))
    return canon._graph_certificate(canon._initialize(graph), mapping)


@pytest.mark.parametrize("smiles", ["CC", "O.O", "F/C=C/F", "F[C@](Cl)(Br)I"])
def test_numbered_graph_survives_pruning_and_relabeling(smiles):
    graph = StereoMolGraph.from_rdmol(Chem.AddHs(Chem.MolFromSmiles(smiles)))
    expected = _signature(graph, prune=False)
    assert _signature(graph) == expected
    graph.relabel_atoms({a: 7 - 11 * a for a in graph.atoms}, copy=False)
    assert _signature(graph) == expected


def test_canonical_pruning_skips_equivalent_leaves(monkeypatch):
    graph = StereoMolGraph.from_rdmol(Chem.AddHs(Chem.MolFromSmiles("C")))
    record = canon._record_leaf
    leaves = []

    def observe(params, state):
        leaves.append(state.prune_automorphisms)
        record(params, state)

    monkeypatch.setattr(canon, "_record_leaf", observe)
    assert _signature(graph) == _signature(graph, prune=False)
    assert 0 < leaves.count(True) < leaves.count(False)


def test_canonical_stereo_preserves_undefined_attachments_and_lone_pairs():
    unknown = PlanarBond((0, 1, 2, 3, 4, 5), None).canonical_form()
    assert unknown == PlanarBond((1, 0, 2, 3, 4, 5), None).canonical_form()
    assert unknown != PlanarBond((4, 1, 2, 3, 0, 5), None).canonical_form()
    left = Tetrahedral((0, -4, 5, 6, None), 1)
    assert (
        left.canonical_form() == Tetrahedral((0, 5, -4, 6, None), -1).canonical_form()
    )
    assert left.canonical_form() != left.invert().canonical_form()


def test_reaction_priorities_and_bond_changes_survive_pruning():
    graph = CondensedReactionGraph()
    for atom in range(6):
        graph.add_atom(atom, "C")
    graph.add_formed_bond(0, 1)
    graph.add_broken_bond(3, 4)
    graph.add_bond(1, 2)
    graph.add_bond(4, 5)
    mapping = canon.canon_atom_num(graph)
    assert {mapping[a] for a in (0, 1, 3, 4)} == {1, 2, 3, 4}
    assert _signature(graph) == _signature(graph, prune=False)
    exchanged = {a: mapping[(a + 3) % 6] for a in graph.atoms}
    assert canon._graph_certificate(canon._initialize(graph), exchanged) != _signature(
        graph
    )
