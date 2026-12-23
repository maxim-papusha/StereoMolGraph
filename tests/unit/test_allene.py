import numpy as np
import pytest
from rdkit import Chem

from stereomolgraph import StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.algorithms.circular import color_refine_smg
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.graph2rdmol import stereo_condensed_reaction_graph_to_rdmol
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import Allene


def _allene(smiles, permutation=1):
    mol = Chem.MolFromSmiles(smiles)
    _, center, _ = mol.GetSubstructMatch(Chem.MolFromSmarts("C=C=C"))
    atom = mol.GetAtomWithIdx(center)
    atom.SetChiralTag(Chem.ChiralType.CHI_ALLENE)
    if permutation is not None:
        atom.SetUnsignedProp("_chiralPermutation", permutation)
    return StereoMolGraph.from_rdmol(mol, lone_pair_stereo=False), center


def test_allene_descriptor_permutations():
    stereo = Allene((0, 1, 2, None, 3, 4, 5), 1)
    assert stereo == Allene((0, 2, 1, 4, 5, None, 3), 1)
    assert stereo == Allene((0, 1, 2, 3, None, 5, 4), 1)
    assert stereo.invert() == Allene(stereo.atoms, -1)
    assert stereo != stereo.invert()
    assert not Allene(stereo.atoms).includes(Allene((0, 1, 2, None, 4, 3, 5), 1))


@pytest.mark.parametrize(
    "permutation, parity, generate_orders",
    [(1, 1, True), (2, -1, False), (None, None, False)],
)
def test_rdkit_allene_roundtrip(permutation, parity, generate_orders):
    graph, center = _allene("FC=C=C(Br)I", permutation)
    expected = Allene((2, 1, 3, 0, None, 4, 5), parity)
    assert graph.get_atom_stereo(center) == expected
    assert not graph.bond_stereo

    output = graph.to_rdmol(generate_bond_orders=generate_orders)
    assert output.GetAtomWithIdx(1).GetTotalNumHs() == 1
    Chem.SanitizeMol(output)
    atom = output.GetAtomWithIdx(center)
    assert atom.GetChiralTag() == Chem.ChiralType.CHI_ALLENE
    assert atom.GetUnsignedProp("_chiralPermutation") == (permutation or 0)
    assert all(b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds())
    if generate_orders:
        assert not any(a.GetNumRadicalElectrons() for a in output.GetAtoms())
    assert StereoMolGraph.from_rdmol(output).get_atom_stereo(center) == expected


def test_untagged_allene_keeps_terminal_hydrogens():
    mol = Chem.MolFromSmiles("FC=C=CF", sanitize=False)
    graph = StereoMolGraph.from_rdmol(mol, resonance=False)
    assert graph.get_atom_stereo(2) == Allene((2, 1, 3, 0, None, 4, None))
    assert not graph.bond_stereo
    mol = graph.to_rdmol()
    Chem.SanitizeMol(mol)
    assert all(end.GetTotalNumHs() == 1 for end in mol.GetAtomWithIdx(2).GetNeighbors())


def test_allene_does_not_replace_a_radical_with_hydrogen():
    with pytest.raises(ValueError, match="allene"):
        _allene("F[C]=C=C(Br)I")


@pytest.mark.parametrize("tagged", [False, True])
def test_allene_resonance(tagged):
    # Only the form that loses the allene has a double bond between 3 and 4.
    mol = Chem.AddHs(Chem.MolFromSmiles("FC=C=CC=C[CH2-]"))
    if tagged:
        center = mol.GetAtomWithIdx(2)
        center.SetChiralTag(Chem.ChiralType.CHI_ALLENE)
        center.SetUnsignedProp("_chiralPermutation", 2)

    graph = StereoMolGraph.from_rdmol(mol)
    assert graph.get_atom_stereo(2).parity == (-1 if tagged else None)
    assert set(graph.bond_stereo) == {frozenset((4, 5)), frozenset((5, 6))}


def test_skip_resonance_forms_that_create_an_allene():
    mol = Chem.AddHs(Chem.MolFromSmiles("F/C=[C-]/C=CC=C"))
    original = StereoMolGraph.from_rdmol(mol, resonance=False)
    graph = StereoMolGraph.from_rdmol(mol)
    assert not graph.atom_stereo
    assert graph.bond_stereo == original.bond_stereo


def test_allene_json_roundtrip_after_relabeling():
    graph, _ = _allene("FC=C=C(Br)I")
    relabeled = graph.relabel_atoms(dict(enumerate((42, 0, 11, 7, -4, 99))))
    restored = JSONHandler.json_deserialize(JSONHandler.json_serialize(relabeled))
    assert restored == graph
    assert restored.get_atom_stereo(11) == Allene((11, 0, 7, 42, None, -4, 99), 1)


@pytest.mark.parametrize(
    "smiles, first_chiral_radius",
    [("FC(Cl)=C=C(Br)I", 2), ("FCCC(CCCCl)=C=C(Br)I", 4)],
)
def test_allene_aggregation_radius(smiles, first_chiral_radius):
    graph, center = _allene(smiles)
    plain = graph.copy()
    plain.delete_atom_stereo(center)
    np.testing.assert_array_equal(
        color_refine_smg(graph, 1), color_refine_smg(plain, 1)
    )
    mirror = graph.enantiomer()
    np.testing.assert_array_equal(
        color_refine_smg(graph, first_chiral_radius - 1),
        color_refine_smg(mirror, first_chiral_radius - 1),
    )
    left = color_refine_smg(graph, first_chiral_radius)
    right = color_refine_smg(mirror, first_chiral_radius)
    assert left[center] != right[center]
    assert hash(graph.freeze()) != hash(mirror.freeze())


def test_allene_stereo_change():
    graph, center = _allene("FCCCC(CCCCl)=C=C(Br)I")
    reaction = StereoCondensedReactionGraph(graph)
    stereo = reaction.get_atom_stereo(center)
    reaction.delete_atom_stereo(center)
    reaction.set_atom_stereo_change(formed=stereo)
    # Ring opening makes the combined colors unique before product parity appears.
    reaction.add_bond(1, 3, reaction=Change.BROKEN)
    assert hash(reaction.freeze()) != hash(reaction.enantiomer().freeze())


def test_allene_ligand_replacement():
    graph, center = _allene("FC(Cl)=C=C(Br)I.[Cl-]")
    product = graph.relabel_atoms({2: 7, 7: 2})
    reaction = StereoCondensedReactionGraph.from_graphs(graph, product)
    mol, _ = stereo_condensed_reaction_graph_to_rdmol(reaction)
    assert mol.GetAtomWithIdx(1).GetDegree() == 4
    assert mol.GetAtomWithIdx(center).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
