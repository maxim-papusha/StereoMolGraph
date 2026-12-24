import pytest
from rdkit import Chem

from stereomolgraph import StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.graph2rdmol import stereo_condensed_reaction_graph_to_rdmol
from stereomolgraph.stereodescriptors import Allene


def _allene(smiles, permutation=1):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    _, center, _ = mol.GetSubstructMatch(Chem.MolFromSmarts("C=C=C"))
    atom = mol.GetAtomWithIdx(center)
    atom.SetChiralTag(Chem.ChiralType.CHI_ALLENE)
    if permutation is not None:
        atom.SetUnsignedProp("_chiralPermutation", permutation)
    return StereoMolGraph.from_rdmol(mol, lone_pair_stereo=False), center


def test_allene_descriptor_permutations():
    stereo = Allene((0, 1, 2, 3, 4, 5, 6), 1)
    assert stereo == Allene((0, 2, 1, 5, 6, 3, 4), 1)
    assert stereo == Allene((0, 1, 2, 4, 3, 6, 5), 1)
    assert stereo.invert() == Allene(stereo.atoms, -1)
    assert stereo != stereo.invert()
    assert not Allene(stereo.atoms).includes(Allene((0, 1, 2, 3, 5, 4, 6), 1))


@pytest.mark.parametrize(
    "permutation, parity, generate_orders",
    [(1, 1, True), (2, -1, False), (None, None, False)],
)
def test_rdkit_allene_roundtrip(permutation, parity, generate_orders):
    graph, center = _allene("FC=C=C(Br)I", permutation)
    expected = Allene((2, 1, 3, 0, 6, 4, 5), parity)
    assert graph.get_atom_stereo(center) == expected
    assert not graph.bond_stereo

    output = graph.to_rdmol(generate_bond_orders=generate_orders)
    assert output.GetAtomWithIdx(6).GetAtomicNum() == 1
    assert output.GetBondBetweenAtoms(1, 6) is not None
    Chem.SanitizeMol(output)
    atom = output.GetAtomWithIdx(center)
    assert atom.GetChiralTag() == Chem.ChiralType.CHI_ALLENE
    assert atom.GetUnsignedProp("_chiralPermutation") == (permutation or 0)
    assert all(b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds())
    if generate_orders:
        assert not any(a.GetNumRadicalElectrons() for a in output.GetAtoms())
    assert StereoMolGraph.from_rdmol(output).get_atom_stereo(center) == expected


@pytest.mark.parametrize(
    "smiles", ["FC=C=C([S@OH1](F)(F)(F)(F)F)I", "FC=C=C[S@OH1](F)(F)(F)(F)F"]
)
@pytest.mark.parametrize("generate_orders", [False, True])
def test_allene_with_octahedral_substituent(smiles, generate_orders):
    graph, _ = _allene(smiles)
    mol = graph.to_rdmol(generate_bond_orders=generate_orders)
    Chem.SanitizeMol(mol)
    assert StereoMolGraph.from_rdmol(mol) == graph


def test_untagged_allene_preserves_adjacent_nitrile():
    mol = Chem.AddHs(Chem.MolFromSmiles("FC=C=CC#N"))
    graph = StereoMolGraph.from_rdmol(mol)
    assert graph.get_atom_stereo(2) == Allene((2, 1, 3, 0, 6, 4, 7))
    assert not graph.bond_stereo
    mol = graph.to_rdmol()
    Chem.SanitizeMol(mol)
    assert mol.GetBondBetweenAtoms(4, 5).GetBondType() == Chem.BondType.TRIPLE
    assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())


def test_tagged_allene_requires_two_substituents_per_end():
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
    relabeled = graph.relabel_atoms(dict(enumerate((42, 0, 11, 7, -4, 99, 5))))
    restored = JSONHandler.json_deserialize(JSONHandler.json_serialize(relabeled))
    assert restored == graph
    assert restored.get_atom_stereo(11) == Allene((11, 0, 7, 42, 5, -4, 99), 1)


def test_allene_stereo_change():
    graph, center = _allene("FCCCC(CCCCl)=C=C(Br)I")
    assert graph != graph.enantiomer()
    reaction = StereoCondensedReactionGraph(graph)
    stereo = reaction.get_atom_stereo(center)
    reaction.delete_atom_stereo(center)
    reaction.set_atom_stereo_change(formed=stereo)
    assert reaction != reaction.enantiomer()


def test_allene_ligand_replacement():
    graph, center = _allene("FC(Cl)=C=C(Br)I.[Cl-]")
    product = graph.relabel_atoms({2: 7, 7: 2})
    reaction = StereoCondensedReactionGraph.from_graphs(graph, product)
    mol, _ = stereo_condensed_reaction_graph_to_rdmol(reaction)
    assert mol.GetAtomWithIdx(1).GetDegree() == 4
    assert mol.GetAtomWithIdx(center).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED


def test_fleeting_bond_at_unchanged_allene():
    graph, center = _allene("FC(Cl)=C=C(Br)I.[Cl-]")
    reaction = StereoCondensedReactionGraph(graph)
    reaction.add_fleeting_bond(1, 7)
    mol, _ = stereo_condensed_reaction_graph_to_rdmol(reaction)
    assert mol.GetBondBetweenAtoms(1, 7) is not None
    assert mol.GetAtomWithIdx(center).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
    assert reaction.get_atom_stereo(center) == graph.get_atom_stereo(center)


def test_fleeting_bond_at_octahedral_substituent():
    graph, center = _allene("[Cl-].FC=C=C([S@OH1](F)(F)(F)(F)F)I")
    reaction = StereoCondensedReactionGraph(graph)
    reaction.add_fleeting_bond(0, 5)
    mol, _ = stereo_condensed_reaction_graph_to_rdmol(reaction)
    assert mol.GetAtomWithIdx(5).GetDegree() == 7
    assert mol.GetAtomWithIdx(5).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
    assert mol.GetAtomWithIdx(center).GetChiralTag() == Chem.ChiralType.CHI_ALLENE
