import json

import numpy as np
import pytest
from rdkit import Chem

from stereomolgraph import StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.algorithms.circular import (
    circular_stereo_fingerprint,
    circular_stereo_generator,
    color_refine_smg,
)
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import Allene


def _tagged_allene(smiles, permutation):
    mol = Chem.MolFromSmiles(smiles)
    _, center, _ = mol.GetSubstructMatch(Chem.MolFromSmarts("C=C=C"))
    atom = mol.GetAtomWithIdx(center)
    atom.SetChiralTag(Chem.ChiralType.CHI_ALLENE)
    if permutation is not None:
        atom.SetUnsignedProp("_chiralPermutation", permutation)
    return mol, center


def test_allene_descriptor_permutations():
    stereo = Allene((0, 1, 2, None, 3, 4, 5), 1)
    reverse_axis = Allene((0, 2, 1, 4, 5, None, 3), 1)
    swap_both_ends = Allene((0, 1, 2, 3, None, 5, 4), 1)
    swap_one_end = Allene((0, 1, 2, 3, None, 4, 5), -1)
    assert stereo == reverse_axis == swap_both_ends == swap_one_end
    assert stereo != stereo.invert()
    assert hash(stereo) == hash(swap_one_end)
    assert stereo.canonical_form() == swap_one_end.canonical_form()


@pytest.mark.parametrize(
    "permutation,parity", [(1, 1), (2, -1), (0, None), (None, None)]
)
@pytest.mark.parametrize("generate_bond_orders", [True, False])
def test_rdkit_allene_roundtrip(permutation, parity, generate_bond_orders):
    mol, center = _tagged_allene("FC=C=C(Br)I", permutation)
    graph = StereoMolGraph.from_rdmol(mol, lone_pair_stereo=False)
    descriptor = graph.get_atom_stereo(center)
    assert isinstance(descriptor, Allene)
    assert descriptor.parity == parity
    assert descriptor.atoms.count(None) == 1
    assert not graph.bond_stereo

    output = graph.to_rdmol(generate_bond_orders=generate_bond_orders)
    Chem.SanitizeMol(output)
    atom = output.GetAtomWithIdx(center)
    assert atom.GetChiralTag() == Chem.ChiralType.CHI_ALLENE
    assert atom.GetUnsignedProp("_chiralPermutation") == (permutation or 0)
    assert all(b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds())
    assert sum(end.GetTotalNumHs() for end in atom.GetNeighbors()) == 1
    if generate_bond_orders:
        assert Chem.MolToSmiles(output) == Chem.MolToSmiles(mol)
    restored = StereoMolGraph.from_rdmol(output).get_atom_stereo(center)
    assert isinstance(restored, Allene)
    assert (restored.atoms, restored.parity) == (descriptor.atoms, parity)


def test_allene_json_roundtrip():
    mol, _ = _tagged_allene("FC=C=C(Br)I", 1)
    graph = StereoMolGraph.from_rdmol(mol)
    relabeled = graph.relabel_atoms(dict(enumerate((42, 0, 11, 7, -4, 99))))
    assert relabeled == graph

    data = JSONHandler.json_serialize(relabeled)
    atoms = [11, 0, 7, 42, None, -4, 99]
    assert json.loads(data)["StereoMolGraph"]["Atom Stereo"] == {
        "11": {"Allene": [atoms, 1]}
    }
    restored = JSONHandler.json_deserialize(data)
    assert restored == graph
    assert restored.get_atom_stereo(11).atoms == tuple(atoms)


@pytest.mark.parametrize(
    "smiles,first_chiral_radius",
    [("FC(Cl)=C=C(Br)I", 2), ("FCCC(CCCCl)=C=C(Br)I", 4)],
)
def test_allene_aggregation_radius(smiles, first_chiral_radius):
    mol, center = _tagged_allene(smiles, 1)
    graph = StereoMolGraph.from_rdmol(mol)
    mirror = graph.enantiomer()
    left = circular_stereo_generator(graph)
    right = circular_stereo_generator(mirror)
    for radius in range(first_chiral_radius + 1):
        colors, reflected = next(left), next(right)
        assert np.array_equal(color_refine_smg(graph, max_iter=radius), colors)
        assert np.array_equal(
            circular_stereo_fingerprint(
                graph, radius=radius, n_bits=0, accumulate=False, include_hydrogens=True
            ),
            colors if radius else [],
        )
        if radius < first_chiral_radius:
            assert np.array_equal(colors, reflected)
        else:
            assert colors[center] != reflected[center]

    no_stereo = graph.copy()
    no_stereo.delete_atom_stereo(center)
    assert np.array_equal(
        color_refine_smg(graph, max_iter=1), color_refine_smg(no_stereo, max_iter=1)
    )
    assert hash(graph.freeze()) != hash(mirror.freeze())


def test_allene_stereo_change():
    mol, center = _tagged_allene("FCCCC(CCCCl)=C=C(Br)I", 1)
    reaction = StereoCondensedReactionGraph(StereoMolGraph.from_rdmol(mol))
    stereo = reaction.get_atom_stereo(center)
    reaction.delete_atom_stereo(center)
    reaction.set_atom_stereo_change(formed=stereo)
    # Ring opening makes the combined colors unique before product parity appears.
    reaction.add_bond(1, 3, reaction=Change.BROKEN)
    assert hash(reaction.freeze()) != hash(reaction.enantiomer().freeze())
