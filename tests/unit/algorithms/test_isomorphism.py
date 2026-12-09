import numpy as np
import pytest

from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms
from stereomolgraph.coords import Geometry
from stereomolgraph.graphs import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import Tetrahedral


class TestIsomorphismMG:
    _TestClass: type[MolGraph] = MolGraph

    @pytest.fixture
    def water_graph(self, water_geo):
        return self._TestClass.from_geometry(water_geo)

    @pytest.fixture
    def mol_graph(self):
        mol_graph = self._TestClass()
        mol_graph.add_atom(0, atom_type="C")
        mol_graph.add_atom(1, atom_type="H")
        mol_graph.add_atom(2, atom_type="O")
        mol_graph.add_bond(0, 1, bond_order=1)
        return mol_graph

    @pytest.fixture
    def enantiomer_graph1(self, enantiomer_geos):
        return self._TestClass.from_geometry(enantiomer_geos[0])

    @pytest.fixture
    def enantiomer_graph2(self, enantiomer_geos):
        return self._TestClass.from_geometry(enantiomer_geos[1])

    def test_get_isomorphic_mappings(self, water_graph, mol_graph):
        assert [] == [i for i in vf2pp_all_isomorphisms(mol_graph, water_graph)]

        assert all(
            mapping in ({0: 0, 1: 1, 2: 2}, {0: 0, 2: 1, 1: 2})
            for mapping in (i for i in vf2pp_all_isomorphisms(water_graph, water_graph))
        )

    def test_get_isomorphic_mappings_of_enantiomers(
        self, enantiomer_graph1, enantiomer_graph2
    ):
        assert 2 == len(
            list(vf2pp_all_isomorphisms(enantiomer_graph1, enantiomer_graph2))
        )

    def test_get_automorphic_mappings(self, water_graph):
        assert all(
            mapping in ({0: 0, 1: 1, 2: 2}, {0: 0, 2: 1, 1: 2})
            for mapping in (i for i in vf2pp_all_isomorphisms(water_graph, water_graph))
        )

    def test_accepts_array_atom_labels(self, water_graph):
        atom_labels = np.array([0, 1, 1], dtype=np.int64)

        assert {
            frozenset(mapping.items())
            for mapping in vf2pp_all_isomorphisms(
                water_graph,
                water_graph,
                atom_labels=(atom_labels, atom_labels),
            )
        } == {
            frozenset({0: 0, 1: 1, 2: 2}.items()),
            frozenset({0: 0, 1: 2, 2: 1}.items()),
        }


class TestIsomorphismCRG(TestIsomorphismMG):
    _TestClass: type[CondensedReactionGraph] = CondensedReactionGraph


class TestIsomorphismSMG(TestIsomorphismMG):
    _TestClass: type[StereoMolGraph] = StereoMolGraph

    @pytest.fixture
    def chiral_product_graph1(self, data_path):
        filepath = data_path / "disrot_reaction" / "(Z)-(4S)-3,4-Dichlor-2-pentene.xyz"
        chiral_product_geo1 = Geometry.from_xyz_file(filepath)

        return self._TestClass.from_geometry(chiral_product_geo1)

    @pytest.fixture
    def chiral_product_graph2(self, data_path):
        filepath = data_path / "conrot_reaction/(Z)-(4S)-3,4-Dichlor-2-pentene.xyz"
        chiral_product_geo2 = Geometry.from_xyz_file(filepath)
        return self._TestClass.from_geometry(chiral_product_geo2)

    def test_get_atom_stereo_isomorphic_mappings(self, chiral_product_graph1):
        isomorphic_graph = chiral_product_graph1.copy()
        isomorphic_graph.relabel_atoms({0: 1, 1: 0, 2: 2, 3: 3, 4: 4, 5: 5, 6: 6, 7: 7})
        m1 = {i: i for i in range(15)}
        m2 = {**m1, 11: 10, 12: 11, 10: 12}
        m3 = {**m1, 12: 10, 10: 11, 11: 12}
        m4 = {**m1, 7: 6, 8: 7, 6: 8}
        m5 = {**m1, 7: 6, 8: 7, 6: 8, 11: 10, 12: 11, 10: 12}
        m6 = {**m1, 7: 6, 8: 7, 6: 8, 12: 10, 10: 11, 11: 12}
        m7 = {**m1, 8: 6, 6: 7, 7: 8}
        m8 = {**m1, 8: 6, 6: 7, 7: 8, 11: 10, 12: 11, 10: 12}
        m9 = {**m1, 8: 6, 6: 7, 7: 8, 12: 10, 10: 11, 11: 12}
        assert {
            frozenset(mapping.items())
            for mapping in vf2pp_all_isomorphisms(
                chiral_product_graph1, isomorphic_graph, stereo=True
            )
        } == {
            frozenset(mapping.items())
            for mapping in (m1, m2, m3, m4, m5, m6, m7, m8, m9)
        }

    def test_get_isomorphic_mappings2(
        self, chiral_product_graph1, chiral_product_graph2
    ):
        assert chiral_product_graph1.is_isomorphic(chiral_product_graph2)
        assert chiral_product_graph1.is_isomorphic(chiral_product_graph2)
        gen_iso = vf2pp_all_isomorphisms(
            chiral_product_graph1,
            chiral_product_graph2,
            stereo=True,
        )
        assert len(list(gen_iso)) == 9


class TestIsomorphismSCRG(TestIsomorphismCRG, TestIsomorphismSMG):
    _TestClass: type[StereoCondensedReactionGraph] = StereoCondensedReactionGraph


def test_hydrogen_chloride_matches_its_copy():
    graph = StereoMolGraph()
    graph.add_atom(0, "H")
    graph.add_atom(1, "Cl")
    graph.add_bond(0, 1)

    assert graph == graph.copy()


@pytest.fixture
def formic_acid_reactions():
    """Andreas Copan's formic-acid dimer reproduction from issue #66."""

    def ts(formed):
        graph = StereoCondensedReactionGraph()
        for atom, symbol in enumerate("COOHHCOOHH"):
            graph.add_atom(atom, symbol)
        for bond in [
            (0, 1),
            (1, 3),
            (0, 4),
            (5, 6),
            (6, 8),
            (5, 9),
            (0, 2),
            (2, 5),
            (5, 7),
            (7, 0),
        ]:
            (graph.add_formed_bond if bond in formed else graph.add_bond)(*bond)
        graph.set_atom_stereo_change(formed=Tetrahedral((0, 1, 2, 4, 7), 1))
        graph.set_atom_stereo_change(formed=Tetrahedral((5, 6, 2, 9, 7), -1))
        return graph

    return ts([(0, 2), (5, 7)]), ts([(2, 5), (7, 0)])


def test_formic_acid_reaction_isomers(formic_acid_reactions):
    first, second = formic_acid_reactions

    assert first.reactant() == second.reactant()
    assert first.product() == second.product()
    assert first != second
    assert second != first
    assert not list(
        vf2pp_all_isomorphisms(first, second, stereo=True, stereo_change=True)
    )


@pytest.mark.parametrize("reaction_index", [0, 1])
def test_reaction_isomorphism_after_atom_relabeling(
    formic_acid_reactions, reaction_index
):
    reaction = formic_acid_reactions[reaction_index]
    other = formic_acid_reactions[1 - reaction_index]
    # Reverse the numerical order and use noncontiguous atom IDs.
    relabeling = {atom: 100 - 7 * atom for atom in reaction.atoms}
    relabeled = reaction.relabel_atoms(relabeling)

    assert reaction == relabeled
    assert relabeled == reaction
    assert other != relabeled
    mappings = list(
        vf2pp_all_isomorphisms(reaction, relabeled, stereo=True, stereo_change=True)
    )
    assert relabeling in mappings
    for mapping in mappings:
        for atom1, atom2 in reaction.bonds:
            assert reaction.get_bond_attribute(atom1, atom2, "reaction") == (
                relabeled.get_bond_attribute(mapping[atom1], mapping[atom2], "reaction")
            )


def test_reaction_isomer_deduplication(formic_acid_reactions):
    first, second = formic_acid_reactions
    relabeled = first.relabel_atoms({atom: 100 - 7 * atom for atom in first.atoms})
    first.freeze()
    second.freeze()
    relabeled.freeze()

    assert hash(first) == hash(relabeled)
    assert len({first, second, relabeled}) == 2
    lookup = {first: "first", second: "second", relabeled: "relabeled first"}
    assert len(lookup) == 2
    assert lookup[first] == "relabeled first"
    assert lookup[second] == "second"


@pytest.mark.parametrize("first_label", [None, *Change])
@pytest.mark.parametrize("second_label", [None, *Change])
@pytest.mark.parametrize("subgraph", [False, True])
@pytest.mark.parametrize("supplied_labels", [False, True])
def test_bond_reaction_labels(first_label, second_label, subgraph, supplied_labels):
    pattern = CondensedReactionGraph()
    pattern.add_atom(10, "C")
    pattern.add_atom(20, "O")
    pattern.add_bond(10, 20, **({"reaction": first_label} if first_label else {}))

    target = CondensedReactionGraph()
    # Different atom IDs, insertion order, and endpoint order must be harmless.
    if subgraph:
        target.add_atom(300, "H")
    target.add_atom(200, "O")
    target.add_atom(100, "C")
    target.add_bond(200, 100, **({"reaction": second_label} if second_label else {}))
    if subgraph:
        target.add_bond(200, 300)

    atom_labels = None
    if supplied_labels:
        # Equal labels on the compared bond cannot encode its reaction label.
        atom_labels = (
            np.zeros(len(pattern), dtype=np.int64),
            np.array([int(atom == 300) for atom in target.atoms], dtype=np.int64),
        )
    mappings = list(
        vf2pp_all_isomorphisms(
            pattern, target, atom_labels=atom_labels, subgraph=subgraph
        )
    )
    if first_label == second_label:
        assert {10: 100, 20: 200} in mappings
    else:
        assert mappings == []


@pytest.mark.parametrize(
    "graph_type",
    [MolGraph, StereoMolGraph, CondensedReactionGraph, StereoCondensedReactionGraph],
)
def test_bond_metadata_does_not_change_isomorphism(graph_type):
    first = graph_type()
    first.add_atom(0, "C")
    first.add_atom(1, "O")
    first.add_bond(0, 1, bond_order=1, annotation="first")
    second = first.copy()
    second.set_bond_attribute(0, 1, "bond_order", 2)
    second.set_bond_attribute(0, 1, "annotation", "second")

    assert first == second
    assert list(vf2pp_all_isomorphisms(first, second)) == [{0: 0, 1: 1}]
