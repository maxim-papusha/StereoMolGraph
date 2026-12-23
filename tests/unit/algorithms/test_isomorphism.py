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
from stereomolgraph.stereodescriptors import PlanarBond, Tetrahedral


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

    def test_empty_graph(self):
        graph = self._TestClass()
        assert list(vf2pp_all_isomorphisms(graph, graph)) == [{}]
        assert graph == self._TestClass()

    def test_relabel_isolated_atom(self):
        graph = self._TestClass()
        graph.add_atom(0, "C", tag=np.array([1, 2]))
        other = graph.relabel_atoms({0: 1})
        assert list(vf2pp_all_isomorphisms(graph, other, atom_attribute="tag")) == [
            {0: 1}
        ]
        other.get_atom_attribute(1, "tag")[0] = 3
        assert not list(vf2pp_all_isomorphisms(graph, other, atom_attribute="tag"))
        graph.set_atom_attribute(0, "tag", None)
        other.delete_atom_attribute(1, "tag")
        assert not list(vf2pp_all_isomorphisms(graph, other, atom_attribute="tag"))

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

    def test_missing_target_bond_does_not_mutate_graph(self):
        loops = self._TestClass()
        for i in (0, 1):
            loops.add_atom(i, "C")
        edge = loops.copy()
        edge.add_bond(0, 1)
        loops.add_bond(0, 0)
        loops.add_bond(1, 1)
        for target in (edge, edge.relabel_atoms({})):
            assert not list(vf2pp_all_isomorphisms(loops, target))
            assert set(target.bonds) == {frozenset((0, 1))}

    def test_reaction_is_a_bond_label(self):
        graph = self._TestClass()
        graph.add_atom(0, "C")
        graph.add_atom(1, "O")
        graph.add_formed_bond(0, 1)
        other = graph.copy()
        other.set_atom_attribute(0, "reaction", np.array([1, 2]))
        assert graph.is_isomorphic(other)
        assert hash(graph.freeze()) == hash(other.freeze())
        assert not list(vf2pp_all_isomorphisms(graph, other, atom_attribute="reaction"))

        # The TS projection is a molecular graph, even if it retains metadata.
        ts = graph.ts()
        plain = ts.copy()
        plain.delete_bond_attribute(0, 1, "reaction")
        assert ts == plain
        assert not list(vf2pp_all_isomorphisms(ts, plain, bond_attribute="reaction"))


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

    def test_bond_stereo_change_mapping(self):
        graph = self._TestClass()
        for i, symbol in enumerate(("F", "C", "C", "Cl")):
            graph.add_atom(i, symbol)
        for i in range(3):
            graph.add_bond(i, i + 1)
        graph.set_bond_stereo_change(formed=PlanarBond((0, None, 1, 2, 3, None), 0))
        other = graph.copy()
        with pytest.raises(ValueError, match="merge atoms"):
            other.relabel_atoms({1: 2}, copy=False)
        assert other == graph
        assert other.relabel_atoms({1: -1}, copy=False) is other
        assert graph == other
        assert list(
            vf2pp_all_isomorphisms(graph, other, stereo=True, stereo_change=True)
        ) == [{0: 0, 1: -1, 2: 2, 3: 3}]
        other.set_bond_stereo_change(fleeting=PlanarBond((0, None, -1, 2, 3, None), 0))
        assert graph != other
        assert not list(
            vf2pp_all_isomorphisms(graph, other, stereo=True, stereo_change=True)
        )


def test_hydrogen_chloride_matches_its_copy():
    graph = StereoMolGraph()
    graph.add_atom(0, "H")
    graph.add_atom(1, "Cl")
    graph.add_bond(0, 1)

    assert graph == graph.copy()


def test_reaction_graph_equality_requires_same_type():
    crg = CondensedReactionGraph()
    crg.add_atom(0, "C")
    scrg = StereoCondensedReactionGraph(crg)
    assert crg != scrg
    assert crg != MolGraph(crg)
    assert scrg != StereoMolGraph(scrg)


def test_formic_acid_dimerization():
    """Different pairs of forming C–O bonds give distinct reactions (#66)."""

    def reaction(formed):
        graph = StereoCondensedReactionGraph()
        for atom, symbol in enumerate("COOHHCOOHH"):
            graph.add_atom(atom, symbol)
        for carbon in (0, 5):
            graph.add_bond(carbon, carbon + 1)
            graph.add_bond(carbon + 1, carbon + 3)
            graph.add_bond(carbon, carbon + 4)
            for ligand in (2, 7):
                if (carbon, ligand) in formed:
                    graph.add_formed_bond(carbon, ligand)
                else:
                    graph.add_bond(carbon, ligand)
        graph.set_atom_stereo_change(formed=Tetrahedral((0, 1, 2, 4, 7), 1))
        graph.set_atom_stereo_change(formed=Tetrahedral((5, 6, 2, 9, 7), -1))
        return graph.freeze()

    first = reaction({(0, 2), (5, 7)})
    second = reaction({(0, 7), (5, 2)})
    relabeled = first.relabel_atoms({2: 100, 5: -7}).freeze()
    assert first.reactant() == second.reactant()
    assert first.product() == second.product()
    assert first != second
    assert not list(
        vf2pp_all_isomorphisms(first, second, stereo=True, stereo_change=True)
    )
    assert first == relabeled
    assert len({first, second, relabeled}) == 2


@pytest.mark.parametrize(
    "graph_type", [CondensedReactionGraph, StereoCondensedReactionGraph]
)
@pytest.mark.parametrize("left", [None, *Change])
@pytest.mark.parametrize("right", [None, *Change])
def test_bond_reaction_labels(graph_type, left, right):
    def graph(change):
        g = graph_type()
        g.add_atom(10, "C")
        g.add_atom(20, "O")
        g.add_bond(10, 20, **({"reaction": change} if change else {}))
        return g

    a, b = graph(left), graph(right)
    assert a.is_isomorphic(b) == (left == right)
    labels = np.array([0, 1], dtype=np.int64)
    mappings = vf2pp_all_isomorphisms(
        a, b, atom_labels=(labels, labels), bond_attribute="order"
    )
    assert list(mappings) == ([{10: 10, 20: 20}] if left == right else [])


@pytest.mark.parametrize("option", ["atom_attribute", "bond_attribute"])
def test_attribute_requires_one_name_and_full_graphs(option):
    a = MolGraph()
    a.add_atom(0, "C")
    with pytest.raises(TypeError, match="single attribute name"):
        list(vf2pp_all_isomorphisms(a, a, **{option: ("charge", "tag")}))
    b = a.copy()
    b.add_atom(1, "O")
    with pytest.raises(ValueError, match="full graphs"):
        list(vf2pp_all_isomorphisms(a, b, subgraph=True, **{option: "tag"}))


def test_single_attribute():
    graph = MolGraph()
    graph.add_atom(0, "C", charge=-1)
    graph.add_atom(1, "C", charge=-2)
    graph.add_atom(2, "O")
    graph.add_bond(0, 2, order=1)
    graph.add_bond(1, 2, order=2)
    other = graph.relabel_atoms({2: 3})
    other.set_bond_attribute(0, 3, "order", 2)
    other.set_bond_attribute(1, 3, "order", 1)

    assert graph == other
    assert len(list(vf2pp_all_isomorphisms(graph, other))) == 2
    assert list(vf2pp_all_isomorphisms(graph, other, atom_attribute="charge")) == [
        {0: 0, 1: 1, 2: 3}
    ]
    assert list(vf2pp_all_isomorphisms(graph, other, bond_attribute="order")) == [
        {0: 1, 1: 0, 2: 3}
    ]
    with pytest.raises(ValueError, match="either"):
        list(
            vf2pp_all_isomorphisms(
                graph, other, atom_attribute="charge", bond_attribute="order"
            )
        )
