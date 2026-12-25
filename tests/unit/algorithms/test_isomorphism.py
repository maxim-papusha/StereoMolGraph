import numpy as np
import pytest

from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms
from stereomolgraph.algorithms.symmetry import symmetry_number
from stereomolgraph.coords import Geometry
from stereomolgraph.graphs import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import (
    AtropBond,
    PlanarBond,
    SquarePlanar,
    Tetrahedral,
)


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
        assert not list(vf2pp_all_isomorphisms(loops, edge, bond_change=True))
        assert set(edge.bonds) == {frozenset((0, 1))}

    def test_reaction_is_a_bond_label(self):
        graph = self._TestClass()
        graph.add_atom(0, "C")
        graph.add_atom(1, "O")
        graph.add_formed_bond(0, 1)
        other = graph.copy()
        other.set_atom_attribute(0, "reaction", np.array([1, 2]))
        assert graph.is_isomorphic(other)
        assert hash(graph.freeze()) == hash(other.freeze())

        # The TS projection is a molecular graph, even if it retains metadata.
        ts = graph.ts()
        plain = ts.copy()
        plain.delete_bond_attribute(0, 1, "reaction")
        assert ts == plain
        assert not list(vf2pp_all_isomorphisms(ts, plain, bond_change=True))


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

    def test_symmetry_preserves_reaction_changes(self):
        graph = self._TestClass()
        graph.add_atom(0, "C")
        for i in range(1, 5):
            graph.add_atom(i, "H")
            graph.add_bond(0, i)
        graph.set_bond_attribute(0, 4, "reaction", Change.FORMED)
        assert symmetry_number(graph.ts()) == 24
        assert symmetry_number(graph) == 6
        graph.set_atom_stereo_change(formed=Tetrahedral((0, 1, 2, 3, 4), 1))
        assert symmetry_number(graph) == 3

    def test_bond_stereo_change_mapping(self):
        graph = self._TestClass()
        for i, symbol in enumerate(("F", "C", "C", "Cl")):
            graph.add_atom(i, symbol)
        for i in range(3):
            graph.add_bond(i, i + 1)
        graph.set_bond_stereo_change(formed=PlanarBond((0, None, 1, 2, 3, None), 0))
        other = graph.relabel_atoms({0: 0, 1: -1, 2: 2, 3: 3})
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
    relabeled = first.relabel_atoms({i: i + 10 for i in first.atoms}).freeze()
    assert first.reactant() == second.reactant()
    assert first.product() == second.product()
    assert first != second
    assert not list(
        vf2pp_all_isomorphisms(
            first, second, stereo=True, stereo_change=True, bond_change=True
        )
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
    assert list(vf2pp_all_isomorphisms(a, b)) == [{10: 10, 20: 20}]
    mappings = vf2pp_all_isomorphisms(
        a, b, atom_labels=(labels, labels), bond_change=True
    )
    assert list(mappings) == ([{10: 10, 20: 20}] if left == right else [])


def test_atom_labels_and_bond_changes_require_the_same_mapping():
    graph = CondensedReactionGraph()
    for i, symbol in enumerate("CCO"):
        graph.add_atom(i, symbol)
    graph.add_bond(0, 2)
    graph.add_formed_bond(1, 2)
    other = graph.copy()
    other.add_formed_bond(0, 2)
    other.add_bond(1, 2)
    labels = np.array([10, 11, 20], dtype=np.int64)
    assert list(vf2pp_all_isomorphisms(graph, other, atom_labels=(labels, labels))) == [
        {0: 0, 1: 1, 2: 2}
    ]
    assert list(vf2pp_all_isomorphisms(graph, other, bond_change=True)) == [
        {0: 1, 1: 0, 2: 2}
    ]
    assert not list(
        vf2pp_all_isomorphisms(
            graph, other, atom_labels=(labels, labels), bond_change=True
        )
    )


@pytest.fixture(
    params=[
        Tetrahedral((0, 1, 2, 3, 4), 1),
        Tetrahedral((0, 1, 2, 3, None), 1),
        PlanarBond((0, 4, 1, 2, 3, 5), 0),
        PlanarBond((0, None, 1, 2, 3, None), 0),
    ],
    ids=["atom", "atom-lone-pair", "bond", "bond-lone-pairs"],
)
def subgraph_stereo(request):
    return request.param


def _stereo_fragment(stereo, graph_type=StereoMolGraph):
    graph = graph_type()
    if isinstance(stereo, Tetrahedral):
        symbols = {
            0: "P" if None in stereo.atoms else "C",
            1: "C",
            2: "N",
            3: "O",
            4: "F",
        }
        bonds = [(0, atom) for atom in stereo.atoms[1:] if atom is not None]
    else:
        center = "N" if None in stereo.atoms else "C"
        symbols = {0: "C", 1: center, 2: center, 3: "O", 4: "H", 5: "F"}
        bonds = [(1, 2)] + [
            (center, atom)
            for center, ligands in ((1, stereo.atoms[:2]), (2, stereo.atoms[4:]))
            for atom in ligands
            if atom is not None
        ]
    for atom in sorted(a for a in stereo.atoms if a is not None):
        graph.add_atom(atom, symbols[atom])
    for bond in bonds:
        graph.add_bond(*bond)
    return graph


def _set_stereo_constraint(graph, stereo, change=None):
    kind = "atom" if isinstance(stereo, Tetrahedral) else "bond"
    if change is None:
        getattr(graph, f"set_{kind}_stereo")(stereo)
    else:
        getattr(graph, f"set_{kind}_stereo_change")(**{change.value: stereo})


def _alternative_stereo(stereo):
    if isinstance(stereo, Tetrahedral):
        return stereo.invert()
    atoms = (*stereo.atoms[:4], stereo.atoms[5], stereo.atoms[4])
    return type(stereo)(atoms, stereo.parity)


def _larger_stereo_target(graph, stereo):
    target = graph.copy()
    target.add_atom(20, "C")
    target.add_bond(1 if isinstance(stereo, Tetrahedral) else 0, 20)
    relabeling = {atom: 100 - 7 * atom for atom in target.atoms}
    return target.relabel_atoms(relabeling), {
        atom: relabeling[atom] for atom in graph.atoms
    }


@pytest.mark.parametrize("change", [None, Change.FORMED])
@pytest.mark.parametrize(
    "required,candidate,matches",
    [
        ("defined", "equivalent", True),
        ("defined", "opposite", False),
        ("defined", "absent", False),
        ("defined", "undefined", False),
        ("undefined", "defined", True),
        ("undefined", "opposite", True),
        ("absent", "defined", True),
    ],
)
def test_subgraph_stereo_constraints(
    subgraph_stereo, change, required, candidate, matches
):
    stereo = subgraph_stereo
    graph_type = StereoCondensedReactionGraph if change else StereoMolGraph
    pattern = _stereo_fragment(stereo, graph_type)
    target = _stereo_fragment(stereo, graph_type)
    permutation = tuple(stereo.PERMUTATION_GROUP)[1]
    configurations = {
        "defined": stereo,
        "equivalent": type(stereo)(
            tuple(stereo.atoms[i] for i in permutation), stereo.parity
        ),
        "opposite": _alternative_stereo(stereo),
        "undefined": type(stereo)(stereo.atoms, None),
    }
    if required != "absent":
        _set_stereo_constraint(pattern, configurations[required], change)
    if candidate != "absent":
        _set_stereo_constraint(target, configurations[candidate], change)
    target, mapping = _larger_stereo_target(target, stereo)

    assert list(vf2pp_all_isomorphisms(pattern, target, subgraph=True)) == [mapping]
    assert list(
        vf2pp_all_isomorphisms(
            pattern,
            target,
            subgraph=True,
            stereo=True,
            stereo_change=change is not None,
        )
    ) == ([mapping] if matches else [])


def test_subgraph_undefined_stereo_preserves_descriptor_type(subgraph_stereo):
    stereo = subgraph_stereo
    pattern = _stereo_fragment(stereo)
    _set_stereo_constraint(pattern, type(stereo)(stereo.atoms, None))
    target = _stereo_fragment(stereo)
    if isinstance(stereo, Tetrahedral):
        target.set_atom_stereo(SquarePlanar(stereo.atoms, 0))
    else:
        target.set_bond_stereo(AtropBond(stereo.atoms, 1))
    target, _ = _larger_stereo_target(target, stereo)

    assert not list(vf2pp_all_isomorphisms(pattern, target, subgraph=True, stereo=True))


@pytest.mark.parametrize(
    "stereo",
    [
        Tetrahedral((0, 1, 2, 3, None), 1),
        PlanarBond((0, None, 1, 2, 3, None), 0),
    ],
)
def test_subgraph_none_ligand_slots_are_not_wildcards(stereo):
    pattern = _stereo_fragment(stereo)
    _set_stereo_constraint(pattern, type(stereo)(stereo.atoms, None))
    target = pattern.copy()
    atoms = list(stereo.atoms)
    for index, atom in enumerate(atoms):
        if atom is None:
            ligand = 20 + index
            center = 0 if isinstance(stereo, Tetrahedral) else (1 if index < 2 else 2)
            target.add_atom(ligand, "H")
            target.add_bond(center, ligand)
            atoms[index] = ligand
    _set_stereo_constraint(target, type(stereo)(tuple(atoms), stereo.parity))

    assert list(vf2pp_all_isomorphisms(pattern, target, subgraph=True))
    assert not list(vf2pp_all_isomorphisms(pattern, target, subgraph=True, stereo=True))


@pytest.mark.parametrize("pattern_change", list(Change))
@pytest.mark.parametrize("target_change", [None, *Change])
def test_subgraph_stereo_change_stages(subgraph_stereo, pattern_change, target_change):
    stereo = subgraph_stereo
    pattern = _stereo_fragment(stereo, StereoCondensedReactionGraph)
    target = _stereo_fragment(stereo, StereoCondensedReactionGraph)
    _set_stereo_constraint(pattern, stereo, pattern_change)
    _set_stereo_constraint(target, stereo, target_change)
    target, mapping = _larger_stereo_target(target, stereo)

    assert list(
        vf2pp_all_isomorphisms(pattern, target, subgraph=True, stereo=True)
    ) == [mapping]
    assert list(
        vf2pp_all_isomorphisms(
            pattern, target, subgraph=True, stereo=True, stereo_change=True
        )
    ) == ([mapping] if pattern_change == target_change else [])


def test_subgraph_ignores_target_stereo_extending_outside_pattern():
    pattern = StereoMolGraph()
    pattern.add_atom(0, "C")
    pattern.add_atom(3, "O")
    pattern.add_bond(0, 3)
    stereo = Tetrahedral((0, 1, 2, 3, 4), 1)
    target = _stereo_fragment(stereo)
    target.set_atom_stereo(stereo)

    assert list(
        vf2pp_all_isomorphisms(pattern, target, subgraph=True, stereo=True)
    ) == [{0: 0, 3: 3}]


@pytest.mark.parametrize(
    "pattern_symbols,target_symbols,expected",
    [
        ("", "", [{}]),
        ("", "C", [{}]),
        ("CO", "C", []),
        ("CO", "CO", []),
        ("CO", "CCO", [{0: 0, 1: 2}]),
        ("CN", "COO", []),
        ("CC", "COO", []),
    ],
    ids=[
        "both-empty",
        "empty-pattern",
        "oversized",
        "disconnected-nonmatch",
        "disconnected-match",
        "missing-label",
        "label-count",
    ],
)
def test_subgraph_initial_checks(pattern_symbols, target_symbols, expected):
    pattern, target = MolGraph(), MolGraph()
    for graph, symbols in ((pattern, pattern_symbols), (target, target_symbols)):
        for atom, symbol in enumerate(symbols):
            graph.add_atom(atom, symbol)
    # The disconnected C/O pattern must not match two bonded target atoms.
    for atom in range(len(target_symbols) - 1):
        target.add_bond(atom, atom + 1)

    assert list(vf2pp_all_isomorphisms(pattern, target, subgraph=True)) == expected


@pytest.mark.parametrize("extra_edge", [False, True])
def test_subgraph_preserves_non_edges(extra_edge):
    pattern = MolGraph()
    for atom, symbol in enumerate("CNO"):
        pattern.add_atom(atom, symbol)
    pattern.add_bond(0, 1)
    pattern.add_bond(1, 2)
    target = pattern.copy()
    if extra_edge:
        target.add_bond(0, 2)
    target.add_atom(3, "H")
    target.add_bond(2, 3)

    assert list(vf2pp_all_isomorphisms(pattern, target, subgraph=True)) == (
        [] if extra_edge else [{0: 0, 1: 1, 2: 2}]
    )


def test_subgraph_accepts_equal_size_with_additional_target_stereo():
    stereo = Tetrahedral((0, 1, 2, 3, 4), 1)
    pattern = _stereo_fragment(stereo)
    target = pattern.copy()
    target.set_atom_stereo(stereo)

    assert list(
        vf2pp_all_isomorphisms(pattern, target, subgraph=True, stereo=True)
    ) == [{atom: atom for atom in pattern.atoms}]


def test_subgraph_bond_changes_and_atom_labels():
    pattern = CondensedReactionGraph()
    pattern.add_atom(0, "C")
    pattern.add_atom(1, "O")
    pattern.add_formed_bond(0, 1)
    target = pattern.copy()
    target.add_atom(2, "C")
    target.add_formed_bond(1, 2)
    target.add_atom(3, "C")
    target.add_broken_bond(1, 3)

    labels = (np.array([6, 8]), np.array([6, 8, 7, 6]))
    assert list(
        vf2pp_all_isomorphisms(
            pattern, target, atom_labels=labels, subgraph=True, bond_change=True
        )
    ) == [{0: 0, 1: 1}]
