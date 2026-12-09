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


@pytest.mark.parametrize(
    "configuration", ["equivalent", "opposite", "missing", "undefined"]
)
def test_subgraph_stereo_requirements(subgraph_stereo, configuration):
    stereo = subgraph_stereo
    pattern = _stereo_fragment(stereo)
    _set_stereo_constraint(pattern, stereo)
    target = _stereo_fragment(stereo)
    if configuration == "equivalent":
        permutation = tuple(stereo.PERMUTATION_GROUP)[1]
        candidate = type(stereo)(
            tuple(stereo.atoms[i] for i in permutation), stereo.parity
        )
    elif configuration == "opposite":
        candidate = _alternative_stereo(stereo)
    else:
        candidate = type(stereo)(stereo.atoms, None)
    if configuration != "missing":
        _set_stereo_constraint(target, candidate)
    target, mapping = _larger_stereo_target(target, stereo)

    assert list(vf2pp_all_isomorphisms(pattern, target, subgraph=True)) == [mapping]
    assert list(
        vf2pp_all_isomorphisms(pattern, target, subgraph=True, stereo=True)
    ) == ([mapping] if configuration == "equivalent" else [])


@pytest.mark.parametrize("constraint", ["undefined", "undefined-opposite", "absent"])
def test_subgraph_stereo_constraints_are_directional(subgraph_stereo, constraint):
    stereo = subgraph_stereo
    pattern = _stereo_fragment(stereo)
    if constraint != "absent":
        _set_stereo_constraint(pattern, type(stereo)(stereo.atoms, None))
    target = _stereo_fragment(stereo)
    candidate = (
        _alternative_stereo(stereo) if constraint == "undefined-opposite" else stereo
    )
    _set_stereo_constraint(target, candidate)
    target, mapping = _larger_stereo_target(target, stereo)

    assert list(
        vf2pp_all_isomorphisms(pattern, target, subgraph=True, stereo=True)
    ) == [mapping]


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


@pytest.mark.parametrize(
    "configuration",
    ["opposite", "missing", "undefined", "undefined-pattern", "absent-pattern"],
)
def test_subgraph_stereo_change_configurations(subgraph_stereo, configuration):
    stereo = subgraph_stereo
    pattern = _stereo_fragment(stereo, StereoCondensedReactionGraph)
    target = _stereo_fragment(stereo, StereoCondensedReactionGraph)
    if configuration != "absent-pattern":
        required = (
            type(stereo)(stereo.atoms, None)
            if configuration == "undefined-pattern"
            else stereo
        )
        _set_stereo_constraint(pattern, required, Change.FORMED)
    if configuration != "missing":
        candidate = (
            _alternative_stereo(stereo) if configuration == "opposite" else stereo
        )
        if configuration == "undefined":
            candidate = type(stereo)(stereo.atoms, None)
        _set_stereo_constraint(target, candidate, Change.FORMED)
    target, mapping = _larger_stereo_target(target, stereo)

    assert list(
        vf2pp_all_isomorphisms(
            pattern, target, subgraph=True, stereo=True, stereo_change=True
        )
    ) == ([mapping] if configuration in ("undefined-pattern", "absent-pattern") else [])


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
