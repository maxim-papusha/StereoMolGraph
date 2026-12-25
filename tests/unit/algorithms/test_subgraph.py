import numpy as np
import pytest

from stereomolgraph.algorithms.isomorphism import (
    vf2pp_all_isomorphisms,
    vf2pp_all_subgraph_matches,
)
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


@pytest.mark.parametrize("induced", [True, False])
@pytest.mark.parametrize("change", [None, Change.FORMED])
@pytest.mark.parametrize(
    "required,candidate,matches",
    [
        ("defined", "equivalent", True),
        ("defined", "opposite", False),
        ("defined", "absent", False),
        ("defined", "undefined", False),
        ("undefined", "defined", True),
        ("undefined", "undefined", True),
        ("undefined", "absent", False),
        ("undefined", "opposite", True),
        ("absent", "defined", True),
    ],
)
def test_subgraph_stereo_constraints(
    induced, subgraph_stereo, change, required, candidate, matches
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

    assert list(vf2pp_all_subgraph_matches(pattern, target, induced=induced)) == [
        mapping
    ]
    assert list(
        vf2pp_all_subgraph_matches(
            pattern,
            target,
            induced=induced,
            stereo="includes",
            stereo_change=change is not None,
        )
    ) == ([mapping] if matches else [])
    exact = candidate == "equivalent" or required == candidate
    assert list(
        vf2pp_all_subgraph_matches(
            pattern,
            target,
            induced=induced,
            stereo="exact",
            stereo_change=change is not None,
        )
    ) == ([mapping] if exact else [])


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

    assert not list(vf2pp_all_subgraph_matches(pattern, target, stereo="includes"))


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

    assert list(vf2pp_all_subgraph_matches(pattern, target))
    assert not list(vf2pp_all_subgraph_matches(pattern, target, stereo="includes"))


@pytest.mark.parametrize("pattern_change", list(Change))
@pytest.mark.parametrize("target_change", [None, *Change])
def test_subgraph_stereo_change_stages(subgraph_stereo, pattern_change, target_change):
    stereo = subgraph_stereo
    pattern = _stereo_fragment(stereo, StereoCondensedReactionGraph)
    target = _stereo_fragment(stereo, StereoCondensedReactionGraph)
    _set_stereo_constraint(pattern, stereo, pattern_change)
    _set_stereo_constraint(target, stereo, target_change)
    target, mapping = _larger_stereo_target(target, stereo)

    assert list(vf2pp_all_subgraph_matches(pattern, target, stereo="includes")) == [
        mapping
    ]
    assert list(
        vf2pp_all_subgraph_matches(
            pattern, target, stereo="includes", stereo_change=True
        )
    ) == ([mapping] if pattern_change == target_change else [])


@pytest.mark.parametrize("mode", ["exact", "includes"])
def test_subgraph_ignores_target_stereo_extending_outside_pattern(mode):
    pattern = StereoMolGraph()
    pattern.add_atom(0, "C")
    pattern.add_atom(3, "O")
    pattern.add_bond(0, 3)
    stereo = Tetrahedral((0, 1, 2, 3, 4), 1)
    target = _stereo_fragment(stereo)
    target.set_atom_stereo(stereo)

    assert list(vf2pp_all_subgraph_matches(pattern, target, stereo=mode)) == [
        {0: 0, 3: 3}
    ]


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

    assert list(vf2pp_all_subgraph_matches(pattern, target)) == expected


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

    assert list(vf2pp_all_subgraph_matches(pattern, target)) == (
        [] if extra_edge else [{0: 0, 1: 1, 2: 2}]
    )


def test_path_in_triangle():
    pattern = MolGraph()
    for atom, symbol in enumerate("OCC"):
        pattern.add_atom(atom, symbol)
    pattern.add_bond(0, 1)
    pattern.add_bond(1, 2)
    target = pattern.copy()
    target.add_bond(0, 2)

    # After O maps, both target carbons are on the frontier. The last pattern
    # carbon can still map to either of them in a monomorphism.
    assert not list(vf2pp_all_isomorphisms(pattern, target))
    assert not list(vf2pp_all_subgraph_matches(pattern, target, induced=True))
    assert not list(vf2pp_all_subgraph_matches(pattern, target))
    expected = {(0, 1, 2), (0, 2, 1)}
    mappings = vf2pp_all_subgraph_matches(pattern, target, induced=False)
    assert {tuple(m[a] for a in pattern.atoms) for m in mappings} == expected
    assert not list(vf2pp_all_subgraph_matches(target, pattern, induced=False))


def test_monomorphism_allows_edges_between_components():
    pattern = MolGraph()
    pattern.add_atom(0, "C")
    pattern.add_atom(1, "C")
    target = pattern.copy()
    target.add_bond(0, 1)

    assert not list(vf2pp_all_subgraph_matches(pattern, target, induced=True))
    assert sorted(
        m[0] for m in vf2pp_all_subgraph_matches(pattern, target, induced=False)
    ) == [0, 1]


def test_subgraph_accepts_equal_size_with_additional_target_stereo():
    stereo = Tetrahedral((0, 1, 2, 3, 4), 1)
    pattern = _stereo_fragment(stereo)
    target = pattern.copy()
    target.set_atom_stereo(stereo)

    assert list(vf2pp_all_subgraph_matches(pattern, target, stereo="includes")) == [
        {atom: atom for atom in pattern.atoms}
    ]
    assert not list(vf2pp_all_subgraph_matches(pattern, target, stereo="exact"))
    assert not list(vf2pp_all_isomorphisms(pattern, target, stereo=True))
    with pytest.warns(DeprecationWarning, match="vf2pp_all_subgraph_matches"):
        assert list(
            vf2pp_all_isomorphisms(pattern, target, stereo=True, subgraph=True)
        ) == [{atom: atom for atom in pattern.atoms}]


@pytest.mark.parametrize("induced", [True, False])
def test_subgraph_bond_changes_and_atom_labels(induced):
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
        vf2pp_all_subgraph_matches(
            pattern, target, induced=induced, atom_labels=labels, bond_change=True
        )
    ) == [{0: 0, 1: 1}]

    mappings = vf2pp_all_subgraph_matches(
        pattern, target, induced=induced, atom_labels=labels
    )
    assert sorted(m[0] for m in mappings) == [0, 3]


def test_extra_target_stereo_change():
    stereo = Tetrahedral((0, 1, 2, 3, 4), 1)
    pattern = _stereo_fragment(stereo, StereoCondensedReactionGraph)
    pattern.set_atom_stereo_change(formed=stereo)
    target = pattern.copy()
    target.set_atom_stereo_change(broken=stereo.invert(), formed=stereo)
    assert list(
        vf2pp_all_subgraph_matches(
            pattern, target, stereo="includes", stereo_change=True
        )
    )
    assert not list(
        vf2pp_all_subgraph_matches(pattern, target, stereo="exact", stereo_change=True)
    )


def test_invalid_stereo_options():
    graph = StereoMolGraph()
    with pytest.raises(ValueError, match="stereo must"):
        list(vf2pp_all_subgraph_matches(graph, graph, stereo="unknown"))
    with pytest.raises(ValueError, match="Stereo changes"):
        list(vf2pp_all_subgraph_matches(graph, graph, stereo_change=True))


@pytest.mark.parametrize("change", [None, Change.FORMED])
def test_missing_ligand_is_not_an_unconstrained_query(change):
    pattern = StereoCondensedReactionGraph()
    pattern.add_atom(0, "C")
    target = pattern.copy()
    _set_stereo_constraint(pattern, Tetrahedral((0, 1, 2, 3, 4), 1), change)
    with pytest.raises(ValueError, match="missing atom 1"):
        list(
            vf2pp_all_subgraph_matches(
                pattern, target, stereo="includes", stereo_change=True
            )
        )


def test_extracted_reaction_pattern_rejects_reverse(subgraph_stereo):
    reactant = _stereo_fragment(subgraph_stereo)
    product = reactant.copy()
    _set_stereo_constraint(reactant, subgraph_stereo)
    _set_stereo_constraint(product, _alternative_stereo(subgraph_stereo))
    reaction = StereoCondensedReactionGraph.from_graphs(reactant, product)
    pattern = reaction.subgraph(iter(reaction.active_atoms(stereo=True)))

    def matches(target):
        return list(
            vf2pp_all_subgraph_matches(
                pattern, target, stereo="includes", stereo_change=True
            )
        )

    assert matches(reaction) == [{atom: atom for atom in reaction.atoms}]
    assert not matches(reaction.reverse_reaction())


def test_extraction_retains_each_complete_stage_independently():
    broken = Tetrahedral((0, 1, 2, 3, 4), 1)
    formed = Tetrahedral((0, 1, 2, 3, 5), -1)
    fleeting = Tetrahedral((0, 1, 2, 3, None), 1)
    reaction = _stereo_fragment(broken, StereoCondensedReactionGraph)
    reaction.add_atom(5, "Cl")
    reaction.add_formed_bond(0, 5)
    reaction.set_atom_stereo_change(broken=broken, formed=formed, fleeting=fleeting)

    pattern = reaction.subgraph(range(5))
    assert pattern.get_atom_stereo_change(0) == {
        Change.BROKEN: broken,
        Change.FLEETING: fleeting,
    }
    assert not reaction.subgraph(range(3)).atom_stereo_changes


def test_extra_bond_does_not_relax_reaction_stereo():
    stereo = Tetrahedral((0, 1, 2, 3, 4), 1)
    pattern = _stereo_fragment(stereo, StereoCondensedReactionGraph)
    pattern.set_atom_stereo_change(formed=stereo)
    target = pattern.copy()
    target.add_broken_bond(1, 2)
    options = dict(stereo="includes", stereo_change=True, bond_change=True)

    assert not list(
        vf2pp_all_subgraph_matches(pattern, target, induced=True, **options)
    )
    assert list(
        vf2pp_all_subgraph_matches(pattern, target, induced=False, **options)
    ) == [{atom: atom for atom in pattern.atoms}]
    target.set_atom_stereo_change(formed=stereo.invert())
    assert not list(
        vf2pp_all_subgraph_matches(pattern, target, induced=False, **options)
    )
    target.set_atom_stereo_change(broken=stereo)
    assert not list(
        vf2pp_all_subgraph_matches(pattern, target, induced=False, **options)
    )
