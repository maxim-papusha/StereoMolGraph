import pytest

from stereomolgraph import Bond, CondensedReactionGraph, StereoCondensedReactionGraph
from stereomolgraph.experimental import crg_from_rsmiles, scrg_from_rsmiles
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import Tetrahedral


@pytest.mark.parametrize(
    "convert, graph_type",
    [
        (crg_from_rsmiles, CondensedReactionGraph),
        (scrg_from_rsmiles, StereoCondensedReactionGraph),
    ],
)
def test_mapped_hydrogen_transfer(convert, graph_type):
    graph = convert("[H:7][Cl:3].[Br-:9]>O>[Br:9][H:7].[Cl-:3]")

    assert type(graph) is graph_type
    assert set(graph.atoms) == {3, 7, 9}
    assert set(graph.get_broken_bonds()) == {Bond((7, 3))}
    assert set(graph.get_formed_bonds()) == {Bond((7, 9))}


def test_tetrahedral_inversion():
    graph = scrg_from_rsmiles(
        "[H:7][C@:1]([F:2])([Cl:3])[Br:4]>>[H:7][C@@:1]([F:2])([Cl:3])[Br:4]"
    )
    change = graph.get_atom_stereo_change(1)
    assert change[Change.BROKEN] == Tetrahedral((1, 7, 2, 3, 4), -1)
    assert change[Change.FORMED] == Tetrahedral((1, 7, 2, 3, 4), 1)


def test_unspecified_tetrahedral_stereo():
    side = "[H:7][C:1]([F:2])([Cl:3])[Br:4]"
    graph = scrg_from_rsmiles(f"{side}>>{side}")
    assert graph.atom_stereo[1].parity is None


def test_double_bond_isomerization():
    graph = scrg_from_rsmiles(
        r"[F:1]/[C:2]([H:5])=[C:3]([H:6])/[Cl:4]>>"
        r"[F:1]/[C:2]([H:5])=[C:3]([H:6])\[Cl:4]"
    )
    change = graph.get_bond_stereo_change((2, 3))
    assert change[Change.BROKEN] != change[Change.FORMED]


@pytest.mark.parametrize(
    "reaction, message",
    [
        (">>[Cl-:1]", "reactants and products"),
        ("[CH4:1]>>[CH4:1]", "Hydrogens"),
        ("[H][Cl:1]>>[H][Cl:1]", "non-zero"),
        ("[Cl:1].[Cl:1]>>[Cl:1]", "Duplicate"),
        ("[Cl-:1]>>[Cl-:2]", "must match"),
        ("[Cl-:1]>>[Br-:1]", "must match"),
    ],
)
def test_invalid_reaction(reaction, message):
    with pytest.raises(ValueError, match=message):
        crg_from_rsmiles(reaction)
