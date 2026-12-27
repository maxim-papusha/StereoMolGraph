from copy import deepcopy
from itertools import permutations

import numpy as np
import pytest

from stereomolgraph.coords import Geometry, are_planar
from stereomolgraph.stereodescriptors import (
    AtropBond,
    Octahedral,
    PlanarBond,
    RigidBond12,
    RigidBond13,
    RigidBond23,
    RigidBond33,
    SquarePlanar,
    Tetrahedral,
    TrigonalBipyramidal,
)
from stereomolgraph.xyz2graph import atom_stereo_from_coords


class TestPlanar:
    def test_are_planar_true(self):
        coords = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 0.1],
            ],
            dtype=np.float64,
        )
        assert are_planar(coords, threshold=0.5)

    def test_are_planar_false(self):
        coords = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 1.0],
            ],
            dtype=np.float64,
        )
        assert not are_planar(coords, threshold=0.1)


class TestTetrahedral:
    def test_constructor_normalizes_iterables(self):
        atoms = [0, 1, 2, 3, None]
        stereo = Tetrahedral(iter(atoms), 1)
        assert stereo.atoms == tuple(atoms)
        with pytest.raises(AssertionError):
            Tetrahedral((0, 1, 2, 3), 1)

    def test_from_coords(self, enantiomer_geos):
        coords1 = enantiomer_geos[0].coords
        coords2 = enantiomer_geos[1].coords
        atoms = (3, 0, 1, 2, 4)

        stereo1 = atom_stereo_from_coords(atoms, coords1.take(atoms, axis=0))
        stereo2 = atom_stereo_from_coords(atoms, coords2.take(atoms, axis=0))
        assert stereo1 is not None and stereo2 is not None
        assert stereo1.parity == -1
        assert stereo2.parity == 1

    def test_from_permuted_coords(self, enantiomer_geos):
        coords = enantiomer_geos[0].coords
        different_perms = {
            atom_stereo_from_coords(atoms := (3, *perm), coords.take(atoms, axis=0))
            for perm in permutations((0, 1, 2, 4))
        }
        assert len(different_perms) == 1

    def test_equality(self):
        stereo1 = Tetrahedral((6, 0, 1, 2, 3), 1)
        stereo2 = Tetrahedral((6, 1, 2, 0, 3), 1)
        stereo3 = Tetrahedral((6, 0, 2, 1, 3), -1)
        stereo4 = Tetrahedral((6, 0, 2, 1, 3), 1)
        assert stereo1 == stereo2 == stereo3 != stereo4
        assert hash(stereo1) == hash(stereo2) == hash(stereo3) != hash(stereo4)

    def test_equality_with_none(self):
        stereo1 = Tetrahedral((6, 0, 1, 2, 3), None)
        stereo2 = Tetrahedral((6, 1, 2, 3, 0), None)
        assert stereo1 == stereo2

    def test_permutations(self):
        stereo1 = Tetrahedral((6, 0, 1, 2, 3), 1)
        stereo2 = Tetrahedral((6, 1, 2, 0, 3), 1)
        assert set(stereo1._perm_atoms()) == set(stereo2._perm_atoms())


class TestTrigonalBipyramidal:
    def test_from_coords(self, data_path):
        pcl5 = Geometry.from_xyz_file(data_path / "PCl5.xyz")
        result = atom_stereo_from_coords(
            (0, 1, 2, 3, 4, 5), pcl5.coords.take((0, 1, 2, 3, 4, 5), axis=0)
        )
        assert result is not None
        assert result.parity == 1
        assert set(result.atoms) == {3, 4, 0, 1, 2, 5}

    def test_equality(self):
        stereo1 = TrigonalBipyramidal((6, 0, 1, 2, 3, 4), 1)
        stereo2 = TrigonalBipyramidal((6, 1, 0, 2, 3, 4), -1)
        stereo3 = TrigonalBipyramidal((6, 1, 0, 3, 4, 2), -1)
        stereo4 = TrigonalBipyramidal((6, 1, 0, 3, 4, 2), 1)
        stereo5 = deepcopy(stereo4)
        assert stereo1 == stereo2 == stereo3 != stereo4
        assert (
            hash(stereo1)
            == hash(stereo2)
            == hash(stereo3)
            != hash(stereo4)
            == hash(stereo5)
        )

    def test_equality_with_none(self):
        stereo1 = TrigonalBipyramidal((0, 1, 2, 3, 4, 5), None)
        stereo2 = TrigonalBipyramidal((0, 2, 1, 3, 4, 5), None)
        different_center = TrigonalBipyramidal((1, 0, 2, 3, 4, 5), None)
        assert stereo1 == stereo2 != different_center


class TestPlanarBond:
    def test_equality(self):
        stereo1 = PlanarBond((5, 4, 3, 2, 1, 0), 0)
        stereo2 = PlanarBond((4, 5, 3, 2, 0, 1), 0)
        stereo3 = PlanarBond((1, 0, 2, 3, 5, 4), 0)
        stereo4 = PlanarBond((4, 5, 3, 2, 1, 0), 0)
        stereo5 = deepcopy(stereo4)
        assert stereo1 == stereo2 == stereo3 != stereo4 == stereo5
        assert (
            hash(stereo1)
            == hash(stereo2)
            == hash(stereo3)
            != hash(stereo4)
            == hash(stereo5)
        )

    def test_equality_with_none(self):
        stereo3 = PlanarBond((1, 0, 2, 3, 5, 4), None)
        stereo4 = PlanarBond((5, 4, 3, 2, 1, 0), None)
        assert stereo3 == stereo4


@pytest.mark.parametrize(
    "descriptor,parities,ligand_count",
    [
        (Tetrahedral, (1, -1), 4),
        (SquarePlanar, (0,), 4),
        (TrigonalBipyramidal, (1, -1), 5),
        (Octahedral, (1, -1), 6),
    ],
)
def test_undefined_atom_stereo_preserves_center(descriptor, parities, ligand_count):
    atoms = tuple(range(ligand_count + 1))
    unknown = descriptor(atoms, None)
    expected = {(0, *neighbors) for neighbors in permutations(atoms[1:])}
    assert set(unknown._perm_atoms()) == expected
    reordered = descriptor((0, *reversed(atoms[1:])), None)
    assert unknown == reordered
    assert hash(unknown) == hash(reordered)
    assert unknown.includes(reordered)

    for reordered_atoms in expected:
        for parity in parities:
            assigned = descriptor(reordered_atoms, parity)
            assert unknown.includes(assigned)
            assert not assigned.includes(unknown)
            assert unknown != assigned
    changed_center = (1, 0, *atoms[2:])
    for parity in (None, *parities):
        different = descriptor(changed_center, parity)
        assert unknown != different
        assert not unknown.includes(different)
        assert not different.includes(unknown)


@pytest.mark.parametrize(
    "descriptor,parities,left_count,right_count",
    [
        (PlanarBond, (0,), 2, 2),
        (AtropBond, (1, -1), 2, 2),
    ],
)
def test_undefined_bond_stereo_preserves_connectivity(
    descriptor, parities, left_count, right_count
):
    left = tuple(range(left_count))
    a, b = left_count, left_count + 1
    right = tuple(range(b + 1, b + 1 + right_count))
    atoms = (*left, a, b, *right)
    unknown = descriptor(atoms, None)
    expected = {
        (*first, a, b, *second)
        for first in permutations(left)
        for second in permutations(right)
    }
    if left_count == right_count:
        expected.update(
            (*second, b, a, *first)
            for first in permutations(left)
            for second in permutations(right)
        )
    assert set(unknown._perm_atoms()) == expected
    for reordered_atoms in expected:
        equivalent = descriptor(reordered_atoms, None)
        assert unknown == equivalent
        assert hash(unknown) == hash(equivalent)
        assert unknown.includes(equivalent)
        for parity in parities:
            assigned = descriptor(reordered_atoms, parity)
            assert unknown.includes(assigned)
            assert unknown != assigned and not assigned.includes(unknown)

    # Exchanging endpoints alone, moving a ligand to the other endpoint, or
    # exchanging a center with a ligand changes connectivity.
    for i, j in ((a, b), (0, len(atoms) - 1), (0, a)):
        changed = list(atoms)
        changed[i], changed[j] = changed[j], changed[i]
        for parity in (None, *parities):
            different = descriptor(tuple(changed), parity)
            assert unknown != different
            assert not unknown.includes(different)
            assert not different.includes(unknown)


@pytest.mark.parametrize(
    "descriptor,left_size,right_size,parities,rotamer_count",
    [
        (RigidBond33, 3, 3, (1, -1, 0), 3),
        (RigidBond23, 2, 3, (1, -1, 0), 6),
        (RigidBond13, 1, 3, (1, -1, 0), 3),
        (RigidBond12, 1, 2, (0,), 2),
    ],
)
@pytest.mark.parametrize("repeated_ligands", [False, True])
def test_rigid_bond_isomerizations_follow_internal_rotations(
    descriptor, left_size, right_size, parities, rotamer_count, repeated_ligands
):
    atoms = tuple(range(left_size + right_size + 2))
    if repeated_ligands:
        atoms = (*atoms[:-2], None, None)
    left = atoms[:left_size]
    centers = atoms[left_size : left_size + 2]
    right = atoms[left_size + 2 :]
    rotated_atoms = [
        (*left[i:], *left[:i], *centers, *right[j:], *right[:j])
        for i in range(left_size)
        for j in range(right_size)
    ]
    unknown = descriptor(atoms, None)
    assert len(descriptor.ISOMERIZATIONS) == rotamer_count - 1
    for parity in parities:
        assigned = descriptor(atoms, parity)
        rotations = {descriptor(ordering, parity) for ordering in rotated_atoms}
        mirrors = {rotation.invert() for rotation in rotations}
        expected = rotations | mirrors
        if not repeated_ligands:
            assert len(rotations) == rotamer_count
            assert len(expected) == rotamer_count * (2 if parity else 1)
        assert assigned.get_isomers() == expected
        assert assigned.invert().get_isomers() == expected
        representatives = assigned.get_isomers(enantiomers=True)
        assert representatives <= rotations
        assert expected == representatives | {item.invert() for item in representatives}
        if parity == parities[0]:
            assert unknown.get_isomers() == expected
        for isomer in expected:
            equivalent = descriptor(isomer.atoms, None)
            assert unknown == equivalent
            assert hash(unknown) == hash(equivalent)
            assert unknown.includes(isomer)
        if parity:
            assert assigned == descriptor(assigned._inverted_atoms(), -parity)

    # Moving a ligand across the bond changes its attachment.
    different_atoms = (atoms[-1], *atoms[1:-1], atoms[0])
    assert unknown != descriptor(different_atoms, None)
    assert not unknown.includes(descriptor(different_atoms, parities[0]))


@pytest.mark.parametrize(
    "descriptor,atoms,expected_count",
    [(PlanarBond, (0, 1, 2, 3, 4, 5), 2), (SquarePlanar, (0, 1, 2, 3, 4), 3)],
)
def test_undefined_includes_distinct_planar_isomers(descriptor, atoms, expected_count):
    unknown = descriptor(atoms, None)
    isomers = unknown.get_isomers()
    assert len(isomers) == expected_count
    for isomer in isomers:
        assert isomer.parity == 0
        assert unknown.includes(isomer)
        for other in isomers:
            assert isomer.includes(other) == (isomer == other)


def test_octahedral_lookup_matches_enumeration():
    # Atom IDs need not be consecutive or coincide with permutation indices.
    atoms = (42, 17, 3, 91, 8, 24, 12)
    assigned = Octahedral(atoms, 1)
    unknown = Octahedral(atoms)
    allowed = set(assigned._perm_atoms())
    mirrored = set(assigned._perm_atoms(inverted=True))
    for ligands in permutations(atoms[1:]):
        order = (atoms[0], *ligands)
        candidate = Octahedral(order, 1)
        assert (assigned == candidate) == (order in allowed)
        assert (assigned == Octahedral(order, -1)) == (order in mirrored)
        assert unknown.includes(candidate)


@pytest.mark.parametrize("replacement", [99, 2, None])
def test_lookup_rejects_changed_ligands(replacement):
    atoms = (0, 1, 2, 3, 4)
    candidate = Tetrahedral((0, 1, 2, 3, replacement), 1)
    assert Tetrahedral(atoms, 1) != candidate
    assert not Tetrahedral(atoms).includes(candidate)


def test_lookup_respects_instance_permutations_on_custom_subclass():
    class CustomTetrahedral(Tetrahedral):
        pass

    stereo = CustomTetrahedral((0, 1, 2, 3, 4), 1)
    reordered = CustomTetrahedral((0, 2, 3, 1, 4), 1)
    assert stereo == reordered
    stereo.PERMUTATION_GROUP = ((0, 1, 2, 3, 4),)
    assert stereo != reordered


def test_includes_defined_configuration_uses_equality():
    atoms = (0, 1, 2, 3, 4)
    assigned = Tetrahedral(atoms, 1)
    assert assigned.includes(Tetrahedral((0, 2, 1, 3, 4), -1))
    assert not assigned.includes(assigned.invert())
    assert not assigned.includes(SquarePlanar(atoms, 0))
    assert not assigned.includes(None)


def test_stereo_matching_requires_same_concrete_type():
    atoms = (0, 1, 2, 3, 4)
    tetrahedral = Tetrahedral(atoms)
    square_planar = SquarePlanar(atoms)
    assert tetrahedral != square_planar
    assert not tetrahedral.includes(square_planar)
    assert not square_planar.includes(tetrahedral)


@pytest.mark.parametrize(
    "descriptor,atoms,equivalent_atoms,different_atoms,parity",
    [
        (Tetrahedral, (0, 1, 1, 2, None), (0, None, 1, 2, 1), (0, 1, 2, 2, None), 1),
        (
            PlanarBond,
            (None, 1, 2, 3, None, 4),
            (1, None, 2, 3, 4, None),
            (None, None, 2, 3, 1, 4),
            0,
        ),
        (
            RigidBond33,
            (None, None, 1, 3, 4, 5, 5, 6),
            (1, None, None, 3, 4, 6, 5, 5),
            (None, 1, 1, 3, 4, 5, 5, 6),
            1,
        ),
    ],
)
def test_undefined_preserves_optional_atom_multiplicities(
    descriptor, atoms, equivalent_atoms, different_atoms, parity
):
    unknown = descriptor(atoms, None)
    equivalent = descriptor(equivalent_atoms, None)
    assert unknown == equivalent
    assert hash(unknown) == hash(equivalent)
    assert unknown.includes(descriptor(equivalent_atoms, parity))
    assert unknown != descriptor(different_atoms, None)
    assert not unknown.includes(descriptor(different_atoms, parity))
    assigned = descriptor(atoms, parity)
    permuted = descriptor(
        tuple(atoms[i] for i in descriptor.PERMUTATION_GROUP[-1]), parity
    )
    assert assigned == permuted


class TestAtropBond:
    def test_equality(self):
        stereo = AtropBond((0, 1, 2, 3, 4, 5), 1)
        assert stereo == AtropBond((5, 4, 3, 2, 1, 0), 1)  # C2 rotation
        assert stereo != AtropBond((4, 5, 3, 2, 1, 0), 1)  # mirror image
        mirror = stereo.invert()
        assert (mirror.atoms, mirror.parity) == ((1, 0, 2, 3, 4, 5), 1)
        assert mirror == AtropBond((4, 5, 3, 2, 1, 0), 1)
        assert mirror == AtropBond(stereo.atoms, -1)
        assert mirror.invert().atoms == stereo.atoms

    @pytest.mark.parametrize("parity", [None, 1, -1])
    def test_get_isomers(self, parity):
        atoms = (0, 1, 2, 3, 4, 5)
        stereo = AtropBond(atoms, parity)
        expected_parity = 1 if parity is None else parity
        assert {(s.atoms, s.parity) for s in stereo.get_isomers()} == {
            (atoms, expected_parity),
            ((1, 0, 2, 3, 4, 5), expected_parity),
        }


@pytest.mark.parametrize(
    "stereo,all_count,pair_count",
    [
        (Tetrahedral((0, 1, 2, 3, 4), None), 2, 1),
        (AtropBond((0, 1, 2, 3, 4, 5), None), 2, 1),
        (PlanarBond((0, 1, 2, 3, 4, 5), None), 2, 2),
        (Octahedral((0, 1, 2, 3, 4, 5, 6), None), 30, 15),
        (Octahedral((0, None, None, 3, 4, 5, 6), None), 15, 9),
    ],
)
def test_get_isomers_can_group_mirror_pairs(stereo, all_count, pair_count):
    isomers = stereo.get_isomers(enantiomers=False)
    representatives = stereo.get_isomers(enantiomers=True)
    assert stereo.get_isomers() == isomers
    assert len(isomers) == all_count
    assert len(representatives) == pair_count
    assert isomers == representatives | {s.invert() for s in representatives}


@pytest.mark.parametrize(
    "descriptor,ligand_count,parities,isomer_count",
    [
        (Tetrahedral, 4, (1, -1), 2),
        (SquarePlanar, 4, (0,), 3),
        (TrigonalBipyramidal, 5, (1, -1), 20),
        (Octahedral, 6, (1, -1), 30),
    ],
)
@pytest.mark.parametrize("repeated_ligands", [False, True])
def test_isomerizations_cover_all_atom_configurations(
    descriptor, ligand_count, parities, isomer_count, repeated_ligands
):
    ligands = tuple(range(ligand_count))
    if repeated_ligands:
        ligands = (None, None, *ligands[2:])
    atoms = (99, *ligands)
    expected = {
        descriptor((99, *perm), parity)
        for perm in permutations(ligands)
        for parity in parities
    }
    assert len(descriptor.ISOMERIZATIONS) == isomer_count // len(parities) - 1
    if not repeated_ligands:
        assert len(expected) == isomer_count
    for parity in (None, *parities):
        isomers = descriptor(atoms, parity).get_isomers()
        assert isomers == expected
        assert {isomer.parity for isomer in isomers} == {
            parities[0] if parity is None else parity
        }


@pytest.mark.parametrize(
    "descriptor,parities,isomerization_count",
    [(PlanarBond, (0,), 1), (AtropBond, (1, -1), 0)],
)
@pytest.mark.parametrize("repeated_ligands", [False, True])
def test_isomerizations_cover_all_bond_configurations(
    descriptor, parities, isomerization_count, repeated_ligands
):
    left = (None, None) if repeated_ligands else (0, 1)
    atoms = (*left, 2, 3, 4, 5)
    expected = {
        descriptor((*first, 2, 3, *second), parity)
        for first in permutations(left)
        for second in permutations((4, 5))
        for parity in parities
    }
    assert len(descriptor.ISOMERIZATIONS) == isomerization_count
    for parity in (None, *parities):
        isomers = descriptor(atoms, parity).get_isomers()
        assert isomers == expected
        assert {isomer.parity for isomer in isomers} == {
            parities[0] if parity is None else parity
        }


@pytest.mark.parametrize(
    "descriptor,center_slots",
    [
        (Tetrahedral, {0}),
        (SquarePlanar, {0}),
        (TrigonalBipyramidal, {0}),
        (Octahedral, {0}),
        (PlanarBond, {2, 3}),
        (AtropBond, {2, 3}),
        (RigidBond33, {3, 4}),
        (RigidBond23, {2, 3}),
        (RigidBond13, {1, 2}),
        (RigidBond12, {1, 2}),
    ],
)
def test_isomerizations_change_arrangement(descriptor, center_slots):
    identity = tuple(range(len(descriptor.PERMUTATION_GROUP[0])))
    inversion = descriptor.INVERSION
    achiral = descriptor in (SquarePlanar, PlanarBond, RigidBond12)
    assert (inversion is None) == achiral
    orderings = (*descriptor.PERMUTATION_GROUP, *descriptor.ISOMERIZATIONS)
    if inversion is not None:
        orderings += (inversion,)
    for ordering in orderings:
        assert tuple(sorted(ordering)) == identity
        assert {ordering[i] for i in center_slots} == center_slots
    parity = 0 if inversion is None else 1
    reference = descriptor(identity, parity)
    seen = {reference, reference.invert()}
    for ordering in descriptor.ISOMERIZATIONS:
        isomer = descriptor(ordering, parity)
        assert isomer not in seen
        seen.update((isomer, isomer.invert()))
