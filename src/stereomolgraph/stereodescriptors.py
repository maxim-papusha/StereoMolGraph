from __future__ import annotations

import sys
from functools import cache
from typing import (
    TYPE_CHECKING,
    Any,
    Final,
    Generic,
    Literal,
    Protocol,
    cast,
    runtime_checkable,
)

if sys.version_info >= (3, 13):
    from typing import TypeVar
else:
    from typing_extensions import TypeVar

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator, Mapping, Set

    from typing_extensions import Self

    from stereomolgraph.graphs.mg import AtomId, Bond


OInt = None | int
"Optional Integer"

Permutation = tuple[int, ...]
"Index permutation for a descriptor's atom positions."

ChiralParity = Literal[1, -1] | None
AchiralParity = Literal[0] | None
Parity = ChiralParity | AchiralParity

A = TypeVar("A", bound=tuple[OInt, ...], covariant=True, default=tuple[OInt, ...])
P = TypeVar("P", bound=Parity, covariant=True, default=Parity)


def _reorder_atoms(atoms: A, permutation: Permutation | None = None) -> A:
    """Build an atom tuple using a descriptor's shape-preserving permutation."""
    assert permutation is None or len(atoms) == len(permutation)
    reordered = (
        tuple(atoms) if permutation is None else tuple(atoms[i] for i in permutation)
    )
    # Descriptor permutations preserve the tuple length and required atom slots.
    return cast("A", reordered)


@runtime_checkable
class Stereo(Protocol, Generic[A, P]):
    """
    Protocol to represent the orientation of a group of atoms in space.
    This is used to represent local stereochemistry and simultaneously the
    hybridization of atoms.

    Use ``includes()`` to check whether a descriptor admits a configuration.
    Defined descriptors use equality. Undefined descriptors also admit
    compatible defined configurations of the same concrete type, preserving
    the central atom and ligand attachments.
    """

    @property
    def atoms(self) -> A:
        """Atom IDs and optional ligand placeholders in descriptor order."""
        ...

    @property
    def parity(self) -> P | None:
        """Signed orientation, zero for achiral, or None for undefined."""
        ...

    @property
    def PERMUTATION_GROUP(self) -> Iterable[Permutation]:
        """Index permutations that preserve the same configuration."""
        ...

    @property
    def INVERSION(self) -> Permutation | None:
        """Mirror index permutation, with None for achiral descriptors."""
        ...

    @property
    def ISOMERIZATIONS(self) -> Iterable[Permutation]:
        """Index reorderings for alternative ligand arrangements.

        Each entry represents a different arrangement up to symmetry and
        mirroring, such as a different choice of axial ligands. The reference
        arrangement is implicit. ``PERMUTATION_GROUP`` supplies equivalent
        orderings, and ``invert()`` supplies mirror partners during generation.
        """
        ...

    def __init__(self, atoms: A, parity: P | None = None): ...

    def __eq__(self, other: object) -> bool: ...

    def canonical_form(
        self, labels: Mapping[OInt, Any] | None = None
    ) -> tuple[Any, ...]: ...

    def includes(self, other: object) -> bool:
        """Return whether this descriptor admits the candidate configuration."""
        ...

    def __hash__(self) -> int: ...

    def invert(self) -> Self:
        """Mirror a signed configuration by reordering atoms at fixed parity."""
        ...

    def get_isomers(self, enantiomers: bool = False) -> Set[Self]:
        """Generate distinct isomers, including both mirror partners by default.

        Pass ``enantiomers=True`` to keep one representative per mirror pair.
        """
        ...


@runtime_checkable
class AtomStereo(Stereo[A, P], Protocol, Generic[A, P]):
    @property
    def central_atom(self) -> AtomId: ...


@runtime_checkable
class BondStereo(Stereo[A, P], Protocol, Generic[A, P]):
    @property
    def bond(self) -> Bond: ...


class _StereoMixin(Generic[A, P]):
    __slots__ = ("atoms", "parity")

    PERMUTATION_GROUP: Iterable[Permutation]
    INVERSION: Permutation | None = None
    ISOMERIZATIONS: Iterable[Permutation] = ()

    def __repr__(self) -> str:
        return f"{self.__class__.__name__}({self.atoms}, {self.parity})"

    def __init__(self, atoms: A, parity: P | None = None):
        atoms_tuple = _reorder_atoms(atoms)
        assert len(atoms_tuple) == len(next(iter(self.PERMUTATION_GROUP)))
        self.atoms: Final[A] = atoms_tuple
        self.parity: Final[P | None] = parity

    def _perm_atoms(self, *, inverted: bool = False) -> Iterator[A]:
        group = self.PERMUTATION_GROUP
        if self.parity is None:
            group = self._isomer_permutations()
        atoms = self._inverted_atoms() if inverted else self.atoms
        return (_reorder_atoms(atoms, perm) for perm in group)

    def canonical_form(
        self, labels: Mapping[OInt, Any] | None = None
    ) -> tuple[Any, ...]:
        """Return normalized parity and the least equivalent atom ordering.

        Optional labels replace atom IDs before comparison, including the
        lone-pair placeholder. Undefined stereo retains its attachment rules.
        """
        parity = 2 if self.parity is None else abs(self.parity)
        orders = self._perm_atoms(inverted=self.parity == -1)
        if labels is not None:
            atoms = min(tuple(labels[a] for a in order) for order in orders)
        elif None in self.atoms:
            atoms = min(orders, key=lambda order: tuple((a is None, a) for a in order))
        else:
            atoms = min(orders)
        return (parity, *atoms)

    @classmethod
    @cache
    def _isomer_permutations(cls) -> tuple[Permutation, ...]:
        """Expand all isomers into equivalent orderings at the reference parity."""
        group = tuple(cls.PERMUTATION_GROUP)
        arrangements = tuple(cls.ISOMERIZATIONS)
        if (inversion := cls.INVERSION) is not None:
            arrangements += (
                inversion,
                *(_reorder_atoms(ordering, inversion) for ordering in arrangements),
            )
        orderings = set(group)
        orderings.update(
            _reorder_atoms(ordering, symmetry)
            for ordering in arrangements
            for symmetry in group
        )
        return tuple(sorted(orderings))

    def get_isomers(self, enantiomers: bool = False) -> Set[Self]:
        """Generate the reference arrangement, alternatives, and their mirrors.

        The input parity defines the reference, with defaults of 1 for chiral
        or 0 for achiral descriptors. Apply each alternative at that parity,
        then call ``invert()`` to add mirror orderings at the same parity.

        If ``enantiomers`` is True, keep one representative per mirror pair.
        By default, return both members of each pair.
        """
        alternatives = tuple(self.ISOMERIZATIONS)
        has_inversion = self.INVERSION is not None
        if not alternatives and not has_inversion:
            return {self}
        parity = self.parity
        if parity is None:
            parity = 1 if has_inversion else 0
        isomers = {type(self)(self.atoms, parity)}
        isomers.update(
            type(self)(_reorder_atoms(self.atoms, perm), parity)
            for perm in alternatives
        )
        if not has_inversion:
            return isomers
        if not enantiomers:
            isomers.update({isomer.invert() for isomer in isomers})
            return isomers

        representatives: set[Self] = set()
        for isomer in isomers:
            if isomer.invert() not in representatives:
                representatives.add(isomer)
        return representatives

    def invert(self) -> Self:
        """Mirror the atom ordering of a signed descriptor at fixed parity.

        Achiral and undefined descriptors return themselves.
        """
        if self.parity in (None, 0) or self.INVERSION is None:
            return self
        return type(self)(self._inverted_atoms(), self.parity)

    def _inverted_atoms(self) -> A:
        return _reorder_atoms(self.atoms, self.INVERSION)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, type(self)):
            return NotImplemented
        s_atoms, o_atoms = self.atoms, other.atoms
        parity, other_parity = self.parity, other.parity

        if parity is None or other_parity is None:
            return (
                parity is None
                and other_parity is None
                and (o_atoms == s_atoms or o_atoms in self._perm_atoms())
            )

        if parity in (1, 0, -1):
            if parity == 0 and other_parity in (1, -1):
                return False
            if parity != 0 and other_parity == 0:
                return False
            if len(s_atoms) != len(o_atoms) or not set(s_atoms).issuperset(o_atoms):
                return False
            if parity == other_parity:
                return o_atoms == s_atoms or o_atoms in self._perm_atoms()
            if (parity, other_parity) in ((1, -1), (-1, 1)):
                return other._inverted_atoms() in self._perm_atoms()
        raise RuntimeError(
            "This should not happen! "
            "Either the parity is not set correctly or the atoms are not "
            "ordered correctly."
        )

    def includes(self, other: object) -> bool:
        """Return whether this descriptor admits the candidate configuration.

        Equal descriptors include each other. An undefined descriptor also
        includes its compatible defined configurations, including parity zero.
        The descriptor type, central atoms and ligand attachments must match.
        """
        if type(other) is not type(self):
            return False
        if TYPE_CHECKING:
            assert isinstance(other, type(self))
        if self.parity is not None or other.parity is None:
            return self == other
        atoms = other._inverted_atoms() if other.parity == -1 else other.atoms
        return atoms in self._perm_atoms()

    def __hash__(self) -> int:
        orderings = frozenset(self._perm_atoms())
        if self.parity in (None, 0):
            return hash(orderings)

        mirror_orderings = frozenset(self._perm_atoms(inverted=True))
        if self.parity == 1:
            return hash((orderings, mirror_orderings))
        if self.parity == -1:
            return hash((mirror_orderings, orderings))
        raise RuntimeError("Something is wrong with parity")


class Tetrahedral(
    _StereoMixin[tuple[int, OInt, OInt, OInt, OInt], ChiralParity],
):
    r"""Represents all possible configurations of atoms for a Tetrahedral
    Stereochemistry::

       parity = 1      parity = -1
           4                4
           |                |
           0                0
        /  ¦  \          /  ¦  \
       2   1   3        3   1   2

    Atoms of the tetrahedral stereochemistry are ordered in a way that when the
    first atom is rotated to the back, the other atoms in order are rotated in
    the direction defined by the stereo.

    :ivar atoms: Atoms of the stereochemistry
    :ivar parity: Stereochemistry
    :ivar PERMUTATION_GROUP: Permutations allowed by the stereochemistry
    """

    INVERSION = (0, 2, 1, 3, 4)
    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4),
        (0, 3, 1, 2, 4),
        (0, 2, 3, 1, 4),
        (0, 1, 4, 2, 3),
        (0, 2, 1, 4, 3),
        (0, 4, 2, 1, 3),
        (0, 1, 3, 4, 2),
        (0, 4, 1, 3, 2),
        (0, 3, 4, 1, 2),
        (0, 2, 4, 3, 1),
        (0, 3, 2, 4, 1),
        (0, 4, 3, 2, 1),
    )

    @property
    def central_atom(self) -> AtomId:
        return self.atoms[0]


class Allene(
    _StereoMixin[tuple[int, int, int, int, int, int, int], ChiralParity],
):
    """Axial C=C=C stereochemistry.

    Order atoms as ``(center, left, right, L1, L2, R1, R2)`` with explicit
    hydrogens. Swapping the ligands at one end inverts the parity.
    RDKit SMILES may omit the ``CHI_ALLENE`` tag.
    """

    INVERSION = (0, 1, 2, 4, 3, 5, 6)
    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4, 5, 6),
        (0, 1, 2, 4, 3, 6, 5),
        (0, 2, 1, 5, 6, 3, 4),
        (0, 2, 1, 6, 5, 4, 3),
    )

    @property
    def central_atom(self) -> AtomId:
        return self.atoms[0]


class SquarePlanar(
    _StereoMixin[tuple[int, OInt, OInt, OInt, OInt], AchiralParity],
):
    r""" Represents all possible configurations of atoms for a
    SquarePlanar Stereochemistry::

        1     4
         \   /
           0
         /   \
        2     3

    Atoms of the Square Planar stereochemistry are ordered in a way that


    :ivar atoms: Atoms of the stereochemistry
    :ivar parity: Stereochemistry
    """

    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4),
        (0, 2, 3, 4, 1),
        (0, 3, 4, 1, 2),
        (0, 4, 1, 2, 3),
        (0, 4, 3, 2, 1),
        (0, 3, 2, 1, 4),
        (0, 2, 1, 4, 3),
        (0, 1, 4, 3, 2),
    )

    ISOMERIZATIONS = (
        (0, 1, 2, 4, 3),
        (0, 1, 3, 2, 4),
    )

    @property
    def central_atom(self) -> AtomId:
        return self.atoms[0]


class TrigonalBipyramidal(
    _StereoMixin[tuple[int, OInt, OInt, OInt, OInt, OInt], ChiralParity],
):
    r"""Represents all possible configurations of atoms for a
    TrigonalBipyramidal Stereochemistry::

       parity = 1             parity = -1
        3   1                     1   3
         ◁  ¦                    ¦  ▷
            0  — 5           5 —  0
         ◀  ¦                    ¦  ▶
        4   2                     2   4

    Atoms of the trigonal bipyramidal stereochemistry are ordered in a way that
    when the first two atoms are the top and bottom of the bipyramid. The last
    three equatorial atoms are ordered in a way that when the first atom is
    rotated to the back, the other atoms in order are rotated in the direction
    defined by the stereo.

    :ivar atoms: Atoms of the stereochemistry
    :ivar parity: Stereochemistry
    """

    INVERSION = (0, 1, 2, 3, 5, 4)
    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4, 5),
        (0, 1, 2, 5, 3, 4),
        (0, 1, 2, 4, 5, 3),
        (0, 2, 1, 3, 5, 4),
        (0, 2, 1, 5, 4, 3),
        (0, 2, 1, 4, 3, 5),
    )

    # One arrangement for each alternative axial pair.
    ISOMERIZATIONS = (
        (0, 1, 3, 2, 4, 5),
        (0, 1, 4, 2, 3, 5),
        (0, 1, 5, 2, 3, 4),
        (0, 2, 3, 1, 4, 5),
        (0, 2, 4, 1, 3, 5),
        (0, 2, 5, 1, 3, 4),
        (0, 3, 4, 1, 2, 5),
        (0, 3, 5, 1, 2, 4),
        (0, 4, 5, 1, 2, 3),
    )

    @property
    def central_atom(self) -> AtomId:
        return self.atoms[0]


class Octahedral(
    _StereoMixin[tuple[int, OInt, OInt, OInt, OInt, OInt, OInt], ChiralParity],
):
    """Represents all possible configurations of atoms for a Octahedral
    Stereochemistry::

        parity = 1             parity = -1
         3  1   6                3  2  6
          ◁ ¦ /                  ◁ ¦ /
            0                       0
          / ¦ ▶                  / ¦  ▶
         4  2  5                4   1  5
    """

    INVERSION = (0, 2, 1, 3, 4, 5, 6)
    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4, 5, 6),
        (0, 1, 2, 6, 3, 4, 5),
        (0, 1, 2, 5, 6, 3, 4),
        (0, 1, 2, 4, 5, 6, 3),
        (0, 2, 1, 4, 3, 6, 5),
        (0, 2, 1, 5, 4, 3, 6),
        (0, 2, 1, 6, 5, 4, 3),
        (0, 2, 1, 3, 6, 5, 4),
        (0, 3, 5, 2, 4, 1, 6),
        (0, 3, 5, 6, 2, 4, 1),
        (0, 3, 5, 1, 6, 2, 4),
        (0, 3, 5, 4, 1, 6, 2),
        (0, 5, 3, 1, 4, 2, 6),
        (0, 5, 3, 6, 1, 4, 2),
        (0, 5, 3, 2, 6, 1, 4),
        (0, 5, 3, 4, 2, 6, 1),
        (0, 4, 6, 3, 2, 5, 1),
        (0, 4, 6, 1, 3, 2, 5),
        (0, 4, 6, 5, 1, 3, 2),
        (0, 4, 6, 2, 5, 1, 3),
        (0, 6, 4, 3, 1, 5, 2),
        (0, 6, 4, 2, 3, 1, 5),
        (0, 6, 4, 5, 2, 3, 1),
        (0, 6, 4, 1, 5, 2, 3),
    )

    # One arrangement for each alternative pairing of opposite ligands.
    ISOMERIZATIONS = (
        (0, 1, 2, 3, 4, 6, 5),
        (0, 1, 2, 3, 5, 4, 6),
        (0, 1, 3, 2, 4, 5, 6),
        (0, 1, 3, 2, 4, 6, 5),
        (0, 1, 3, 2, 5, 4, 6),
        (0, 1, 4, 2, 3, 5, 6),
        (0, 1, 4, 2, 3, 6, 5),
        (0, 1, 4, 2, 5, 3, 6),
        (0, 1, 5, 2, 3, 4, 6),
        (0, 1, 5, 2, 3, 6, 4),
        (0, 1, 5, 2, 4, 3, 6),
        (0, 1, 6, 2, 3, 4, 5),
        (0, 1, 6, 2, 3, 5, 4),
        (0, 1, 6, 2, 4, 3, 5),
    )

    @property
    def central_atom(self) -> AtomId:
        return self.atoms[0]


class PlanarBond(
    _StereoMixin[tuple[OInt, OInt, int, int, OInt, OInt], AchiralParity],
):
    r""" Represents all possible configurations of atoms for a
    Planar Structure and should be used for aromatic and double bonds::

        0        4
         \      /
          2 == 3
         /      \
        1        5

    All atoms of the double bond are in one plane. Atoms 2 and 3 are the center
    Atoms 0 and 1 are bonded to 2 and atoms 4 and 5 are bonded to 3.
    The stereochemistry is defined by the relative orientation
    of the atoms 0, 1, 4 and 5.

    :ivar atoms: Atoms of the stereochemistry
    :ivar parity: Stereochemistry
    :ivar PERMUTATION_GROUP: Permutations allowed by the stereochemistry
    """

    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4, 5),
        (1, 0, 2, 3, 5, 4),
        (4, 5, 3, 2, 0, 1),
        (5, 4, 3, 2, 1, 0),
    )

    ISOMERIZATIONS = ((0, 1, 2, 3, 5, 4),)

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[2:4])
        assert len(bond) == 2
        return bond


class AtropBond(
    _StereoMixin[tuple[OInt, OInt, int, int, OInt, OInt], ChiralParity],
):
    r"""
    Represents all possible configurations of atoms for a
    Atropostereoisomer bond::
    
        parity = 1          parity = -1
        1       5           1        5
         \     /            ◀      /
          2 - 3               2 - 3
        ◀      \            /      \
        0        4         0         4


    """

    INVERSION = (1, 0, 2, 3, 4, 5)
    # The C2 axis perpendicular to the bond (through its midpoint) maps
    # 0 -> 5, 1 -> 4, 2 -> 3 (and back), so its group is PlanarBond's.
    # (4, 5, 3, 2, 1, 0) would be that C2 followed by the inversion: the
    # mirror image.
    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4, 5),
        (1, 0, 2, 3, 5, 4),
        (4, 5, 3, 2, 0, 1),
        (5, 4, 3, 2, 1, 0),
    )

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[2:4])
        assert len(bond) == 2
        return bond


class RigidBond33(
    _StereoMixin[tuple[OInt, OInt, OInt, int, int, OInt, OInt, OInt], Parity],
):
    r"""
    Represents a rigid-bond arrangement with three ligands on each end::

            parity = 1
             0    5
             |    |
        1  ▷ 3 - 4 ◁ 6
            ◀     ▶
           2        7

            parity = -1
             0    5
             |    |
        1  ▷ 3 - 4 ◁ 7
            ◀     ▶
           2        6


    """

    INVERSION = (0, 2, 1, 3, 4, 5, 7, 6)
    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4, 5, 6, 7),
        (5, 7, 6, 4, 3, 0, 2, 1),
        (1, 2, 0, 3, 4, 6, 7, 5),
        (6, 5, 7, 4, 3, 1, 0, 2),
        (2, 0, 1, 3, 4, 7, 5, 6),
        (7, 6, 5, 4, 3, 2, 1, 0),
    )

    # Rotating both ends together is a symmetry. Cycle the right end alone.
    ISOMERIZATIONS = (
        (0, 1, 2, 3, 4, 6, 7, 5),
        (0, 1, 2, 3, 4, 7, 5, 6),
    )

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[3:5])
        assert len(bond) == 2
        return bond


class RigidBond23(
    _StereoMixin[tuple[OInt, OInt, int, int, OInt, OInt, OInt], Parity],
):
    r"""
    Represents a rigid-bond arrangement with two and three ligands::

            parity = 1
           0     4
            \    |
             2 - 3 ◁ 5
            /     ▶
           1        6

            parity = -1
           0     4
            \    |
             2 - 3 ◁ 6
            /     ▶
           1        5
    """

    INVERSION = (0, 1, 2, 3, 4, 6, 5)
    PERMUTATION_GROUP = ((0, 1, 2, 3, 4, 5, 6),)

    # Combine the left half-turn with the right third-turns.
    ISOMERIZATIONS = (
        (0, 1, 2, 3, 5, 6, 4),
        (0, 1, 2, 3, 6, 4, 5),
        (1, 0, 2, 3, 4, 5, 6),
        (1, 0, 2, 3, 5, 6, 4),
        (1, 0, 2, 3, 6, 4, 5),
    )

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[2:4])
        assert len(bond) == 2
        return bond


class RigidBond13(
    _StereoMixin[tuple[OInt, int, int, OInt, OInt, OInt], Parity],
):
    r"""
    Represents a rigid-bond arrangement with one and three ligands::

            parity = 1
          0     3
           \    |
            1 - 2 ◁ 4
                  ▶
                   5

            parity = -1
          0     3
           \    |
            1 - 2 ◁ 5
                  ▶
                   4
    """

    INVERSION = (0, 1, 2, 3, 5, 4)
    PERMUTATION_GROUP = ((0, 1, 2, 3, 4, 5),)

    ISOMERIZATIONS = (
        (0, 1, 2, 4, 5, 3),
        (0, 1, 2, 5, 3, 4),
    )

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[1:3])
        assert len(bond) == 2
        return bond


class RigidBond12(
    _StereoMixin[tuple[OInt, int, int, OInt, OInt], AchiralParity],
):
    r"""
    Represents a rigid-bond arrangement with one and two ligands::

            parity = 0
          0         3
           \      /
            1 - 2
                  \
                   4
    """

    PERMUTATION_GROUP = ((0, 1, 2, 3, 4),)
    ISOMERIZATIONS = ((0, 1, 2, 4, 3),)

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[1:3])
        assert len(bond) == 2
        return bond


RigidBond = (
    RigidBond33 | RigidBond23 | RigidBond13 | RigidBond12 | PlanarBond | AtropBond
)
