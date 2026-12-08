from __future__ import annotations

import sys
from functools import cache
from typing import (
    TYPE_CHECKING,
    Any,
    Generic,
    Literal,
    Protocol,
    TypeVar,
    cast,
    runtime_checkable,
)

if sys.version_info >= (3, 13):
    from typing import TypeVar
else:
    from typing_extensions import TypeVar

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator, Set

    from typing_extensions import Self

    from stereomolgraph.graphs.mg import AtomId, Bond


OInt = None | int
"Optional Integer"

A = TypeVar("A", bound=tuple[OInt, ...], covariant=True, default=tuple[OInt, ...])
P = TypeVar(
    "P",
    covariant=True,
    bound=None | Literal[1, 0, -1],
    default=None | Literal[1, 0, -1],
)


@runtime_checkable
class Stereo(Protocol, Generic[A, P]):
    """
    Protocol to represent the orientation of a group of atoms in space.
    This is used to represent local stereochemistry and simultaneously the
    hybridization of atoms.

    Comparisons use configuration inclusion: an undefined descriptor includes all
    defined stereoisomers of the same concrete type and local connectivity.
    The central atom and the attachment of ligands to bond atoms are preserved.
    Configurations are enumerated by get_isomers() from positive or zero parity;
    rigid bonds retain their single configuration.
    Achiral descriptors include all distinct configurations with parity zero.
    Greater-or-equal also accepts equality under the descriptor's symmetry rules.
    This is a partial order; distinct defined configurations are incomparable.
    """

    atoms: A
    """Atoms are a order dependent tuple of integers."""

    parity: P
    """parity is a number that defines the orientation of the atoms. If None,
        the relative orientation of the atoms is not defined.
        If 0 the orientation is defined and part of a achiral stereochemistry.
        If 1 or -1 the orientation is defined and part of a chiral stereochemistry.
        """

    @property
    def PERMUTATION_GROUP(
        self,
    ) -> Iterable[tuple[int, ...]]:
        """Index permutations that preserve the same configuration."""
        ...

    @property
    def ISOMERIZATIONS(
        self,
    ) -> Iterable[tuple[int, ...]]:
        """Index reorderings for alternative ligand arrangements.

        Each entry represents a different arrangement up to symmetry and
        mirroring, such as a different choice of axial ligands. The reference
        arrangement is implicit. ``PERMUTATION_GROUP`` supplies equivalent
        orderings, and ``invert()`` supplies mirror partners during generation.
        """
        ...

    def __init__(self, atoms: A, parity: P = None): ...

    def __eq__(self, other: Any) -> bool: ...

    def __gt__(self, other: Any) -> bool: ...

    def __ge__(self, other: Any) -> bool: ...

    def __hash__(self) -> int: ...

    def invert(self) -> Self:
        """Mirror a signed configuration by reordering atoms at fixed parity."""
        ...

    def get_isomers(self, enantiomers: bool = False) -> Set[Self]:
        """Generate distinct isomers, or one per mirror pair if enantiomers is True."""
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
    __slots__ = ("atoms", "parity", "_is_frozen")

    PERMUTATION_GROUP: tuple[tuple[int, ...], ...]
    ISOMERIZATIONS: tuple[tuple[int, ...], ...] = ()
    inversion: tuple[int, ...] | None
    """Index reordering that mirrors a configuration at fixed parity."""

    _include_mirror_isomers = True
    atoms: A
    parity: P

    def __repr__(self) -> str:
        return f"{self.__class__.__name__}({self.atoms}, {self.parity})"

    def __init__(self, atoms: A, parity: P = None):
        object.__setattr__(self, "_is_frozen", False)
        atoms_tuple = cast(A, tuple(atoms))
        assert len(atoms_tuple) == len(self.PERMUTATION_GROUP[0])
        object.__setattr__(self, "atoms", atoms_tuple)
        object.__setattr__(self, "parity", parity)
        object.__setattr__(self, "_is_frozen", True)

    def __setattr__(self, name: str, value: Any) -> None:
        if getattr(self, "_is_frozen", False):
            raise AttributeError(
                f"{self.__class__.__name__} is immutable; cannot set {name!r}"
            )
        object.__setattr__(self, name, value)

    def _perm_atoms(self) -> Iterator[A]:
        group = (
            self._isomer_permutations()
            if self.parity is None
            else self.PERMUTATION_GROUP
        )
        return (cast(A, tuple(self.atoms[i] for i in perm)) for perm in group)

    @classmethod
    def _isomer_arrangements(cls) -> tuple[tuple[int, ...], ...]:
        """Return the reference ordering and the alternative arrangements."""
        identity = tuple(range(len(cls.PERMUTATION_GROUP[0])))
        return (identity, *cls.ISOMERIZATIONS)

    @classmethod
    @cache
    def _isomer_permutations(cls) -> tuple[tuple[int, ...], ...]:
        """Expand all isomers into equivalent orderings at the reference parity."""
        arrangements = cls._isomer_arrangements()
        if cls._include_mirror_isomers and (inversion := cls.inversion) is not None:
            arrangements += tuple(
                tuple(ordering[i] for i in inversion) for ordering in arrangements
            )
        orderings = {
            tuple(ordering[i] for i in symmetry)
            for ordering in arrangements
            for symmetry in cls.PERMUTATION_GROUP
        }
        return tuple(sorted(orderings))

    def get_isomers(self, enantiomers: bool = False) -> set[Self]:
        """Generate the reference arrangement, alternatives, and their mirrors.

        The input parity defines the reference, with defaults of 1 for chiral
        or 0 for achiral descriptors. Apply each alternative at that parity,
        then call ``invert()`` to add mirror orderings at the same parity.
        Rigid bonds return the original descriptor.

        If ``enantiomers`` is True, keep one representative per mirror pair.
        By default, return both members of each pair.
        """
        include_mirrors = self._include_mirror_isomers and self.inversion is not None
        if not self.ISOMERIZATIONS and not include_mirrors:
            return {self}
        parity = self.parity
        if parity is None:
            parity = cast(P, 0 if self.inversion is None else 1)
        isomers = {
            self.__class__(
                cast(A, tuple(self.atoms[i] for i in perm)),
                parity,
            )
            for perm in self._isomer_arrangements()
        }
        if not include_mirrors:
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
        if self.parity in (None, 0) or self.inversion is None:
            return self
        return type(self)(self._inverted_atoms(), self.parity)

    def _inverted_atoms(self) -> A:
        if self.inversion is None:
            return self.atoms
        atoms = tuple([self.atoms[i] for i in self.inversion])
        assert len(atoms) == len(self.atoms) == len(self.inversion)
        return atoms  # type: ignore[return-value]

    def __eq__(self, other: Any) -> bool:
        if type(self) is not type(other):
            return NotImplemented
        s_atoms, o_atoms = self.atoms, other.atoms

        if self.parity is None or other.parity is None:
            return (
                self.parity is None
                and other.parity is None
                and (o_atoms == s_atoms or o_atoms in self._perm_atoms())
            )

        set_s_atoms = set(s_atoms)
        set_o_atoms = set(o_atoms)

        if self.parity in (1, -1):
            if other.parity == 0:
                return False

            if len(s_atoms) != len(o_atoms) or not set_s_atoms.issuperset(set_o_atoms):
                return False

            elif self.parity == other.parity:
                return o_atoms == s_atoms or any(
                    o_atoms == p for p in self._perm_atoms()
                )

            elif self.parity * -1 == other.parity:
                return any(other._inverted_atoms() == p for p in self._perm_atoms())

        if self.parity == 0:
            if other.parity in (1, -1):
                return False

            if len(s_atoms) != len(o_atoms) or not set_s_atoms.issuperset(set_o_atoms):
                return False

            if self.parity == other.parity:
                return o_atoms == s_atoms or o_atoms in self._perm_atoms()
        raise RuntimeError(
            "This should not happen! "
            "Either the parity is not set correctly or the atoms are not "
            "ordered correctly."
        )

    def __gt__(self, other: Any) -> bool:
        """Return whether self strictly includes other's configurations.

        Undefined parity includes all defined stereoisomers, including distinct
        parity-zero configurations, of the same type and local connectivity.
        Rigid bonds retain their single configuration. Central atoms, ligand
        attachments, repeated atoms and ``None`` atom entries are preserved.
        """
        if type(self) is not type(other):
            return NotImplemented
        other_atoms = other._inverted_atoms() if other.parity == -1 else other.atoms
        return (
            self.parity is None
            and other.parity is not None
            and other_atoms in self._perm_atoms()
        )

    def __ge__(self, other: Any) -> bool:
        """Return whether self includes or equals other.

        Defined configurations compare equal using their allowed permutations
        and parity; unequal defined configurations are incomparable.
        """
        if type(self) is not type(other):
            return NotImplemented
        return self == other or self > other

    def __hash__(self) -> int:
        if self.parity is None:
            return hash(frozenset(self._perm_atoms()))
        elif self.parity == 0:
            perm = frozenset(
                {
                    tuple([self.atoms[i] for i in perm])
                    for perm in self.PERMUTATION_GROUP
                }
            )
            return hash(perm)
        # else parity in (1, -1):
        perm = frozenset(
            {tuple([self.atoms[i] for i in perm]) for perm in self.PERMUTATION_GROUP}
        )

        inverted_perm = frozenset(
            {
                tuple([self._inverted_atoms()[i] for i in perm])
                for perm in self.PERMUTATION_GROUP
            }
        )

        if self.parity == 1:
            return hash((perm, inverted_perm))
        elif self.parity == -1:
            return hash((inverted_perm, perm))
        else:
            raise RuntimeError("Something is wrong with parity")


class Tetrahedral(
    _StereoMixin[tuple[int, OInt, OInt, OInt, OInt], None | Literal[1, -1]],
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

    inversion = (0, 2, 1, 3, 4)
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


class SquarePlanar(
    _StereoMixin[tuple[int, OInt, OInt, OInt, OInt], None | Literal[0]],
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

    inversion = None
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
    _StereoMixin[tuple[int, OInt, OInt, OInt, OInt, OInt], None | Literal[1, -1]],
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

    inversion = (0, 1, 2, 3, 5, 4)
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
    _StereoMixin[tuple[int, OInt, OInt, OInt, OInt, OInt, OInt], None | Literal[1, -1]],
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

    inversion = (0, 2, 1, 3, 4, 5, 6)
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
    _StereoMixin[tuple[OInt, OInt, int, int, OInt, OInt], None | Literal[0]],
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

    inversion = None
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
    _StereoMixin[tuple[OInt, OInt, int, int, OInt, OInt], None | Literal[1, -1]],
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

    inversion = (1, 0, 2, 3, 4, 5)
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
    _StereoMixin[
        tuple[OInt, OInt, OInt, int, int, OInt, OInt, OInt], None | Literal[1, -1]
    ],
):
    r"""
    Represents a bond that cannot freely rotate::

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

    parity = 0
    inversion = (0, 2, 1, 3, 4, 5, 7, 6)
    _bond: Bond
    PERMUTATION_GROUP = (
        (0, 1, 2, 3, 4, 5, 6, 7),
        (5, 7, 6, 4, 3, 0, 2, 1),
        (1, 2, 0, 3, 4, 6, 7, 5),
        (6, 5, 7, 4, 3, 1, 0, 2),
        (2, 0, 1, 3, 4, 7, 5, 6),
        (7, 6, 5, 4, 3, 2, 1, 0),
    )

    _include_mirror_isomers = False

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[3:5])
        assert len(bond) == 2
        return bond


class RigidBond23(
    _StereoMixin[tuple[OInt, OInt, int, int, OInt, OInt, OInt], None | Literal[1, -1]],
):
    r"""
    Represents a bond that cannot freely rotate::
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

    parity = 0
    inversion = (0, 1, 2, 3, 4, 6, 5)
    _bond: Bond
    PERMUTATION_GROUP = ((0, 1, 2, 3, 4, 5, 6),)

    _include_mirror_isomers = False

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[2:4])
        assert len(bond) == 2
        return bond


class RigidBond13(
    _StereoMixin[tuple[OInt, int, int, OInt, OInt, OInt], None | Literal[1, -1]],
):
    r"""
    Represents a bond that cannot freely rotate::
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

    parity = 0
    inversion = (0, 1, 2, 3, 5, 4)
    _bond: Bond
    PERMUTATION_GROUP = ((0, 1, 2, 3, 4, 5),)

    _include_mirror_isomers = False

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[1:3])
        assert len(bond) == 2
        return bond


class RigidBond12(
    _StereoMixin[tuple[OInt, int, int, OInt, OInt], None | Literal[0]],
):
    r"""
    Represents a bond that cannot freely rotate::
            parity = 1
          0         3
           \      /
            1 - 2
                  \
                   4
    """

    parity = 0
    inversion = None
    _bond: Bond
    PERMUTATION_GROUP = ((0, 1, 2, 3, 4),)

    @property
    def bond(self) -> Bond:
        bond = frozenset(self.atoms[1:3])
        assert len(bond) == 2
        return bond


RigidBond = (
    RigidBond33 | RigidBond23 | RigidBond13 | RigidBond12 | PlanarBond | AtropBond
)
