from __future__ import annotations

from enum import Enum
from typing import TYPE_CHECKING

from typing_extensions import override

from stereomolgraph.algorithms.circular import (
    color_refine_crg,
    label_hash,
    numpy_int_multiset_hash,
)
from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms
from stereomolgraph.coords import BondsFromDistance
from stereomolgraph.graphs.mg import Bond, MolGraph

if TYPE_CHECKING:
    from typing import Any

    import numpy as np
    from rdkit import Chem
    from typing_extensions import Self

    from stereomolgraph.coords import GeometryProtocol


class Change(Enum):
    FORMED = "formed"
    FLEETING = "fleeting"
    BROKEN = "broken"

    def __repr__(self) -> str:
        return self.name


class CondensedReactionGraph(MolGraph):
    """
    Graph representing a reaction. Atoms are nodes and (potentially changing)
    bonds are edges. Every node has to have an attribute "atom_type" of type
    Element. Edges can have an attribute "reaction" of type Change.
    This is used to represent the change in connectivity during the reaction.

    Two graphs are equal, iff. they are isomporhic and of the same type.
    """

    __slots__: tuple[str, ...] = tuple()

    __hash__ = MolGraph.__hash__

    @override
    def _compute_colors(self) -> np.ndarray:
        labels = label_hash(self, atom_labels=("atom_type", "isotope", "reaction"))
        return color_refine_crg(self, atom_labels=labels)

    @override
    def _compute_hash(self) -> int:
        if self.n_atoms == 0:
            return hash(self.__class__)
        else:
            return int(numpy_int_multiset_hash(self._get_colors()))

    @override
    def __eq__(self, other: object) -> bool:
        if not isinstance(other, self.__class__):
            return NotImplemented

        o_color_array = other._get_colors()
        s_color_array = self._get_colors()

        return any(
            vf2pp_all_isomorphisms(
                self,
                other,
                atom_labels=(s_color_array, o_color_array),
                stereo=False,
                stereo_change=False,
                subgraph=False,
            )
        )

    @override
    def add_bond(self, atom1: int, atom2: int, **attr: Any):
        """
        Adds a bond between atom1 and atom2.

        :param atom1: id of atom1
        :param atom2:   id of atom2
        """
        if "reaction" in attr and not isinstance(attr.get("reaction"), Change):
            raise TypeError("reaction bond has to have reaction attribute")
        super().add_bond(atom1, atom2, **attr)

    @override
    def set_bond_attribute(self, atom1: int, atom2: int, attr: str, value: Any):
        """
        sets the Attribute of the bond between Atom1 and Atom2.

        :param atom1: Atom1
        :param atom2: Atom2
        :param attr: Attribute
        :param value: Value
        """
        if attr == "reaction" and not isinstance(value, Change):
            raise ValueError("reaction bond has to have reaction attribute")
        super().set_bond_attribute(atom1, atom2, attr, value)

    def add_formed_bond(self, atom1: int, atom2: int, **attr: Any):
        """
        Adds a bond between atom1 and atom2 with reaction attribute
        set to FORMED.

        :param atom1: Atom1
        :param atom2: Atom2
        """

        attr["reaction"] = Change.FORMED
        if atom1 in self._atom_attrs and atom2 in self._atom_attrs:
            self.add_bond(atom1, atom2, **attr)
        else:
            raise ValueError("Atoms have to be in the graph")

    def add_broken_bond(self, atom1: int, atom2: int, **attr: Any):
        """
        Adds a bond between atom1 and atom2 with reaction attribute
        set to BROKEN.

        :param atom1: Atom1
        :param atom2: Atom2
        """
        if atom1 in self._atom_attrs and atom2 in self._atom_attrs:
            self.add_bond(atom1, atom2, reaction=Change.BROKEN, **attr)
        else:
            raise ValueError("Atoms have to be in the graph")

    def add_fleeting_bond(self, atom1: int, atom2: int, **attr: Any):
        """
        Adds a bond between atom1 and atom2 with reaction attribute
        set to FLEETING.

        :param atom1: Atom1
        :param atom2: Atom2
        """
        if atom1 in self._atom_attrs and atom2 in self._atom_attrs:
            self.add_bond(atom1, atom2, reaction=Change.FLEETING, **attr)
        else:
            raise ValueError("Atoms have to be in the graph")

    def get_formed_bonds(self) -> set[Bond]:
        """
        Returns all bonds that are formed during the reaction

        :return: formed bonds
        """
        f_bonds: set[Bond] = set()
        for bond in self.bonds:
            atom1, atom2 = bond
            if self.get_bond_attribute(atom1, atom2, "reaction") == Change.FORMED:
                f_bonds.add(bond)
        return f_bonds

    def get_broken_bonds(self) -> set[Bond]:
        """
        Returns all bonds that are broken during the reaction

        :return: broken bonds
        """
        b_bonds: set[Bond] = set()
        for bond in self.bonds:
            atom1, atom2 = bond
            if self.get_bond_attribute(atom1, atom2, "reaction") == Change.BROKEN:
                b_bonds.add(bond)
        return b_bonds

    def get_fleeting_bonds(self) -> set[Bond]:
        """
        Returns all bonds that are fleeting during the reaction.

        :return: fleeting bonds
        """
        f_bonds: set[Bond] = set()
        for bond in self.bonds:
            atom1, atom2 = bond
            if self.get_bond_attribute(atom1, atom2, "reaction") == Change.FLEETING:
                f_bonds.add(bond)
        return f_bonds

    def active_atoms(self, additional_layer: int = 0) -> set[int]:
        """
        Atoms involved in the reaction with additional layers of atoms
        in the neighborhood.

        :param additional_layer: Number of additional layers of atoms to
                                 include, defaults to 0
        :return: Atoms involved in the reaction
        """
        active_atoms: set[int] = set()
        for bond in self.get_formed_bonds() | self.get_broken_bonds():
            active_atoms.update(bond)
        for _ in range(additional_layer):
            for atom in active_atoms.copy():
                active_atoms.update(self._neighbors[atom])
        return active_atoms

    def reactant(self, keep_attributes: bool = True) -> MolGraph:
        """Reactant of the reaction

        Creates the reactant of the reaction.
        Formed bonds are not present in the reactant.

        :param keep_attributes: attributes on atoms and bonds to be kept,
                                defaults to True
        :return: Reactant of the reaction
        """
        product = MolGraph()
        for atom in self.atoms:
            if keep_attributes is True:
                attrs = self._atom_attrs[atom]
            else:
                attrs = {
                    "atom_type": self._atom_attrs[atom]["atom_type"],
                    "isotope": self.get_atom_isotope(atom),
                }
            product.add_atom(atom, **attrs)
        for bond in self.bonds:
            bond_reaction = self._bond_attrs[bond].get("reaction", None)
            if bond_reaction is None or bond_reaction == Change.BROKEN:
                if keep_attributes is True:
                    attrs = self._bond_attrs[bond].copy()
                    attrs.pop("reaction", None)
                else:
                    attrs = {}
                product.add_bond(*bond, **attrs)
        return product

    def product(self, keep_attributes: bool = True) -> MolGraph:
        """Product of the reaction

        Creates the product of the reaction.
        Broken bonds are not present in the product.

        :param keep_attributes: attributes on atoms and bonds to be kept,
                                defaults to True
        :return: Product of the reaction
        """
        product = MolGraph()
        for atom in self.atoms:
            if keep_attributes is True:
                attrs = self._atom_attrs[atom]
            else:
                attrs = {
                    "atom_type": self._atom_attrs[atom]["atom_type"],
                    "isotope": self.get_atom_isotope(atom),
                }
            product.add_atom(atom, **attrs)
        for bond in self.bonds:
            bond_reaction = self._bond_attrs[bond].get("reaction", None)
            if bond_reaction is None or bond_reaction == Change.FORMED:
                if keep_attributes is True:
                    attrs = self._bond_attrs[bond].copy()
                    attrs.pop("reaction", None)
                else:
                    attrs = {}
                product.add_bond(*bond, **attrs)
        return product

    def ts(self) -> MolGraph:
        return MolGraph(self)

    def reverse_reaction(self) -> Self:
        """Creates the reaction in the opposite direction.

        Broken bonds are turned into formed bonds and the other way around.

        :return: Reversed reaction
        """
        rev_reac = self.copy()
        for bond in self.bonds:
            bond_reaction = self._bond_attrs[bond].get("reaction", None)
            if bond_reaction == Change.FORMED:
                rev_reac.add_broken_bond(*bond)
            elif bond_reaction == Change.BROKEN:
                rev_reac.add_formed_bond(*bond)

        return rev_reac

    @override
    def to_rdmol(
        self,
        generate_bond_orders: bool = False,
        allow_charged_fragments: bool = False,
        charge: int = 0,
    ) -> Chem.rdchem.Mol:
        raise NotImplementedError(
            "Rdkit is not able to represent reactions as condensed reaction graphs."
        )

    @classmethod
    def from_graphs(
        cls,
        reactant_graph: MolGraph,
        product_graph: MolGraph,
        ts_graph: MolGraph | None = None,
    ) -> Self:
        """Creates a CondensedReactionGraph from reactant and product MolGraphs

        CondensedReactionGraph is constructed from bond changes from reactant
        to product. Reactant, product and transition state must have the same
        atom IDs, with matching elements and isotope mass numbers at each ID.

        :param reactant_graph: reactant of the reaction
        :param product_graph: product of the reaction
        :param ts_graph: optional transition-state graph
        :raises ValueError: Atom identities differ between the input graphs.
        :return: CondensedReactionGraph
        """

        reactant_atoms = set(
            zip(
                reactant_graph.atoms,
                reactant_graph.atom_types,
                reactant_graph.isotopes,
            )
        )
        product_atoms = set(
            zip(product_graph.atoms, product_graph.atom_types, product_graph.isotopes)
        )
        if reactant_atoms != product_atoms:
            raise ValueError(
                "Reactant and product must match in atom IDs, elements and isotopes"
            )

        crg = cls()

        for atom, atom_type, isotope in zip(
            reactant_graph.atoms, reactant_graph.atom_types, reactant_graph.isotopes
        ):
            crg.add_atom(atom, atom_type, isotope=isotope)

        bonds = set(reactant_graph.bonds) | set(product_graph.bonds)

        for bond in bonds:
            if reactant_graph.has_bond(*bond) and product_graph.has_bond(*bond):
                crg.add_bond(*bond)
            elif reactant_graph.has_bond(*bond):
                crg.add_broken_bond(*bond)
            elif product_graph.has_bond(*bond):
                crg.add_formed_bond(*bond)

        if ts_graph is not None:
            ts_atoms = set(zip(ts_graph.atoms, ts_graph.atom_types, ts_graph.isotopes))
            if reactant_atoms != ts_atoms:
                raise ValueError(
                    "Transition state must match the reactant's atom IDs, elements "
                    "and isotopes"
                )

            assert set(ts_graph.bonds).issuperset(bonds), (
                "TS graph has to contain all bonds from reactant and product"
            )

            for bond in ts_graph.bonds:
                if bond not in crg.bonds:
                    crg.add_fleeting_bond(*bond)

        return crg

    @classmethod
    def from_geometries(
        cls,
        reactant_geo: GeometryProtocol,
        product_geo: GeometryProtocol,
        ts_geo: GeometryProtocol | None = None,
        switching_function: BondsFromDistance = BondsFromDistance(),
    ) -> Self:
        """Creates a CondensedReactionGraph from reactant
        and product Geometries.


        CondensedReactionGraph  is constructed from bond changes from reactant
        to the product. The atoms order and atom types of the reactant and
        product have to be the same. The switching function is used to
        determine the connectivity of the atoms.

        :param reactant_geo: geometry of the reactant
        :param product_geo: geometry of the product
        :param switching_function: function to define the connectivity
                                   from geometry,
                                   defaults to StepSwitchingFunction()
        :return: CondensedReactionGraph
        """

        reactant = MolGraph.from_geometry(reactant_geo, switching_function)
        product = MolGraph.from_geometry(product_geo, switching_function)
        return cls.from_graphs(reactant_graph=reactant, product_graph=product)
