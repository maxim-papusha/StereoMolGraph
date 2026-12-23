from __future__ import annotations

from collections.abc import Callable, Hashable, Iterable, Mapping, Sequence
from typing import TypeVar

from stereomolgraph import AtomId, Bond, StereoMolGraph
from stereomolgraph.algorithms._automorphism import stabilizer_orbit
from stereomolgraph.algorithms.circular import color_refine_smg, label_hash
from stereomolgraph.algorithms.isomorphism import (
    _automorphism_generators,
    _last_bond_automorphism,
    vf2pp_all_isomorphisms,
)
from stereomolgraph.stereodescriptors import (
    OInt,
    PlanarBond,
    RigidBond,
    RigidBond12,
    RigidBond13,
    RigidBond23,
    RigidBond33,
    Tetrahedral,
)

ItemT = TypeVar("ItemT", bound=Hashable)


def get_automorphism_classes(
    items: Iterable[ItemT],
    mappings: Iterable[Mapping[AtomId, AtomId]],
    map_item: Callable[[ItemT, Mapping[AtomId, AtomId]], ItemT],
) -> dict[ItemT, set[ItemT]]:
    items = tuple(items)

    parent: dict[ItemT, ItemT] = {item: item for item in items}
    rank: dict[ItemT, int] = {item: 0 for item in items}

    def find(item: ItemT) -> ItemT:
        root = item
        while parent[root] != root:
            root = parent[root]
        while parent[item] != item:
            next_item = parent[item]
            parent[item] = root
            item = next_item
        return root

    def union(item1: ItemT, item2: ItemT) -> None:
        root1 = find(item1)
        root2 = find(item2)
        if root1 == root2:
            return
        if rank[root1] < rank[root2]:
            root1, root2 = root2, root1
        parent[root2] = root1
        if rank[root1] == rank[root2]:
            rank[root1] += 1

    for mapping in mappings:
        for item in items:
            mapped_item = map_item(item, mapping)
            if mapped_item in parent:
                union(item, mapped_item)

    classes: dict[ItemT, set[ItemT]] = {}
    for item in items:
        root = find(item)
        classes.setdefault(root, set()).add(item)

    return {item: set(classes[find(item)]) for item in items}


def _automorphisms(
    graph: StereoMolGraph,
    mappings: Iterable[Mapping[AtomId, AtomId]] | None,
    prune: bool,
) -> Iterable[Mapping[AtomId, AtomId]]:
    if mappings is not None:
        return mappings
    if prune:
        return _automorphism_generators(graph)
    return vf2pp_all_isomorphisms(graph, graph, stereo=True)


def atom_automorphism_classes(
    smg: StereoMolGraph,
    mappings: Iterable[Mapping[AtomId, AtomId]] | None = None,
    *,
    prune_automorphisms: bool = False,
) -> dict[AtomId, set[AtomId]]:
    """Group atoms by orbit. Supplied mappings take precedence over pruning."""
    return get_automorphism_classes(
        smg.atoms,
        _automorphisms(smg, mappings, prune_automorphisms),
        lambda atom, mapping: mapping[atom],
    )


def bond_automorphism_classes(
    smg: StereoMolGraph,
    mappings: Iterable[Mapping[AtomId, AtomId]] | None = None,
    *,
    prune_automorphisms: bool = False,
) -> dict[Bond, set[Bond]]:
    """Group bonds by orbit. Supplied mappings take precedence over pruning."""
    # External symmetry uses this set order to select reference bonds.
    return get_automorphism_classes(
        set(smg.bonds),
        _automorphisms(smg, mappings, prune_automorphisms),
        lambda bond, mapping: Bond(mapping[atom] for atom in bond),
    )


def _group_order(generators: Sequence[Mapping[AtomId, AtomId]]) -> int:
    """Multiply successive orbit sizes in the VF2++ atom insertion order."""
    if not generators:
        return 1
    order = 1
    for atom in generators[0]:
        if any(p[atom] != atom for p in generators):
            order *= len(stabilizer_orbit([atom], generators))
            generators = [p for p in generators if p[atom] == atom]
    return order


def symmetry_number(
    graph: StereoMolGraph, atom_labels=None, *, prune_automorphisms: bool = False
) -> int:
    """Count stereo-preserving automorphisms by enumeration or stabilizer orbits."""
    if atom_labels is None and graph.atoms:
        atom_labels = color_refine_smg(graph)
    if prune_automorphisms:
        return _group_order(_automorphism_generators(graph, atom_labels=atom_labels))

    labels = (atom_labels, atom_labels) if atom_labels is not None else None
    matches = vf2pp_all_isomorphisms(graph, graph, stereo=True, atom_labels=labels)
    return sum(1 for _ in matches)


def _bond_sides(
    graph: StereoMolGraph, bond: Bond
) -> tuple[AtomId, AtomId, tuple[AtomId, ...], tuple[AtomId, ...]]:
    """Put the end with fewer substituents first, keeping the order on ties."""
    a, b = bond
    left = tuple(x for x in graph.bonded_to(a) if x != b)
    right = tuple(x for x in graph.bonded_to(b) if x != a)
    if len(left) > len(right):
        return b, a, right, left
    return a, b, left, right


def _map_bond_stereo(stereo: RigidBond, mapping: Mapping[AtomId, AtomId]) -> RigidBond:
    return type(stereo)(
        atoms=tuple(mapping[a] if a is not None else None for a in stereo.atoms),
        parity=stereo.parity,
    )


_BOND_ORIENTATIONS = {
    (1, 2): (RigidBond12, 0),
    (1, 3): (RigidBond13, 1),
    (2, 2): (PlanarBond, 0),
    (2, 3): (RigidBond23, 1),
    (3, 3): (RigidBond33, 1),
}


def bond_symmetry_number(
    graph: StereoMolGraph,
    bond: Bond,
    mappings: Iterable[Mapping[AtomId, AtomId]] | None = None,
    *,
    prune_automorphisms: bool = False,
) -> int:
    """Count distinct orientations about a bond with both endpoints fixed.

    With pruning, close the orientation orbit under generators of the
    pointwise stabilizer of the endpoints. Supplied mappings take precedence.
    """
    if Bond(bond) not in graph.bonds:
        raise ValueError("Bond has to be part of the graph")

    a, b, left, right = _bond_sides(graph, bond)
    if not left:
        return 1

    sizes = len(left), len(right)
    if sizes not in _BOND_ORIENTATIONS:
        raise NotImplementedError(f"Unsupported bond substituent counts {sizes}")
    descriptor, parity = _BOND_ORIENTATIONS[sizes]
    reference = descriptor((*left, a, b, *right), parity)

    if mappings is None and prune_automorphisms:
        # Distinguish both endpoints. Filtering whole-molecule generators
        # would miss products that fix the endpoints.
        labels = label_hash(graph)
        atoms = list(graph.atoms)
        labels[atoms.index(a)], labels[atoms.index(b)] = -1, -2
        generators = _automorphism_generators(graph, atom_labels=labels)
        orbit = {reference}
        pending = [reference]
        while pending:
            orientation = pending.pop()
            for generator in generators:
                image = _map_bond_stereo(orientation, generator)
                if image not in orbit:
                    orbit.add(image)
                    pending.append(image)
        return len(orbit)

    if mappings is None:
        mappings = vf2pp_all_isomorphisms(graph, graph, stereo=True)
    return len(
        {
            _map_bond_stereo(reference, p)
            for p in mappings
            if p[a] == a
            and p[b] == b
            and all(p[x] in left for x in left)
            and all(p[x] in right for x in right)
        }
    )


def _rigid_orientation(graph: StereoMolGraph, bond: Bond) -> RigidBond | None:
    """Assign one reference orientation for a class of equivalent bonds."""
    if graph.get_bond_stereo(bond) is not None:
        return None
    a, b, left, _ = _bond_sides(graph, bond)
    if len(left) < 2:
        return None

    first, second = graph.get_atom_stereo(a), graph.get_atom_stereo(b)
    if not isinstance(second, Tetrahedral):
        return None

    def neighbors(stereo: Tetrahedral, opposite: AtomId) -> tuple[OInt, ...]:
        for atoms in stereo._perm_atoms():
            if atoms[1] == opposite:
                return atoms[2:]
        raise ValueError(f"Could not order neighbors of atom {stereo.central_atom}")

    if isinstance(first, Tetrahedral):
        # View the tetrahedra from opposite ends of the bond.
        assert first.parity is not None and second.parity is not None
        left3, right3 = neighbors(first, b), neighbors(second, a)
        if first.parity == -1:
            left3 = left3[::-1]
        if second.parity == 1:
            right3 = right3[::-1]
        return RigidBond33((*left3, a, b, *right3), first.parity * second.parity)
    if len(left) == 2:
        right3 = neighbors(second, a)
        return RigidBond23((*left, a, b, *reversed(right3)), second.parity)
    return None


def external_symmetry_number(
    graph: StereoMolGraph,
    mappings: Iterable[Mapping[AtomId, AtomId]] | None = None,
    *,
    prune_automorphisms: bool = False,
) -> int:
    """Calculate the upper bound of the external symmetry number.

    With pruning, count the subgroup preserving the assigned rigid-bond
    orientations. Supplied mappings take precedence.
    """

    if any(stereo.parity is None for stereo in graph.stereo.values()):
        raise ValueError("Stereodescriptor parity has to be assigned")

    prune = prune_automorphisms and mappings is None
    permutations = list(_automorphisms(graph, mappings, prune))
    classes = bond_automorphism_classes(graph, permutations)
    rigid: list[RigidBond] = []
    for group in {frozenset(c) for c in classes.values()}:
        source, *targets = group
        reference = _rigid_orientation(graph, source)
        if reference is None:
            continue
        rigid.append(reference)
        a, b = source
        for target in targets:
            # Coupled rotations depend on the last matching orientation.
            if prune:
                mapping = _last_bond_automorphism(graph, source, target)
            else:
                mapping = next(
                    (p for p in reversed(permutations) if {p[a], p[b]} == target),
                    None,
                )
            if mapping is not None:
                rigid.append(_map_bond_stereo(reference, mapping))

    if prune:
        if rigid and permutations:
            permutations = _automorphism_generators(graph, extra_stereo=rigid)
        return _group_order(permutations)

    count = sum(
        all(_map_bond_stereo(s, p) in rigid for s in rigid) for p in permutations
    )
    if count == 0:
        raise RuntimeError("External symmetry number is zero, this should not happen")
    return count
