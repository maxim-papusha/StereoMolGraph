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


def atom_automorphism_classes(
    smg: StereoMolGraph,
    mappings: Iterable[Mapping[AtomId, AtomId]] | None = None,
    *,
    prune_automorphisms: bool = False,
) -> dict[AtomId, set[AtomId]]:
    """Return atoms grouped by orbit under stereo-preserving automorphisms.

    Enable pruning to use generators. Supplied mappings take precedence.
    """
    if mappings is None:
        mappings = (
            _automorphism_generators(smg)
            if prune_automorphisms
            else vf2pp_all_isomorphisms(smg, smg, stereo=True)
        )

    return get_automorphism_classes(
        smg.atoms,
        mappings,
        lambda atom, mapping: mapping[atom],
    )


def bond_automorphism_classes(
    smg: StereoMolGraph,
    mappings: Iterable[Mapping[AtomId, AtomId]] | None = None,
    *,
    prune_automorphisms: bool = False,
) -> dict[Bond, set[Bond]]:
    """Return bonds grouped by orbit under stereo-preserving automorphisms.

    Enable pruning to use generators. Supplied mappings take precedence.
    """
    if mappings is None:
        mappings = (
            _automorphism_generators(smg)
            if prune_automorphisms
            else vf2pp_all_isomorphisms(smg, smg, stereo=True)
        )

    classes = get_automorphism_classes(
        {bond for bond in smg.bonds},
        mappings,
        lambda bond, mapping: Bond(mapping[atom] for atom in bond),
    )

    return classes


def symmetry_number(
    graph: StereoMolGraph, atom_labels=None, *, prune_automorphisms: bool = False
) -> int:
    """Count stereo-preserving molecular automorphisms.

    With pruning, multiply stabilizer orbit sizes instead of enumerating matches.
    """
    if atom_labels is None and graph.atoms:
        atom_labels = color_refine_smg(graph)
    if not prune_automorphisms:
        labels = (atom_labels, atom_labels) if atom_labels is not None else None
        return sum(
            1
            for _ in vf2pp_all_isomorphisms(
                graph, graph, stereo=True, atom_labels=labels
            )
        )

    return _group_order(list(_automorphism_generators(graph, atom_labels=atom_labels)))


def _group_order(generators: Sequence[Mapping[AtomId, AtomId]]) -> int:
    """Multiply successive orbit sizes along the strong generators' base."""
    size = 1
    if generators:
        # Mapping insertion order is the search order of the strong generators.
        for atom in generators[0]:
            if any(perm[atom] != atom for perm in generators):
                size *= len(stabilizer_orbit([atom], generators))
                generators = [perm for perm in generators if perm[atom] == atom]
    return size


def _map_bond_stereo(stereo: RigidBond, mapping: Mapping[AtomId, AtomId]) -> RigidBond:
    return type(stereo)(
        atoms=tuple(mapping[a] if a is not None else None for a in stereo.atoms),
        parity=stereo.parity,
    )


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

    a1, a2 = bond

    nbrs1 = tuple(a for a in graph.bonded_to(a1) if a != a2)
    nbrs2 = tuple(a for a in graph.bonded_to(a2) if a != a1)

    if len(nbrs1) == 0 or len(nbrs2) == 0:
        return 1

    if len(nbrs1) > len(nbrs2):
        a1, a2 = a2, a1
        nbrs1, nbrs2 = nbrs2, nbrs1

    if len(nbrs1) == 3 and len(nbrs2) == 3:
        s = RigidBond33(atoms=(*nbrs1, a1, a2, *nbrs2), parity=1)
    elif len(nbrs1) == 2 and len(nbrs2) == 3:
        s = RigidBond23(atoms=(*nbrs1, a1, a2, *nbrs2), parity=1)
    elif len(nbrs1) == 1 and len(nbrs2) == 3:
        s = RigidBond13(atoms=(*nbrs1, a1, a2, *nbrs2), parity=1)
    elif len(nbrs1) == 2 and len(nbrs2) == 2:
        s = PlanarBond(atoms=(*nbrs1, a1, a2, *nbrs2), parity=0)
    elif len(nbrs1) == 1 and len(nbrs2) == 2:
        s = RigidBond12(atoms=(*nbrs1, a1, a2, *nbrs2), parity=0)
    else:
        raise NotImplementedError(
            "Bonds with more than 3 substituents are not supported"
        )

    if mappings is None and prune_automorphisms:
        # Filtering whole-molecule generators would miss products that fix
        # both ends. Distinct labels generate the endpoint stabilizer directly.
        labels = label_hash(graph)
        positions = {atom: i for i, atom in enumerate(graph.atoms)}
        marker = int(labels.max()) + 1
        labels[positions[a1]], labels[positions[a2]] = marker, marker + 1
        generators = list(_automorphism_generators(graph, atom_labels=labels))
        orbit = {s}
        pending = [s]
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
    unique_reorderings: set[RigidBond] = set()

    for mapping in mappings:
        if mapping[a1] != a1 or mapping[a2] != a2:
            continue
        map_nrbrs1 = tuple(mapping[nbr] for nbr in nbrs1)
        map_nrbrs2 = tuple(mapping[nbr] for nbr in nbrs2)

        if any(map_nrbr not in nbrs1 for map_nrbr in map_nrbrs1) or any(
            map_nrbr not in nbrs2 for map_nrbr in map_nrbrs2
        ):
            continue

        reordering = type(s)(atoms=(*map_nrbrs1, a1, a2, *map_nrbrs2), parity=1)
        unique_reorderings.add(reordering)

    return len(unique_reorderings)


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
    if mappings is None:
        mappings = (
            _automorphism_generators(graph)
            if prune
            else vf2pp_all_isomorphisms(graph, graph, stereo=True)
        )
    permutations = list(mappings)
    bond_eq_classes = bond_automorphism_classes(graph, permutations)

    def ordered_tetrahedral_neighbors(
        stereo: Tetrahedral,
        bonded_atom: AtomId,
        *,
        is_left: bool,
    ) -> tuple[OInt, OInt, OInt]:
        for permuted_atoms in stereo._perm_atoms():
            if permuted_atoms[1] != bonded_atom:
                continue

            ordered_neighbors = (
                permuted_atoms[2],
                permuted_atoms[3],
                permuted_atoms[4],
            )
            if (is_left and stereo.parity == 1) or (
                not is_left and stereo.parity == -1
            ):
                return ordered_neighbors

            return (
                ordered_neighbors[2],
                ordered_neighbors[1],
                ordered_neighbors[0],
            )

        raise ValueError(
            f"Could not order tetrahedral neighbors for atom {stereo.central_atom}"
        )

    rigid_bonds: dict[Bond, RigidBond] = {}

    # 1. Loop over bond equivalence classes
    for eq_cls in {frozenset(eq_cls) for eq_cls in bond_eq_classes.values()}:
        eq_bonds = tuple(eq_cls)
        eq_cls_iterator = iter(eq_bonds)

        # a. Atoms a1, a2 in the first bond of the equivalence class
        a1, a2 = next(eq_cls_iterator)

        # b. If there is already bond stereochemistry, skip this equivalence class
        if graph.get_bond_stereo({a1, a2}) is not None:
            continue

        # c. Determine the neighbors external to the bond
        nbrs1 = tuple(a for a in graph.bonded_to(a1) if a != a2)
        nbrs2 = tuple(a for a in graph.bonded_to(a2) if a != a1)
        if len(nbrs1) > len(nbrs2):
            a1, a2 = a2, a1
            nbrs1, nbrs2 = nbrs2, nbrs1

        if len(nbrs1) < 2:
            continue

        # d. Get the stereochemistry of the atoms
        stereo1 = graph.get_atom_stereo(a1)
        stereo2 = graph.get_atom_stereo(a2)
        hb: RigidBond | None = None

        # e. Assign RigidBond33 for two tetrahedral atoms
        if isinstance(stereo1, Tetrahedral) and isinstance(stereo2, Tetrahedral):
            assert stereo1.parity is not None and stereo2.parity is not None
            parity = stereo1.parity * stereo2.parity

            # i. Form RigidBond33, ordering external neighbors consistently
            #    with the tetrahedral stereochemistry
            left3 = ordered_tetrahedral_neighbors(stereo1, a2, is_left=True)
            right3 = ordered_tetrahedral_neighbors(stereo2, a1, is_left=False)
            hb = RigidBond33(atoms=(*left3, a1, a2, *right3), parity=parity)

        # f. Assign RigidBond23 for an sp2 and a tetrahedral atom
        elif len(nbrs1) == 2 and isinstance(stereo2, Tetrahedral):
            # i. Get the right neighbors in an order consistent with their parity
            # (Reverse the order of the external neighbors since the parity is opposite)
            right5 = next(
                (a1, a2, *reversed(p[2:])) for p in stereo2._perm_atoms() if p[1] == a1
            )
            # i. If both external neighbors of a1 have orbits of length 2
            hb = RigidBond23(atoms=(*nbrs1, *right5), parity=stereo2.parity)

        if hb is None:
            continue

        source = hb.bond
        rigid_bonds[source] = hb
        for eq_bond in eq_cls_iterator:
            # The exhaustive algorithm retains the last orientation assigned
            # to each equivalent bond, which matters for coupled rotations.
            if prune:
                mapping = _last_bond_automorphism(graph, source, eq_bond)
                rigid_bonds[eq_bond] = _map_bond_stereo(hb, mapping)
            else:
                for mapping in reversed(permutations):
                    if frozenset((mapping[a1], mapping[a2])) == eq_bond:
                        rigid_bonds[eq_bond] = _map_bond_stereo(hb, mapping)
                        break

    if prune:
        if not rigid_bonds or not permutations:
            return _group_order(permutations)
        constrained = _automorphism_generators(graph, extra_stereo=rigid_bonds.values())
        return _group_order(list(constrained))

    ext_sym_num = sum(
        all(
            _map_bond_stereo(hb, mapping) in rigid_bonds.values()
            for hb in rigid_bonds.values()
        )
        for mapping in permutations
    )
    if ext_sym_num == 0:
        raise RuntimeError("External symmetry number is zero, this should not happen")
    return ext_sym_num
