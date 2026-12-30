from __future__ import annotations

import itertools
from collections import defaultdict
from functools import cache
from typing import TYPE_CHECKING, Literal, cast

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Callable, Collection, Iterator
    from typing import TypeVar

    from stereomolgraph.graphs import (
        CondensedReactionGraph,
        MolGraph,
        StereoCondensedReactionGraph,
        StereoMolGraph,
    )
    from stereomolgraph.stereodescriptors import AtomStereo, BondStereo, Stereo

    S = TypeVar("S", bound=Stereo)
    AS = TypeVar("AS", bound=AtomStereo)
    BS = TypeVar("BS", bound=BondStereo)
    N = TypeVar("N", bound=int)


def _numpy_int_tuple_hash(
    arr: np.ndarray[tuple[int, ...], np.dtype[np.int64]],
    out: None | np.ndarray[tuple[Literal[1], ...], np.dtype[np.int64]] = None,
) -> np.ndarray:
    """Hash integer tuples along the last axis using signed 64-bit arithmetic."""
    with np.errstate(over="ignore"):
        length = arr.shape[-1]
        single = arr.ndim == 1
        if out is not None:
            output = out
            output.fill(0x345678)
        elif single:
            output = np.int64(0x345678)
        else:
            output = np.full(arr.shape[:-1], 0x345678, dtype=np.int64)

        mult = 1000003
        for idx in range(length):
            output ^= arr[idx] if single else arr[..., idx]
            output *= mult
            mult += 82518 + 2 * (length - idx)

        output += 97531
        return np.asarray(output)


def numpy_int_multiset_hash(
    arr: np.ndarray[tuple[int, ...], np.dtype[np.int64]],
    out: None | np.ndarray[tuple[Literal[1], ...], np.dtype[np.int64]] = None,
) -> np.ndarray:
    """
    Hash function for a multiset (order-independent with duplicates) of integers.
    Works by sorting the elements and then applying the tuple hashing function.
    """
    sorted_arr = np.sort(arr, axis=-1)
    return _numpy_int_tuple_hash(sorted_arr, out)


def label_hash(
    mg: MolGraph,
    atom_labels: Collection[str] = ("atom_type",),
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    """Generate deterministic labels from integer atom attributes.

    :param mg: MolGraph object containing the atoms.
    :param atom_labels: Attribute names to hash. Values must fit in a signed
        64-bit integer. Missing values and ``None`` are distinct from zero.
    """
    if atom_labels == ("atom_type",):
        return np.array(mg.atom_types, dtype=np.int64)

    labels = frozenset(atom_labels)
    # Pair each value with a presence flag so no integer is reserved for None.
    values = np.zeros((mg.n_atoms, 2 * len(labels)), dtype=np.int64)
    for column, name in enumerate(sorted(labels)):
        for row, atom in enumerate(mg.atoms):
            value = mg.get_atom_attribute(atom, name)
            if value is None:
                continue
            if not isinstance(value, (int, np.integer)):
                raise TypeError(f"Atom label {name!r} must be an integer")
            values[row, 2 * column] = 1
            values[row, 2 * column + 1] = int(value)
    return _numpy_int_tuple_hash(values)


def circular_generator(
    mg: MolGraph,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> Iterator[np.ndarray[tuple[int], np.dtype[np.int64]]]:
    """Yield atom labels at each round of connectivity refinement (1-WL).

    Optional initial labels must follow graph atom order. The input array
    is copied so independent refinements can reuse the same labels.
    """
    n_atoms = len(mg.atoms)
    if atom_labels is not None:
        assert len(atom_labels) == n_atoms
        atom_labels = atom_labels.copy()

    atom_hash = label_hash(mg, ("atom_type",)) if atom_labels is None else atom_labels
    atom_hash_view = atom_hash.view()
    atom_hash_view.setflags(write=False)
    yield atom_hash_view

    prev_atom_hash = np.zeros_like(atom_hash, dtype=np.int64)

    if n_atoms == 0:
        return

    arr_id_dict, id_arr_dict = {}, {}
    for id, atom in enumerate(mg.atoms):
        arr_id_dict[atom] = id
        id_arr_dict[id] = atom

    bonded_lst = [
        (id, [arr_id_dict[a] for a in mg.bonded_to(atom)])
        for atom, id in arr_id_dict.items()
    ]

    bonded_lst.sort(key=lambda x: len(x[1]))

    id_nbrs_tuple_list = []
    for n_nbrs, group in itertools.groupby(bonded_lst, key=lambda x: len(x[1])):
        if n_nbrs == 0:
            continue  # Skip aggregation if no neighbors

        group = list(group)
        ids_lst, nbrs_lists = [], []
        for id, nbrs in group:
            ids_lst.append(id)
            nbrs_lists.append(nbrs)

        ids = np.array(ids_lst, dtype=np.int16)
        nbrs = np.array(nbrs_lists, dtype=np.int16)
        id_nbrs_tuple_list.append((ids, nbrs))

    max_ids = max((len(ids) for ids, _ in id_nbrs_tuple_list), default=0)
    hash_pair = np.empty((max_ids, 2), dtype=np.int64)
    for _ in itertools.repeat(None):
        prev_atom_hash[:] = atom_hash[:]
        for ids, nbrs in id_nbrs_tuple_list:
            # Compute the new hash for each atom based on its neighbors
            atom_hash[ids] = numpy_int_multiset_hash(prev_atom_hash[nbrs])
            hash_pair_view = hash_pair[: len(ids)]
            hash_pair_view[:, 0] = atom_hash[ids]
            hash_pair_view[:, 1] = prev_atom_hash[ids]
            atom_hash[ids] = _numpy_int_tuple_hash(hash_pair_view, out=atom_hash[ids])
        atom_hash_view = atom_hash.view()
        atom_hash_view.setflags(write=False)
        yield atom_hash_view


@cache
def _bond_type_label(cls: type) -> np.int64:
    """Distinguish types with the same permutations, e.g. PlanarBond and AtropBond."""
    name = f"{cls.__module__}.{cls.__qualname__}"
    return _numpy_int_tuple_hash(np.fromiter(map(ord, name), dtype=np.int64))[()]


def circular_stereo_generator(
    smg: StereoMolGraph,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
    *,
    include_placeholder_stereo: bool = True,
) -> Iterator[np.ndarray[tuple[int], np.dtype[np.int64]]]:
    """Run the Stereochemistry-Aware Circular Algorithm for StereoMolGraph.

    Atom stereo contributes from radius one. Bond stereo, including its type,
    contributes from radius two, when both ends' ligands are in reach.

    :param include_placeholder_stereo: Keep descriptors with ``None`` ligand
        placeholders, as in ``StereoMolGraph.subgraph``. Set to false for lookup
        against fragments that omit these descriptors.

    See :cite:`papusha2026circular`.
    """

    n_atoms = len(smg.atoms)
    if atom_labels is not None:
        assert len(atom_labels) == n_atoms

    init_atom_hash = (
        label_hash(smg, ("atom_type",)) if atom_labels is None else atom_labels
    )
    atom_hash = np.append(init_atom_hash, 0)  # 0 for "None" in Stereo.atoms

    atom_hash_view = atom_hash[:-1].view()
    atom_hash_view.setflags(write=False)
    yield atom_hash_view

    if len(smg.bonds) == 0:
        while True:
            atom_hash_view = atom_hash[:-1].view()
            atom_hash_view.setflags(write=False)
            yield atom_hash_view

    prev_atom_hash = np.zeros_like(atom_hash, dtype=np.int64)

    arr_id_dict, id_arr_dict = {}, {}
    stereo_hash_pointer = {}
    for id, atom in enumerate(smg.atoms):
        arr_id_dict[atom] = id
        id_arr_dict[id] = atom
        stereo_hash_pointer[id] = []  # arr_id: list[stereo_pointer]

    arr_id_dict[None] = -1
    id_arr_dict[-1] = None

    grouped_atom_stereo: dict = defaultdict(list)
    atoms_with_atom_stereo: set[int] = set()

    grouped_bond_stereo: dict = defaultdict(list)

    as_atoms = []
    as_perm_atoms = []
    as_nbr_atoms = []

    bs_perm_atoms = []

    # i: arrays to store intermediate values.
    # Avoids additional memory allocation.
    i_a_perm_nbrs = []
    i_a_perm = []
    i_a = []

    i_b_perm = []
    i_b = []

    for atom, stereo in smg.atom_stereo.items():
        if not include_placeholder_stereo and None in stereo.atoms:
            continue
        if stereo.parity is not None:
            nbr_atoms = (
                stereo.atoms if stereo.parity != -1 else stereo._inverted_atoms()  # type: ignore
            )

            grouped_atom_stereo[stereo.PERMUTATION_GROUP].append((atom, nbr_atoms))

            atoms_with_atom_stereo.add(atom)

    for bond, stereo in smg.bond_stereo.items():
        if not include_placeholder_stereo and None in stereo.atoms:
            continue
        if stereo.parity is not None:
            nbr_atoms = (
                stereo.atoms if stereo.parity != -1 else stereo._inverted_atoms()  # type: ignore
            )

            key = (type(stereo), stereo.PERMUTATION_GROUP)
            grouped_bond_stereo[key].append((bond, nbr_atoms))

    atoms_without_atom_stereo = set(smg.atoms) - atoms_with_atom_stereo

    # Atoms without an atom-stereo descriptor have no stereo: their neighbors
    # form an unordered multiset, hashed directly instead of enumerating the
    # full permutation group (infeasible for high coordination). Atoms with the
    # same number of neighbors are grouped for vectorized multiset hashing.
    no_stereo_by_degree = defaultdict(list)
    for atom in atoms_without_atom_stereo:
        nbrs = [arr_id_dict[a] for a in smg.bonded_to(atom)]
        if nbrs:
            no_stereo_by_degree[len(nbrs)].append((arr_id_dict[atom], nbrs))

    no_stereo_atoms = []
    no_stereo_nbrs = []
    for nbrs_lst in no_stereo_by_degree.values():
        no_stereo_atoms.append(np.array([a for a, _ in nbrs_lst], dtype=np.int16))
        no_stereo_nbrs.append(np.array([n for _, n in nbrs_lst], dtype=np.int16))

    # atom_stereo
    for perm_group, atom_nbr_atoms_list_tup in grouped_atom_stereo.items():
        atom_arr_ids = np.array(
            [arr_id_dict[atom] for atom, _ in atom_nbr_atoms_list_tup],
            dtype=np.int16,
        )
        as_atoms.append(atom_arr_ids)

        nbr_atoms = np.array(
            [
                [arr_id_dict[a] for a in nbr_lst]
                for _atom, nbr_lst in atom_nbr_atoms_list_tup
            ],
            dtype=np.int16,
        )

        as_nbr_atoms.append(nbr_atoms)

        perm_group = np.array(perm_group, dtype=np.int8)
        perm_atoms = nbr_atoms[..., perm_group]
        as_perm_atoms.append(perm_atoms)

        # intermediate arrays
        a_perm_nbrs = np.zeros(perm_atoms.shape, dtype=np.int64)
        i_a_perm_nbrs.append(a_perm_nbrs)
        i_a_perm.append(np.zeros(a_perm_nbrs.shape[0:2], dtype=np.int64))
        i_atom_stereo = np.zeros(a_perm_nbrs.shape[0:1], dtype=np.int64)
        i_a.append(i_atom_stereo)

        for stereo_id, atom_arr_id in enumerate(atom_arr_ids):
            stereo_hash_pointer[atom_arr_id].append(
                i_atom_stereo[stereo_id : stereo_id + 1]
            )
            # by reference

    # no_stereo atoms: one direct multiset-hash descriptor each
    i_no_stereo = []
    no_stereo_pairs = []
    for atom_arr_ids in no_stereo_atoms:
        i_atom_stereo = np.zeros((len(atom_arr_ids),), dtype=np.int64)
        i_no_stereo.append(i_atom_stereo)
        no_stereo_pairs.append(np.empty((len(atom_arr_ids), 2), dtype=np.int64))
        for stereo_id, atom_arr_id in enumerate(atom_arr_ids):
            stereo_hash_pointer[atom_arr_id].append(
                i_atom_stereo[stereo_id : stereo_id + 1]
            )
            # by reference

    # bond_stereo
    for (cls, perm_group), atom_nbr_atoms_list_tup in grouped_bond_stereo.items():
        atom_arr_ids = np.array(
            [
                [arr_id_dict[atom] for atom in bond]
                for bond, _ in atom_nbr_atoms_list_tup
            ],
            dtype=np.int16,
        )
        nbr_atoms = np.array(
            [
                [arr_id_dict[a] for a in nbr_lst]
                for _atom, nbr_lst in atom_nbr_atoms_list_tup
            ],
            dtype=np.int16,
        )

        arr_perm_group = np.array(perm_group, dtype=np.int8)
        perm_atoms = nbr_atoms[..., arr_perm_group]
        bs_perm_atoms.append(perm_atoms)

        # Keep the type separate from the unordered permutation hashes.
        b_perm = np.empty((len(atom_arr_ids), len(perm_group) + 1), dtype=np.int64)
        b_perm[:, 0] = _bond_type_label(cls)
        i_b_perm.append(b_perm)
        i_bond_stereo = np.empty(len(atom_arr_ids), dtype=np.int64)
        i_b.append(i_bond_stereo)

        for stereo_id, (atom_arr_id1, atom_arr_id2) in enumerate(atom_arr_ids):
            stereo_hash_pointer[atom_arr_id1].append(
                i_bond_stereo[stereo_id : stereo_id + 1]
            )
            stereo_hash_pointer[atom_arr_id2].append(
                i_bond_stereo[stereo_id : stereo_id + 1]
            )
        # by reference

    i_atoms_with_n_stereo = []  # atoms, i_stereo, group

    pntr = sorted(
        ((id, ptr) for id, ptr in stereo_hash_pointer.items() if ptr),
        key=lambda x: len(x[1]),
    )

    for key, group in itertools.groupby(pntr, key=lambda x: len(x[1])):
        group = list(group)

        ids = []
        pntr_groups = []
        for id, ptrs in group:
            ids.append(id)
            pntr_groups.append(ptrs)

        atoms = np.array(ids, dtype=np.int16)
        i_hash = np.empty((len(pntr_groups), key), dtype=np.int64)
        i_atoms_with_n_stereo.append((atoms, i_hash, pntr_groups))

    for radius in itertools.count(1):
        # atom stereo
        for perm_atoms, a_perm_nbrs, a_perm, a in zip(
            as_perm_atoms, i_a_perm_nbrs, i_a_perm, i_a
        ):
            _numpy_int_tuple_hash(atom_hash[perm_atoms], out=a_perm)
            numpy_int_multiset_hash(a_perm, out=a)

        # no_stereo atoms
        for ids, nbrs, pair, d in zip(
            no_stereo_atoms, no_stereo_nbrs, no_stereo_pairs, i_no_stereo
        ):
            # Use the same tuple order as circular_generator.
            numpy_int_multiset_hash(atom_hash[nbrs], out=pair[:, 0])
            pair[:, 1] = atom_hash[ids]
            _numpy_int_tuple_hash(pair, out=d)

        # Bond descriptors reach two bonds away, so they use radius i - 2.
        if radius > 1:
            for perm_atoms, b_perm, b in zip(bs_perm_atoms, i_b_perm, i_b):
                _numpy_int_tuple_hash(prev_atom_hash[perm_atoms], out=b_perm[:, 1:])
                b_perm[:, 1:].sort(axis=1)
                _numpy_int_tuple_hash(b_perm, out=b)

        # Save radius i - 1 before writing any group of new atom colors.
        if i_b:
            prev_atom_hash[:] = atom_hash
        for (
            atoms,
            i_stereo,
            ptr_lsts,
        ) in i_atoms_with_n_stereo:  # atoms, i_stereo, group
            # The first entry is always the atom term. At radius one even the
            # number of incident bond descriptors must stay out of the key.
            if radius == 1:
                i_stereo = i_stereo[:, :1]
                i_stereo[:, 0] = [ptrs[0].item() for ptrs in ptr_lsts]
            else:
                i_stereo[:] = np.asarray(
                    [[ptr.item() for ptr in ptr_list] for ptr_list in ptr_lsts]
                )
            atom_hash[atoms] = numpy_int_multiset_hash(i_stereo)
        atom_hash_view = atom_hash[:-1].view()
        atom_hash_view.setflags(write=False)
        assert n_atoms == len(atom_hash_view)
        yield atom_hash_view


def _reaction_generator(
    graph: CondensedReactionGraph,
    generator: Callable,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
    max_iter: int | None = None,
) -> Iterator[np.ndarray[tuple[int], np.dtype[np.int64]]]:
    if atom_labels is None:
        atom_labels = label_hash(graph)

    if hasattr(graph, "atom_stereo_changes") and hasattr(graph, "bond_stereo_changes"):
        ts = cast("StereoCondensedReactionGraph", graph).ts(
            infer_non_fleeting_stereo=False
        )
    else:
        ts = graph.ts()

    n_atoms = graph.n_atoms
    reactant = graph.reactant()
    product = graph.product()
    assert n_atoms == reactant.n_atoms
    assert n_atoms == product.n_atoms
    assert n_atoms == ts.n_atoms
    color_iters = [
        generator(reactant, atom_labels=atom_labels),
        generator(product, atom_labels=atom_labels),
        generator(ts, atom_labels=atom_labels),
    ]

    stacked: np.ndarray | None = None
    hash_buf: np.ndarray | None = None

    counter = itertools.count(1, 1) if max_iter is None else range(max_iter + 1)
    for _ in counter:
        for axis, it in enumerate(color_iters):
            color = next(it)
            assert len(color) == n_atoms, (
                f"len(color): {len(color)}, n_atoms: {n_atoms}, axis: {axis}"
            )
            if stacked is None:
                stacked = np.empty((*color.shape, 3), dtype=np.int64)
                hash_buf = np.empty(color.shape, dtype=np.int64)
            np.copyto(stacked[..., axis], color)

        assert stacked is not None and hash_buf is not None
        hashed = _numpy_int_tuple_hash(stacked, out=hash_buf)
        hash_view = hashed.view()
        hash_view.setflags(write=False)
        assert len(hash_view) == n_atoms
        yield hash_view


def reaction_circular_generator(
    graph: CondensedReactionGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> Iterator[np.ndarray[tuple[int], np.dtype[np.int64]]]:
    return _reaction_generator(
        graph=graph,
        generator=circular_generator,
        atom_labels=atom_labels,
        max_iter=max_iter,
    )


def reaction_circular_stereo_generator(
    graph: StereoCondensedReactionGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> Iterator[np.ndarray[tuple[int], np.dtype[np.int64]]]:
    return _reaction_generator(
        graph=graph,
        generator=circular_stereo_generator,
        atom_labels=atom_labels,
        max_iter=max_iter,
    )


def _color_refine(
    graph: MolGraph,
    generator: Callable,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
    *,
    has_bond_stereo: bool = False,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    sm_generator = generator(graph, atom_labels=atom_labels)

    n_atoms = graph.n_atoms

    atom_hash = next(sm_generator)
    n_atom_classes = np.unique(atom_hash).shape[0]

    # Bond descriptors read colors from two rounds back. Even if every atom
    # is distinct, the latest ligand colors still need to reach the bond.
    required_stable_rounds = 2 if has_bond_stereo else 1
    stable_rounds = 0
    counter = itertools.count(1, 1) if max_iter is None else range(max_iter + 1)
    for _ in counter:
        atom_hash = next(sm_generator)
        new_n_classes = np.unique(atom_hash).shape[0]
        if new_n_classes < n_atom_classes:
            raise RuntimeError("Number of atom classes decreased.")
        elif new_n_classes > n_atoms:
            raise RuntimeError(
                "Number of atom classes exceeded number of atoms."
                f"n_classes: {new_n_classes} and n_atoms: {n_atoms}, "
                f"old_classes{n_atom_classes}"
            )
        stable_rounds = stable_rounds + 1 if new_n_classes == n_atom_classes else 0
        if stable_rounds == required_stable_rounds:
            break
        if new_n_classes == n_atoms and not has_bond_stereo:
            break
        n_atom_classes = new_n_classes

    return atom_hash


def color_refine_mg(
    graph: MolGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    return _color_refine(
        graph=graph,
        generator=circular_generator,
        max_iter=max_iter,
        atom_labels=atom_labels,
    )


def color_refine_smg(
    graph: StereoMolGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    return _color_refine(
        graph=graph,
        generator=circular_stereo_generator,
        max_iter=max_iter,
        atom_labels=atom_labels,
        has_bond_stereo=any(s.parity is not None for s in graph.bond_stereo.values()),
    )


def color_refine_crg(
    graph: CondensedReactionGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    return _color_refine(
        graph=graph,
        generator=reaction_circular_generator,
        max_iter=max_iter,
        atom_labels=atom_labels,
    )


def color_refine_scrg(
    graph: StereoCondensedReactionGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    has_bond_stereo = any(s.parity is not None for s in graph.bond_stereo.values())
    has_bond_change = any(
        s is not None and s.parity is not None
        for changes in graph.bond_stereo_changes.values()
        for s in changes.values()
    )
    return _color_refine(
        graph=graph,
        generator=reaction_circular_stereo_generator,
        max_iter=max_iter,
        atom_labels=atom_labels,
        has_bond_stereo=has_bond_stereo or has_bond_change,
    )


def color_refine_hash_mg(graph: MolGraph) -> int:
    """Color-refined hash for plain `MolGraph` objects."""
    initial_color_array = np.array(graph.atom_types, dtype=np.int64)
    color_array = color_refine_mg(graph, atom_labels=initial_color_array)
    return int(numpy_int_multiset_hash(color_array))


def color_refine_hash_smg(graph: StereoMolGraph) -> int:
    """Color-refined hash for `StereoMolGraph` objects.

    Drops the extra sentinel slot the stereo generator appends.
    """
    initial_color_array = np.array(graph.atom_types, dtype=np.int64)
    color_array = color_refine_smg(graph, atom_labels=initial_color_array)
    return int(numpy_int_multiset_hash(color_array))


def color_refine_hash_crg(graph: CondensedReactionGraph) -> int:
    """Color-refined hash for `CondensedReactionGraph` objects."""
    color_array = color_refine_crg(graph)
    return int(numpy_int_multiset_hash(color_array))


def color_refine_hash_scrg(graph: StereoCondensedReactionGraph) -> int:
    """Color-refined hash for `StereoCondensedReactionGraph` objects."""
    color_array = color_refine_scrg(graph)
    return int(numpy_int_multiset_hash(color_array))


def modulo_fold(vec: np.ndarray, n_bits: int = 1024, count: bool = True) -> np.ndarray:
    idx = np.mod(vec, n_bits)
    fp = np.zeros(n_bits, dtype=np.uint32)
    if count:
        np.add.at(fp, idx, 1)
    else:
        fp[idx] = 1

    return fp


def _incident_bond_sets(graph: MolGraph) -> dict[int, frozenset[int]]:
    """At radius one, each center covers exactly its incident bonds."""
    incident: dict[int, set[int]] = {atom: set() for atom in graph.atoms}
    for index, bond in enumerate(graph.bonds):
        for atom in bond:
            incident[atom].add(index)
    return {atom: frozenset(bonds) for atom, bonds in incident.items()}


def _circular_fingerprint(
    graph: MolGraph,
    gen: Iterator[np.ndarray],
    radius: int,
    *,
    include_radius_zero: bool,
    n_bits: int | None,
    count: bool,
    accumulate: bool,
    include_hydrogens: bool,
    deduplicate_bond_sets: bool,
) -> np.ndarray:
    """Collect each requested radius before folding the identifiers."""
    if radius < 0:
        raise ValueError("radius must be nonnegative")
    if n_bits is not None and n_bits < 0:
        raise ValueError("n_bits must be nonnegative or None")

    # Isolated atoms retain their initial label at every refinement step.
    centers = [
        index
        for index, (atom, element) in enumerate(zip(graph.atoms, graph.atom_types))
        if (include_hydrogens or element != 1)
        and (include_radius_zero or graph.bonded_to(atom))
    ]
    if deduplicate_bond_sets:
        neighbors = graph.neighbors
        atoms = tuple(graph.atoms)
        environments = _incident_bond_sets(graph)
        # Isolated atoms have no positive-radius bond environment.
        seen: set[frozenset[int]] = {frozenset()}

    layers = []
    for r, colors in zip(range(radius + 1), gen):
        if r == 0 and not include_radius_zero:
            continue
        keep = accumulate or r == radius
        if not deduplicate_bond_sets or r == 0:
            if keep:
                layers.append(colors[centers])
            continue

        if r > 1:
            environments = {
                atom: environments[atom].union(*(environments[n] for n in adjacent))
                for atom, adjacent in neighbors.items()
            }
        if not keep:
            # Earlier radii take precedence even when only the last is requested.
            seen.update(environments[atoms[index]] for index in centers)
            continue

        minima: dict[frozenset[int], np.int64] = {}
        for index in centers:
            bonds = environments[atoms[index]]
            if bonds in seen:
                continue
            if bonds not in minima or colors[index] < minima[bonds]:
                minima[bonds] = colors[index]
        seen.update(minima)
        layers.append(np.fromiter(minima.values(), dtype=np.int64))

    fp = np.concatenate(layers) if layers else np.empty(0, dtype=np.int64)
    if n_bits:
        return modulo_fold(fp, n_bits, count=count)
    if count:
        return fp
    try:
        return np.unique(fp, sorted=False)
    except TypeError:  # NumPy < 2.3 has no sorted keyword.
        return np.unique(fp)


def circular_fingerprint(
    graph: MolGraph,
    radius: int = 3,
    n_bits: int | None = 2048,
    count: bool = True,
    accumulate: bool = True,
    include_hydrogens: bool = False,
    *,
    deduplicate_bond_sets: bool = False,
) -> np.ndarray:
    """Build a 1-WL circular fingerprint for a molecular graph.

    :param graph: Molecular graph to fingerprint.
    :param radius: Maximum bond radius to include. Radius zero uses atom types.
    :param n_bits: Length of the folded fingerprint. Use ``0`` or ``None`` to
        return unfolded identifiers.
    :param count: Count occurrences instead of recording presence. Unfolded
        output repeats identifiers for counts and returns unique IDs for presence.
    :param accumulate: Include all radii up to ``radius`` or only the final radius
        if false.
    :param include_hydrogens: Include hydrogen-centered environments. Hydrogens
        can belong to the environment of any center.
    :param deduplicate_bond_sets: Apply ECFP-style duplicate structure removal
        before folding. Each nonempty set of covered bonds contributes the
        smallest unfolded identifier at its first radius only. Earlier radii
        are checked even with ``accumulate=False``. Radius zero is unchanged.
        Bonds to explicit hydrogens count even when H centers are excluded.
    """
    return _circular_fingerprint(
        graph,
        circular_generator(graph),
        radius,
        include_radius_zero=True,
        n_bits=n_bits,
        count=count,
        accumulate=accumulate,
        include_hydrogens=include_hydrogens,
        deduplicate_bond_sets=deduplicate_bond_sets,
    )


def circular_stereo_fingerprint(
    graph: StereoMolGraph,
    radius: int = 3,
    n_bits: int | None = 2048,
    count: bool = True,
    accumulate: bool = True,
    include_hydrogens: bool = False,
    *,
    deduplicate_bond_sets: bool = False,
    include_placeholder_stereo: bool = True,
) -> np.ndarray:
    """Build a circular stereo fingerprint starting at bond radius one.

    Options follow :func:`circular_fingerprint`. Set ``deduplicate_bond_sets=True``
    to apply ECFP-style duplicate structure removal across radii before folding.
    Initial atom labels seed refinement but are excluded from both unfolded
    and modulo-folded fingerprints. Isolated atoms never refine and contribute
    no identifiers. Radius zero returns an empty array or an all-zero vector.

    :param include_placeholder_stereo: Keep atom and bond descriptors with
        ``None`` ligands. See :func:`circular_stereo_generator`.
    """
    return _circular_fingerprint(
        graph,
        circular_stereo_generator(
            graph, include_placeholder_stereo=include_placeholder_stereo
        ),
        radius,
        include_radius_zero=False,
        n_bits=n_bits,
        count=count,
        accumulate=accumulate,
        include_hydrogens=include_hydrogens,
        deduplicate_bond_sets=deduplicate_bond_sets,
    )
