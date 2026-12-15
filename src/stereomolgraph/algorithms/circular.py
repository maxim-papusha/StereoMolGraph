from __future__ import annotations

import itertools
from collections import defaultdict, deque
from typing import TYPE_CHECKING, cast

import numpy as np

from stereomolgraph.stereodescriptors import Allene

if TYPE_CHECKING:
    from collections.abc import Callable, Collection, Iterable, Iterator, Sequence
    from typing import Literal, TypeVar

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
    """
    Mimics the python SipHash hashing function for tuples of integers
    with numpy int64 arrays.

    def SipHash(arr_slice):
        h = 0x345678
        mult = 1000003
        length = len(arr_slice)
        for i in range(1, length + 1):
            h = (h ^ arr_slice[i-1]) * mult
            mult += 82520 + 2 * (length - i)
        return h + 97531
    """
    # overflow is an expected behavior in this case
    with np.errstate(over="ignore"):
        arr_shape = arr.shape
        length = arr_shape[-1]
        if out is None:
            output = np.full(arr_shape[:-1], 0x345678, dtype=np.int64)
        else:
            output = out
            output.fill(0x345678)

        n = 82518 + 2 * length
        m = range(n, n - 2 * (length - 1), -2)
        mults = itertools.accumulate(m, initial=1000003)

        for idx, mult in enumerate(mults):
            output ^= arr[..., idx]
            output *= mult

        output += 97531
        return output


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
    """Generates a hash for each atom based on choosen attributes.

    :param mg: MolGraph object containing the atoms.
    :param atom_labels: Iterable of attribute names to use for hashing.
    """
    if atom_labels == ("atom_type",):
        atom_hash = mg.atom_types
    else:
        atom_hash = [
            hash(
                frozenset(
                    (attr, mg.get_atom_attribute(atom, attr)) for attr in atom_labels
                )
            )
            for atom in mg.atoms
        ]
    return np.array(atom_hash, dtype=np.int64)


def circular_generator(
    mg: MolGraph,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> Iterator[np.ndarray[tuple[int], np.dtype[np.int64]]]:
    """Color refinement algorithm for MolGraph.

    This algorithm refines the atom coloring based on their connectivity.
    Identical to the Weisfeiler-Lehman (1-WL) algorithm.

    :param mg: MolGraph object containing the atoms and their connectivity.
    :param max_iter: Maximum number of iterations for refinement.
        Default is None, which means it will run until convergence."""
    n_atoms = len(mg.atoms)
    if atom_labels is not None:
        assert len(atom_labels) == n_atoms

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


def circular_stereo_generator(
    smg: StereoMolGraph,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> Iterator[np.ndarray[tuple[int], np.dtype[np.int64]]]:
    """Run the Circular Stereo Algorithm for StereoMolGraph.

    Allene centers use ordinary bonded-neighbor colors at every radius.
    Their stereo descriptor enters at radius two because its ligands are
    two bonds away.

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
    allene_stereo = []
    atoms_with_atom_stereo: set[int] = set()
    atoms_with_bond_stereo: set[int] = set()

    grouped_bond_stereo: dict = defaultdict(list)

    as_atoms = []
    as_perm_atoms = []
    as_nbr_atoms = []

    bs_atoms = []
    bs_nbr_atoms = []
    bs_perm_atoms = []

    # i: arrays to store intermediate values.
    # Avoids additional memory allocation.
    i_a_perm_nbrs = []
    i_a_perm = []
    i_a = []

    i_b_perm_nbrs = []
    i_b_perm = []
    i_b = []

    for atom, stereo in smg.atom_stereo.items():
        if stereo.parity is not None:
            nbr_atoms = (
                stereo.atoms if stereo.parity != -1 else stereo._inverted_atoms()  # type: ignore
            )

            if isinstance(stereo, Allene):
                allene_stereo.append((atom, nbr_atoms))
            else:
                grouped_atom_stereo[stereo.PERMUTATION_GROUP].append((atom, nbr_atoms))
                atoms_with_atom_stereo.add(atom)

    for bond, stereo in smg.bond_stereo.items():
        if stereo.parity is not None:
            nbr_atoms = (
                stereo.atoms if stereo.parity != -1 else stereo._inverted_atoms()  # type: ignore
            )

            grouped_bond_stereo[stereo.PERMUTATION_GROUP].append((bond, nbr_atoms))

            for atom in bond:
                atoms_with_bond_stereo.add(atom)

    atoms_without_atom_stereo = set(smg.atoms) - atoms_with_atom_stereo

    # Atoms without one-bond atom stereo, including allene centers, hash their
    # bonded neighbors as a multiset. Group by degree for vectorized hashing.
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

    if allene_stereo:
        allene_ids = np.array([arr_id_dict[atom] for atom, _ in allene_stereo])
        allene_atom_ids = np.array(
            [[arr_id_dict[atom] for atom in atoms] for _, atoms in allene_stereo]
        )
        allene_permutations = allene_atom_ids[..., Allene.PERMUTATION_GROUP]
        allene_perm_hashes = np.empty(allene_permutations.shape[:2], dtype=np.int64)
        allene_hash_pairs = np.empty((len(allene_ids), 2), dtype=np.int64)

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
    for perm_group, atom_nbr_atoms_list_tup in grouped_bond_stereo.items():
        atom_arr_ids = np.array(
            [
                [arr_id_dict[atom] for atom in bond]
                for bond, _ in atom_nbr_atoms_list_tup
            ],
            dtype=np.int16,
        )
        bs_atoms.append(atom_arr_ids)

        nbr_atoms = np.array(
            [
                [arr_id_dict[a] for a in nbr_lst]
                for _atom, nbr_lst in atom_nbr_atoms_list_tup
            ],
            dtype=np.int16,
        )

        bs_nbr_atoms.append(nbr_atoms)
        arr_perm_group = np.array(perm_group, dtype=np.int8)
        perm_atoms = nbr_atoms[..., arr_perm_group]
        bs_perm_atoms.append(perm_atoms)

        # intermediate arrays
        b_perm_nbrs = np.zeros(perm_atoms.shape, dtype=np.int64)
        i_b_perm_nbrs.append(b_perm_nbrs)
        i_b_perm.append(np.zeros(b_perm_nbrs.shape[0:2], dtype=np.int64))
        i_bond_stereo = np.zeros(b_perm_nbrs.shape[0:1], dtype=np.int64)
        i_bond_stereo.fill(_numpy_int_tuple_hash(_numpy_int_tuple_hash(arr_perm_group)))
        i_b.append(i_bond_stereo)

        for stereo_id, (atom_arr_id1, atom_arr_id2) in enumerate(atom_arr_ids):
            stereo_hash_pointer[atom_arr_id1].append(
                i_bond_stereo[stereo_id : stereo_id + 1]
            )
            stereo_hash_pointer[atom_arr_id2].append(
                i_bond_stereo[stereo_id : stereo_id + 1]
            )
        # by reference

    atom_groups = []
    pointers = sorted(
        ((atom, ptrs) for atom, ptrs in stereo_hash_pointer.items() if ptrs),
        key=lambda item: len(item[1]),
    )
    for n_descriptors, group in itertools.groupby(
        pointers, key=lambda item: len(item[1])
    ):
        ids, pointer_lists = zip(*group)
        atoms = np.array(ids, dtype=np.int16)
        hashes = np.empty((len(atoms), n_descriptors), dtype=np.int64)
        atom_groups.append((atoms, hashes, pointer_lists))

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

        # bond stereo
        for perm_atoms, b_perm_nbrs, b_perm, b in zip(
            bs_perm_atoms, i_b_perm_nbrs, i_b_perm, i_b
        ):
            _numpy_int_tuple_hash(prev_atom_hash[perm_atoms], out=b_perm)
            numpy_int_multiset_hash(b_perm, out=b)

        use_allene_stereo = bool(allene_stereo) and radius >= 2
        if use_allene_stereo:
            # Allene ligands are two bonds away, so use radius-(r-2) colors.
            _numpy_int_tuple_hash(
                prev_atom_hash[allene_permutations], out=allene_perm_hashes
            )
            numpy_int_multiset_hash(allene_perm_hashes, out=allene_hash_pairs[:, 1])

        # Preserve the complete radius-(r-1) coloring before writing radius r.
        prev_atom_hash[:] = atom_hash
        for atoms, i_stereo, ptr_lsts in atom_groups:
            i_stereo[:] = np.asarray(
                [[ptr.item() for ptr in ptr_list] for ptr_list in ptr_lsts]
            )
            atom_hash[atoms] = numpy_int_multiset_hash(i_stereo)

        if use_allene_stereo:
            allene_hash_pairs[:, 0] = atom_hash[allene_ids]
            atom_hash[allene_ids] = _numpy_int_tuple_hash(allene_hash_pairs)

        atom_hash_view = atom_hash[:-1].view()
        atom_hash_view.setflags(write=False)
        assert n_atoms == len(atom_hash_view)
        yield atom_hash_view


def _reaction_component_colors(
    graph: CondensedReactionGraph,
    generator: Callable,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
    max_iter: int | None = None,
) -> Iterator[np.ndarray]:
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

    stacked = np.empty((n_atoms, len(color_iters)), dtype=np.int64)
    counter = itertools.count(1, 1) if max_iter is None else range(max_iter + 1)
    for _ in counter:
        for axis, it in enumerate(color_iters):
            color = next(it)
            assert len(color) == n_atoms, (
                f"len(color): {len(color)}, n_atoms: {n_atoms}, axis: {axis}"
            )
            np.copyto(stacked[..., axis], color)
        yield stacked


def _reaction_generator(
    graph: CondensedReactionGraph,
    generator: Callable,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
    max_iter: int | None = None,
) -> Iterator[np.ndarray[tuple[int], np.dtype[np.int64]]]:
    hash_buf = np.empty(graph.n_atoms, dtype=np.int64)
    for stacked in _reaction_component_colors(graph, generator, atom_labels, max_iter):
        hashed = _numpy_int_tuple_hash(stacked, out=hash_buf)
        hash_view = hashed.view()
        hash_view.setflags(write=False)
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
    color_iters: Iterator[np.ndarray],
    n_atoms: int,
    max_iter: int | None = None,
    stable_rounds: int = 1,
) -> np.ndarray:
    atom_hash = next(color_iters)
    if n_atoms == 0:
        return atom_hash

    def class_counts(colors):
        return tuple(np.unique(column).size for column in colors.reshape(n_atoms, -1).T)

    n_atom_classes = class_counts(atom_hash)
    unchanged_rounds = 0

    counter = itertools.count(1) if max_iter is None else range(1, max_iter + 1)
    for _ in counter:
        atom_hash = next(color_iters)
        new_n_classes = class_counts(atom_hash)
        if any(new < old for new, old in zip(new_n_classes, n_atom_classes)):
            raise RuntimeError("Number of atom classes decreased.")

        unchanged_rounds = (
            unchanged_rounds + 1 if new_n_classes == n_atom_classes else 0
        )
        if unchanged_rounds == stable_rounds or (
            stable_rounds == 1 and new_n_classes == (n_atoms,)
        ):
            break
        n_atom_classes = new_n_classes

    return atom_hash


def color_refine_mg(
    graph: MolGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    return _color_refine(
        circular_generator(graph, atom_labels=atom_labels),
        n_atoms=graph.n_atoms,
        max_iter=max_iter,
    )


def _has_specified_allene(descriptors: Iterable[AtomStereo | None]) -> bool:
    return any(
        isinstance(stereo, Allene) and stereo.parity is not None
        for stereo in descriptors
    )


def color_refine_smg(
    graph: StereoMolGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    """Refine stereo-aware atom colors up to ``max_iter``, or until stable."""
    # A split can reach an allene center two rounds later, even after the
    # current atom colors have reached a plateau or become all distinct.
    return _color_refine(
        circular_stereo_generator(graph, atom_labels=atom_labels),
        n_atoms=graph.n_atoms,
        max_iter=max_iter,
        stable_rounds=2 if _has_specified_allene(graph.atom_stereo.values()) else 1,
    )


def color_refine_crg(
    graph: CondensedReactionGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    return _color_refine(
        reaction_circular_generator(graph, atom_labels=atom_labels),
        n_atoms=graph.n_atoms,
        max_iter=max_iter,
    )


def color_refine_scrg(
    graph: StereoCondensedReactionGraph,
    max_iter: int | None = None,
    atom_labels: None | np.ndarray[tuple[int], np.dtype[np.int64]] = None,
) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    if _has_specified_allene(graph.atom_stereo.values()) or any(
        _has_specified_allene(changes.values())
        for changes in graph.atom_stereo_changes.values()
    ):
        # The combined reaction colors can be stable while the reactant,
        # product, or transition state still has colors waiting to propagate.
        colors = _color_refine(
            _reaction_component_colors(graph, circular_stereo_generator, atom_labels),
            n_atoms=graph.n_atoms,
            max_iter=max_iter,
            stable_rounds=2,
        )
        hashed = _numpy_int_tuple_hash(colors)
        hashed.setflags(write=False)
        return hashed

    return _color_refine(
        reaction_circular_stereo_generator(graph, atom_labels=atom_labels),
        n_atoms=graph.n_atoms,
        max_iter=max_iter,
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


def circular_fingerprint(
    graph: MolGraph,
    radius: int = 3,
    n_bits: int = 2048,
    count: bool = True,
    accumulate: bool = True,
    include_hydrogens: bool = False,
) -> np.ndarray:
    """Build a circular fingerprint for a molecular graph.

    If ``accumulate`` is ``True``, identifiers from every radius up to the
    requested radius are included. Otherwise, only the last radius is used.
    If ``include_hydrogens`` is ``False``, atom environments centered on
    hydrogens are excluded.

    :param graph: Molecular graph to fingerprint.
    :param radius: Maximum refinement radius to include.
    :param n_bits: Length of the folded fingerprint. If ``0`` or ``None``,
        return the unique integer identifiers instead of a folded bit/count vector.
    :param count: If ``True``, all unique values are used once.
    :param accumulate: Whether to include identifiers from all radii up to
        ``radius`` instead of only the final radius.
    :param include_hydrogens: Whether to include hydrogen-centered
        environments.
    """
    gen = circular_generator(graph)

    all_colors: Sequence[np.ndarray] = [] if accumulate else deque([], maxlen=1)

    if include_hydrogens:
        for colors, _r in zip(gen, range(radius + 1)):
            all_colors.append(colors.copy() if accumulate else colors)

    elif not include_hydrogens:
        non_hydrogens = np.array(
            [i for i, atom_type in enumerate(graph.atom_types) if atom_type != 1]
        )
        for colors, _r in zip(gen, range(radius + 1)):
            # colors is always copied because of fancy indexing
            all_colors.append(colors[non_hydrogens])

    if not all_colors:
        return np.zeros(n_bits, dtype=np.uint32)

    fp = np.concatenate(all_colors)
    if n_bits:
        fp = modulo_fold(fp, n_bits, count=count)
    elif not n_bits and not count:
        fp = np.unique(fp, sorted=False)
    return fp


def circular_stereo_fingerprint(
    graph: StereoMolGraph,
    radius: int = 3,
    n_bits: int = 2048,
    count: bool = True,
    accumulate: bool = True,
    include_hydrogens: bool = False,
) -> np.ndarray:
    """Build a circular stereo fingerprint for a molecular graph.

    If ``accumulate`` is ``True``, identifiers from every radius up to the
    requested radius are included. Otherwise, only the last radius is used.
    If ``include_hydrogens`` is ``False``, atom environments centered on
    hydrogens are excluded.

    :param graph: Molecular graph to fingerprint.
    :param radius: Maximum refinement radius to include.
    :param n_bits: Length of the folded fingerprint. If ``0`` or ``None``,
        return the unique integer identifiers instead of a folded bit/count vector.
    :param count: If ``True``, all unique values are used once.
    :param accumulate: Whether to include identifiers from all radii up to
        ``radius`` instead of only the final radius.
    :param include_hydrogens: Whether to include hydrogen-centered
        environments.
    """
    gen = circular_stereo_generator(graph)

    # Skip iteration 0 (atom types only) — start from radius 1
    next(gen)

    all_colors: Sequence[np.ndarray] = [] if accumulate else deque([], maxlen=1)

    if include_hydrogens:
        for _, colors in zip(range(1, radius + 1), gen):
            all_colors.append(colors.copy() if accumulate else colors)

    elif not include_hydrogens:
        non_hydrogens = np.array(
            [i for i, atom_type in enumerate(graph.atom_types) if atom_type != 1]
        )
        for _, colors in zip(range(1, radius + 1), gen):
            # colors is always copied because of fancy indexing
            all_colors.append(colors[non_hydrogens])

    if not all_colors:
        return np.zeros(n_bits, dtype=np.uint32)

    fp = np.concatenate(all_colors)
    if n_bits:
        fp = modulo_fold(fp, n_bits, count=count)
    elif not n_bits and not count:
        fp = np.unique(fp, sorted=False)
    return fp
