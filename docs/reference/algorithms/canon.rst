Canonical atom numbering
========================

Use the same numbering for all states of a mapped reaction. The input must
already specify which atoms correspond across states. The function returns a
mapping from the supplied atom IDs to consecutive numbers starting at one.

.. autofunction:: stereomolgraph.algorithms.canon.canon_atom_num

Comparing reaction centers
--------------------------

For a hydrogen transfer, the donor, hydrogen and acceptor receive the first
three numbers, even when other heavy atoms are present.

.. doctest::

   >>> from stereomolgraph import CondensedReactionGraph
   >>> from stereomolgraph.algorithms.canon import canon_atom_num
   >>> reaction = CondensedReactionGraph()
   >>> for atom, element in [(10, "C"), (20, "O"), (30, "H"), (40, "N")]:
   ...     reaction.add_atom(atom, element)
   >>> reaction.add_bond(10, 20)
   >>> reaction.add_broken_bond(20, 30)
   >>> reaction.add_formed_bond(30, 40)
   >>> numbers = canon_atom_num(reaction)
   >>> sorted(numbers[a] for a in (20, 30, 40))
   [1, 2, 3]

For grouping by connectivity change, compare the numbered elements and
**all** bonds between those active atoms, keeping the change tags.
Substituents outside this set can resolve ties between equivalent mappings
without changing the numbered center. Symmetry can leave several valid
assignments of individual atom IDs.

For an E/Z isomerization, the set of formed and broken bonds is empty.
The atoms in the broken and formed planar bond descriptors then come first.
To distinguish opposite twists with the same mapped endpoints, supply the
fleeting configuration explicitly. Fleeting **bonds** contribute to connectivity.
Fleeting **stereodescriptors** only break ties after endpoint stereochemistry.

Canonical JSON
--------------

The experimental JSON writer preserves atom IDs. Relabel a copy first to
compare two inputs of the same graph type.

.. doctest::

   >>> from stereomolgraph.experimental import JSONHandler
   >>> def canonical_json(graph):
   ...     numbered = graph.relabel_atoms(dict(canon_atom_num(graph)))
   ...     return JSONHandler.json_serialize(numbered)
   >>> other = reaction.relabel_atoms({10: 4, 20: 3, 30: 2, 40: 1})
   >>> canonical_json(reaction) == canonical_json(other)
   True

The writer groups changes by stage (``BROKEN``, ``FLEETING``, ``FORMED``).
This is the file layout. The order used to choose the numbering is given
above. The reader also accepts legacy reaction files. For comparisons
across software versions, renumber both graphs with the same version.

The reader and writer preserve optional isotope masses and JSON-compatible
atom and bond attributes. These fields do not participate in the numbering
on this branch. Comparing serialized strings is only a canonical comparison
when the graphs use the features considered by the numbering algorithm.

Optional automorphism pruning
-----------------------------

The default search discards branches with worse label prefixes. Equal prefixes
can still leave many alternatives, especially for equivalent explicit
hydrogens. Set ``prune_automorphisms=True`` to skip equivalent branches.

.. doctest::

   >>> from stereomolgraph import MolGraph
   >>> methane = MolGraph()
   >>> methane.add_atom(0, "C")
   >>> for h in range(1, 5):
   ...     methane.add_atom(h, "H")
   ...     methane.add_bond(0, h)
   >>> pruned = canon_atom_num(methane, prune_automorphisms=True)
   >>> numbered = methane.relabel_atoms(dict(pruned))
   >>> JSONHandler.json_serialize(numbered) == canonical_json(methane)
   True

The search learns symmetries from identical complete numbered records.
At each step it uses only permutations that fix every already numbered atom.
Matching center records alone cannot justify pruning because the substituents
or stereochemistry may still differ. The option preserves the numbered graph
and can add overhead when few atoms are equivalent.
