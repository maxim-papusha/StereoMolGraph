Isomorphism
===========

Use ``vf2pp_all_isomorphisms(g1, g2)`` for whole graphs. With ``stereo=True``,
mapped stereodescriptors must be equal, including undefined parity.

Induced subgraph matching
-------------------------

``vf2pp_all_subgraph_matches(pattern, target)`` yields mappings from pattern
atoms to target atoms. It preserves bonds and non-bonds between mapped atoms.
For example, a three-atom path matches part of a longer chain but cannot match
a triangle. Equal sizes are allowed. The empty pattern yields one empty mapping.

Choose how to compare stereodescriptors with ``stereo``.

* ``"ignore"`` (default) checks connectivity and labels only.
* ``"exact"`` requires all descriptors contained in the match to agree in
  both directions, including their presence and parity.
* ``"includes"`` requires each pattern descriptor to admit the mapped target
  configuration. Undefined parity accepts compatible configurations of the
  same geometry and ligand attachments. An absent pattern descriptor imposes
  no constraint.

Only descriptors whose real atoms are all in the match participate.
A ``None`` ligand slot remains a lone pair. Removing a real ligand when
extracting a pattern drops the corresponding descriptor.

For reactions, set ``bond_change=True`` to compare changes on mapped bonds.
Set ``stereo_change=True`` with a stereo mode of ``"exact"`` or ``"includes"``
to compare broken, fleeting and formed descriptors separately. For example,
a formed-only pattern allows an additional broken descriptor in inclusion mode.
Reaction subgraphs retain each stage whose real atoms are all selected.

Both functions accept ``atom_labels`` in each graph's atom order. For subgraph
searches, use labels that stay comparable across different neighborhoods.

Migrating existing calls
------------------------

Replace ``vf2pp_all_isomorphisms(pattern, target, subgraph=True)`` with
``vf2pp_all_subgraph_matches(pattern, target)``. If the old call also passed
``stereo=True``, use ``stereo="includes"`` in the new call.

.. automodule:: stereomolgraph.algorithms.isomorphism
    :members:
