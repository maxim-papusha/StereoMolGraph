Isomorphism
===========

Use ``vf2pp_all_isomorphisms(g1, g2)`` for whole graphs and
``vf2pp_all_subgraphs(pattern, target)`` for pattern-to-target mappings.
By default, a three-atom path matches part of a longer chain but cannot
match a triangle. Set ``induced=False`` to allow extra bonds between mapped
atoms (monomorphism).

Subgraph searches ignore stereo by default. With ``stereo="exact"``, all
fully mapped descriptors must agree. With ``stereo="includes"``, each pattern
descriptor must admit the target configuration. An absent pattern descriptor imposes
no constraint. Undefined parity still requires matching geometry and ligand
attachments. A ``None`` ligand represents a lone pair.

Replace ``subgraph=True`` with a call to ``vf2pp_all_subgraphs``. If the old
call also used ``stereo=True``, pass ``stereo="includes"``.

.. automodule:: stereomolgraph.algorithms.isomorphism
    :members:
