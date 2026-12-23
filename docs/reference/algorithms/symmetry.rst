Symmetry
========

The symmetry-number approach is described in :cite:`papusha2026symmetry`.

Set ``prune_automorphisms=True`` to calculate molecular, bond or external
symmetry numbers from generators. The same option is available for atom and
bond orbits. Enumeration remains the default. Where a function accepts
``mappings``, passing them explicitly bypasses the search.

For a bond, the search fixes each endpoint and counts distinct relative
orientations. External symmetry is an upper bound for the chosen rigid-bond
orientations. The pruned search uses the same assignment order as enumeration,
so the result can still depend on atom ordering for coupled rotations.

.. automodule:: stereomolgraph.algorithms.symmetry
    :members:
