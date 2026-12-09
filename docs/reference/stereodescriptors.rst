Stereodescriptors
=================

Stereodescriptors describe the local arrangement of atoms around a
stereogenic atom or bond. Each descriptor stores an ordered tuple of atom IDs
and optional ligand placeholders. The ``atoms`` and ``parity`` fields are annotated
as ``Final`` for type checking. Descriptor equality and hashing depend on both
fields.

Parity and matching
-------------------

The parity type aliases are available from ``stereomolgraph.stereodescriptors``.

* ``ChiralParity`` accepts ``1`` and ``-1`` for the two signed orientations.
* ``AchiralParity`` accepts ``0`` for a defined achiral configuration.
* ``Parity`` combines both aliases. ``RigidBond13``, ``RigidBond23``, and
  ``RigidBond33`` use it to also accept legacy parity ``0``.

Each alias includes ``None`` for an undefined configuration. Defined and
undefined configurations compare unequal. Use
``stereo.includes(candidate)`` to test whether an undefined descriptor admits
a candidate of the same concrete type. The central atom or bond and its
ligand attachments must match. A defined descriptor uses equality for this
check.

.. doctest::

   >>> from stereomolgraph.stereodescriptors import PlanarBond
   >>> unknown = PlanarBond((0, 1, 2, 3, 4, 5))
   >>> assigned = PlanarBond((1, 0, 2, 3, 4, 5), 0)
   >>> unknown.includes(assigned), unknown == assigned
   (True, False)

Permutations and isomers
------------------------

A ``Permutation`` is a tuple of integer indices into ``atoms``.
``PERMUTATION_GROUP`` lists orderings that preserve the configuration.
``ISOMERIZATIONS`` lists one ordering per alternative arrangement up to symmetry
and mirroring. The reference arrangement is implicit.

``get_isomers()`` uses the descriptor's parity for the reference and alternative
arrangements. When parity is undefined, it uses ``1`` if ``INVERSION`` is
defined and ``0`` if ``INVERSION`` is ``None``.

For signed configurations, ``invert()`` applies ``INVERSION`` to the atom order
and preserves parity. This is equivalent to flipping the parity sign at the
original atom ordering. With parity ``0`` or ``None``, ``invert()`` returns the
input descriptor. By default, ``get_isomers()`` includes both members of each
distinct mirror pair. Pass ``enantiomers=True`` to select one representative per
pair. Equivalent configurations, including those with repeated ligands, appear
once.

Rigid-bond rotations
--------------------

The rigid-bond descriptors enumerate discrete arrangements from internal
rotation about the bond axis. A half-turn exchanges two ligand slots, and a
third-turn cycles three. Each rotation preserves ligand attachment and the
cyclic order of the three-ligand ends.

The counts below include the reference arrangement and assume distinct ligands.
The mirror column uses signed parity for the chiral descriptors.

.. list-table::
   :header-rows: 1

   * - Descriptor
     - Rotational arrangements
     - Arrangements with mirrors
   * - :class:`~stereomolgraph.stereodescriptors.RigidBond12`
     - 2
     - 2
   * - :class:`~stereomolgraph.stereodescriptors.RigidBond13`
     - 3
     - 6
   * - :class:`~stereomolgraph.stereodescriptors.RigidBond23`
     - 6
     - 12
   * - :class:`~stereomolgraph.stereodescriptors.RigidBond33`
     - 3
     - 6

For ``RigidBond33``, rotating both ends together is already a symmetry. Cycling
one end gives the two alternative relative arrangements.

.. doctest::

   >>> from stereomolgraph.stereodescriptors import RigidBond23
   >>> bond = RigidBond23((0, 1, 2, 3, 4, 5, 6), 1)
   >>> len(bond.get_isomers(enantiomers=True)), len(bond.get_isomers())
   (6, 12)

API reference
-------------

.. autoclass:: stereomolgraph.stereodescriptors.Stereo
    :no-index-entry:
    :members:
    :member-order: bysource


.. autoclass:: stereomolgraph.stereodescriptors.AtomStereo
    :show-inheritance:
    :no-index-entry:
    :members:
    :member-order: alphabetical

.. autoclass:: stereomolgraph.stereodescriptors.BondStereo
    :show-inheritance:
    :no-index-entry:
    :members:
    :member-order: alphabetical


.. autoclass:: stereomolgraph.stereodescriptors.Tetrahedral
    :no-index-entry:
    :members:
    :member-order: alphabetical
    :inherited-members:
    :show-inheritance:

.. autoclass:: stereomolgraph.stereodescriptors.SquarePlanar
    :no-index-entry:
    :members:
    :member-order: alphabetical
    :inherited-members:
    :show-inheritance:

.. autoclass:: stereomolgraph.stereodescriptors.TrigonalBipyramidal
    :no-index-entry:
    :members:
    :member-order: alphabetical
    :inherited-members:
    :show-inheritance:

.. autoclass:: stereomolgraph.stereodescriptors.Octahedral
    :no-index-entry:
    :members:
    :member-order: alphabetical
    :inherited-members:
    :show-inheritance:

.. autoclass:: stereomolgraph.stereodescriptors.PlanarBond
    :no-index-entry:
    :members:
    :member-order: alphabetical
    :inherited-members:
    :show-inheritance:

.. autoclass:: stereomolgraph.stereodescriptors.AtropBond
    :no-index-entry:
    :members:
    :member-order: alphabetical
    :inherited-members:
    :show-inheritance:


.. autoclass:: stereomolgraph.stereodescriptors.RigidBond12
    :members:


.. autoclass:: stereomolgraph.stereodescriptors.RigidBond13
    :members:


.. autoclass:: stereomolgraph.stereodescriptors.RigidBond23
    :members:


.. autoclass:: stereomolgraph.stereodescriptors.RigidBond33
    :members:
