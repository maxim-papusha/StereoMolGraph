Stereodescriptors
=================

Stereodescriptors describe the local arrangement of atoms around a
stereogenic atom or bond. Treat ``atoms`` and ``parity`` as read-only. Both
participate in equality and hashing.

Parity and matching
-------------------

Parity is ``1`` or ``-1`` for a signed orientation, ``0`` for a defined
achiral configuration, or ``None`` for an undefined configuration.
The module provides ``ChiralParity``, ``AchiralParity``, and ``Parity``
type aliases.

Use ``stereo.includes(candidate)`` to match a configuration of the same
type. Defined descriptors use equality. Undefined descriptors can also
match compatible configurations that preserve ligand attachments.

.. doctest::

   >>> from stereomolgraph.stereodescriptors import PlanarBond
   >>> unknown = PlanarBond((0, 1, 2, 3, 4, 5))
   >>> assigned = PlanarBond((1, 0, 2, 3, 4, 5), 0)
   >>> unknown.includes(assigned), unknown == assigned
   (True, False)

Isomers and mirrors
-------------------

``get_isomers()`` returns distinct configurations, including mirror partners
and rigid-bond rotations. Pass ``enantiomers=True`` to keep one representative
per mirror pair. Undefined inputs use parity ``1`` for chiral descriptors
and parity ``0`` for achiral descriptors.

``invert()`` mirrors a signed descriptor by reordering its atoms at fixed
parity. With parity ``0`` or ``None``, it returns the input descriptor.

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

.. autoclass:: stereomolgraph.stereodescriptors.Allene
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
