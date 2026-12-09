Stereodescriptors
==================

Stereodescriptors are standardized notations that precisely define the 3D spatial arrangement of atoms around a molecular center. These descriptors combine three key aspects of molecular geometry:

- **Hybridization state**
- **Stereochemical configuration**
- **Relative positioning** of substituents

They serve as fundamental building blocks for representing molecular stereochemical perception in algorithms.


**Order Sensitivity**  
Stereodescriptor assignments depend critically on the input order of ligand atoms.

**Permutation Invariance**  
Within their defined symmetry group, stereodescriptors are invariant to permitted atom permutations.

``stereo.includes(candidate)`` checks whether a descriptor admits a candidate
configuration. Defined descriptors use equality. An undefined descriptor also
admits compatible defined configurations of the same concrete type and ligand
connectivity.

``ISOMERIZATIONS`` lists one index reordering per alternative ligand arrangement
up to symmetry and mirroring. For example, an entry can select a different
axial pair. The reference arrangement is implicit, and ``PERMUTATION_GROUP``
lists orderings that preserve a configuration.

``get_isomers()`` builds the reference and alternative arrangements at the input
parity. It uses ``1`` for undefined chiral descriptors or ``0`` for undefined
achiral ones, then applies ``invert()`` to generate mirror partners. For signed
descriptors, ``invert()`` applies the ``INVERSION`` index reordering and keeps
the parity. This represents the same mirror as flipping the sign at the original
atom ordering. Achiral descriptors use ``None`` for ``INVERSION``.
Both mirror partners are included by default. Repeated ligands can make them
equivalent. Pass ``enantiomers=True`` to keep one representative per mirror pair.

For ``RigidBond12``, ``RigidBond13``, ``RigidBond23``, and ``RigidBond33``, the
alternative arrangements come from internal rotation about the bond axis.
The ligands at a two-ligand end exchange positions in a half-turn. At a
three-ligand end they cycle in third-turns. These rotations keep ligands attached
to the same end and preserve the cyclic order at three-ligand ends. With distinct
ligands, the reference and alternative rotations give 2, 3, 6, and 3 discrete
arrangements respectively, before adding mirror partners.


**Chiral Centers**  
Tetrahedral atoms and other chiral elements use ``1``/``-1`` parity to distinguish enantiomers.   

**Achiral Centers**  
Use parity ``0``   

**Special Case: ``None``**  
The ``None`` parity is used for:  
1. Represents unknown or unspecified stereochemistry  
2. Allows non-enantiomeric rearrangements (e.g., square planar ligand exchange)  
3. Functions as a stereochemical wildcard in substructure searching    
        

When using stereodescriptors, remember they encode *local* configuration. Global molecular chirality emerges from combinations of local descriptors and molecular topology.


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
