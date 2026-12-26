# Changelog


## [unreleased]

- Serialize canonically numbered graphs deterministically with `JSONHandler`.
  Store stereo sites as numeric atom IDs or pairs of IDs.
  Group bond and stereo changes by reaction stage and read older JSON files.
  Preserve isotope masses and JSON-compatible atom and bond attributes.
  Read the former `NonRotatableBond` descriptor as `RigidBond33`.
- Add opt-in automorphism pruning for canonical numbering.
- Add opt-in VF2++ pruning for atom and bond orbits and for molecular, bond
  and external symmetry numbers.
- Stabilize VF2++ candidate order when starting a disconnected component.
  This can change the assigned external symmetry number for disconnected
  inputs with coupled rotations.
- Add `canon_atom_num()` for canonical numbering of molecules and reactions.
  Order reactions by center connectivity, full connectivity and bond changes,
  endpoint stereochemistry, then fleeting stereochemistry.
- Add `includes()` for matching undefined stereo.
- Enumerate rigid-bond rotations and group mirror pairs with the descriptor method `get_isomers(enantiomers=True)`.
- Keep parity fixed in `invert()` and rename `inversion` to `INVERSION`.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.

### Fixed

- Preserve stereogenic sites and ligand attachments in undefined stereo equality. Distinguish undefined stereo from assigned stereo.
- Preserve atropisomer configuration when exporting to RDKit. Reject inconsistent ligand assignments.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
