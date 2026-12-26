# Changelog


## [unreleased]

- Add `stereomolgraph.io.json` for strings and text streams. Keep the
  `stereomolgraph.experimental.JSONHandler` import for existing code.
- Serialize canonically numbered graphs deterministically with `JSONHandler`.
  Store stereo sites as numeric atom IDs or pairs of IDs.
  Group bond and stereo changes by reaction stage and read older JSON files.
  Preserve isotope masses and JSON-compatible atom and bond attributes.
- Add `canon_atom_num()` for canonical numbering of molecules and reactions.
  Order reactions by center connectivity, full connectivity and bond changes,
  endpoint stereochemistry, then fleeting stereochemistry.
- Support allene stereochemistry in RDKit and JSON with explicit hydrogens.
  RDKit import keeps the input molecule's stereo and skips entire resonance
  forms that create, remove or move an allene axis.
  RDKit export preserves allene stereo next to octahedral centers.
  Reaction drawings keep temporary bonds and omit allene or octahedral
  tags that conflict with the drawn connectivity.
- Add `includes()` for matching undefined stereo.
- Enumerate rigid-bond rotations and group mirror pairs with the descriptor method `get_isomers(enantiomers=True)`.
- Keep parity fixed in `invert()` and rename `inversion` to `INVERSION`.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.
- Support isotopes in graph matching, circular fingerprints and RDKit conversion.
  Custom atom attributes used by `label_hash` must fit in signed 64-bit integers.

### Fixed

- Read older experimental JSON files that use `NonRotatableBond` for `RigidBond33`.
- Preserve stereogenic sites and ligand attachments in undefined stereo equality. Distinguish undefined stereo from assigned stereo.
- Preserve atropisomer configuration when exporting to RDKit. Reject inconsistent ligand assignments.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
