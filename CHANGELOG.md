# Changelog


## [unreleased]

- Add `includes()` for matching undefined stereo.
- Enumerate rigid-bond rotations and group mirror pairs with the descriptor method `get_isomers(enantiomers=True)`.
- Keep parity fixed in `invert()` and rename `inversion` to `INVERSION`.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Add optional ECFP-style duplicate structure removal by bond set across radii
  to 1-WL and stereo circular fingerprints.
- Exclude unrefined labels of isolated atoms from folded and unfolded stereo
  fingerprints, including when duplicate removal is disabled.
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.

### Fixed

- Include bond stereo and its type from radius two, using colors from two rounds
  back. Rebuild stored stereo hashes and fingerprints for graphs with bond stereo.
- Allow circular stereo lookups to ignore descriptors with lone-pair placeholders
  via `include_placeholder_stereo=False`.
- Preserve stereogenic sites and ligand attachments in undefined stereo equality. Distinguish undefined stereo from assigned stereo.
- Read older experimental JSON files that use `NonRotatableBond` for `RigidBond33`.
- Preserve atropisomer configuration when exporting to RDKit. Reject inconsistent ligand assignments.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
