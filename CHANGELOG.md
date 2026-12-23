# Changelog


## [unreleased]

- Add `includes()` for matching undefined stereo.
- Allow full VF2++ matches to compare one additional atom or bond attribute.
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
- Match formed, broken and fleeting bonds under the same atom mapping in reaction graphs (#66).
- Handle empty graphs and require the same graph type for equality.
- Preserve stereo changes when relabeling atoms and reject duplicate target IDs.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
