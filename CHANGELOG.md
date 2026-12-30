# Changelog


## [unreleased]

- Add `includes()` for matching undefined stereo.
- Enumerate rigid-bond rotations and group mirror pairs with the descriptor method `get_isomers(enantiomers=True)`.
- Keep parity fixed in `invert()` and rename `inversion` to `INVERSION`.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Use deterministic integer hashes for custom atom labels. Values must fit in
  a signed 64-bit integer. Missing attributes and `None` differ from zero.
- Add optional ECFP-style duplicate structure removal by bond set across radii
  to 1-WL and stereo circular fingerprints.
- Exclude unrefined labels of isolated atoms from folded and unfolded stereo
  fingerprints, including when duplicate removal is disabled.
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.

### Fixed

- Preserve stereogenic sites and ligand attachments in undefined stereo equality. Distinguish undefined stereo from assigned stereo.
- Preserve atropisomer configuration when exporting to RDKit. Reject inconsistent ligand assignments.
- Keep input labels unchanged during circular refinement. Reactants, products
  and transition states now refine independently. Only a bond's `reaction`
  attribute represents a connectivity change.
- Include bond stereo and its type from radius two, using colors from two rounds
  back. Rebuild stored stereo hashes and fingerprints for graphs with bond stereo.
- Allow circular stereo lookups to ignore descriptors with lone-pair placeholders
  via `include_placeholder_stereo=False`.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
