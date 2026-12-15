# Changelog


## [unreleased]

- Prune equivalent VF2++ branches for atom and bond orbits and `symmetry_number()`.
- Add `canon_atom_num()` for canonical numbering of molecules and reactions
  with optional automorphism pruning.
- Add `generate_stereoisomers` and `generate_fleeting_stereoisomers` to `stereomolgraph.algorithms.isomers`. In both functions, `enantiomers=True` yields both compatible mirror forms and `False` yields one representative per pair, including pairs related by exchanging equivalent fixed sites.
- Deprecate the two `stereomolgraph.experimental` generators. When migrating, invert any explicit `enantiomers` value. Omitting the flag in either API yields both compatible mirror forms for molecules and one representative per pair for fleeting stereoisomers.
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
- Preserve fixed stereo during isomer generation, including broken and formed reaction stages.
- Mirror bond stereo and bond stereo changes in `enantiomer()`.
- Preserve atropisomer configuration when exporting to RDKit. Reject inconsistent ligand assignments.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
