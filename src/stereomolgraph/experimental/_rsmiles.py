from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from stereomolgraph import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.rdmol2graph import RDMol2StereoMolGraph, mol_graph_from_rdmol


def _parse_reaction(
    rsmiles: str, sanitize: bool
) -> tuple[tuple[Chem.Mol, ...], tuple[Chem.Mol, ...]]:
    # Use RDKit's SMILES mode and sanitize individual molecules. SanitizeRxn
    # can merge explicit hydrogens into their neighbors and lose their maps.
    reaction = rdChemReactions.ReactionFromSmarts(rsmiles, useSmiles=True)
    if reaction is None:
        raise ValueError("Invalid reaction SMILES")
    reactants = tuple(reaction.GetReactants())
    products = tuple(reaction.GetProducts())
    if not reactants or not products:
        raise ValueError("Reaction SMILES must contain both reactants and products")

    def mapped_atoms(mols: tuple[Chem.Mol, ...]) -> dict[int, int]:
        elements = {}
        for mol in mols:
            if sanitize:
                Chem.SanitizeMol(mol)
            else:
                mol.UpdatePropertyCache(strict=False)
                Chem.GetSymmSSSR(mol)
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
            for atom in mol.GetAtoms():
                if atom.GetTotalNumHs():
                    raise ValueError(
                        "Hydrogens must be explicit, separately mapped atoms"
                    )
                number = atom.GetAtomMapNum()
                if not number:
                    raise ValueError("Every atom must have a non-zero atom map number")
                if number in elements:
                    raise ValueError(f"Duplicate atom map number {number}")
                elements[number] = atom.GetAtomicNum()
        return elements

    if mapped_atoms(reactants) != mapped_atoms(products):
        raise ValueError("Atom maps and elements must match on both sides")
    return reactants, products


def crg_from_rsmiles(rsmiles: str, *, sanitize: bool = True) -> CondensedReactionGraph:
    """Build a condensed reaction graph from atom-mapped reaction SMILES.

    Each atom, including each hydrogen, must have its own non-zero map
    number. The same numbers must identify the same elements on both sides.
    Map numbers become graph atom IDs. Agents in the middle field are ignored.

    :param rsmiles: Reaction SMILES, e.g. ``[H:1][Cl:2]>>[H+:1].[Cl-:2]``.
    :param sanitize: Sanitize reactant and product molecules with RDKit.
    :raises ValueError: If the reaction or its atom mapping is invalid.
    """
    reactants, products = _parse_reaction(rsmiles, sanitize)

    def convert(mols: tuple[Chem.Mol, ...]) -> MolGraph:
        return MolGraph.compose(
            mol_graph_from_rdmol(MolGraph, mol, use_atom_map_number=True)
            for mol in mols
        )

    return CondensedReactionGraph.from_graphs(convert(reactants), convert(products))


@dataclass
class RSMILES2StereoCondensedReactionGraph:
    """Reusable converter for :func:`scrg_from_rsmiles` with fixed options."""

    sanitize: bool = True
    stereo_complete: bool = False
    lone_pair_stereo: bool = True
    resonance: bool = True

    def __call__(self, rsmiles: str) -> StereoCondensedReactionGraph:
        """Convert one atom-mapped reaction SMILES to a stereo reaction graph."""
        reactants, products = _parse_reaction(rsmiles, self.sanitize)
        converter = RDMol2StereoMolGraph(
            use_atom_map_number=True,
            stereo_complete=self.stereo_complete,
            lone_pair_stereo=self.lone_pair_stereo,
            resonance=self.resonance,
        )

        def convert(mols: tuple[Chem.Mol, ...]) -> StereoMolGraph:
            return StereoMolGraph.compose([converter(mol) for mol in mols])

        return StereoCondensedReactionGraph.from_graphs(
            convert(reactants), convert(products)
        )


def scrg_from_rsmiles(
    rsmiles: str,
    *,
    sanitize: bool = True,
    stereo_complete: bool = False,
    lone_pair_stereo: bool = True,
    resonance: bool = True,
) -> StereoCondensedReactionGraph:
    """Build a stereo condensed reaction graph from atom-mapped reaction SMILES.

    The same mapping and explicit hydrogen requirements as
    :func:`crg_from_rsmiles` apply. Stereo options are passed to
    :class:`stereomolgraph.rdmol2graph.RDMol2StereoMolGraph`.

    :param rsmiles: Reaction SMILES (``reactants>>products``).
    :param sanitize: Sanitize reactant and product molecules with RDKit.
    :param stereo_complete: Assign default parities to unspecified stereocenters.
    :param lone_pair_stereo: Include stereochemistry involving lone pairs.
    :param resonance: Include bond stereo from resonance structures.
    """
    return RSMILES2StereoCondensedReactionGraph(
        sanitize=sanitize,
        stereo_complete=stereo_complete,
        lone_pair_stereo=lone_pair_stereo,
        resonance=resonance,
    )(rsmiles)
