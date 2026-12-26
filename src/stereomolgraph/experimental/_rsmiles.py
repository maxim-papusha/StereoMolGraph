from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from stereomolgraph import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.rdmol2graph import RDMol2StereoMolGraph, mol_graph_from_rdmol


def _prepare_side(mols: tuple[Chem.Mol, ...]) -> dict[int, int]:
    """Sanitize each molecule and map atom IDs to atomic numbers."""
    elements = {}
    for mol in mols:
        # SanitizeRxn can merge mapped hydrogens into their neighbors.
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        for atom in mol.GetAtoms():
            if atom.GetTotalNumHs():
                raise ValueError("Hydrogens must be explicit, separately mapped atoms")
            number = atom.GetAtomMapNum()
            if not number:
                raise ValueError("Every atom must have a non-zero atom map number")
            if number in elements:
                raise ValueError(f"Duplicate atom map number {number}")
            elements[number] = atom.GetAtomicNum()
    return elements


def _parse_reaction(
    rsmiles: str,
) -> tuple[tuple[Chem.Mol, ...], tuple[Chem.Mol, ...]]:
    reaction = rdChemReactions.ReactionFromSmarts(rsmiles, useSmiles=True)
    if reaction is None:
        raise ValueError("Invalid reaction SMILES")
    reactants = tuple(reaction.GetReactants())
    products = tuple(reaction.GetProducts())
    if not reactants or not products:
        raise ValueError("Reaction SMILES must contain both reactants and products")
    if _prepare_side(reactants) != _prepare_side(products):
        raise ValueError("Atom maps and elements must match on both sides")
    return reactants, products


def crg_from_rsmiles(rsmiles: str) -> CondensedReactionGraph:
    """Build a condensed reaction graph from atom-mapped reaction SMILES.

    Each atom, including each hydrogen, needs a unique non-zero map number
    on each side. The same numbers must identify the same elements on both
    sides. Map numbers become graph atom IDs. Agents are ignored.

    :param rsmiles: Reaction SMILES, e.g. ``[H:1][Cl:2]>>[H+:1].[Cl-:2]``.
    :raises ValueError: If the reaction or its atom mapping is invalid.
    """
    reactants, products = _parse_reaction(rsmiles)

    def convert(mols: tuple[Chem.Mol, ...]) -> MolGraph:
        return MolGraph.compose(
            mol_graph_from_rdmol(MolGraph, mol, use_atom_map_number=True)
            for mol in mols
        )

    return CondensedReactionGraph.from_graphs(convert(reactants), convert(products))


def scrg_from_rsmiles(rsmiles: str) -> StereoCondensedReactionGraph:
    """Like :func:`crg_from_rsmiles`, including atom and bond stereochemistry."""
    reactants, products = _parse_reaction(rsmiles)
    convert = RDMol2StereoMolGraph(use_atom_map_number=True)
    return StereoCondensedReactionGraph.from_graphs(
        StereoMolGraph.compose([convert(mol) for mol in reactants]),
        StereoMolGraph.compose([convert(mol) for mol in products]),
    )
