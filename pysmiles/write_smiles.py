# -*- coding: utf-8 -*-
# Copyright 2018 Peter C Kroon

# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Exposes functionality for writing SMILES strings
"""

from collections import defaultdict

import networkx as nx

from .smiles_helper import remove_explicit_hydrogens, format_atom


def _get_ring_marker(used_markers):
    """
    Returns the lowest number larger than 0 that is not in `used_markers`.

    Parameters
    ----------
    used_markers : Container
        The numbers that can't be used.

    Returns
    -------
    int
        The lowest number larger than 0 that's not in `used_markers`.
    """
    new_marker = 1
    while new_marker in used_markers:
        new_marker += 1
    return new_marker


def _write_edge_symbol(molecule, n_idx, n_jdx):
    """
    Determines whether a symbol should be written for the edge between `n_idx`
    and `n_jdx` in `molecule`. It should not be written if it's a bond of order
    1 or an aromatic bond between two aromatic atoms; unless it's a single bond
    between two aromatic atoms.

    Parameters
    ----------
    molecule : nx.Graph
        The molecule.
    n_idx : Hashable
        The first node key describing the edge.
    n_jdx : Hashable
        The second node key describing the edge.

    Returns
    -------
    bool
        Whether an explicit symbol is needed for this edge.
    """
    order = molecule.edges[n_idx, n_jdx].get('order', 1)
    aromatic_atoms = molecule.nodes[n_idx].get('element', '*').islower() and\
                     molecule.nodes[n_jdx].get('element', '*').islower()
    aromatic_bond = aromatic_atoms and order == 1.5
    cross_aromatic = aromatic_atoms and order == 1
    single_bond = order == 1
    return cross_aromatic or not (aromatic_bond or single_bond)


def write_smiles(molecule, default_element='*', start=None):
    """
    Creates a SMILES string describing `molecule` according to the OpenSMILES
    standard.

    Parameters
    ----------
    molecule : nx.Graph
        The molecule for which a SMILES string should be generated.
    default_element : str
        The element to write if the attribute is missing for a node.
    start : Hashable
        The atom at which the depth first traversal of the molecule should
        start. A sensible one is chosen: preferably a terminal heteroatom.

    Returns
    -------
    str
        The SMILES string describing `molecule`.
    """
    """TODO: Implement this function"""
    pass
