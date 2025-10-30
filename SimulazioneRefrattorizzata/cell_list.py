
import numpy as np
import math
from collections import defaultdict

class CellList:
    """
    A data structure to accelerate finding neighboring molecules.
    
    The simulation box is divided into a grid of cells. Molecules are sorted into
    these cells, so that finding neighbors only requires checking the molecule's
    own cell and the adjacent cells, avoiding a full O(N^2) search.
    """
    def __init__(self, box_dims, cutoff):
        """
        Initializes the cell list.

        Args:
            box_dims (np.array): The dimensions of the simulation box.
            cutoff (float): The maximum interaction distance to consider for neighbors.
                            The cell size will be based on this value.
        """
        self.box_dims = box_dims
        self.cutoff = cutoff
        
        # Calculate grid dimensions ensuring cells are at least as large as the cutoff
        self.grid_dims = (self.box_dims / cutoff).astype(int)
        # Prevent zero-sized grid for very small boxes
        self.grid_dims[self.grid_dims == 0] = 1
        
        self.cell_size = self.box_dims / self.grid_dims
        self.cells = defaultdict(list)

    def _get_cell_index(self, position):
        """Calculates the grid index (ix, iy, iz) for a given position."""
        # Ensure position is within bounds due to floating point inaccuracies
        indices = (position / self.cell_size).astype(int)
        return tuple(np.clip(indices, 0, self.grid_dims - 1))

    def update(self, molecules):
        """
        Clears and rebuilds the cell list with the current molecule positions.
        
        Args:
            molecules (list): A list of all Molecule objects to be placed in the list.
        """
        self.cells.clear()
        for mol in molecules:
            if mol.position is not None:
                cell_idx = self._get_cell_index(mol.position)
                self.cells[cell_idx].append(mol)

    def get_potential_neighbors(self, molecule):
        """
        Gets a list of potential neighbors for a given molecule.

        This includes all molecules in the same cell and adjacent cells (27-cell cube).

        Args:
            molecule (Molecule): The molecule to find neighbors for.

        Returns:
            list: A list of Molecule objects that are potential neighbors.
        """
        if molecule.position is None:
            return []
            
        center_idx = self._get_cell_index(molecule.position)
        potential_neighbors = []
        
        # Iterate over the 3x3x3 cube of cells around the molecule's cell
        for dx in [-1, 0, 1]:
            for dy in [-1, 0, 1]:
                for dz in [-1, 0, 1]:
                    # Apply periodic boundary conditions to the cell indices
                    neighbor_cell_x = (center_idx[0] + dx) % self.grid_dims[0]
                    neighbor_cell_y = (center_idx[1] + dy) % self.grid_dims[1]
                    neighbor_cell_z = (center_idx[2] + dz) % self.grid_dims[2]
                    
                    neighbor_idx = (neighbor_cell_x, neighbor_cell_y, neighbor_cell_z)
                    
                    potential_neighbors.extend(self.cells[neighbor_idx])
        
        # The list may contain the molecule itself, which should be handled by the caller
        return potential_neighbors
