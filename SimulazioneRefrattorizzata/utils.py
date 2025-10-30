import numpy as np

def calculate_distance_vector_pbc(pos1, pos2, box_dims):
    """
    Calculates the shortest vector between two points in a periodic box.
    Vector points from pos2 to pos1.
    """
    delta = pos1 - pos2
    delta -= box_dims * np.round(delta / box_dims)
    return delta

def calculate_distance_squared_pbc(pos1, pos2, box_dims):
    """
    Calculates the squared shortest distance between two points in a periodic box.
    """
    if pos1 is None or pos2 is None:
        return float('inf')
    
    delta_pbc = calculate_distance_vector_pbc(np.asarray(pos1), np.asarray(pos2), box_dims)
    return np.sum(delta_pbc**2)

def apply_pbc_to_position(position, box_dims):
    """
    Applies periodic boundary conditions to wrap a position back into the box.
    The box is assumed to start at (0,0,0).
    """
    return position % box_dims

