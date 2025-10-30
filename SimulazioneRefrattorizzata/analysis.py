import numpy as np
from collections import deque

def analyze_network(molecules, monomer_info):
    """
    Analyzes the polymer network to calculate conversion, cluster properties,
    and molecular weight distribution. Returns a dictionary of results.
    """
    if not molecules:
        return {
            'conversion_percent': 0, 'num_clusters': 0, 'largest_cluster_monomers': 0,
            'active_monomer_sites': 0, 'Mn_polymers': 0, 'Mw_polymers': 0, 'PDI_polymers': 0
        }

    # --- 1. Calculate Degree of Conversion ---
    initial_sites = sum(m.base_functionality for m in molecules if not m.is_initiator)
    current_active_sites = sum(m.get_num_active_sites() for m in molecules if not m.is_initiator)
    consumed_sites = initial_sites - current_active_sites
    conversion = (consumed_sites / initial_sites) * 100 if initial_sites > 0 else 0

    # --- 2. Identify Clusters using Breadth-First Search (BFS) ---
    mol_map = {mol.id: mol for mol in molecules}
    visited_ids = set()
    all_clusters = []

    for mol in molecules:
        if mol.id not in visited_ids:
            current_cluster_mols = []
            q = deque([mol])
            visited_ids.add(mol.id)
            
            while q:
                current_mol = q.popleft()
                current_cluster_mols.append(current_mol)
                
                for site in current_mol.reactive_sites:
                    if not site["is_active"]:
                        neighbor_id = site["bonded_to_molecule_id"]
                        if neighbor_id is not None and neighbor_id not in visited_ids:
                            if neighbor_id in mol_map: # Ensure neighbor is in the current list
                                visited_ids.add(neighbor_id)
                                q.append(mol_map[neighbor_id])
            all_clusters.append(current_cluster_mols)
            
    # --- 3. Calculate Cluster Properties and MWD for polymeric chains ---
    largest_cluster_monomer_count = 0
    polymer_clusters = [] # Clusters with more than 1 monomer

    for cluster in all_clusters:
        num_monomers = sum(1 for m in cluster if not m.is_initiator)
        if num_monomers > largest_cluster_monomer_count:
            largest_cluster_monomer_count = num_monomers
        if num_monomers > 1:
            cluster_mass = sum(monomer_info[m.type]["molar_mass"] for m in cluster)
            polymer_clusters.append({'mass': cluster_mass, 'count': 1})

    # Calculate Mn, Mw, PDI
    Mn = 0
    Mw = 0
    PDI = 0
    if polymer_clusters:
        sum_ni_mi = sum(c['mass'] for c in polymer_clusters)
        sum_ni = len(polymer_clusters)
        sum_ni_mi2 = sum(c['mass']**2 for c in polymer_clusters)
        
        Mn = sum_ni_mi / sum_ni if sum_ni > 0 else 0
        Mw = sum_ni_mi2 / sum_ni_mi if sum_ni_mi > 0 else 0
        PDI = Mw / Mn if Mn > 0 else 0

    # Ensure this function returns a dictionary with all the required keys
    return {
        'conversion_percent': conversion,
        'num_clusters': len(all_clusters),
        'largest_cluster_monomers': largest_cluster_monomer_count,
        'active_monomer_sites': current_active_sites,
        'Mn_polymers': Mn,
        'Mw_polymers': Mw,
        'PDI_polymers': PDI
    }

