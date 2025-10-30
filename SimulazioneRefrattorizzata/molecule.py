import random
import numpy as np

class Molecule:
    """
    Represents a single monomer or initiator molecule in the simulation.
    """
    def __init__(self, molecule_id, monomer_type, details):
        self.id = molecule_id
        self.type = monomer_type
        self.position = None 
        
        self.full_name = details.get("full_name", "Unknown")
        self.base_functionality = int(details.get("functionality", 0))
        self.collision_radius = float(details.get("collision_radius", 1.0))
        self.is_initiator = details.get("is_initiator", False)
        
        self.is_radical_end = False 
        self.radical_age = 0
        self.initiated_by_id = None 
        
        # Explicitly cast all kinetic and energy parameters to float to prevent TypeErrors
        self.k_d_pre_exponential = float(details.get("k_d_pre_exponential", 0.0))
        self.efficiency_factor = float(details.get("efficiency_factor", 0.0))
        self.k_p_pre_exponential = float(details.get("k_p_pre_exponential", 0.0))
        self.k_t_comb_pre_exponential = float(details.get("k_t_comb_pre_exponential", 0.0))
        self.k_t_disp_pre_exponential = float(details.get("k_t_disp_pre_exponential", 0.0))
        self.k_tr_pre_exponential = float(details.get("k_tr_pre_exponential", 0.0))

        self.ea_init_kj_mol = float(details.get("activation_energy_init_kj_mol", 1e6))
        self.ea_prop_kj_mol = float(details.get("activation_energy_prop_kj_mol", 1e6))
        self.ea_term_comb_kj_mol = float(details.get("activation_energy_term_comb_kj_mol", 1e6))
        self.ea_term_disp_kj_mol = float(details.get("activation_energy_term_disp_kj_mol", 1e6))
        self.ea_transfer_kj_mol = float(details.get("activation_energy_transfer_kj_mol", 1e6))

        self.reactive_sites = []
        self._initialize_reactive_sites()

    def _initialize_reactive_sites(self):
        self.reactive_sites = []
        for i in range(self.base_functionality):
            self.reactive_sites.append({
                "local_site_id": i,
                "is_active": True, 
                "bonded_to_molecule_id": None,
                "bonded_to_site_id_on_other_molecule": None
            })

    def get_num_active_sites(self):
        return sum(1 for site in self.reactive_sites if site["is_active"])

    def find_random_active_site_index(self):
        active_site_indices = [i for i, site in enumerate(self.reactive_sites) if site["is_active"]]
        return random.choice(active_site_indices) if active_site_indices else None
    
    def get_num_bonds_formed(self): 
        return self.base_functionality - self.get_num_active_sites()

    def __repr__(self):
        pos_str = f"Pos: {np.array(self.position).round(2)}" if self.position is not None else 'UNPOSITIONED'
        active_sites_str = f"Active Sites: {self.get_num_active_sites()}/{self.base_functionality}"
        radical_str = "RADICAL" if self.is_radical_end else ""
        type_str = "INIT" if self.is_initiator else self.type
        
        return (f"Molecule(ID: {self.id}, Type: {type_str}, {pos_str}, {active_sites_str}, "
                f"Bonds: {self.get_num_bonds_formed()}, Radius: {self.collision_radius} {radical_str})")

