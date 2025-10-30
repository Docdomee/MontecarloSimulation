import random
import numpy as np
import math
from molecule import Molecule
from cell_list import CellList
from logger import DataLogger # NEW
import utils
import analysis # NEW

class Simulation:
    """
    Manages the state and execution of the polymerization simulation.
    """
    def __init__(self, config, molar_ratios, total_mass_g, target_density_g_cm3):
        self.config = config
        self.molar_ratios = molar_ratios
        self.total_mass_g = total_mass_g
        self.target_density_g_cm3 = target_density_g_cm3
        
        self.molecules = []
        self.box_dimensions = None
        self.molecule_counts = {}
        self.positioned_molecules = []
        self.cell_list = None
        
        self.monomer_info = self.config["monomers"]
        
        self.avogadro = float(self.config["AVOGADRO_NUMBER"])
        self.kb_ev_k = float(self.config["BOLTZMANN_CONSTANT_EV_K"])
        self.temperature_k = float(self.config["SIMULATION_TEMPERATURE_K"])
        
        self.kbt_ev = self.kb_ev_k * self.temperature_k
        self.kj_mol_to_ev = 1 / 96.485 

        # Initialize the data logger
        self.logger = DataLogger()

    def get_positioned_molecules(self):
        return [m for m in self.molecules if m.position is not None]

    def initialize_system(self):
        """
        LOGICA DI INIZIALIZZAZIONE CORRETTA:
        1. Crea le molecole.
        2. Crea una scatola molto grande (bassa densità) per posizionarle facilmente.
        3. Posiziona casualmente tutte le molecole.
        4. Comprimi gradualmente la scatola fino alla densità target.
        5. Inizializza la cell list e procedi.
        """
        self._calculate_composition()
        
        if sum(self.molecule_counts.values()) == 0:
            print("Error: Effective number of molecules is zero. Halting.")
            return False

        self._create_molecules()

        print("\n--- Initializing system with a low-density box ---")
        initial_density_factor = 0.05
        initial_density = self.target_density_g_cm3 * initial_density_factor
        self._calculate_box_dimensions(density_override=initial_density)
        initial_volume = self.box_dimensions[0]**3
        
        self._position_molecules_randomly()
        self.positioned_molecules = self.get_positioned_molecules()
        if len(self.positioned_molecules) < len(self.molecules):
            print("Error: Failed to place all molecules even in a low-density box. Halting.")
            return False
        
        print("\n--- Compressing the system to target density ---")
        n_compression_steps = 100
        # Calcola il volume finale target
        effective_mass_g = sum( (count / self.avogadro) * self.monomer_info[m_type]["molar_mass"] for m_type, count in self.molecule_counts.items() )
        target_density_g_A3 = self.target_density_g_cm3 * (1e-8)**3
        final_volume_target = effective_mass_g / target_density_g_A3
        
        for step in range(1, n_compression_steps + 1):
            # --- FORMULA DI COMPRESSIONE CORRETTA ---
            # Interpola linearmente il volume dal valore iniziale a quello finale
            current_volume = initial_volume - (initial_volume - final_volume_target) * (step / n_compression_steps)
            new_side_length = current_volume**(1/3.0)
            
            scaling_factor = new_side_length / self.box_dimensions[0]
            
            for mol in self.molecules:
                mol.position *= scaling_factor
            
            self.box_dimensions = np.array([new_side_length] * 3)
            for mol in self.molecules:
                mol.position = utils.apply_pbc_to_position(mol.position, self.box_dimensions)

        print(f"Compression complete. Final box dimensions: {self.box_dimensions.round(2)} A (Volume: {self.box_dimensions[0]**3:.2f} A^3)")

        self.positioned_molecules = self.get_positioned_molecules()
        max_radius = max(m.collision_radius for m in self.molecules)
        cutoff = 2 * max_radius + self.config["ADDITIONAL_BONDING_DISTANCE"]

        # --- FASE 4: Finalizzazione ---
        self.positioned_molecules = self.get_positioned_molecules()
        max_radius = max(m.collision_radius for m in self.molecules)
        cutoff = 2 * max_radius + self.config["ADDITIONAL_BONDING_DISTANCE"]
        self.cell_list = CellList(self.box_dimensions, cutoff)
        self.cell_list.update(self.positioned_molecules)
        print(f"\nCell list initialized with a cutoff distance of {cutoff:.2f} Å.")
            
        return True

    def _calculate_composition(self):
        # ... (unchanged) ...
        print(f"\n--- Calculating Composition for Mass {self.total_mass_g:.4g} g ---")
        avg_molar_mass = sum(ratio * self.monomer_info[key]["molar_mass"] for key, ratio in self.molar_ratios.items())
        print(f"Average mixture molar mass: {avg_molar_mass:.2f} g/mol")
        
        total_moles = self.total_mass_g / avg_molar_mass
        print(f"Total moles in system: {total_moles:.4e} mol")

        total_molecule_count = round(total_moles * self.avogadro)
        
        raw_counts = {key: self.molar_ratios[key] * total_molecule_count for key in self.molar_ratios}
        
        limit = self.config["MAX_MOLECULES_FOR_VISUAL_DEMO"]
        if total_molecule_count > limit:
            scale_factor = limit / total_molecule_count
            self.molecule_counts = {key: round(count * scale_factor) for key, count in raw_counts.items()}
        else:
            self.molecule_counts = {key: round(count) for key, count in raw_counts.items()}

        final_count = sum(self.molecule_counts.values())
        print(f"Final counts for simulation (Total {final_count} molecules): {self.molecule_counts}")

    def _create_molecules(self):
        # ... (unchanged) ...
        self.molecules = []
        mol_id_counter = 0
        for m_type, count in self.molecule_counts.items():
            details = self.monomer_info[m_type]
            for _ in range(count):
                self.molecules.append(Molecule(mol_id_counter, m_type, details))
                mol_id_counter += 1
        print(f"\nCreated a list with {len(self.molecules)} molecule objects.")

    def _calculate_box_dimensions(self, density_override=None):
        effective_mass_g = sum(
            (count / self.avogadro) * self.monomer_info[m_type]["molar_mass"]
            for m_type, count in self.molecule_counts.items()
        )
        
        density_to_use = self.target_density_g_cm3 if density_override is None else density_override
        if density_override is not None:
            print(f"Calculating box for temporary density: {density_to_use:.3g} g/cm^3")
        else:
            print(f"Effective mass for {len(self.molecules)} simulated molecules: {effective_mass_g:.4e} g")

        target_density_g_A3 = density_to_use * (1e-8)**3
        
        if target_density_g_A3 <= 0:
            raise ValueError("Target density must be positive.")
            
        box_volume_A3 = effective_mass_g / target_density_g_A3
        box_side_A = box_volume_A3**(1/3.0)
        self.box_dimensions = np.array([box_side_A] * 3)
        print(f"Box dimensions: {self.box_dimensions.round(2)} A (Volume: {box_volume_A3:.2f} A^3)")

    def _calculate_potential_energy_single(self, mol):
        """Calculates the repulsive potential energy for a single molecule with its neighbors."""
        energy = 0.0
        k_repulsion = self.config["HARMONIC_REPULSION_K"]
        
        for neighbor in self.cell_list.get_potential_neighbors(mol):
            if mol.id == neighbor.id: continue
            
            dist_sq = utils.calculate_distance_squared_pbc(mol.position, neighbor.position, self.box_dimensions)
            sum_radii = mol.collision_radius + neighbor.collision_radius
            
            if dist_sq < sum_radii**2:
                dist = np.sqrt(dist_sq)
                overlap = sum_radii - dist
                energy += 0.5 * k_repulsion * overlap**2
        return energy
    # def _position_molecules_in_box(self):
    #     # ... (unchanged) ...
    #     while True:
    #         print(f"\n--- Choose Initial Positioning Method ---")
    #         choice = input("Select (1: Random with overlap check, 2: Grid): ")
    #         if choice == '1':
    #             self._position_molecules_randomly()
    #             break
    #         elif choice == '2':
    #             self._position_molecules_on_grid()
    #             break
    #         else:
    #             print("Invalid choice. Please select 1 or 2.")
    def _position_molecules_randomly(self):
        print(f"\nAttempting random placement for {len(self.molecules)} molecules...")
        max_attempts_per_molecule = 50000  # Aumentato per sicurezza
        positioned_count = 0
        
        # --- MODIFICA CHIAVE: Ordina le molecole per raggio, dalla più grande alla più piccola ---
        sorted_molecules = sorted(self.molecules, key=lambda m: m.collision_radius, reverse=True)
        
        # Lista temporanea per tenere traccia delle molecole già posizionate
        positioned_molecules_list = []

        for i, mol in enumerate(sorted_molecules):
            is_placed = False
            for _ in range(max_attempts_per_molecule):
                tentative_pos = np.random.uniform(0, self.box_dimensions)
                has_overlap = False
                # Controlla la sovrapposizione solo con le molecole già posizionate
                for other_mol in positioned_molecules_list:
                    dist_sq = utils.calculate_distance_squared_pbc(tentative_pos, other_mol.position, self.box_dimensions)
                    # Usa la somma dei raggi come criterio di collisione
                    if dist_sq < (mol.collision_radius + other_mol.collision_radius)**2:
                        has_overlap = True
                        break
                
                if not has_overlap:
                    mol.position = tentative_pos
                    positioned_molecules_list.append(mol) # Aggiungi alla lista delle posizionate
                    is_placed = True
                    positioned_count += 1
                    break
            
            if not is_placed:
                mol.position = None
        
        # Assicurati che la lista originale di molecole abbia le posizioni aggiornate
        # (non strettamente necessario se gli oggetti sono gli stessi, ma è una buona pratica)
        self.molecules = sorted_molecules

        print(f"Random placement complete. {positioned_count}/{len(self.molecules)} molecules positioned successfully.")   


    def _position_molecules_on_grid(self):
        # ... (unchanged) ...
        n_mol = len(self.molecules)
        if n_mol == 0: return
        print(f"\nPlacing {n_mol} molecules on a grid...")
        
        points_per_dim = math.ceil(n_mol**(1/3.0)) or 1
        spacings = self.box_dimensions / points_per_dim
        
        mol_idx = 0
        shuffled_molecules = random.sample(self.molecules, n_mol)
        
        for i, j, k in np.ndindex((points_per_dim, points_per_dim, points_per_dim)):
            if mol_idx < n_mol:
                center_pos = np.array([i + 0.5, j + 0.5, k + 0.5]) * spacings
                shuffled_molecules[mol_idx].position = center_pos
                mol_idx += 1
            else:
                break
        print("Grid placement complete.")

    def run(self):
        """Runs the main simulation loop and logs data at each cycle."""
        num_cycles = self.config["SIMULATION_CYCLES"]
        print(f"\n--- Starting Combined Simulation ({num_cycles} cycles at {self.temperature_k} K) ---")

        for cycle in range(num_cycles):
            print(f"\n-- Simulation Cycle {cycle + 1}/{num_cycles} --")
            for mol in self.positioned_molecules:
                if mol.is_radical_end:
                    mol.radical_age += 1
            self._run_mc_movement_step()
            bonds_this_cycle, transfers_this_cycle, disps_this_cycle = self._run_polymerization_step()
            
            # --- Data Logging for the current cycle ---
            num_radicals = sum(1 for m in self.positioned_molecules if m.is_radical_end)
            active_initiators = sum(1 for m in self.positioned_molecules if m.is_initiator and m.get_num_active_sites() > 0)
            
            # Perform analysis at the end of the cycle
            analysis_results = analysis.analyze_network(self.positioned_molecules, self.monomer_info)

            # Prepare data dictionary for the logger
            log_data = {
                'cycle': cycle + 1,
                'bonds_formed': bonds_this_cycle,
                'transfers': transfers_this_cycle,
                'disproportions': disps_this_cycle,
                'active_monomer_sites': analysis_results['active_monomer_sites'],
                'radical_ends': num_radicals,
                'active_initiators': active_initiators,
                'conversion_percent': analysis_results['conversion_percent'],
                'num_clusters': analysis_results['num_clusters'],
                'largest_cluster_monomers': analysis_results['largest_cluster_monomers'],
                'Mn_polymers': analysis_results['Mn_polymers'],
                'Mw_polymers': analysis_results['Mw_polymers'],
                'PDI_polymers': analysis_results['PDI_polymers']
            }
            self.logger.log_cycle(log_data)
            
            print(f"End of Cycle {cycle+1}: Conversion: {analysis_results['conversion_percent']:.2f}%, PDI: {analysis_results['PDI_polymers']:.2f}")

            if num_radicals == 0 and active_initiators == 0 and cycle < num_cycles - 1:
                print("No active initiators or radical ends remain. Halting polymerization cycles.")
                break

    def _run_mc_movement_step(self):
        """Performs MC movement steps using the Metropolis-Hastings criterion based on a soft potential."""
        num_steps = len(self.positioned_molecules) * self.config["MOVEMENT_STEPS_FACTOR_PER_MOLECULE"]
        max_disp = self.config["MAX_MOLECULE_DISPLACEMENT"]
        print(f"\n--- Simulating MC Movement (Steps: {num_steps}) with Metropolis criterion ---")
        
        if not self.positioned_molecules:
            print("No molecules to move.")
            return

        accepted_moves = 0
        for _ in range(num_steps):
            mol_to_move = random.choice(self.positioned_molecules)
            
            # 1. Calcola l'energia prima della mossa
            e_old = self._calculate_potential_energy_single(mol_to_move)
            
            # 2. Proponi una mossa
            original_pos = np.copy(mol_to_move.position)
            displacement = np.random.uniform(-max_disp, max_disp, size=3)
            mol_to_move.position = utils.apply_pbc_to_position(original_pos + displacement, self.box_dimensions)
            
            # 3. Calcola l'energia dopo la mossa
            e_new = self._calculate_potential_energy_single(mol_to_move)
            
            # 4. Applica il criterio di Metropolis-Hastings
            delta_e = e_new - e_old
            
            if delta_e < 0 or (self.kbt_ev > 0 and random.random() < math.exp(-delta_e / self.kbt_ev)):
                # Accetta la mossa
                accepted_moves += 1
            else:
                # Rifiuta la mossa, torna alla posizione originale
                mol_to_move.position = original_pos
        
        self.cell_list.update(self.positioned_molecules)
        acceptance_ratio = (accepted_moves / num_steps) * 100 if num_steps > 0 else 0
        print(f"Movement complete. Acceptance ratio: {acceptance_ratio:.2f}%. Cell list rebuilt.")

    def _calculate_reaction_probability(self, mol1, mol2, reaction_type):
        # ... (unchanged) ...
        if self.kbt_ev <= 0: return 0.0

        if reaction_type == 'initiation':
            pre_exponential_factor = mol1.k_d_pre_exponential * mol1.efficiency_factor * mol2.k_p_pre_exponential
            ea_kj_mol = (mol1.ea_init_kj_mol + mol2.ea_prop_kj_mol) / 2.0
        elif reaction_type == 'propagation':
            pre_exponential_factor = mol1.k_p_pre_exponential * mol2.k_p_pre_exponential
            ea_kj_mol = (mol1.ea_prop_kj_mol + mol2.ea_prop_kj_mol) / 2.0
        elif reaction_type == 'termination_comb':
            pre_exponential_factor = mol1.k_t_comb_pre_exponential * mol2.k_t_comb_pre_exponential
            ea_kj_mol = (mol1.ea_term_comb_kj_mol + mol2.ea_term_comb_kj_mol) / 2.0
        elif reaction_type == 'termination_disp':
            pre_exponential_factor = mol1.k_t_disp_pre_exponential * mol2.k_t_disp_pre_exponential
            ea_kj_mol = (mol1.ea_term_disp_kj_mol + mol2.ea_term_disp_kj_mol) / 2.0
        elif reaction_type == 'chain_transfer':
            pre_exponential_factor = mol1.k_tr_pre_exponential * mol2.k_tr_pre_exponential
            ea_kj_mol = (mol1.ea_transfer_kj_mol + mol2.ea_transfer_kj_mol) / 2.0
        else:
            return 0.0

        ea_ev = ea_kj_mol * self.kj_mol_to_ev
        prob_scaling_factor = 1.5e-13 # Adjusted from 1.0e-14
        
        probability = pre_exponential_factor * prob_scaling_factor * math.exp(-ea_ev / self.kbt_ev)
        
        return max(0.0, min(1.0, probability))

    # In simulation.py, sostituisci tutto il vecchio metodo con questo

    def _run_polymerization_step(self):
        num_attempts = len(self.positioned_molecules) * self.config["REACTION_ATTEMPTS_FACTOR_PER_MOLECULE"]
        dist_add = self.config["ADDITIONAL_BONDING_DISTANCE"]
        min_age_for_termination = self.config.get("MINIMUM_RADICAL_AGE_FOR_TERMINATION", 0)
        
        prob_weights_dict = self.config["REACTION_TYPE_WEIGHTS"]
        reaction_choices = list(prob_weights_dict.keys())
        weights = list(prob_weights_dict.values())

        print(f"\n--- Simulating Polymerization (Attempts: {num_attempts}) ---")
        bonds_formed, transfers_done, disproportions_done = 0, 0, 0

        for _ in range(num_attempts):
            active_initiators = [m for m in self.positioned_molecules if m.is_initiator and m.get_num_active_sites() > 0]
            growing_chains = [m for m in self.positioned_molecules if m.is_radical_end and m.get_num_active_sites() > 0]
            
            if not active_initiators and not growing_chains: break 

            reaction_type = random.choices(reaction_choices, weights=weights, k=1)[0]
            
            # --- Iniziazione ---
            if reaction_type == 'initiation' and active_initiators:
                initiator = random.choice(active_initiators)
                for monomer in self.cell_list.get_potential_neighbors(initiator):
                    if not monomer.is_initiator and not monomer.is_radical_end and monomer.get_num_active_sites() > 0:
                        dist_sq = utils.calculate_distance_squared_pbc(initiator.position, monomer.position, self.box_dimensions)
                        reaction_dist_sq = (initiator.collision_radius + monomer.collision_radius + dist_add)**2
                        if dist_sq < reaction_dist_sq:
                            prob = self._calculate_reaction_probability(initiator, monomer, 'initiation')
                            if random.random() < prob:
                                if self._form_bond(initiator, monomer):
                                    monomer.is_radical_end = True
                                    monomer.initiated_by_id = initiator.id
                                    monomer.radical_age = 0 # Reset age for new radical
                                    bonds_formed += 1
                                    break
            
            # --- Propagazione ---
            elif reaction_type == 'propagation' and growing_chains:
                chain1 = random.choice(growing_chains)
                for monomer in self.cell_list.get_potential_neighbors(chain1):
                    if monomer.id != chain1.id and not monomer.is_initiator and not monomer.is_radical_end and monomer.get_num_active_sites() > 0:
                        dist_sq = utils.calculate_distance_squared_pbc(chain1.position, monomer.position, self.box_dimensions)
                        reaction_dist_sq = (chain1.collision_radius + monomer.collision_radius + dist_add)**2
                        if dist_sq < reaction_dist_sq:
                            prob = self._calculate_reaction_probability(chain1, monomer, 'propagation')
                            if random.random() < prob:
                                if self._form_bond(chain1, monomer):
                                    chain1.is_radical_end = False
                                    monomer.is_radical_end = True
                                    monomer.radical_age = 0 # Reset age for new radical
                                    if chain1.initiated_by_id is not None:
                                        monomer.initiated_by_id = chain1.initiated_by_id
                                    bonds_formed += 1
                                    break

            # --- Terminazione per Combinazione ---
            elif reaction_type == 'termination_comb' and len(growing_chains) >= 2:
                chain1 = random.choice(growing_chains)
                for chain2 in self.cell_list.get_potential_neighbors(chain1):
                    if chain1.id != chain2.id and chain2.is_radical_end:
                        # CRUCIAL CHECK: Both radicals must be old enough to terminate
                        if chain1.radical_age >= min_age_for_termination and chain2.radical_age >= min_age_for_termination:
                            dist_sq = utils.calculate_distance_squared_pbc(chain1.position, chain2.position, self.box_dimensions)
                            reaction_dist_sq = (chain1.collision_radius + chain2.collision_radius + dist_add)**2
                            if dist_sq < reaction_dist_sq:
                                prob = self._calculate_reaction_probability(chain1, chain2, 'termination_comb')
                                if random.random() < prob:
                                    if self._form_bond(chain1, chain2):
                                        chain1.is_radical_end = False
                                        chain2.is_radical_end = False
                                        bonds_formed += 1
                                        break

            # --- Terminazione per Disproporzionamento ---
            elif reaction_type == 'termination_disp' and len(growing_chains) >= 2:
                chain1 = random.choice(growing_chains)
                for chain2 in self.cell_list.get_potential_neighbors(chain1):
                    if chain1.id != chain2.id and chain2.is_radical_end:
                        # CRUCIAL CHECK: Both radicals must be old enough to terminate
                        if chain1.radical_age >= min_age_for_termination and chain2.radical_age >= min_age_for_termination:
                            dist_sq = utils.calculate_distance_squared_pbc(chain1.position, chain2.position, self.box_dimensions)
                            reaction_dist_sq = (chain1.collision_radius + chain2.collision_radius + dist_add)**2
                            if dist_sq < reaction_dist_sq:
                                prob = self._calculate_reaction_probability(chain1, chain2, 'termination_disp')
                                if random.random() < prob:
                                    chain1.is_radical_end = False
                                    chain2.is_radical_end = False
                                    disproportions_done += 1
                                    break

            # --- Trasferimento di Catena ---
            elif reaction_type == 'chain_transfer' and growing_chains:
                chain_rad = random.choice(growing_chains)
                for target in self.cell_list.get_potential_neighbors(chain_rad):
                    if target.id != chain_rad.id and not target.is_initiator and not target.is_radical_end:
                        dist_sq = utils.calculate_distance_squared_pbc(chain_rad.position, target.position, self.box_dimensions)
                        reaction_dist_sq = (chain_rad.collision_radius + target.collision_radius + dist_add)**2
                        if dist_sq < reaction_dist_sq:
                            prob = self._calculate_reaction_probability(chain_rad, target, 'chain_transfer')
                            if random.random() < prob:
                                chain_rad.is_radical_end = False
                                target.is_radical_end = True
                                target.radical_age = 0 # Reset age for new radical
                                target.initiated_by_id = target.id 
                                transfers_done += 1
                                break 
        
        print(f"Polymerization complete. {bonds_formed} bonds, {transfers_done} transfers, {disproportions_done} disproportions.")
        return bonds_formed, transfers_done, disproportions_done

    def _form_bond(self, mol1, mol2):
        # ... (unchanged) ...
        site1_idx = mol1.find_random_active_site_index()
        site2_idx = mol2.find_random_active_site_index()

        if site1_idx is not None and site2_idx is not None:
            site1 = mol1.reactive_sites[site1_idx]
            site2 = mol2.reactive_sites[site2_idx]
            
            site1["is_active"] = False
            site1["bonded_to_molecule_id"] = mol2.id
            site1["bonded_to_site_id_on_other_molecule"] = site2["local_site_id"]
            
            site2["is_active"] = False
            site2["bonded_to_molecule_id"] = mol1.id
            site2["bonded_to_site_id_on_other_molecule"] = site1["local_site_id"]
            
            return True
        return False

