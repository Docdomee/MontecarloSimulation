import os
import yaml
from simulation import Simulation
from analysis import analyze_network
from visualization import visualize_network_3d, export_xyz, export_bonds
from plot_results import plot_simulation_data

def get_user_input_composition(monomer_info):
    # ... (unchanged) ...
    print("\n--- Define Molar Percentages (including initiator) ---")
    while True:
        molar_ratios = {}
        total_percentage = 0
        for key, details in monomer_info.items():
            prompt = f"- {details['full_name']} ({key}) [%]: "
            while True:
                try:
                    perc_str = input(prompt)
                    perc = float(perc_str) if perc_str else 0.0
                    if 0 <= perc <= 100:
                        molar_ratios[key] = perc / 100.0
                        total_percentage += perc
                        break
                    else:
                        print("Error: Percentage must be between 0 and 100.")
                except ValueError:
                    print("Error: Please enter a valid number.")

        print(f"\nTotal percentage entered: {total_percentage:.2f}%")
        if 99.9 < total_percentage < 100.1:
            total_ratio = sum(molar_ratios.values())
            if total_ratio > 0:
                return {k: v / total_ratio for k, v in molar_ratios.items()}
            else:
                print("Error: All percentages are zero. Please try again.")
        else:
            print("Error: The sum of percentages must be 100%. Please try again.")

def run_simulation(config, molar_ratios, mass_g, density_g_cm3, output_dir="results", silent=False):
    """
    Runs a single simulation with the given parameters and saves the output.
    """
    try:
        monomer_info = config["monomers"]

        # --- Simulation Setup ---
        sim = Simulation(config, molar_ratios, mass_g, density_g_cm3, silent=silent)
        is_initialized = sim.initialize_system()

        if not is_initialized:
            print(f"[{output_dir}] System initialization failed. Exiting.")
            return

        # --- Run Simulation ---
        sim.run()

        # --- Final Analysis & Output ---
        final_positioned_molecules = sim.get_positioned_molecules()
        analysis_results = analyze_network(final_positioned_molecules, monomer_info)

        # --- Exporting and Plotting Data ---
        os.makedirs(output_dir, exist_ok=True)
        export_xyz(final_positioned_molecules, sim.box_dimensions, monomer_info, filename=os.path.join(output_dir, "final_configuration.xyz"))
        export_bonds(final_positioned_molecules, filename=os.path.join(output_dir, "final_bonds.txt"))

        log_filepath = os.path.join(output_dir, "simulation_log.csv")
        sim.logger.save(log_filepath)
        plot_simulation_data(log_filepath)

        if not silent:
            print(f"[{output_dir}] Simulation finished. Conversion: {analysis_results['conversion_percent']:.2f}%")
        return analysis_results

    except Exception as e:
        print(f"\n[{output_dir}] An unexpected error occurred: {e}")
        import traceback
        traceback.print_exc()
        return None

def main_interactive():
    """Main entry point for interactive simulation."""
    try:
        with open("config.yaml", "r", encoding="utf-8") as f:
            config = yaml.safe_load(f)

        monomer_info = config["monomers"]

        # --- User Input ---
        molar_ratios = get_user_input_composition(monomer_info)

        while True:
            try:
                mass_g = float(input("Total system mass (g, e.g., 1e-11): "))
                if mass_g > 0: break
                else: print("Error: Mass must be positive.")
            except ValueError:
                print("Error: Please enter a valid number.")

        while True:
            try:
                density_str = input(f"Target density of the liquid mixture (g/cm^3, default {config['DEFAULT_TARGET_DENSITY_G_CM3']}): ")
                density_g_cm3 = float(density_str) if density_str else config['DEFAULT_TARGET_DENSITY_G_CM3']
                if density_g_cm3 > 0: break
                else: print("Error: Density must be positive.")
            except ValueError:
                print("Error: Please enter a valid number.")

        output_dir = "results/interactive_run"

        # --- Simulation Execution ---
        run_simulation(config, molar_ratios, mass_g, density_g_cm3, output_dir=output_dir)

    except FileNotFoundError:
        print("Error: config.yaml not found! Make sure it's in the same directory.")
    except Exception as e:
        print(f"\nAn unexpected error occurred: {e}")
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    main_interactive()
