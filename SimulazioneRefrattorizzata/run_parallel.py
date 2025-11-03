import multiprocessing
import os
import sys
import yaml
from main import run_simulation
from functools import partial
import itertools

def print_help():
    """Prints a help message explaining how to set up simulation parameters."""
    help_message = """
    To configure parallel simulations, edit the `run_parallel.py` script.

    1. Constant Parameters:
       - Modify the `constant_params` dictionary to set parameters that are the same for all simulation runs.
       - 'mass_g': Total mass of the system in grams.
       - 'density_g_cm3': Target density of the system in g/cm^3.

    2. Variable Parameters:
       - The `simulation_runs` list contains dictionaries, where each dictionary defines a single simulation run.
       - 'molar_ratios': A dictionary defining the molar ratios of the monomers and initiator. The keys are the names of the species as defined in `config.yaml`, and the values are their molar ratios. The sum of the ratios should be 1.0.
       - 'output_dir': The directory where the results of the simulation will be saved. Each run should have a unique output directory.

    Example of a single simulation run definition:
    run1 = {
        'molar_ratios': {'INIT': 0.01, 'NVC': 0.99, 'BisGMA': 0.0, 'PEGDA': 0.0, 'TEGDA': 0.0},
        'output_dir': 'results/run1_NVC'
    }

    You can add as many run definitions to the `simulation_runs` list as you need.
    """
    print(help_message)

def worker(config, constant_params, run_params):
    """
    Worker function to run a single simulation.
    """
    molar_ratios = run_params['molar_ratios']
    output_dir = run_params['output_dir']

    mass_g = constant_params['mass_g']
    density_g_cm3 = constant_params['density_g_cm3']

    print(f"--- Starting simulation in {output_dir} ---")
    run_simulation(config, molar_ratios, mass_g, density_g_cm3, output_dir, silent=True)
    print(f"--- Finished simulation in {output_dir} ---")

def main():
    """
    Main function to run simulations in parallel.
    """
    if '--help' in sys.argv or '-h' in sys.argv:
        print_help()
        return

    # Get the directory where the script is located
    script_dir = os.path.dirname(os.path.abspath(__file__))
    config_path = os.path.join(script_dir, "config.yaml")

    # Load base configuration
    with open(config_path, "r", encoding="utf-8") as f:
        config = yaml.safe_load(f)

    # --- Define Simulation Parameters ---

    # Constant parameters for all runs
    constant_params = {
        'mass_g': 1e-11,
        'density_g_cm3': config['DEFAULT_TARGET_DENSITY_G_CM3']
    }

    # Variable parameters for different runs
    simulation_runs = []

    # Example: Three different molar ratios
    run1_ratios = {'INIT': 0.01, 'NVC': 0.99, 'BisGMA': 0.0, 'PEGDA': 0.0, 'TEGDA': 0.0}
    run2_ratios = {'INIT': 0.01, 'NVC': 0.0, 'BisGMA': 0.99, 'PEGDA': 0.0, 'TEGDA': 0.0}
    run3_ratios = {'INIT': 0.01, 'NVC': 0.49, 'BisGMA': 0.50, 'PEGDA': 0.0, 'TEGDA': 0.0}

    simulation_runs.append({'molar_ratios': run1_ratios, 'output_dir': os.path.join(script_dir, 'results/run1_NVC')})
    simulation_runs.append({'molar_ratios': run2_ratios, 'output_dir': os.path.join(script_dir, 'results/run2_BisGMA')})
    simulation_runs.append({'molar_ratios': run3_ratios, 'output_dir': os.path.join(script_dir, 'results/run3_NVC_BisGMA')})

    # --- Run Simulations in Parallel ---
    num_processes = multiprocessing.cpu_count()
    print(f"Running {len(simulation_runs)} simulations on {num_processes} cores.")

    # Use partial to pass the constant config and params to the worker
    worker_partial = partial(worker, config, constant_params)

    with multiprocessing.Pool(processes=num_processes) as pool:
        pool.map(worker_partial, simulation_runs)

    print("--- All simulations completed ---")

if __name__ == "__main__":
    # Change the current working directory to the script's directory
    # This ensures that all relative paths in the simulation code work correctly
    script_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(script_dir)
    main()
