import pandas as pd
import matplotlib.pyplot as plt
import os

def plot_simulation_data(csv_filepath="results/simulation_log.csv"):
    """
    Reads the simulation log file and generates a plot of the key kinetics.
    """
    if not os.path.exists(csv_filepath):
        print(f"Plotting Error: Log file not found at {csv_filepath}")
        return

    try:
        df = pd.read_csv(csv_filepath)
    except pd.errors.EmptyDataError:
        print("Plotting Error: The log file is empty. No data to plot.")
        return

    print(f"Generating plots from {csv_filepath}...")

    fig, axs = plt.subplots(2, 2, figsize=(15, 12))
    fig.suptitle('Simulation Kinetics and Polymer Properties', fontsize=16)

    # 1. Conversion vs. Cycle
    axs[0, 0].plot(df['cycle'], df['conversion_percent'], marker='o', linestyle='-', color='b')
    axs[0, 0].set_title('Monomer Conversion vs. Cycle')
    axs[0, 0].set_xlabel('Simulation Cycle')
    axs[0, 0].set_ylabel('Conversion (%)')
    axs[0, 0].grid(True)
    axs[0, 0].set_ylim(0, 101)

    # 2. Molecular Weight vs. Cycle
    axs[0, 1].plot(df['cycle'], df['Mn_polymers'], marker='s', linestyle='--', color='r', label='Mn (Number Avg)')
    axs[0, 1].plot(df['cycle'], df['Mw_polymers'], marker='^', linestyle='--', color='g', label='Mw (Weight Avg)')
    axs[0, 1].set_title('Average Molecular Weight vs. Cycle')
    axs[0, 1].set_xlabel('Simulation Cycle')
    axs[0, 1].set_ylabel('Molecular Weight (g/mol)')
    axs[0, 1].legend()
    axs[0, 1].grid(True)
    axs[0, 1].set_yscale('log') # MWD often spans orders of magnitude

    # 3. PDI vs. Cycle
    axs[1, 0].plot(df['cycle'], df['PDI_polymers'], marker='x', linestyle=':', color='purple')
    axs[1, 0].set_title('Polydispersity Index (PDI) vs. Cycle')
    axs[1, 0].set_xlabel('Simulation Cycle')
    axs[1, 0].set_ylabel('PDI (Mw/Mn)')
    axs[1, 0].grid(True)
    axs[1, 0].set_ylim(bottom=1) # PDI cannot be less than 1

    # 4. Number of Clusters vs. Cycle
    axs[1, 1].plot(df['cycle'], df['num_clusters'], marker='d', linestyle='-', color='orange')
    axs[1, 1].set_title('Number of Clusters vs. Cycle')
    axs[1, 1].set_xlabel('Simulation Cycle')
    axs[1, 1].set_ylabel('Total Number of Clusters')
    axs[1, 1].grid(True)

    plt.tight_layout(rect=[0, 0.03, 1, 0.95])
    
    # Save the figure
    output_path = "results/simulation_kinetics.png"
    plt.savefig(output_path)
    print(f"Kinetics plot saved to {output_path}")
    plt.close()
