Polymerization Simulation Suite
This project is a Monte Carlo simulation tool for studying radical polymerization in a 3D space. It models the initiation, propagation, and termination steps of polymerization for a configurable mix of monomers.
Project Structure
The project has been refactored into a modular structure for clarity and extensibility:
* main.py: The main entry point for running the simulation. Handles user input and orchestrates the simulation process.
* simulation.py: Contains the core Simulation class that manages the state and steps of the simulation (initialization, movement, polymerization).
* molecule.py: Defines the Molecule class, representing the individual monomers and initiators.
* analysis.py: Provides functions for analyzing the final polymer network (e.g., calculating conversion, cluster size, etc.).
* visualization.py: Includes functions for generating 3D plots of the molecular system and exporting data to standard formats (.xyz, bond lists).
* utils.py: Contains utility functions, primarily for handling Periodic Boundary Conditions (PBC).
* config.yaml: A configuration file where all scientific and simulation parameters are defined. This allows for running different experiments without changing the source code.
* requirements.txt: A list of the necessary Python libraries for this project.
How to Run
1. Install Dependencies:
pip install -r requirements.txt

2. Adjust Parameters (Optional):
Modify the config.yaml file to set up the desired chemical system and simulation parameters.
3. Run the Simulation:
python main.py

The script will then prompt you for the molar composition and total mass of the system.