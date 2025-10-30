import csv
import os

class DataLogger:
    """
    Handles logging simulation data to a CSV file over time.
    """
    def __init__(self, filename="simulation_log.csv"):
        self.filename = filename
        self.fieldnames = [
            'cycle', 'bonds_formed', 'transfers', 'disproportions',
            'active_monomer_sites', 'radical_ends', 'active_initiators',
            'conversion_percent', 'num_clusters', 'largest_cluster_monomers',
            'Mn_polymers', 'Mw_polymers', 'PDI_polymers'
        ]
        self.data = []

        # Create output directory if it doesn't exist
        output_dir = "results"
        if not os.path.exists(output_dir):
            os.makedirs(output_dir)
        self.filepath = os.path.join(output_dir, self.filename)

        print(f"Data logger initialized. Results will be saved to: {self.filepath}")

    def log_cycle(self, cycle_data):
        """
        Stores the data from a single simulation cycle.
        
        Args:
            cycle_data (dict): A dictionary containing the data for the cycle,
                               matching the fieldnames.
        """
        self.data.append(cycle_data)
        print(f"Logger: Data for cycle {cycle_data.get('cycle', -1)} recorded.")

    def save(self):
        """
        Writes all logged data to the CSV file.
        """
        if not self.data:
            print("Logger: No data to save.")
            return

        try:
            with open(self.filepath, 'w', newline='') as csvfile:
                writer = csv.DictWriter(csvfile, fieldnames=self.fieldnames)
                writer.writeheader()
                writer.writerows(self.data)
            print(f"Logger: Successfully saved simulation log to {self.filepath}")
        except IOError as e:
            print(f"Logger: Error saving file! {e}")

