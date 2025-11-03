import csv
import os

class DataLogger:
    def __init__(self):
        self.fieldnames = [
            'cycle', 'bonds_formed', 'transfers', 'disproportions',
            'active_monomer_sites', 'radical_ends', 'active_initiators',
            'conversion_percent', 'num_clusters', 'largest_cluster_monomers',
            'Mn_polymers', 'Mw_polymers', 'PDI_polymers'
        ]
        self.data = []

    def log_cycle(self, cycle_data):
        self.data.append(cycle_data)

    def save(self, filepath):
        if not self.data:
            return

        try:
            os.makedirs(os.path.dirname(filepath), exist_ok=True)
            with open(filepath, 'w', newline='') as csvfile:
                writer = csv.DictWriter(csvfile, fieldnames=self.fieldnames)
                writer.writeheader()
                writer.writerows(self.data)
        except IOError as e:
            print(f"Logger: Error saving file to {filepath}! {e}")
