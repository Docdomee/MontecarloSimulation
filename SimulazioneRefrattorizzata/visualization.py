import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import numpy as np
import os
import utils

def visualize_network_3d(molecules, box_dims, monomer_info, title="3D Network Visualization"):
    """
    Creates a 3D plot of the molecular system and its bonds.
    """
    if not molecules:
        print("Visualization: No molecules to plot.")
        return

    fig = plt.figure(figsize=(12, 10))
    ax = fig.add_subplot(111, projection='3d')
    mols_by_id = {mol.id: mol for mol in molecules}

    # Plot molecules
    plotted_labels = {}
    for mol in molecules:
        color = monomer_info.get(mol.type, {}).get("color", "gray")
        marker_size = (mol.collision_radius**2) * 20
        edge_color, line_width, marker = 'black', 0.3, 'o'
        
        label = f"{mol.type} ({monomer_info[mol.type]['full_name']})"
        legend_label = label if label not in plotted_labels else ""
        if legend_label: plotted_labels[label] = color

        if mol.is_initiator:
            marker = 'P'
            marker_size *= 1.2
        elif mol.initiated_by_id is not None:
            edge_color = 'yellow'
            line_width = 2.5
        
        ax.scatter(mol.position[0], mol.position[1], mol.position[2],
                   c=color, marker=marker, label=legend_label,
                   s=marker_size, alpha=0.8, edgecolors=edge_color, linewidths=line_width)

    # Plot bonds
    plotted_bonds = set()
    for mol1 in molecules:
        for site1 in mol1.reactive_sites:
            if not site1["is_active"] and site1["bonded_to_molecule_id"] is not None:
                mol2_id = site1["bonded_to_molecule_id"]
                bond_id = tuple(sorted((mol1.id, mol2_id)))
                if bond_id in plotted_bonds: continue
                
                plotted_bonds.add(bond_id)
                mol2 = mols_by_id.get(mol2_id)
                if mol2 and mol2.position is not None:
                    pos1 = mol1.position
                    # Get wrapped position of mol2 for plotting
                    pos2_wrapped = pos1 + utils.calculate_distance_vector_pbc(mol2.position, pos1, box_dims)
                    ax.plot([pos1[0], pos2_wrapped[0]], [pos1[1], pos2_wrapped[1]], [pos1[2], pos2_wrapped[2]],
                            'k-', lw=0.8, alpha=0.6)
    
    # Set plot limits and labels
    ax.set_xlabel("X (Å)")
    ax.set_ylabel("Y (Å)")
    ax.set_zlabel("Z (Å)")
    ax.set_title(title, fontsize=16)
    ax.set_box_aspect((1,1,1)) # Enforce cubic aspect ratio for visualization
    
    # Create legend
    handles = [plt.Line2D([0], [0], marker='o', color='w', label=label,
                          markersize=10, markerfacecolor=color) for label, color in plotted_labels.items()]
    if handles:
        ax.legend(handles=handles, title="Component Types", fontsize=9, loc='upper left', bbox_to_anchor=(1.05, 1))

    plt.tight_layout(rect=[0, 0, 0.85, 1])
    plt.show()

def export_xyz(molecules, box_dims, monomer_info, filename="config_final.xyz"):
    """Exports the final configuration to an .xyz file."""
    if not molecules:
        print(f"Export: No molecules to export to {filename}.")
        return
        
    with open(filename, 'w') as f:
        f.write(f"{len(molecules)}\n")
        f.write(f"Box: {box_dims[0]:.3f} {box_dims[1]:.3f} {box_dims[2]:.3f} (Angstrom)\n")
        for mol in molecules:
            # Use first two letters of type as element, or "In" for initiator
            element_symbol = "In" if mol.is_initiator else mol.type[:2].capitalize()
            f.write(f"{element_symbol:<2} {mol.position[0]:>10.4f} {mol.position[1]:>10.4f} {mol.position[2]:>10.4f}\n")
            
    print(f"Configuration exported to: {os.path.abspath(filename)}")

def export_bonds(molecules, filename="bonds_final.txt"):
    """Exports the list of formed bonds to a text file."""
    exported_bonds = set()
    num_bonds_written = 0
    with open(filename, 'w') as f:
        f.write("# Mol1_ID Mol1_Type Site1_ID Mol2_ID Mol2_Type Site2_ID\n")
        for mol1 in molecules:
            for site1 in mol1.reactive_sites:
                if not site1["is_active"] and site1["bonded_to_molecule_id"] is not None:
                    mol2_id = site1["bonded_to_molecule_id"]
                    site2_id = site1["bonded_to_site_id_on_other_molecule"]
                    
                    # Create a unique, order-independent ID for the bond
                    bond_id = tuple(sorted(((mol1.id, site1["local_site_id"]), (mol2_id, site2_id))))
                    
                    if bond_id not in exported_bonds:
                        mol2 = next((m for m in molecules if m.id == mol2_id), None)
                        if mol2:
                            f.write(f"{mol1.id} {mol1.type} {site1['local_site_id']} {mol2.id} {mol2.type} {site2_id}\n")
                            exported_bonds.add(bond_id)
                            num_bonds_written += 1
                            
    print(f"{num_bonds_written} unique bonds exported to: {os.path.abspath(filename)}")
