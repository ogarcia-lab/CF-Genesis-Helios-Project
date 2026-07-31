# Imports
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.tests.datafiles import PDB, DCD, CRD
from MDAnalysis.analysis import rms
import matplotlib.pyplot as plt

# Minibinder design, 8VDl PDB Crystal Structure Reference, and Antibody with CIDR region Antigen
Minibinder_PDB = "/home/ogarcia/Minibinder_Project_Helios/PDB_Files/8VDL-8VDL-bindcraft-example-twovw_0-resubmit-resubmit_0_l103_s893413_mpnn1_model2.pdb" # Given a reference PDB for now, so I cancompare to RMSD values calculated in Chimera
reference_PDB = "/home/ogarcia/Minibinder_Project_Helios/PDB_Files/8VDL.pdb"


# RMSD Calculation Function
def calculate_rmsd(Minibinder_PDB, reference_PDB):

    # Load the structures
    u_ref = mda.Universe(reference_PDB)
    u_mini = mda.Universe(Minibinder_PDB)

    # Align the Minibinder to the reference structure
    rmsd_analysis = rms.RMSD(u_mini.select_atoms('backbone').positions, 
                             u_ref.select_atoms('backbone and (resid 655-656,666)').positions,
                             center=True, 
                             superposition=True)
    
    # Run the RMSD analysis
    rmsd_analysis.run()

    # Return RMSD values
    return rmsd_analysis.rmsd

# Results
rmsd_values = calculate_rmsd(Minibinder_PDB, reference_PDB)
print("RMSD Values:")
print(rmsd_values)

# Create a DataFrame to store the RMSD values
df = pd.DataFrame(rmsd_values, columns=['Frame', 'Time (ps)', 'RMSD (Å)'])