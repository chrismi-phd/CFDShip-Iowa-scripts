# -*- coding utf-8 -*-
"""
Created on Wed Sep  3 5445 225

@author cmilano
"""

import re
import numpy as np
import pandas as pd
from pathlib import Path
import functions as fc
import os

#Quantities to dimensionalize the tecfiles
#####CHANGE####
folder = Path(r"/p/work1/denizos/Multiloop/RegularWave/01/test_chris")
it0 = 1  #First iteration of the run
U0= 1.123E+01
L0 = 12.88
rho = 1000
U_dim = 1.85*np.sqrt(L0*9.81)  #Dimensional velocity 
deltat = 0.002* np.sqrt(L0/9.81) / 1 #deltat in namelist
#####CHANGE#### 


# Define CG
CG = (0.6478384828, 0.0, 0.0)  # example values (LCB, centerline, draft)


# Remove the output file if it exists
output_file = 'pmax.out1'
if os.path.exists(output_file):
    os.remove(output_file)

# Writing the data to a txt file, using tabs or commas as column delimiters
with open(output_file, 'w') as file:

        file.write(' TITLE="Pressure in Ship reference system"' + "\n")
        file.write(' variables="X" "Y" "Z" "P/(rho*U*U)" "Levelset [-]" "Time [s]"' + "\n")
        # file.write(' zone i=       96999 ,f=point' + "\n")


# Remove the output file if it exists
output_file = 'pmax_transformed.out1'
if os.path.exists(output_file):
    os.remove(output_file)

# Writing the data to a txt file, using tabs or commas as column delimiters
with open(output_file, 'w') as file:

        file.write(' TITLE="Pressure in Ship reference system"' + "\n")
        file.write(' variables="X" "Y" "Z" "P/(rho*U*U)" "Levelset [-]" "Time [s]"' + "\n")
        # file.write(' zone i=       96999 ,f=point' + "\n")

output_file = 'probe1.out1'
if os.path.exists(output_file):
    os.remove(output_file)


# Writing the data to a txt file, using tabs or commas as column delimiters
with open(output_file, 'w') as file:

        file.write(' TITLE="Pressure in Ship reference system"' + "\n")
        file.write(' variables="X" "Y" "Z" "P/(rho*U*U)" "Time [s]"' + "\n")
        # file.write(' zone i=       96999 ,f=point' + "\n")

output_file = 'probe2.out1'
if os.path.exists(output_file):
    os.remove(output_file)


# Writing the data to a txt file, using tabs or commas as column delimiters
with open(output_file, 'w') as file:

        file.write(' TITLE="Pressure in Ship reference system"' + "\n")
        file.write(' variables="X" "Y" "Z" "P/(rho*U*U)" "Time [s]"' + "\n")
        # file.write(' zone i=       96999 ,f=point' + "\n")


scales = {
    "X": 1,
    "Y": 1,
    "Z": 1,
    "FXE": rho * U0**2 * L0**2,
    "FYE": rho * U0**2 * L0**2,
    "FZE": rho * U0**2 * L0**2,
    "TAUW": rho * U0**2,
    "AH": L0*L0,
    "P": rho * U0**2,
    "PHI": 1.0,
    "IBLANK": 1.0
}


data = np.loadtxt(r"GPPH.output_motions1", skiprows=3)



# get all .tec files
tec_files = sorted(folder.glob("*.tec"))

print(f"Found {len(tec_files)} tec files.")





for i, tec_file in enumerate(tec_files, start=1):
    print(f"Processing file {i}/{len(tec_files)}: {tec_file.name}")

    match = re.search(r"hull_(\d+)", tec_file.name)

    if match:
       number = int(match.group(1))

    stem = tec_file.stem
    k = int(stem.split("_")[-1]) - it0 # adjust if your naming is different

    sinkage_current =  -data[k,3]  # meters (downwards)
    trim_current = -data[k,5]*180/np.pi      # degrees (bow up)

    vars_list, zones, vars_data, zones2 = fc.read_tecplot_blocks(tec_file, sinkage_current, trim_current, CG[0], CG[1], CG[2], U_dim, U0, L0, rho, deltat, number)

