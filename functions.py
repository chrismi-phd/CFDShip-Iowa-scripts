# -*- coding: utf-8 -*-
"""
Created on Wed Sep  3 12:47:46 2025

@author: cmilano
"""
import re
import numpy as np
import pandas as pd
from pathlib import Path


i_probe1= 27
k_probe1 = 9
block_probe1 = 0

i_probe2= 4
k_probe2 = 4
block_probe2 = 1

def read_tecplot_blocks(filename, sinkage, trim, x_cg, y_cg, z_cg, U_dim, U0, L0, rho, deltat, number_it):
    with open(filename, "r") as f:
        content = f.read()

    # Extract variable names from VARIABLES = ...
    var_match = re.search(r'VARIABLES\s*=\s*(.*)', content)
    if not var_match:
        raise ValueError("Could not find VARIABLES section in file")
    var_line = var_match.group(1)
    variables = [v.strip().strip('"') for v in var_line.split(",")]

    # Split into ZONES
    zone_splits = re.split(r'ZONE\s+', content)[1:]  # discard before first ZONE
    zones = []
    zones2 = []
    for zone_text in zone_splits:
        # Parse dimensions I,J,K
        dim_match = re.search(r'I\s*=\s*(\d+)\s*,\s*J\s*=\s*(\d+)\s*,\s*K\s*=\s*(\d+)', zone_text)
        if not dim_match:
            continue
        I, J, K = map(int, dim_match.groups())
        npoints = I * J * K
        # print('I: ', I)
        # print('J: ', J)
        # print('K: ', K)
        # print('npoints: ', npoints)
        # Extract just the numeric data (after the header line)
        header_end = zone_text.find("\n")
        data_text = zone_text[header_end:].strip()
        numbers = np.fromstring(data_text, sep=" ")

        # Split into variables
        if len(numbers) < npoints * len(variables):
            raise ValueError(f"Not enough numbers for zone with I={I}, J={J}, K={K}")

        vars_data = {}
        vars_data2 = {}
        for i, var in enumerate(variables):
            start = i * npoints
            end = (i + 1) * npoints
            vars_data[var] = numbers[start:end].reshape((I, J, K))  # reshape for grid
            vars_data2[var] = numbers[start:end]#.reshape((I, J, K))  # reshape for grid
        zones.append(vars_data)
        zones2.append(vars_data['X'])
#        if (idx2 ==1):
#                    #print(vars_data["X"][0,0,0])
#                    x_p1 = vars_data["X"][i_probe1,0,k_probe1]
#                    y_p1 = vars_data["Y"][i_probe1,0,k_probe1]
#                    z_p1 = vars_data["Z"][i_probe1,0,k_probe1]
#                    p_p1 = vars_data["P"][i_probe1,0,k_probe1]
    #print('xp1: ', x_p1)
    #print('yp1: ', y_p1)
    #print('zp1: ', z_p1)
    #print('sink: ', sinkage)
    #print('trim: ', trim)
#                    point_trans = np.array([x_p1, y_p1, z_p1])
#                    CG = np.array([x_cg, y_cg, z_cg])
#                    translation = np.array([0,0,sinkage])
#                    point_orig = trace_point_back(point_trans, CG, np.deg2rad(trim),-translation)
                    #print('translation:', translation)
                    #print('trim: ', np.deg2rad(trim))
                    #print('CG: ', CG)
                    #print('point in movde grid:' ,point_trans)
                    #print('point in orig grid: ', point_orig)
    zones2_array = np.concatenate(zones2, axis=0)
    # Find block with maximum pressure and its coordinates
    max_pressure = -np.inf
    max_block_idx = -1
    max_coords = None
    
    all_pressures = []
    # Find block with maximum pressure
    for idx, zone in enumerate(zones):
            # Mask where PHI > 0
        phi_mask = zone['PHI'] > 0    
        #print(phi_mask)
            # Check if there are any points with PHI > 0
        if np.any(phi_mask):
        # Get max pressure where PHI > 0
            p_masked = zone['P'][phi_mask]
            zone_max_p = np.max(p_masked)
        #zone_max_p = np.max(zone['P'])
            if zone_max_p > max_pressure:
                max_pressure = zone_max_p#*rho*U0*U0/(U_dim*U_dim)
                max_block_idx = idx

            # Find the index of max pressure where PHI > 0
            # Create a masked array to find the actual index
                p_temp = np.copy(zone['P'])
                p_temp[~phi_mask] = -np.inf  # Set non-PHI>0 points to -inf
                max_idx = np.unravel_index(np.argmax(p_temp), zone['P'].shape)

           # if zone_max_p > max_pressure:
           #     max_pressure = zone_max_p
           #     max_block_idx = idx
                # Find the index of max pressure in this zone
            #    max_idx = np.unravel_index(np.argmax(zone['P']), zone['P'].shape)
                max_coords = {
                    'X': zone['X'][max_idx],
                    'Y': zone['Y'][max_idx],
                    'Z': zone['Z'][max_idx],
                    'PHI': zone['PHI'][max_idx]
                }
#    
  
    if max_block_idx > -1:
        print(f"Maximum pressure: {max_pressure*U0*U0/(U_dim*U_dim)}")
        print(f"Found in block (zone): {max_block_idx}")
        print(f"Coordinates: X={max_coords['X']}, Y={max_coords['Y']}, Z={max_coords['Z']}")
        print(f"PHI: PHI={max_coords['PHI']}")

        output_file ='pmax.out1'

        # Append results to text file
        with open(output_file, 'a') as f:
            f.write(f"{max_coords['X']} {max_coords['Y']} {max_coords['Z']} {max_pressure*U0*U0/(U_dim*U_dim)} {max_coords['PHI']} {number_it*deltat} \n")

        #x_new, y_new, z_new = transform_coords(max_coords['X'], max_coords['Y'], max_coords['Z'], x_cg, y_cg, z_cg, sinkage, trim)
        point_trans = np.array([max_coords['X'], max_coords['Y'], max_coords['Z']])
        CG = np.array([x_cg, y_cg, z_cg])
        translation = np.array([0,0,sinkage])
        point_orig = trace_point_back(point_trans, CG, np.deg2rad(trim),-translation)

        output_file ='pmax_transformed.out1'

    # Append results to text file
        with open(output_file, 'a') as f:
            f.write(f" {point_orig[0]} {point_orig[1]} {point_orig[2]} {max_pressure*U0*U0/(U_dim*U_dim)} {max_coords['PHI']} {number_it*deltat} \n")


 #       output_file ='pmax_transformed_old.txt'


 #       x_new, y_new, z_new = transform_coords(max_coords['X'], max_coords['Y'], max_coords['Z'], x_cg, y_cg, z_cg, sinkage, trim)

    # Append results to text file
 #       with open(output_file, 'a') as f:
 #           f.write(f"{x_new} {y_new} {z_new} {max_pressure} {max_coords['PHI']}\n")

    else:

        output_file ='pmax.out1'

        # Append results to text file
        with open(output_file, 'a') as f:
            f.write(" 0.000000000 0.000000000 0.000000000 0.000000000 0.000000000 {number_it*deltat}  \n")


        output_file ='pmax_transformed.out1'

        # Append results to text file
        with open(output_file, 'a') as f:
            f.write("0.000000000 0.000000000 0.000000000 0.000000000 0.000000000 {number_it*deltat} \n")

#        output_file ='pmax_transformed_old.txt'

        # Append results to text file
#        with open(output_file, 'a') as f:
#            f.write("0.000000000 0.000000000 0.000000000 0.000000000 0.000000000 \n")


    zone_text = zone_splits[block_probe1]  # second block
    data_test = get_point_from_zone(zone_text, variables, i=i_probe1, j=1, k=k_probe1)
    x_p1 = data_test["X"]
    y_p1 = data_test["Y"]
    z_p1 = data_test["Z"]
    p_p1 = data_test["P"]
    point_trans = np.array([x_p1, y_p1, z_p1])
    CG = np.array([x_cg, y_cg, z_cg])
    translation = np.array([0,0,sinkage])
    point_orig = trace_point_back(point_trans, CG, np.deg2rad(trim), -translation)
    x_new_p1, y_new_p1, z_new_p1 = transform_coords(x_p1,y_p1,z_p1, x_cg, y_cg, z_cg, sinkage, trim)
    # Append results to text file

    output_file ='probe1.out1'

    # Append results to text file
    with open(output_file, 'a') as f:
        #f.write(f"{x_new_p1} {y_new_p1} {z_new_p1} {p_p1} {x_p1} {y_p1} {z_p1} {sinkage} {trim}\n")
        f.write(f" {point_orig[0]} {point_orig[1]} {point_orig[2]} {p_p1*U0*U0/(U_dim*U_dim)} {number_it*deltat} \n")
   

    zone_text = zone_splits[block_probe2]  # second block
    data_test2 = get_point_from_zone(zone_text, variables, i=i_probe2, j=1, k=k_probe2)
    x_p2 = data_test2["X"]
    y_p2 = data_test2["Y"]
    z_p2 = data_test2["Z"]
    p_p2 = data_test2["P"]
    point_trans2 = np.array([x_p2, y_p2, z_p2])
    point_orig2 = trace_point_back(point_trans2, CG, np.deg2rad(trim), -translation)
    x_new_p2, y_new_p2, z_new_p2 = transform_coords(x_p2,y_p2,z_p2, x_cg, y_cg, z_cg, sinkage, trim)
    # Append results to text file

    output_file ='probe2.out1'

    # Append results to text file
    with open(output_file, 'a') as f:
        #f.write(f"{x_new_p1} {y_new_p1} {z_new_p1} {p_p1} {x_p1} {y_p1} {z_p1} {sinkage} {trim}\n")
        f.write(f" {point_orig2[0]} {point_orig2[1]} {point_orig2[2]} {p_p2*U0*U0/(U_dim*U_dim)} {number_it*deltat}  \n")


    return variables, zones, vars_data2, zones2_array


def transform_coords(x, y, z, x_cg, y_cg, z_cg, sinkage, trim_deg):
    """Apply sinkage (translation) and trim (rotation about y-axis)."""
    theta = np.deg2rad(trim_deg)

    # Shift to CG
    x_rel = x - x_cg
    z_rel = z - z_cg

    # Rotation about y-axis
    x_new = x_rel * np.cos(theta) + z_rel * np.sin(theta) + x_cg
    #print('x_rel * np.cos(theta): ', x_rel * np.cos(theta))
    #print(' z_rel * np.sin(theta): ',  z_rel * np.sin(theta))
    y_new = y  # unchanged
    z_new = -x_rel * np.sin(theta) + z_rel * np.cos(theta) + z_cg + sinkage

    return x_new, y_new, z_new 

def apply_motion_to_zone(zone, cg, sinkage, trim_deg):
    """Apply sinkage and trim to one zone dictionary."""
    x, y, z = zone["X"], zone["Y"], zone["Z"]
    x_new, y_new, z_new = transform_coords(
        x, y, z,
        cg[0], cg[1], cg[2],
        sinkage, trim_deg
    )
    zone["X"], zone["Y"], zone["Z"] = x_new, y_new, z_new
    return zone

def write_tecplot_blocks(filename, variables, zones, title="Hull Solution File"):
    with open(filename, "w") as f:
        # Write header
        f.write(f'TITLE = "{title}"\n')
        f.write("VARIABLES = " + ", ".join(variables) + "\n")

        for i, zone in enumerate(zones):
            # Get array shape
            shape = zone["X"].shape
            if len(shape) == 3:
                K, J, I = shape
            elif len(shape) == 1:  # fallback if flat
                I, J, K = len(zone["X"]), 1, 1
            else:
                raise ValueError("Unexpected array shape")

            # Write zone header (keep same format, you can customize T=)
            f.write(f'ZONE I={I}, J={J}, K={K}, F=BLOCK, T="zone {i+1}"\n')

            # Write variables sequentially (BLOCK format)
            for var in variables:
                data = zone[var].ravel(order="C")  # flatten
                # Write 6 numbers per line like in your original file
                for j in range(0, len(data), 6):
                    line = " ".join(f"{val: .9E}" for val in data[j:j+6])
                    f.write(line + "\n")

def dimensionalize_zones(zones, scales):
    zones_new = []
    for zone in zones:
        zone_new = {}
        for var, arr in zone.items():
            factor = scales.get(var, 1.0)  # default = no scaling
            zone_new[var] = arr * factor
        zones_new.append(zone_new)
    return zones_new


def get_point_from_zone(zone_text, variables, i, j, k):

    # Parse dimensions
    dim_match = re.search(r'I\s*=\s*(\d+)\s*,\s*J\s*=\s*(\d+)\s*,\s*K\s*=\s*(\d+)', zone_text)
    I, J, K = map(int, dim_match.groups())
    # Extract data
    data_text = re.split(r'I\s*=\s*\d+.*\n', zone_text, maxsplit=1)[1]
    data = np.fromstring(data_text, sep=' ')
    data_test = data[0]
    # Check packing type
    packing = "POINT" if "DATAPACKING=POINT" in zone_text.upper() else "BLOCK"
    nvar = len(variables)
    npoints = I * J * K

    # Convert to 0-based
    i0, j0, k0 = i-1, j-1, k-1

    if packing == "BLOCK":
        data = data.reshape((nvar, npoints))
        flat_index = i0 + I * (j0 + J * k0)
        return {variables[v]: data[v, flat_index] for v in range(nvar)}

    #elif packing == "POINT":
    #    data = data.reshape((K, J, I, nvar))
    #    return data_test #dict(zip(variables, data[k0, j0, i0, :])), data_test



def export_zones_to_out1(zones, variables, outfile):
    all_data = {var: [] for var in variables}

    for zone in zones:
        for var in variables:
            all_data[var].append(zone[var].ravel(order="C"))

    # Concatenate across zones
    for var in variables:
        all_data[var] = np.concatenate(all_data[var])

    df = pd.DataFrame(all_data)
    df_sorted = df.sort_values(by="X").reset_index(drop=True)
    df_sorted.to_csv(outfile, sep=" ", index=False, float_format="%.8E")

    return

def trace_point_back(point_trans, CG, rotation_angles, translation):
    """
    Transform a point from translated/rotated ship grid back to original grid.

    Parameters
    ----------
    point_trans : array_like, shape (3,)
        The point coordinates in the translated and rotated grid.
    CG : array_like, shape (3,)
        Center of gravity coordinates in original grid.
    rotation_angles : dict
        Rotation angles in radians, e.g., {'pitch': theta_y, 'roll': theta_x, 'yaw': theta_z}
        Only use the angles relevant for your simulation.
    translation : array_like, shape (3,)
        Translation vector applied after rotation (sinkage, trim offsets).

    Returns
    -------
    point_orig : ndarray, shape (3,)
        Point coordinates in the original grid.
    """
    # Step 1: Remove translation
    point_no_trans = point_trans - translation

    # Step 2: Build rotation matrices (inverse rotation)
    # Rotation order: roll (x), pitch (y), yaw (z)
    theta_x = 0
    theta_y = rotation_angles
    theta_z = 0

    # Rotation matrices
    R_x = np.array([
        [1, 0, 0],
        [0, np.cos(theta_x), np.sin(theta_x)],
        [0, -np.sin(theta_x), np.cos(theta_x)]
    ])

    R_y = np.array([
        [np.cos(theta_y), 0, -np.sin(theta_y)],
        [0, 1, 0],
        [np.sin(theta_y), 0, np.cos(theta_y)]
    ])

    R_z = np.array([
        [np.cos(theta_z), np.sin(theta_z), 0],
        [-np.sin(theta_z), np.cos(theta_z), 0],
        [0, 0, 1]
    ])

    # Combine rotations (inverse = transpose for rigid rotation)
    R = R_z @ R_y @ R_x  # same order used during forward transform
    R_inv = R.T           # inverse rotation

    # Step 3: Translate to CG, apply inverse rotation, then shift back
    point_orig = R_inv @ (point_no_trans - CG) + CG

    return point_orig 
