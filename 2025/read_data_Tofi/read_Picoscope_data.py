import os
import re
import numpy as np
import json



"""This definition sieving the desired data files for a given Picoscope channel """

def open_Picoscope_data_with_mask(folder, pico_channel, mask = None):
    '''Function to open a Picoscope json file and return the voltage values with an optional mask'''

    # looking for files in the folder that are from the Picoscpe
    search_string = 'Picoscope_ch'+pico_channel  # Replace with your search string

    matching_files = [
        f for f in os.listdir(folder)
        if search_string in f and os.path.isfile(os.path.join(folder, f))
    ]

    name_json = matching_files[0][:-5]  # remove .json from the name

    pico_file = os.path.join(folder, matching_files[0])
    with open(pico_file, "r") as f:
        data = json.load(f)
    Y_val = data[0][name_json]['Y_[V]']["V"]
    if mask is None:
        mask = np.int32(np.arange(len(Y_val)))
    dt = data[0][name_json]['dt']["__value"]
    t0 = data[0][name_json]['t0']["__value"]
    return np.array(Y_val)[mask], dt, t0




"""This definition opens each file to extract the voltage values (amplitude of the signal), 
integration time dt and t0 (time offset)"""
def read_data_dfdealy_2025_12_08(selected_files, mask = None):
    '''Function to read the data from the drift tube delay scan taken on the 5th of December 2025.
    The data are stored in the folder_analysis\data\DAQ_downloads\pbar_run_*.JDIR
    The function returns a list of dictionaries with the following keys:
    - run_folder: folder name
    - delay: drift tube delay value
    - integral: integral of the voltage trace
    - vpp: peak-to-peak voltage
    - xval: time values
    - voltage: voltage values
    - product: integral * vpp
    '''
    results = []
    for folder in selected_files:
        # Batman file
        batman_file = os.path.join(folder, "Batman.json")
        with open(batman_file, "r") as f:
            Bval = json.load(f)
        vals = Bval[0]["Batman"]["__value"]
        match = re.search(r"ExtLine_DriftTube_Delay=(\d+)", vals)
        D_delay = int(match.group(1)) if match else 0

        # Picoscope file
        pmt_starship, dt, t0 = open_Picoscope_data_with_mask(folder, "A", mask )
        pmt_beamline, dt, t0 = open_Picoscope_data_with_mask(folder, "B", mask )
        drift_tube_command, dt, t0 = open_Picoscope_data_with_mask(folder, "C", mask )
        camera_trigger, dt, t0 = open_Picoscope_data_with_mask(folder, "D", mask )
        

        # constructing time array
        xval = np.arange(len(drift_tube_command)) * dt - t0

        # Store paired result
        results.append({
            "run_folder": folder,
            "delay": D_delay,
            "xval": xval,
            "pmt_starship": pmt_starship,
            "pmt_beamline": pmt_beamline,
            "camera_trigger":camera_trigger,
            "drift_tube_command":drift_tube_command
        })

    return results