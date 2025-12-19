
# author: Tofianme Sorgwe, Giovanni Cerchiari
# date: 2025/12/08
# description: Script to plot drift tube delay scans for 2025 data

# data were take on the 5th of December 2025
# Aegis Run Log entry: 6337 
# Labbook entry name: 


import matplotlib.pyplot as plt
import numpy as np
import os
import json
import glob
import scienceplots
import re
from read_data_Tofi import read_Picoscope_data as rPd
from core_analysis.time_analysis import find_drift_tube_edge
from core_analysis.time_analysis import extract_integral_in_window






def plot_oscilloscope_traces(result):
    fig, ax = plt.subplots()
    ax.set_title("Run ", fontsize=9)
    ax.grid(True, which="both", ls="--", alpha=0.5)
    ax.set_ylabel("Voltage (V)")
    
    ax.set_xlabel("Time (µs)")
    ax.plot(result["xval"], result["pmt_starship"], "ks", markersize=2)
    ax.plot(result["xval"], result["pmt_beamline"], "ro", markersize=4)  
    ax.plot(result["xval"], result["camera_trigger"], "bd", markersize=4)  
    ax.plot(result["xval"], result["drift_tube_command"], "gs", markersize=4)          
    ax.legend(("pmt_starship", "pmt_beamline", "camera_trigger", "drift_tube_command" ))


def variability_accelerated_beam(folder_analysis, flg_verbose_plots=False):

    General_path = os.path.join(folder_analysis, "data","EOS_downloads")
    Path = os.path.join(General_path, "pbar_run_*.JDIR")
    Folders = glob.glob(Path)
    # -------------
    # This runs are the run in which the drift tube delay was scanned. The antiprotons were bent in the 75 deg branch, but no
    # image of the MCP was avalilable to a mulfunctioning of the powering assembly
    Runs = [i for i in range(487104, 487130)]
    # --- Selecting folders ---
    selected_files = [folder for folder in Folders if any(f"pbar_run_{run}" in folder for run in Runs)]
        # --- Analysis parameters ---
    # PMT integration time 
    dt = 0.008  # [µs]
    # integration window 
    tmin, tmax = 0, 10  #[µs]
    # read the Picoscope files from the runs
    results = rPd.read_data_dfdealy_2025_12_08(selected_files, np.int32(np.arange(4096)))

    # ---- example of traces ----
    plot_oscilloscope_traces(results[5])
    # ---- example of edge finding ----
    t_edge, t_edge_sigma = find_drift_tube_edge(results[5]["xval"],results[5]["drift_tube_command"], [4.5, 0.1], 2, -1, True)

    #
    fig, ax = plt.subplots()
    delay = []
    integral1=[]
    integral11=[]
    integral2=[]
    integral_nonacc = []
    for n in range(len(results)):

        t_edge, t_edge_sigma = find_drift_tube_edge(results[n]["xval"],results[n]["drift_tube_command"], [4.8, 0.1], 2, -1, flg_verbose_plots)

        t = results[n]["xval"]-t_edge
        ind = np.where((t>=tmin) & (t<=tmax))
        t = t[ind[0]]
        pmt_starship = results[n]["pmt_starship"][ind[0]]
        pmt_beamline = results[n]["pmt_beamline"][ind[0]]

        ax.plot(t, pmt_starship)
        delay.append( results[n]["delay"] )
        # first peak
        tmin_peak1, tmax_peak1 = 1.6, 5  #[µs]
        pmt_starship_peak_int, pmt_starship_peak_intt, t_peak1, pmt_starship_peak1 = \
            extract_integral_in_window(t, pmt_starship, tmin_peak1, tmax_peak1)
        integral1.append( pmt_starship_peak_int )
        integral11.append( pmt_starship_peak_intt )

        
    integral1 = np.array(integral1)
    integral11 = np.array(integral11)


    fig, ax = plt.subplots()
    ax.set_title("Run ", fontsize=9)
    ax.grid(True, which="both", ls="--", alpha=0.5)
    ax.plot(integral1, "ks-", markersize=6)
    ax.set_ylabel("integral value (V)")
    ax.set_xlabel("run")

    avg = np.mean(integral1)
    std = np.std(integral1)

    ax.text(0, -90, 'Integral avg = %f'%avg, fontsize=12, color='k')
    ax.text(0, -100, 'Integral std = %f'%std, fontsize=12, color='k')
    ax.text(0, -110, 'Relative std = %f'%(std/avg), fontsize=12, color='k')

    return avg, std

if __name__ == "__main__":
    # Plot configuration 
    plt.style.use(['science', 'no-latex'])
    plt.rcParams.update({'font.size': 15, 'font.family': 'serif', 'grid.linewidth': 0.7, 'grid.alpha':0.3, 'grid.linestyle':'--', 'axes.grid':True})

    flg_verbose_plots = False
    # --- paths ---
    # ==========================================
    # Warning: Computer specific part!!! 
    folder_analysis = os.path.join("C:\\Users","atoms","OneDrive","Desktop","ALPACA_P","python-analyses")
    # ==========================================
    General_path = os.path.join(folder_analysis, "data","DAQ_downloads")
    Path = os.path.join(General_path, "pbar_run_*.JDIR")
    Folders = glob.glob(Path)

    avg, std = variability_accelerated_beam(folder_analysis, flg_verbose_plots)

    plt.show()




    pass