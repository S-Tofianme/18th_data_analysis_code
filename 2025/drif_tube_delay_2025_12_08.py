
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
import variability_accelerated_beam_2025_12_17 as var_data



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


    # calculating variability of in number of pbars from other data in which parameters were kept constant
    avg, std = var_data.variability_accelerated_beam(folder_analysis, flg_verbose_plots)
    relative_uncertainty = np.abs(std/avg)


    # -------------
    # This runs are the run in which the drift tube delay was scanned. The antiprotons were bent in the 75 deg branch, but no
    # image of the MCP was avalilable to a mulfunctioning of the powering assembly
    Runs = [i for i in range(490072, 490085)]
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

    fig, bx = plt.subplots()
    magic_delays = [7200, 7600, 8800, 8000000000]
    delay = []
    integral1=[]
    integral11=[]
    integral2=[]
    integral_nonacc = []
    mn = 0
    for n in range(len(results)):

        if results[n]["delay"]==magic_delays[mn]:
            flg_verbose_plots_in=True
            mn = mn+1
        else:
            flg_verbose_plots_in=flg_verbose_plots
        t_edge, t_edge_sigma = find_drift_tube_edge(results[n]["xval"],results[n]["drift_tube_command"], [4.8, 0.1], 2, -1, flg_verbose_plots_in)

        t = results[n]["xval"]-t_edge
        ind = np.where((t>=tmin) & (t<=tmax))
        t = t[ind[0]]
        pmt_starship = results[n]["pmt_starship"][ind[0]]
        pmt_beamline = results[n]["pmt_beamline"][ind[0]]

        delay.append( results[n]["delay"] )

        # background
        tmin_peak0, tmax_peak0 = 0, 1  #[µs]
        pmt_starship_peak_int, pmt_starship_peak_intt, t_peak0, pmt_starship_peak0 = \
            extract_integral_in_window(t, pmt_starship, tmin_peak0, tmax_peak0)
        background = pmt_starship_peak_int/len(t_peak0)
        pmt_starship= pmt_starship #- background

        # first peak
        tmin_peak1, tmax_peak1 = 1.6, 1.8  #[µs]
        pmt_starship_peak_int, pmt_starship_peak_intt, t_peak1, pmt_starship_peak1 = \
            extract_integral_in_window(t, pmt_starship, tmin_peak1, tmax_peak1)
        integral1.append( pmt_starship_peak_int )
        integral11.append( pmt_starship_peak_intt)

        # first peak and secodary peak
        tmin_peak2, tmax_peak2 = 1.6, 3.5  #[µs]
        pmt_starship_peak_int, pmt_starship_peak_intt, t_peak2, pmt_starship_peak2 = \
            extract_integral_in_window(t, pmt_starship, tmin_peak2, tmax_peak2)
        integral2.append( pmt_starship_peak_int )

        # non-accelerated part that emerges at later times
        tmin_peak3, tmax_peak3 = 5, 10  #[µs]
        pmt_starship_peak_int, pmt_starship_peak_intt, t_peak3, pmt_starship_peak3 = \
            extract_integral_in_window(t, pmt_starship, tmin_peak3, tmax_peak3)
        integral_nonacc.append( pmt_starship_peak_int  )

        if (flg_verbose_plots_in==True or n==5):
            fig, ax = plt.subplots()
            ax.plot(t, pmt_starship,"-")
            ax.set_title("Run ", fontsize=9)
            ax.grid(True, which="both", ls="--", alpha=0.5)
            ax.set_ylabel("Voltage (V)")
            ax.set_title(f"Drift tube delay: {results[n]['delay']} µs", fontsize=9)
            ax.set_xlabel("Time (µs)")
            ax.plot(t_peak1, pmt_starship_peak1, "ro", markersize=8)
            ax.plot(t_peak2, pmt_starship_peak2, "ks", markersize=3)
            ax.plot(t_peak3, pmt_starship_peak3, "gd", markersize=3)
            ax.legend(("pmt_starship", "1st peak", "1st and 2nd peak", "non-accelerated" ))
        if flg_verbose_plots_in==True:
            bx.plot(t, pmt_starship,"-")

    integral1 = np.array(integral1)*dt
    integral11 = np.array(integral11)*dt
    integral2 = np.array(integral2)*dt
    integral_nonacc = np.array(integral_nonacc)*dt
    delay = np.array(delay)
    inds = np.argsort(delay)
    delay = delay[inds]
    integral1 = integral1[inds]
    integral11 = integral11[inds]
    integral2 = integral2[inds]
    integral_nonacc = integral_nonacc[inds]

    fig, ax = plt.subplots()
    ax.set_title("Run ", fontsize=15)
    ax.grid(True, which="both", ls="--", alpha=0.5)
    ax.errorbar(delay,-integral1, yerr= relative_uncertainty*np.abs(integral1), xerr=None,fmt="rs-", markersize=6)
    #ax.errorbar(delay,-integral11,yerr= relative_uncertainty*np.abs(integral11), xerr=None, fmt="ro", markersize=6)
    ax.errorbar(delay,-integral2,yerr= relative_uncertainty*np.abs(integral2), xerr=None, fmt="ko-", markersize=6)
    ax.errorbar(delay,-integral_nonacc,yerr= relative_uncertainty*np.abs(integral_nonacc), xerr=None, fmt="gd-", markersize=6)
    ax.set_yscale("log")
    ax.set_ylabel("Pulse area (V µs)", fontsize=15)
    ax.set_xlabel("Time (ns)", fontsize=15)
    ax.legend(("1st peak", "1st and 2nd peak", "non-accelerated" ))
    ax.set_title("Drift tube delay scan", fontsize=12)

        #ax.legend(("pmt_starship", "pmt_beamline" ))

    # 
    #sum_val = np.sum(voltage)
    #integral = np.trapezoid(voltage, xval[mask])
    #vmax = np.max(voltage)
    #vmin = np.min(voltage)
    #vpp = np.abs(vmax - vmin)
    # --- Collect paired results ---
    



    print(results)
    plt.show()




    pass