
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



def update_pulse(t, y, tpulse, pulse):
    tmin, tmax = tpulse[0], tpulse[-1]  #[µs]
    ind = np.where((t>=tmin) & (t<=tmax))
    t_window = t[ind[0]]
    voltage_window = y[ind[0]]

    dimtpulse = len(tpulse)
    tstep_d_2 = (tpulse[1]-tpulse[0])/2
    for nt in range(len(t_window)):
        for ntpulse in range(dimtpulse):
            if tpulse[ntpulse]-tstep_d_2<=t_window[nt] and tpulse[ntpulse]+tstep_d_2>t_window[nt]:
                pulse[ntpulse] = pulse[ntpulse]+voltage_window[nt]

    return pulse, t_window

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


def kinetic_energy(folder_analysis, flg_verbose_plots=False):

    General_path = os.path.join(folder_analysis, "data","EOS_downloads")
    Path = os.path.join(General_path, "pbar_run_*.JDIR")
    Folders = glob.glob(Path)
    # -------------
    # This runs are the run in which the drift tube delay was scanned. The antiprotons were bent in the 75 deg branch, but no
    # image of the MCP was avalilable to a mulfunctioning of the powering assembly
    RunsGV1 = [480003, 480004, 480005, 480006,480007, 480008, 480009, 480010]
    Runs = [480003, 480004, 480005, 480006,480007, 480008, 480009, 480010,\
            481229, 481230, 481231,\
            481232, 481233, 481234]

    NO_VALVE = 0
    GV1_VALVE = 1
    ELENA_VALVE = 2
    flg_valve = [GV1_VALVE, GV1_VALVE, GV1_VALVE, GV1_VALVE, GV1_VALVE, GV1_VALVE, GV1_VALVE, GV1_VALVE,\
                ELENA_VALVE, ELENA_VALVE, ELENA_VALVE, NO_VALVE, NO_VALVE, NO_VALVE]
    # --- Selecting folders ---
    selected_files = [folder for folder in Folders if any(f"pbar_run_{run}" in folder for run in Runs)]
        # --- Analysis parameters ---
    # PMT integration time 
    dt = 0.008  # [µs]
    # integration window 
    tmin, tmax = 0, 4  #[µs]
    # read the Picoscope files from the runs
    results = rPd.read_data_dfdealy_2025_12_08(selected_files, np.int32(np.arange(4096)))

    # ---- example of traces ----
    plot_oscilloscope_traces(results[0])
    # ---- example of edge finding ----
    t_edge, t_edge_sigma = find_drift_tube_edge(results[0]["xval"],results[0]["drift_tube_command"], [4.5, 0.1], 2, -1, True)

    #
    fig, ax = plt.subplots()
    delay = []
    integral1=[]
    integral11=[]
    integral2=[]
    integral_nonacc = []
    tGV1 = np.linspace(1, 1.4, 25)
    GV1_pulse = 0*tGV1
    tELENA = np.linspace(3.2, 3.62, 25)
    ELENA_pulse = 0*tELENA
    GV1_counter = 0
    ELENA_counter = 0
    for n in range(len(results)):

        t_edge, t_edge_sigma = find_drift_tube_edge(results[n]["xval"],results[n]["drift_tube_command"], [4.8, 0.1], 2, -1, flg_verbose_plots)

        t = results[n]["xval"]-t_edge
        ind = np.where((t>=tmin) & (t<=tmax))
        t = t[ind[0]]
        pmt_starship = results[n]["pmt_starship"][ind[0]]
        pmt_ELENA = results[n]["pmt_beamline"][ind[0]]

        if flg_valve[n]==NO_VALVE:
            col = "g"
            col1 = "g"
        elif(flg_valve[n]==GV1_VALVE):
            col = "k"
            col1 = "b"
            # pulse window
            GV1_pulse,t_window_GV1 = update_pulse(t, pmt_starship+pmt_ELENA, tGV1, GV1_pulse)
            GV1_counter = GV1_counter+1


        elif(flg_valve[n]==ELENA_VALVE):
            col = "r"
            col1 = "m"
            # pulse window
            ELENA_pulse, t_window_ELENA = update_pulse(t, pmt_ELENA, tELENA, ELENA_pulse)
            ELENA_counter=ELENA_counter+1


        
        ax.plot(t, pmt_ELENA, col, linewidth=0.5)
        #ax.plot(t, pmt_starship, col1, linewidth=0.5)
        delay.append( results[n]["delay"] )
        
    ELENA_pulse = ELENA_pulse/ELENA_counter
    GV1_pulse = GV1_pulse/GV1_counter
    ax2 = ax.twinx()
    ax2.plot(tELENA, (len(tELENA)/len(t_window_ELENA))*ELENA_pulse, 'ms-', markersize=4, linewidth=2)
    ax2.plot(tGV1, (len(tGV1)/len(t_window_GV1))*GV1_pulse,'bo-', markersize=4, linewidth=2)

    p_ELENA = ELENA_pulse/np.sum(ELENA_pulse)
    p_GV1 = GV1_pulse/np.sum(GV1_pulse)

    avg_GV1=np.sum(np.multiply(tGV1,p_GV1))
    x2avg_GV1=np.sum(np.multiply(tGV1**2,p_GV1))
    avg_ELENA=np.sum(np.multiply(tELENA,p_ELENA))
    x2avg_ELENA=np.sum(np.multiply(tELENA**2,p_ELENA))

    std_GV1 = np.sqrt(x2avg_GV1-avg_GV1**2)
    std_ELENA = np.sqrt(x2avg_ELENA-avg_ELENA**2)

    t_avg = avg_ELENA-avg_GV1
    t_std = np.sqrt(std_ELENA**2+std_GV1**2)

    v_avg = 1e3*1548/t_avg
    v_std = 1e3*1548/(t_avg**2)*t_std


    m_over_e = 1.6726e-27/1.60218e-19
    E_avg = 0.5*m_over_e*v_avg**2
    E_std = m_over_e*v_avg*v_std

    
    ax2.plot([avg_GV1, avg_GV1], [-0.5, 0.5], 'k-', linewidth=3)
    ax2.plot([avg_ELENA, avg_ELENA], [-0.5, 0.5],'r-', linewidth=3)
    ax2.plot([avg_GV1+std_GV1, avg_GV1+std_GV1], [-0.5, 0.5], 'k--')
    ax2.plot([avg_GV1-std_GV1, avg_GV1-std_GV1], [-0.5, 0.5], 'k--')
    ax2.plot([avg_ELENA+std_ELENA, avg_ELENA+std_ELENA], [-0.5, 0.5],'r--')
    ax2.plot([avg_ELENA-std_ELENA, avg_ELENA-std_ELENA], [-0.5, 0.5],'r--')

    ax.text(0,-0.15,"t = (%.2f +- %.2f) µs"%(t_avg, t_std))
    ax.text(0,-0.3,"v = (%.3f +- %.3f) m/µs"%(v_avg*1e-6, v_std*1e-6))
    ax.text(0,-0.45,"E = (%.2f +- %.2f) keV"%(E_avg*1e-3, E_std*1e-3))
    ax.set_xlabel("time (µs)")
    ax.set_ylabel("Voltage (V)")
    ax2.set_ylabel("Average Voltage (V)")

    ax2.legend(["ELENA avg pulse","GV1 avg pulse", "avg time GV1", "avg time ELENA"], loc="lower left")

    return t_avg, t_std

if __name__ == "__main__":
    # Plot configuration 
    plt.style.use(['science', 'no-latex'])
    plt.rcParams.update({'font.size': 15, 'font.family': 'serif', 'grid.linewidth': 0.7, 'grid.alpha':0.3, 'grid.linestyle':'--', 'axes.grid':True})

    flg_verbose_plots = True
    # --- paths ---
    # ==========================================
    # Warning: Computer specific part!!! 
    folder_analysis = os.path.join("C:\\Users","atoms","OneDrive","Desktop","ALPACA_P","python-analyses")
    # ==========================================
    General_path = os.path.join(folder_analysis, "data","DAQ_downloads")
    Path = os.path.join(General_path, "pbar_run_*.JDIR")
    Folders = glob.glob(Path)

    avg, std = kinetic_energy(folder_analysis, flg_verbose_plots)

    plt.show()




    pass