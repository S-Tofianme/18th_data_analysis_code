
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
import tifffile as tiff
import cv2
from matplotlib.colors import LogNorm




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



def Distance_calculus(tiff_path, R0):
    img = tiff.imread(tiff_path)

    # Ensure grayscale uint8
    if len(img.shape) == 3 and img.shape[2] == 3:
        gray = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
    else:
        gray = cv2.normalize(img, None, 0, 255, cv2.NORM_MINMAX).astype(np.uint8)

    scale_factor = 2.2 / img.shape[0]

    # Threshold
    _, thresh = cv2.threshold(gray, 127, 255, cv2.THRESH_BINARY)

    # Contours
    contours, _ = cv2.findContours(thresh, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    mask = np.zeros_like(gray)
    cv2.drawContours(mask, contours, -1, 255, -1)

    # Centroid
    M = cv2.moments(mask)
    cx, cy = (int(M["m10"]/M["m00"]), int(M["m01"]/M["m00"])) if M["m00"] else (0,0)

    # Image center
    h, w = gray.shape
    center_x, center_y = w//2, h//2

    # Distance
    distance_px = np.sqrt((cx-center_x)**2 + (cy-center_y)**2)
    distance_cm = float(distance_px * scale_factor)

    fig, ax = plt.subplots()

    # Draw circles directly on the grayscale image
    cv2.circle(gray, (cx, cy), 20, (0,0,0), -1)          # centroid (black)
    cv2.circle(gray, (center_x, center_y), 20, (1,150,200), -1)  # center (cyan-ish)

    # Show grayscale with inferno colormap + log normalization
    im = ax.imshow(
        gray,
        extent=[0, gray.shape[1]*scale_factor, 0, gray.shape[0]*scale_factor],
        cmap='inferno',
        norm=LogNorm(vmin=1, vmax=np.max(gray))
    )
    plt.colorbar(im, label='Intensity (arb. units)')


    plt.xlabel('X coordinate, cm')
    plt.ylabel('Y coordinate, cm')
    plt.title(f"Run {R0}, Total_intensity: {np.sum(gray, dtype=np.float64):.2e}")
    #plt.savefig(f"Run_img_{count}.jpg", dpi=300)
    #plt.show()

    return distance_cm, fig



def show_bend(folder_analysis, flg_verbose_plots=False):

    General_path = os.path.join(folder_analysis, "data","DAQ_downloads")
    Path = os.path.join(General_path, "pbar_run_*.JDIR")
    Folders = glob.glob(Path)
    # -------------
    # This runs are the run in which the drift tube delay was scanned. The antiprotons were bent in the 75 deg branch, but no
    # image of the MCP was avalilable to a mulfunctioning of the powering assembly
    Runs = [486589]
    # --- Selecting folders ---
    selected_files = [folder for folder in Folders if any(f"pbar_run_{run}" in folder for run in Runs)]
        # --- Analysis parameters ---
    # PMT integration time 
    dt = 0.008  # [µs]
    # integration window 
    tmin, tmax = 0, 6  #[µs]
    # read the Picoscope files from the runs
    results = rPd.read_data_dfdealy_2025_12_08(selected_files, np.int32(np.arange(4096)))


    Filepath_union = os.path.join(selected_files[0],"Hikrobot Camera_*.tiff")

    General_files = glob.glob(Filepath_union)
    Distance_calculus(General_files[0], Runs[0])

    # ---- example of traces ----
    plot_oscilloscope_traces(results[0])
    # ---- example of edge finding ----
    t_edge, t_edge_sigma = find_drift_tube_edge(results[0]["xval"],results[0]["drift_tube_command"], [4.5, 0.1], 2, -1, True)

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

        ax.plot(t, pmt_starship, 'k-')
        ax.plot(t, pmt_beamline, 'r-')
        delay.append( results[n]["delay"] )
        # first peak

    ax.set_xlabel("time (µs)")
    ax.set_ylabel("Voltage (V)")
    ax.legend(["@ bend", "@ MCP"])

    return 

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

    show_bend(folder_analysis, flg_verbose_plots)

    plt.show()




    pass