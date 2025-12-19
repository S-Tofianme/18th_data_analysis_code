
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit



def extract_integral_in_window(t, y, tmin, tmax):
    '''Function to extract the integral of the voltage trace in a given time window [tmin, tmax]'''
    ind = np.where((t>=tmin) & (t<=tmax))
    t_window = t[ind[0]]
    voltage_window = y[ind[0]]
    integral_s = np.sum(voltage_window)
    integral_t = np.trapz(voltage_window)
    return integral_s, integral_t, t_window, voltage_window

def linear_func(x, a, b):
    return a * x + b

def find_drift_tube_edge(t,y, threshold, edge_value, slope, flg_figure=False):
    '''
    This function extract the edge time point corresponding to the pulse on the drif tube
    Input
    t => time points corresponding to the voltage value y
    y => voltage values corresponding to the time sampling points t
    threshold => array of two components [threshold_1, threshold_2]. The algorithm saves data
                 from the point before crossing the first threshold (threshold_1) to the point after crossing the
                 second threshold (threshold_2)
    edge_value => value of the voltage at which the edge time is extracted

    '''

    # length of the trace
    dim = len(t)
    #-------------------
    # extracting the datapoints of the slope when the driftube command changes status
    k=0
    while (((y[k]>threshold[0]) and (k<dim) )or (t[k]<5)):
        k=k+1
    
    kstart = k-1
    while ((y[k]>threshold[1]) and (k<dim)):
        k=k+1

    kend = k
    tslope = t[kstart:kend]
    yslope = y[kstart:kend]
    # ------------------
    popt, popcov = curve_fit(linear_func, yslope, tslope)
    
    a = popt[0]
    b = popt[1]
    a_sigma = np.sqrt(popcov[0][0])
    b_sigma = np.sqrt(popcov[1][1])
    t_edge = a * edge_value + b
    t_edge_sigma = np.sqrt( (edge_value * a_sigma)**2 + b_sigma**2 )

    if(True == flg_figure):

        yfit = np.linspace(yslope[0], yslope[-1], 20)
        tfit = linear_func(yfit, a,b)
        fig, ax = plt.subplots()
        ax.set_title("Run ", fontsize=9)
        #ax.grid(True, which="both", ls="--", alpha=0.5)
        ax.set_ylabel("Voltage (V)")
        
        ax.set_xlabel("Time (µs)")
        ax.plot(t[(kstart-6):(kend+6)], y[(kstart-6):(kend+6)], "ks", markersize=3)
        ax.plot(tslope, yslope, "ro", markersize=4)        
        ax.plot(tfit, yfit, "r-")
        # plot of the edge time
        t_edge_plot = np.array([t_edge,t_edge])
        yedge_plot = np.array([np.min(yslope), np.max(yslope)])
        ax.plot(t_edge_plot, yedge_plot , "b-")
        ax.plot(t_edge_plot+t_edge_sigma, yedge_plot , "b--")
        ax.plot(t_edge_plot-t_edge_sigma, yedge_plot , "b--")
        ax.legend(("original","slope selected","linear fit","edge time", "edge time conf. interval" ))

        print("a = %f µs"%(popt[0]))
        print("b = %f V"%(popt[1]))
        print("t_edge = %f+-%f µs"%(t_edge,t_edge_sigma))
    return t_edge, t_edge_sigma