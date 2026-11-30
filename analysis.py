# ============================================================
# Helpers for the following two separated Neuropixels notebooks
# ============================================================
#   1. LFPg/CSD analysis
#   2. Spike-LFP phase analysis
# ============================================================


from pathlib import Path
from tkinter import Tk, filedialog
from scipy.io import loadmat
from scipy.signal import resample_poly
from scipy.signal import butter, sosfiltfilt
from scipy.signal import hilbert
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import h5py
    


# =============================================================
# Select data: Kilosort folder
# ============================================================= 
def select_kilosort_folder():
    """Open a folder picker and return the selected Kilosort folder."""
    try:
        root = Tk()
        root.withdraw()
        root.attributes("-topmost", True)
        folder = filedialog.askdirectory(title="Select spike-sorted folder")
        root.destroy()
    except Exception as exc:
        raise RuntimeError(
            "The graphical folder picker could not be opened. "
            "Run the notebook locally in a desktop Python/Jupyter environment."
        ) from exc

    if not folder:
        raise RuntimeError("No folder selected.")

    return Path(folder)

# =============================================================
# Select data: LFP recording data
# =============================================================

def select_lfp_file():
    """
    Open a file picker to select the DryadRealignedLFP .mat file.
    """
    root = Tk()
    root.withdraw()
    root.attributes("-topmost", True)

    file = filedialog.askopenfilename(title="Select DryadRealignedLFP file", filetypes=[("MATLAB files", "*.mat")])

    root.destroy()

    if not file:
        raise RuntimeError("No LFP file selected.")

    return Path(file)

# =============================================================
# Select data: SessionInfo data
# =============================================================
def select_sessionInfo_file():
    """
    Open a file picker to select the sessionInfo .mat file.
    """
    root = Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    file = filedialog.askopenfilename(title="Select sessionInfo file", filetypes=[("MATLAB files", "*.mat")])
    root.destroy()

    if not file:
        raise RuntimeError("No sessionInfo file selected.")

    return Path(file)

# =============================================================
# Load data: SessionInfo data
# =============================================================
def load_sessioninfo(file):
    
    # Load MATLAB file
    data = loadmat(file, squeeze_me=True, struct_as_record=False)
    # Access MATLAB sessionInfo structure
    session = data["sessionInfo"]

    # Extract layer borders
    layerBorders = np.asarray(session.layerBorders, dtype=float).flatten()
    sessionInfo = {"file": Path(file), "layerBorders": layerBorders}

    print("SessionInfo loaded successfully")
    print("Layer borders:", layerBorders)

    return sessionInfo

# =============================================================
# Add data: Layerborders
# =============================================================
def add_layer_borders(ax, layerBorders, depths):
    min_depth = np.min(depths)
    max_depth = np.max(depths)
    for border in layerBorders:
         if min_depth <= border <= max_depth:
            ax.axhline(border, color="gray", linestyle="--", linewidth=1.5)
    # Sort layer borders
    b = np.sort(layerBorders)

    # Layer label positions
    layerY = [np.mean([b[0], b[1]]), np.mean([b[1], b[2]]), np.mean([b[2], b[3]]), np.mean([b[3], b[4]]), np.mean([b[4], b[5]]), np.mean([b[5], b[6]])]
    layerNames = ["L6", "L5", "L4", "L3", "L2", "L1"]

    # Plot only labels within the recorded depth range
    min_depth = np.min(depths)
    max_depth = np.max(depths)

    for y, name in zip(layerY, layerNames):
        if min_depth <= y <= max_depth:
            ax.text(0.48, y, name, color="gray", fontsize=9, fontweight="bold", ha="right")


# =============================================================
# Load data: LFP recording data
# =============================================================

def load_lfp_data(file, start_time=0, duration=500, ds=10, column_index=0, long_column=False, long_columns=(27, 43), depth_range=(1000, 5500)):
    """
    Load LFP data and prepare one physical Neuropixels column (r a combined Long Column.
    """
    # --------------------------------------------------------
    # Load MATLAB file (v7.3 / HDF5)
    # --------------------------------------------------------
    with h5py.File(file, "r") as f:
        clean_data = np.array(f["cleanData"], dtype=float)
        fs = float(np.array(f["cleanDataFS"]).squeeze())
        xcoords = np.array(f["xcoords"]).squeeze()
        ycoords = np.array(f["ycoords"]).squeeze()

        #excluding channels based on outsideprobe
        if "outsideProbe" in f:
            outside_probe = np.array(f["outsideProbe"]).squeeze().astype(bool)
            if outside_probe.shape != clean_data.shape:
                outside_probe = outside_probe.T
        else:
            outside_probe = None

    # LFP data must have shape: channels x samples
    if clean_data.shape[0] != len(xcoords):
        clean_data = clean_data.T
        if outside_probe is not None and outside_probe.shape != clean_data.shape:
            outside_probe = outside_probe.T

    if outside_probe is None:
        outside_probe = np.zeros(clean_data.shape, dtype=bool)

    assert outside_probe.shape == clean_data.shape, "outsideProbe and cleanData shapes do not match!"

    # --------------------------------------------------------
    # Normalize depth (Probe tip = 0 µm)
    # --------------------------------------------------------
    ycoords = ycoords - np.min(ycoords)
    n_channels, n_samples = clean_data.shape

    # --------------------------------------------------------
    # Define analysis time window
    # --------------------------------------------------------
    idx1 = int(round(start_time * fs))
    idx2 = int(round((start_time + duration) * fs))

    if idx2 > n_samples:
        raise ValueError(f"Requested time window ends at {start_time + duration:.1f} s, but recording duration is only {n_samples / fs:.1f} s.")

    # --------------------------------------------------------
    # Outside probe preprocessing
    # --------------------------------------------------------
    outside_window = outside_probe[:, idx1:idx2]
    threshold = 0.1  # Maximum allowed fraction: 10%
    bad_fraction = np.mean(outside_window, axis=1)

    # --------------------------------------------------------
    # Select channels (long Column vs. single Column)
    # --------------------------------------------------------
    unique_x = np.unique(xcoords)

    if long_column:
        selected_column = np.isin(xcoords, long_columns)
        if not np.any(selected_column):
            raise ValueError(f"None of the requested long_columns={long_columns} found in xcoords={unique_x}.")
        
        # setting depth range 
        if depth_range is not None:
            min_d, max_d = depth_range
            selected_column = selected_column & (ycoords >= min_d) & (ycoords <= max_d)
            
        selected_x = np.unique(xcoords[selected_column])
        valid_mask = (selected_column & (bad_fraction <= threshold))
    else:
        if column_index >= len(unique_x):
            raise ValueError(
                f"column_index={column_index}, but only {len(unique_x)} physical columns were found.")
        selected_x = unique_x[column_index]
        selected_column = (xcoords == selected_x)
        valid_mask = (selected_column & (bad_fraction <= threshold))
                        
    channels = np.where(valid_mask)[0]

    # Sort channels by depth (bottom -> top)
    sort_idx = np.argsort(ycoords[channels])
    channels = channels[sort_idx]
    depths = ycoords[channels]
    sorted_x = xcoords[channels]

    # Summary of channel filtering
    print("Channels in target region:", np.sum(selected_column))
    print("Excluded channels:", np.sum(selected_column & (bad_fraction > threshold)))
    print("Remaining channels:", len(channels))
    print("Maximum excluded fraction among remaining channels:",
          f"{np.max(bad_fraction[channels]) * 100:.2f} %" if len(channels) else "0 %")

    # --------------------------------------------------------
    # Extract selected channels + time window & Downsample
    # --------------------------------------------------------
    column_data_raw = clean_data[channels, idx1:idx2]
    fs_ds = fs / ds
    column_data_ds = resample_poly(column_data_raw, up=1, down=ds, axis=1)
    dz = np.median(np.diff(depths))

    # --------------------------------------------------------
    # Store results
    # --------------------------------------------------------
    lfp = {
        "file": Path(file),
        "fs_original": fs,
        "fs": fs_ds,
        "ds": ds,
        "start_time": start_time,
        "duration": duration,
        "long_column": long_column,
        "depth_range": depth_range if long_column else None,
        "selected_x": selected_x,
        "xcoords_sorted": sorted_x,
        "channels": channels,
        "depths": depths,
        "outsideProbe": outside_probe,
        "data_raw": column_data_raw,
        "data": column_data_ds,
        "dz": dz
    }

    # --------------------------------------------------------
    # Print Summary
    # --------------------------------------------------------
    print("\nLFP loaded successfully")
    print(f"File: {Path(file).name}")
    print(f"Original channels: {n_channels} | Original samples: {n_samples} | Fs: {fs:.1f} Hz")
    if long_column:
        print(f"Mode: Long column (combined X = {selected_x} µm, depth = {depth_range} µm, sorted by depth)")
    else:
        print(f"Mode: Single column(selected X = {selected_x:.1f} µm)")
    if len(depths) > 0:
        print(f"Actual depth span: {depths[0]:.1f}–{depths[-1]:.1f} µm")
    print(f"Analysis window: {start_time:.1f}–{start_time + duration:.1f} s | New Fs: {fs_ds:.1f} Hz")
    print(f"Final data shape: {column_data_ds.shape}")

    return lfp

# ===========================================================
# Filter LFP signals
# ===========================================================


def analyze_lfp_bands(lfp):
    """
    Filter the LFP into Delta, Theta and Alpha frequency bands.
    Returns
    -------
    band_results : dict
        Filtered signals.
    """
    # --------------------------------------------------------
    # Input data
    # --------------------------------------------------------
    data = lfp["data"]
    fs = lfp["fs"]
    depths = lfp["depths"]
    # Frequency bands in Hz
    bands = {"Delta": (1, 4), "Theta": (4, 8), "Alpha": (8, 12)}
    band_results = {}

    # --------------------------------------------------------
    # Process each frequency band
    # --------------------------------------------------------
    for band_name, (low_freq, high_freq) in bands.items():
        print(f"Processing {band_name}: {low_freq}-{high_freq} Hz")

        # Butterworth bandpass filter
        sos = butter(4, [low_freq, high_freq], btype="bandpass", fs=fs, output="sos")

        # Filtering
        filtered = sosfiltfilt(sos, data, axis=1)

        

        band_results[band_name] = {
            "range": (low_freq, high_freq),
            "filtered": filtered,
        }


    print("\nBand analysis finished.")


    return band_results


# ======================================================
# Compute LFP phase
# ======================================================


def compute_lfp_phase_by_depth(lfp, band_results):
    """
    Compute instantaneous LFP phase and amplitude separately at every probe depth
    for each frequency band.
    Returns
    -------
    phase_results : dict
        Instantaneous phase for every depth and frequency band.
    """
    depths = lfp["depths"]
    fs = lfp["fs"]
    start_time = lfp.get("start_time", 0)

    phase_results = {}

    for band_name, result in band_results.items():
        filtered = result["filtered"] # already band-pass filtered LFP, shape: depth x time
        
        # ----------------------------------------------------
        # Hilbert transform
        # ----------------------------------------------------
        analytic_signal = hilbert(filtered, axis=1)
        magnitude = np.abs(analytic_signal) # instantaneous amplitude
        phase = np.angle(analytic_signal) # instantaneous phase
        
        time = (np.arange(filtered.shape[1]) / fs + start_time) # Corresponding time axis

        # ----------------------------------------------------
        # Results
        # ----------------------------------------------------
        phase_results[band_name] = {
            "range": result["range"],
            "phase": phase,
            "magnitude": magnitude,
            "filtered": filtered,
            "depths": depths,
            "time": time,
            "fs": fs
        }

    return phase_results
