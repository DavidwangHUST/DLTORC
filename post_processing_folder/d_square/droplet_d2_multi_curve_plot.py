#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Plot normalized droplet diameter squared (d/d0)^2 for case files in this folder.

Case names follow case1_<temperature>K_combustion_<ppm>ppmNO2_NewRedMech_nThread1.npy.
The user chooses one or more temperatures, and every matching case is plotted.
"""

import os
import re
import sys

import numpy as np
import matplotlib.pyplot as plt


plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Calibri", "Carlito", "DejaVu Sans"],
    "font.size": 22,
    "axes.labelsize": 22,
    "axes.titlesize": 22,
    "xtick.labelsize": 22,
    "ytick.labelsize": 22,
    "legend.fontsize": 22,
    "figure.titlesize": 22,
    "mathtext.fontset": "stix",
})

CASE_NAME = re.compile(
    r"case\d+_(?P<temp>\d+)K_combustion_(?P<ppm>\d+)ppmNO2",
    flags=re.IGNORECASE,
)
LINESTYLES = {0: "-", 1000: ":"}


def list_npy_files(current_dir="."):
    return sorted(
        f for f in os.listdir(current_dir)
        if os.path.isfile(os.path.join(current_dir, f)) and f.lower().endswith(".npy")
    )


def parse_case_name(file_name):
    match = CASE_NAME.search(os.path.basename(file_name))
    if match is None:
        return None
    return {
        "temp": int(match.group("temp")),
        "ppm": int(match.group("ppm")),
    }


def case_label(case):
    return f"{case['temp']} K, {case['ppm']} ppm NO$_2$"


def select_cases_by_temperature(current_dir="."):
    npy_files = list_npy_files(current_dir)
    cases = []
    for file_name in npy_files:
        case = parse_case_name(file_name)
        if case is None:
            print(f"Skipping '{file_name}': name does not match the case pattern.")
            continue
        case["file"] = file_name
        cases.append(case)

    if not cases:
        print("Error: No case .npy files found in the current directory.")
        sys.exit(1)

    available = sorted({case["temp"] for case in cases})
    print("Available temperatures from case names:")
    for temperature in available:
        matched = [case["file"] for case in cases if case["temp"] == temperature]
        print(f"  {temperature} K")
        for file_name in matched:
            print(f"    {file_name}")

    selection = input("Enter temperature in K (e.g. 750 or 651,750): ").strip()
    if not selection:
        print("Error: Enter at least one temperature.")
        sys.exit(1)

    chosen = []
    for token in selection.split(","):
        token = token.strip()
        match = re.fullmatch(r"(\d+)\s*K?", token, flags=re.IGNORECASE)
        if match is None:
            print(f"Error: '{token}' is not a temperature in K.")
            sys.exit(1)
        temperature = int(match.group(1))
        if temperature not in available:
            listed = ", ".join(f"{value} K" for value in available)
            print(f"Error: {temperature} K is not in the case files. Available: {listed}.")
            sys.exit(1)
        if temperature not in chosen:
            chosen.append(temperature)

    selected = [case for case in cases if case["temp"] in chosen]
    selected.sort(key=lambda case: (case["temp"], case["ppm"], case["file"]))
    return selected


def extract_time_and_radius(data_file):
    print(f"Loading data from {data_file}...")
    try:
        data = np.load(data_file)
    except Exception as exc:
        print(f"Warning: Failed to load '{data_file}': {exc}")
        return None

    if data.ndim != 3:
        print(f"Warning: Unexpected data shape in '{data_file}': {data.shape}")
        return None

    time_nn = data.shape[0]
    if time_nn < 1:
        print(f"Warning: Empty time dimension in '{data_file}'.")
        return None

    t_index = 1
    radius_index = 3
    radius_point_index = 101

    if data.shape[1] <= radius_point_index or data.shape[2] <= radius_index:
        print(
            f"Warning: Data shape too small for expected indices in '{data_file}': {data.shape}"
        )
        return None

    time_s = np.zeros(time_nn)
    radius = np.zeros(time_nn)
    for i in range(time_nn):
        time_s[i] = data[i, 2, t_index]
        radius[i] = data[i, radius_point_index, radius_index]

    rd0 = radius[0]
    if rd0 == 0.0:
        print(f"Warning: Initial radius is zero in '{data_file}', skipped.")
        return None

    case = parse_case_name(data_file)
    return {
        "file": data_file,
        "case": case,
        "label": case_label(case) if case is not None else os.path.splitext(os.path.basename(data_file))[0],
        "time_s": time_s,
        "time_ms": time_s * 1000.0,
        "radius": radius,
        "rd0": rd0,
        "normalized_d2": (radius / rd0) ** 2,
        "final_radius": radius[-1],
        "points": time_nn,
    }


def output_name(prefix, curves):
    temperatures = []
    for curve in curves:
        temperature = curve["case"]["temp"]
        if temperature not in temperatures:
            temperatures.append(temperature)
    suffix = "_".join(f"{temperature}K" for temperature in temperatures)
    return f"{prefix}_{suffix}.png"


def plot_multiple_curves(curves, output_file):
    fig, ax = plt.subplots(figsize=(8, 6), dpi=100)
    for curve in curves:
        ppm = curve["case"]["ppm"] if curve["case"] is not None else None
        ax.plot(
            curve["time_ms"],
            curve["normalized_d2"],
            linewidth=2.5,
            linestyle=LINESTYLES.get(ppm, "-"),
            label=curve["label"],
        )

    ax.set_xlabel("Time [ms]")
    ax.set_ylabel(r"$(d/d_0)^2$")
    ax.set_xlim(left=0)
    ax.minorticks_on()
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    selected_cases = select_cases_by_temperature(".")

    curves = []
    for case in selected_cases:
        curve_data = extract_time_and_radius(case["file"])
        if curve_data is not None:
            curves.append(curve_data)

    if not curves:
        print("Error: No valid datasets to plot.")
        sys.exit(1)

    output_file = output_name("droplet_d2", curves)
    plot_multiple_curves(curves, output_file)

    print("\nSaved multi-curve plot:")
    print(f"  {output_file}")
    print("\nIncluded datasets:")
    for curve in curves:
        print(
            f"  - {curve['file']}: points={curve['points']}, "
            f"rd0={curve['rd0']:.6e} m, final_radius={curve['final_radius']:.6e} m"
        )


if __name__ == "__main__":
    main()
