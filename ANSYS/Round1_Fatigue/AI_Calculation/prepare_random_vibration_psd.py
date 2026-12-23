"""Prepare native ANSYS Random Vibration input tables for Candidate A.

This script does NOT solve the finite-element model. It turns the agreed
synthetic pulse-train realization (same seed/sample as fatigue_time_history.py)
into one-sided auto-PSD tables and a separate static-mean table.

Model assumptions
----------------
* Input peaks: independent zero-truncated Gaussian samples.
    F1 magnitude: mean 25 kN, sd 20 kN
    F2 magnitude: mean 50 kN, sd 25 kN
    T  magnitude: mean 250 N m, sd 100 N m
* 1000 pulses/lap, te = 0.09 s, pulse = sin^2(pi*u), u in [0,1].
* fs = 385 / 0.09 Hz, N = 385000 samples (90 s).
* Welch one-sided density PSD, Hann window, 50% overlap, segment 3850
  samples = 0.9 s = 10 pulse periods -> df = 1.111... Hz.
* Each channel is centered at its own sample mean before estimating PSD.
  The mean is exported separately; a PSD is a zero-mean second-moment
  description and must not be mistaken for a peak-amplitude distribution.
* The three channels are independent; no cross-PSD tables are needed for
  a first independent-channel native Random Vibration baseline.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import signal
import scipy.stats as st

ROOT = Path(r"D:\MAIN\Mechanical_Strength_Project\ANSYS\Round1_Fatigue")
SRC = ROOT / "AI_Calculation" / "results" / "time_history" / "input_realization.npz"
OUT = ROOT / "AI_Calculation" / "results" / "random_vibration_input_psd"
OUT.mkdir(parents=True, exist_ok=True)

realization = np.load(SRC)
peaks = realization["peaks"]                 # (3, 1000)
te = float(realization["te"])
fs = float(realization["fs"])
seed = int(realization["seed"])
assert peaks.shape == (3, 1000) and abs(te - 0.09) < 1e-12

ns = int(round(fs * te))
assert ns == 385 and fs == ns / te
u = np.arange(ns) / (ns - 1)
pulse = np.sin(np.pi * u) ** 2
x = np.stack([(peaks[k, :, None] * pulse[None, :]).reshape(-1) for k in range(3)])
N = x.shape[1]
t = np.arange(N) / fs
assert N == 385000

meta = [
    ("Fx", "N^2/Hz", "F1 axial magnitude, applied toward -X", 25e3, 20e3),
    ("Fy", "N^2/Hz", "F2 radial magnitude, applied toward +Y", 50e3, 25e3),
    ("Mx", "(N*m)^2/Hz", "T torque magnitude, applied toward +X", 250.0, 100.0),
]

nperseg = 3850
noverlap = 1925
df = None
psd = {}
stats = {}
for k, (name, unit, direction, mu, sd) in enumerate(meta):
    mean = float(x[k].mean())
    std = float(x[k].std(ddof=0))
    # Remove only the overall sample mean. The zero-mean pulse shape and
    # the random amplitude fluctuations remain in the PSD.
    f, S = signal.welch(
        x[k] - mean, fs=fs, window="hann", nperseg=nperseg,
        noverlap=noverlap, nfft=nperseg, detrend="constant",
        return_onesided=True, scaling="density",
    )
    df = float(f[1] - f[0])
    # DC component was removed; force exact zero DC before export.
    S = np.asarray(S, dtype=np.float64)
    S[0] = 0.0
    psd[name] = S
    integrated_variance = float(np.trapz(S, f))
    a = -mu / sd
    theory_mean, theory_var = st.truncnorm.stats(
        a, np.inf, loc=mu, scale=sd, moments="mv"
    )
    stats[name] = {
        "unit": unit,
        "applied_direction": direction,
        "peak_distribution_mean": float(theory_mean),
        "peak_distribution_sd": float(np.sqrt(theory_var)),
        "this_realization_peak_mean": float(peaks[k].mean()),
        "this_realization_peak_sd": float(peaks[k].std(ddof=0)),
        "pulse_train_sample_mean": mean,
        "pulse_train_sample_std": std,
        "psd_integral_variance": integrated_variance,
        "variance_ratio_integral_over_time": integrated_variance / std**2,
        "psd_max": float(S.max()),
        "psd_max_frequency_Hz": float(f[S.argmax()]),
    }
    with open(OUT / f"{name}_PSD_for_ANSYS.csv", "w", encoding="ascii", newline="") as fp:
        fp.write(f"Frequency_Hz,PSD_{name}_{unit}\n")
        for fi, si in zip(f[1:], S[1:]):
            fp.write(f"{fi:.9g},{si:.9e}\n")

f_hz = f
wide = OUT / "all_three_psd_wide.csv"
with open(wide, "w", encoding="ascii", newline="") as fp:
    fp.write("Frequency_Hz,Fx_PSD_N2_per_Hz,Fy_PSD_N2_per_Hz,Mx_PSD_Nm2_per_Hz\n")
    for i in range(1, len(f_hz)):
        fp.write(f"{f_hz[i]:.9g},{psd['Fx'][i]:.9e},{psd['Fy'][i]:.9e},{psd['Mx'][i]:.9e}\n")

means = {
    "Fx_mean_to_apply_toward_-X_N": -stats["Fx"]["pulse_train_sample_mean"],
    "Fy_mean_to_apply_toward_+Y_N": stats["Fy"]["pulse_train_sample_mean"],
    "Mx_mean_to_apply_toward_+X_Nm": stats["Mx"]["pulse_train_sample_mean"],
}
info = {
    "purpose": "native ANSYS Mechanical Random Vibration input preparation only; NOT a fatigue result",
    "source_realization": str(SRC),
    "seed": seed,
    "sample_rate_Hz": fs,
    "duration_s": te * 1000,
    "pulses": 1000,
    "pulse_shape": "sin^2(pi*u), zero at both ends, peak at midpoint",
    "samples_per_pulse": ns,
    "welch_nperseg": nperseg,
    "welch_noverlap": noverlap,
    "welch_window": "hann",
    "df_Hz": df,
    "f_max_Hz": float(f_hz[-1]),
    "rows_per_channel_csv": len(f_hz) - 1,
    "mean_handling": "PSDs are centered about each channel's time mean; means exported separately for a static prestress/mean-load stage",
    "static_means": means,
    "channels": stats,
    "caveats": [
        "A PSD represents a zero-mean stationary random process, not signed peaks or a deterministic pulse waveform.",
        "The regular 0.09 s pulse train is cyclostationary; Welch peaks at multiples of 11.111 Hz are a practical stationary approximation for native Random Vibration.",
        "This PSD baseline alone does not reproduce R=0 tensile mean-stress fatigue; apply the mean loads separately or disclose the difference in fatigue stage."
    ],
}
(OUT / "psd_preparation_info.json").write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding="utf-8")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})
fig, ax = plt.subplots(3, 1, figsize=(11, 9), sharex=True, constrained_layout=True)
labels = [
    ("F1 -> X-direction PSD", "N$^2$/Hz", "#ef8a32"),
    ("F2 -> Y-direction PSD", "N$^2$/Hz", "#2bb673"),
    ("T -> X-moment PSD", "(N m)$^2$/Hz", "#42a5f5"),
]
for k, (name, _, _, _, _) in enumerate(meta):
    y = np.maximum(psd[name][1:], 1e-30)
    ax[k].semilogy(f_hz[1:], y, color=labels[k][2], lw=1.2)
    ax[k].set_ylabel(labels[k][1])
    ax[k].set_title(f"{labels[k][0]}   |   time mean = {stats[name]['pulse_train_sample_mean']:.6g}", loc="left", fontsize=12)
    ax[k].grid(True, which="both", alpha=0.25)
    ax[k].set_xlim(0, 1600)
ax[-1].set_xlabel("Frequency / Hz")
fig.suptitle("Candidate A input PSDs for native Random Vibration (converted from truncated-Gaussian pulse train)", fontsize=14)
fig.savefig(OUT / "input_psd_overview.png", dpi=170)
plt.close(fig)

print(json.dumps({"output_dir": str(OUT), "rows_per_channel": len(f_hz) - 1,
                  "df_Hz": df, "f_max_Hz": float(f_hz[-1]), "stats": stats}, ensure_ascii=False, indent=2))
