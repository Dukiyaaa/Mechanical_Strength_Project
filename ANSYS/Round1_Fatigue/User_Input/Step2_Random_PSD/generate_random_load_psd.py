"""第2步自做版：从习题统计规律独立生成随机载荷样本与 ANSYS PSD 表。

本脚本只使用标准科学Python库 numpy / scipy / matplotlib，
不读取 AI_Calculation、不读取任何ANSYS或AI旧结果。

你可以直接运行：
    python generate_random_load_psd.py

想得到自己的独立随机样本，只需改下面 SEED（任意整数）。
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import signal
from scipy import stats


# ---------------- 题目输入（可自行核对/修改） ----------------
MEAN_SD = {
    # 名称: (均值, 标准差, 峰值单位, 信号量纲, PSD单位, 施加方向)
    "Fx": (25_000.0, 20_000.0, "N", "N", "N^2/Hz", "F1沿-X压缩"),
    "Fy": (50_000.0, 25_000.0, "N", "N", "N^2/Hz", "F2沿+Y"),
    "Mx": (250.0, 100.0, "N*m", "N*m", "(N*m)^2/Hz", "T绕+X"),
}
PULSES_PER_LAP = 1000       # 每圈1000次
EVENT_INTERVAL_S = 0.09     # 参考节奏：90 s/圈
CYCLES_PER_PULSE = 385      # 用于表示sin^2脉冲的离散点数
NFFT_WELCH = 3850           # 0.9 s窗口，恰好10个脉冲周期
OVERLAP = 1925              # 50%重叠
DEFAULT_SEED = 20261223     # 改成你自己的整数即可生成自己的随机实现


def main() -> None:
    parser = argparse.ArgumentParser(description="Step 2: random pulse samples -> PSD tables")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "output")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    fs = CYCLES_PER_PULSE / EVENT_INTERVAL_S
    n_samples = PULSES_PER_LAP * CYCLES_PER_PULSE
    duration = PULSES_PER_LAP * EVENT_INTERVAL_S
    u = np.arange(CYCLES_PER_PULSE) / (CYCLES_PER_PULSE - 1)
    envelope = np.sin(np.pi * u) ** 2

    peaks = {}
    for name, (mean, sd, *_rest) in MEAN_SD.items():
        # 普通高斯N(mean,sd^2)，低于0的值截掉后归一化 = N(0,inf)截断高斯
        a = (0.0 - mean) / sd
        peaks[name] = stats.truncnorm.rvs(
            a, np.inf, loc=mean, scale=sd, size=PULSES_PER_LAP, random_state=rng
        )

    # 保存本次随机样本的1000个峰值，便于核查随机性及复现
    peak_csv = out / "pulse_peaks_sample.csv"
    with open(peak_csv, "w", encoding="ascii", newline="") as fp:
        fp.write("event,F1_peak_N,F2_peak_N,T_peak_Nm\n")
        for i in range(PULSES_PER_LAP):
            fp.write(f"{i+1},{peaks['Fx'][i]:.9g},{peaks['Fy'][i]:.9g},{peaks['Mx'][i]:.9g}\n")

    summary = {
        "note": "Self-contained step-2 data preparation. No AI result file is read; not an FEA result.",
        "seed": args.seed,
        "pulses_per_lap": PULSES_PER_LAP,
        "event_interval_s": EVENT_INTERVAL_S,
        "duration_s": duration,
        "sample_rate_Hz": fs,
        "samples_per_channel": n_samples,
        "pulse_envelope": "sin^2(pi*u), u=0..1; zero at both endpoints",
        "psd": {"method": "Welch one-sided density", "window": "Hann", "nperseg": NFFT_WELCH,
                "noverlap": OVERLAP, "df_Hz": fs / NFFT_WELCH,
                "fmax_Hz": fs / 2, "centered_before_psd": True},
        "channels": {},
    }
    traces = {}
    spectra = {}
    for name, (mean, sd, peak_unit, signal_unit, psd_unit, direction) in MEAN_SD.items():
        # 每个事件：幅值×sin²包络，然后卸载为0；三通道各自独立抽样
        sig = (peaks[name][:, None] * envelope[None, :]).reshape(-1)
        traces[name] = sig
        sig_mean = float(sig.mean())
        sig_std = float(sig.std(ddof=0))
        # PSD对应围绕均值的随机波动；直流/平均载荷单独报告
        f, S = signal.welch(
            sig - sig_mean, fs=fs, window="hann", nperseg=NFFT_WELCH,
            noverlap=OVERLAP, nfft=NFFT_WELCH, detrend="constant",
            return_onesided=True, scaling="density",
        )
        S = np.asarray(S, dtype=np.float64)
        S[0] = 0.0
        spectra[name] = S
        var_integral = float(np.trapz(S, f))
        summary["channels"][name] = {
            "distribution_before_truncation": f"N({mean:.9g}, {sd:.9g}^2)",
            "peak_unit": peak_unit,
            "peak_sample_mean": float(peaks[name].mean()),
            "peak_sample_std_ddof0": float(peaks[name].std(ddof=0)),
            "signal_time_mean": sig_mean,
            "signal_time_std_ddof0": sig_std,
            "mean_load_for_separate_static_bias": (-sig_mean if name == "Fx" else sig_mean),
            "physics_direction": direction,
            "PSD_unit": psd_unit,
            "psd_integral_N2_or_Nm2": var_integral,
            "variance_recovery_ratio": var_integral / sig_std**2,
            "rows_written": len(f) - 1,
            "file": f"{name}_PSD_for_ANSYS.csv",
        }
        csv_path = out / f"{name}_PSD_for_ANSYS.csv"
        with open(csv_path, "w", encoding="ascii", newline="") as fp:
            fp.write(f"Frequency_Hz,PSD_{name}_{psd_unit}\n")
            for fi, si in zip(f[1:], S[1:]):
                fp.write(f"{fi:.9g},{si:.9e}\n")

    # 宽表，便于你自己检查三个通道
    with open(out / "all_three_psd_wide.csv", "w", encoding="ascii", newline="") as fp:
        fp.write("Frequency_Hz,Fx_PSD_N2_per_Hz,Fy_PSD_N2_per_Hz,Mx_PSD_Nm2_per_Hz\n")
        for i in range(1, len(f)):
            fp.write(f"{f[i]:.9g},{spectra['Fx'][i]:.9e},{spectra['Fy'][i]:.9e},{spectra['Mx'][i]:.9e}\n")

    np.savez_compressed(
        out / "generated_time_signals.npz",
        seed=np.array(args.seed),
        sample_rate_Hz=np.array(fs),
        event_interval_s=np.array(EVENT_INTERVAL_S),
        peaks_F1_N=peaks["Fx"], peaks_F2_N=peaks["Fy"], peaks_T_Nm=peaks["Mx"],
        time_F1_N=traces["Fx"].astype(np.float32),
        time_F2_N=traces["Fy"].astype(np.float32),
        time_T_Nm=traces["Mx"].astype(np.float32),
    )
    (out / "step2_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    # 快速可视化：前0.9 s的10个卸载脉冲，以及三通道PSD
    fig, ax = plt.subplots(3, 2, figsize=(14, 10), constrained_layout=True)
    t_ms = np.arange(CYCLES_PER_PULSE * 10) / fs * 1000
    units = {"Fx": ("F1 (N)", "N^2/Hz", "#ef8a32"), "Fy": ("F2 (N)", "N^2/Hz", "#2bb673"),
             "Mx": ("T (N m)", "(N m)^2/Hz", "#42a5f5")}
    for row, name in enumerate(MEAN_SD):
        ax[row, 0].plot(t_ms, traces[name][:CYCLES_PER_PULSE * 10], color=units[name][2], lw=1.3)
        ax[row, 0].set_title(f"{name}: first 10 pulses in the generated realization")
        ax[row, 0].set_xlabel("Time / ms")
        ax[row, 0].set_ylabel(units[name][0])
        ax[row, 0].grid(alpha=0.25)
        ax[row, 1].semilogy(f[1:], np.maximum(spectra[name][1:], 1e-30), color=units[name][2], lw=1.2)
        ax[row, 1].set_xlim(0, 1600)
        ax[row, 1].set_title(f"{name}: single-sided input PSD")
        ax[row, 1].set_xlabel("Frequency / Hz")
        ax[row, 1].set_ylabel(units[name][1])
        ax[row, 1].grid(True, which="both", alpha=0.25)
    fig.suptitle(f"Step 2 - self-generated random pulse train and input PSD (seed={args.seed})")
    fig.savefig(out / "step2_validation.png", dpi=170)
    plt.close(fig)

    print(f"Done. seed={args.seed}; output={out}")
    for name, d in summary["channels"].items():
        print(f"{name}: mean={d['signal_time_mean']:.6g}, std={d['signal_time_std_ddof0']:.6g}, "
              f"PSD rows={d['rows_written']}, variance recovery={d['variance_recovery_ratio']:.3f}")


if __name__ == "__main__":
    main()
