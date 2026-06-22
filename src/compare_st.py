from __future__ import annotations

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


REFERENCE_ST_TUREK = 0.300


def fft_peak(t, sig, fmin=None, fmax=None):
    t = np.asarray(t, dtype=float)
    sig = np.asarray(sig, dtype=float)
    dt = float(np.median(np.diff(t)))
    t_uni = np.arange(t[0], t[-1], dt)
    s_uni = np.interp(t_uni, t, sig)
    s_uni -= s_uni.mean()
    n = len(s_uni)
    freq = np.fft.rfftfreq(n, dt)
    amp = np.abs(np.fft.rfft(s_uni))
    amp[0] = 0
    mask = np.ones_like(freq, dtype=bool)
    if fmin is not None:
        mask &= freq >= fmin
    if fmax is not None:
        mask &= freq <= fmax
    if not mask.any() or amp[mask].max() == 0:
        return 0.0, freq, amp
    f_peak = float(freq[mask][int(amp[mask].argmax())])
    return f_peak, freq, amp


def _parse_meta(path):
    meta = {}
    if not os.path.exists(path):
        return meta
    with open(path) as f:
        for line in f:
            if "=" in line:
                k, v = line.split("=", 1)
                try:
                    meta[k.strip()] = float(v.strip())
                except ValueError:
                    meta[k.strip()] = v.strip()
    return meta


def compute_strouhal_metrics(run_dir, save_plot=False):
    probe_path = os.path.join(run_dir, "probe_uy.csv")
    meta_path  = os.path.join(run_dir, "simulation_meta.txt")

    if not os.path.exists(probe_path):
        return None

    meta = _parse_meta(meta_path)

    fhp = np.loadtxt(probe_path, delimiter=",", skiprows=1)
    if fhp.ndim == 1 or fhp.shape[0] < 100:
        return None

    step = fhp[:, 0]
    u_y_wake = fhp[:, 1]
    u_x_inlet_max = fhp[:, 4] if fhp.shape[1] > 4 else None
    u_x_upstream  = fhp[:, 3] if fhp.shape[1] > 3 else None

    D_fhp = 2 * meta.get("OBSTACLE_RADIUS", 21)
    if D_fhp <= 0:
        return None

    if u_x_inlet_max is not None and float(np.mean(u_x_inlet_max)) > 0:
        U_inlet_max = float(np.mean(u_x_inlet_max))
    elif u_x_upstream is not None and float(np.mean(u_x_upstream)) > 0:
        U_inlet_max = float(np.mean(u_x_upstream)) * 1.5
    else:
        return None

    U_mean_inlet = (2.0/3.0) * U_inlet_max
    if U_mean_inlet <= 0:
        return None

    fmin = 0.08 * U_mean_inlet / D_fhp
    fmax = 0.50 * U_mean_inlet / D_fhp
    f_peak, fs, amp = fft_peak(step, u_y_wake, fmin=fmin, fmax=fmax)

    if f_peak <= 0:
        return None

    St = f_peak * D_fhp / U_mean_inlet
    deviation_pct = (St - REFERENCE_ST_TUREK) / REFERENCE_ST_TUREK * 100.0

    if save_plot:
        fig, axes = plt.subplots(2, 1, figsize=(10, 6))
        axes[0].plot(step, u_y_wake, lw=0.4)
        axes[0].set_xlabel("step")
        axes[0].set_ylabel("u_y at wake probe")
        axes[0].set_title(f"FHP-III u_y(t) wake (D={D_fhp})")
        axes[0].grid(True, alpha=0.3)
        if len(u_y_wake) > 100:
            window = max(5, len(u_y_wake) // 200)
            smooth = np.convolve(u_y_wake, np.ones(window)/window, mode='same')
            axes[0].plot(step, smooth, 'r-', lw=0.8, label=f'MA({window})')
            axes[0].legend()
        axes[1].semilogy(fs, amp, lw=0.6)
        axes[1].axvspan(fmin, fmax, alpha=0.2, color='green', label='search band St in [0.08, 0.50]')
        axes[1].axvline(f_peak, color='red', ls='--', label=f'peak f={f_peak:.4f}')
        axes[1].set_xlabel("frequency (1/step)")
        axes[1].set_ylabel("|FFT(u_y)|")
        axes[1].set_title("Spectrum")
        axes[1].set_xlim(0, 0.01)
        axes[1].legend()
        axes[1].grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(run_dir, "fhp_spectrum.png"), dpi=120)
        plt.close(fig)

    return {
        "f_peak": float(f_peak),
        "St": float(St),
        "U_mean_used": float(U_mean_inlet),
        "U_inlet_max": float(U_inlet_max),
        "D": float(D_fhp),
        "deviation_pct": float(deviation_pct),
    }


def main():
    run_dir = os.getcwd()
    if not os.path.exists(os.path.join(run_dir, "probe_uy.csv")):
        print("probe_uy.csv не найден в текущей папке")
        return

    result = compute_strouhal_metrics(run_dir, save_plot=True)
    if result is None:
        print("больше шагов нужно")
        return

    print("=" * 60)
    print("FHP")
    print("=" * 60)
    print(f"  run dir            : {run_dir}")
    print(f"  D (lattice units)  : {result['D']}")
    print(f"  shedding frequency : {result['f_peak']:.6f} 1/step")
    print(f"  U_inlet_max        : {result['U_inlet_max']:.4f}")
    print(f"  U_mean used        : {result['U_mean_used']:.4f}  (=2/3·U_inlet_max)")
    print(f"  Strouhal St        : {result['St']:.4f}")
    print(f"  Saved fhp_spectrum.png")

    St_fhp = result["St"]

    of_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          "reference", "openfoam", "postProcessing", "forces", "0")
    of_coef = os.path.join(of_dir, "coefficient_0.dat")
    if not os.path.exists(of_coef):
        of_coef = os.path.join(of_dir, "coefficient.dat")

    St_of = None
    if os.path.exists(of_coef):
        data = np.loadtxt(of_coef, comments="#")
        t  = data[:, 0]
        Cd = data[:, 1]
        Cl = data[:, 4]
        mask = t > 2.0
        if mask.sum() < 100:
            mask = t > 0.5 * t.max()
        f_of, _, _ = fft_peak(t[mask], Cl[mask])
        D_of = 0.1
        U_of = 1.0
        St_of = f_of * D_of / U_of
        print()
        print("=" * 60)
        print("OpenFOAM Turek-Schaefer")
        print("=" * 60)
        print(f"  D (m)              : {D_of}")
        print(f"  U mean (m/s)       : {U_of}")
        print(f"  C_d mean           : {float(Cd[mask].mean()):.4f}")
        print(f"  C_l amplitude      : {float(np.abs(Cl[mask]).max()):.4f}")
        print(f"  shedding frequency : {f_of:.4f} Hz")
        print(f"  Strouhal           : {St_of:.4f}")
    else:
        print("OpenFOAM coefficient.dat не найден")

    print()
    print("=" * 60)
    print(f"Reference Turek-Schaefer Re=100: St = {REFERENCE_ST_TUREK:.3f}")
    print(f"  FHP deviation:  {(St_fhp - REFERENCE_ST_TUREK) / REFERENCE_ST_TUREK * 100:+.1f}%")
    if St_of is not None:
        print(f"  OpenFOAM deviation: {(St_of - REFERENCE_ST_TUREK) / REFERENCE_ST_TUREK * 100:+.1f}%")
    print("=" * 60)


if __name__ == "__main__":
    main()
