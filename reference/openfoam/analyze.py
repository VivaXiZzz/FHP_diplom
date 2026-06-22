from __future__ import annotations

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASE_DIR = os.path.dirname(os.path.abspath(__file__))

REF = dict(
    Cd_mean = 3.22,    # ±0.02
    Cd_max  = 3.23,
    CL_max  = 1.00,    # ±0.05
    St      = 0.300,   # ±0.005
    dP      = 2.48,   
)


D       = 0.1
U_mean  = 1.0
TRANSIENT_CUTOFF = 2.0


def load_force_coeffs(path: str):
    data = np.loadtxt(path, comments="#")
    t  = data[:, 0]
    Cd = data[:, 1]
    Cl = data[:, 4]
    return t, Cd, Cl


def fft_peak(t: np.ndarray, signal: np.ndarray):
    t = np.asarray(t)
    dt_uniform = float(np.median(np.diff(t)))
    t_uni = np.arange(t[0], t[-1], dt_uniform)
    s_uni = np.interp(t_uni, t, signal)
    s_uni -= s_uni.mean()
    n = len(s_uni)
    freq = np.fft.rfftfreq(n, dt_uniform)
    amp  = np.abs(np.fft.rfft(s_uni))
    if len(amp) > 1:
        amp[0] = 0
    if amp.max() == 0:
        return 0.0, 0.0
    k_peak = int(amp.argmax())
    return float(freq[k_peak]), float(amp[k_peak] / (n / 2))


def main():
    coef_files = [
        os.path.join(CASE_DIR, "postProcessing", "forces", "0", "coefficient_0.dat"),
        os.path.join(CASE_DIR, "postProcessing", "forces", "0", "coefficient.dat"),
    ]
    for p in coef_files:
        if os.path.exists(p):
            print(f"Using {p}")
            t, Cd, Cl = load_force_coeffs(p)
            break
    else:
        sys.exit("нет коэффицентов")

    if t.max() < TRANSIENT_CUTOFF + 0.5:
        print(f"симуляция запускается только при t={t.max():.2f}")
        cutoff = max(0.5, t.max() * 0.5)
    else:
        cutoff = TRANSIENT_CUTOFF

    mask = t >= cutoff
    t_ss  = t[mask]
    Cd_ss = Cd[mask]
    Cl_ss = Cl[mask]

    Cd_mean = float(Cd_ss.mean())
    Cd_max  = float(Cd_ss.max())
    Cd_amp  = float((Cd_ss.max() - Cd_ss.min()) / 2)
    CL_amp  = float(np.abs(Cl_ss).max())

    f_peak, amp = fft_peak(t_ss, Cl_ss)
    St = f_peak * D / U_mean

    print("=" * 60)
    print("time window     : t in [{:.2f}, {:.2f}] s ({} samples)".format(
        t_ss[0], t_ss[-1], len(t_ss)))
    print(f"C_d среднее        : {Cd_mean:.4f}   (ref: {REF['Cd_mean']:.2f})")
    print(f"C_d макс         : {Cd_max:.4f}   (ref: {REF['Cd_max']:.2f})")
    print(f"C_d амп   : {Cd_amp:.4f}")
    print(f"C_L амп   : {CL_amp:.4f}   (ref: {REF['CL_max']:.2f})")
    print(f"пик : {f_peak:.4f} Hz")
    print(f"число Струхаля     : {St:.4f}   (ref: {REF['St']:.3f})")
    print("=" * 60)

    fig, axes = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    show_mask = t > 0.1
    axes[0].plot(t[show_mask], Cd[show_mask], lw=0.6)
    axes[0].axhline(REF['Cd_mean'], color='red', ls='--', label=f"ref Cd={REF['Cd_mean']}")
    axes[0].axvline(cutoff, color='gray', ls=':', label='transient cutoff')
    axes[0].set_ylabel('Cd')
    axes[0].set_ylim(2.5, 3.5)
    axes[0].legend(loc='lower right')
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(t[show_mask], Cl[show_mask], lw=0.6)
    axes[1].axhline( REF['CL_max'], color='red', ls='--', label=f"±ref CL={REF['CL_max']}")
    axes[1].axhline(-REF['CL_max'], color='red', ls='--')
    axes[1].axvline(cutoff, color='gray', ls=':')
    axes[1].set_xlabel('t (s)')
    axes[1].set_ylabel('Cl')
    axes[1].set_ylim(-1.2, 1.2)
    axes[1].legend(loc='upper right')
    axes[1].grid(True, alpha=0.3)

    plt.tight_layout()
    out = os.path.join(CASE_DIR, "force_coefficients.png")
    plt.savefig(out, dpi=150)
    print(f"Saved plot: {out}")


if __name__ == "__main__":
    main()
