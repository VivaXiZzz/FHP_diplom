from __future__ import annotations

import argparse
import csv
import math
import os
import sys
from pathlib import Path

try:
    import numpy as np
except ImportError:
    print("[verify.py] numpy не установлен; установить: pip install numpy")
    sys.exit(1)

try:
    import matplotlib.pyplot as plt
    HAVE_MPL = True
except ImportError:
    HAVE_MPL = False


def read_profile(path: Path):
    ys, us, rhos = [], [], []
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            ys.append(int(row["Y"]))
            us.append(float(row["MacroVelocity_X"]))
            rhos.append(float(row["Density"]))
    return np.array(ys), np.array(us), np.array(rhos)


def fit_parabola(y: np.ndarray, u: np.ndarray):
    H_eff = float(np.max(y) + 1)
    base = y * (H_eff - y)
    X = np.column_stack([base, np.ones_like(base)])
    coeffs, _, _, _ = np.linalg.lstsq(X, u, rcond=None)
    A, b = coeffs
    u_fit = A * base + b
    ss_res = float(np.sum((u - u_fit) ** 2))
    ss_tot = float(np.sum((u - np.mean(u)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return A, b, u_fit, r2, H_eff


def parse_viscosity(path: Path) -> dict:
    out: dict[str, str] = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if "=" not in line:
                continue
            key, val = line.split("=", 1)
            out[key.strip()] = val.strip()
    return out


def check_conservation(path: Path):
    rows = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append((int(row["step"]),
                         int(row["mass"]),
                         int(row["px"]),
                         int(row["py"])))
    if not rows:
        return None
    arr = np.array(rows)
    return {
        "n_samples": len(rows),
        "mass_min": int(arr[:, 1].min()),
        "mass_max": int(arr[:, 1].max()),
        "px_min": int(arr[:, 2].min()),
        "px_max": int(arr[:, 2].max()),
        "py_min": int(arr[:, 3].min()),
        "py_max": int(arr[:, 3].max()),
    }


def main():
    parser = argparse.ArgumentParser(description="FHP-III post-processing")
    parser.add_argument("--profile", default="liquid_poiseuille_profile.csv")
    parser.add_argument("--viscosity", default="viscosity.txt")
    parser.add_argument("--conservation", default="conservation.csv")
    parser.add_argument("--plot", action="store_true",
                        help="сохранить parabola_fit.png (требует matplotlib)")
    args = parser.parse_args()

    here = Path.cwd()
    profile_path = (here / args.profile).resolve()
    viscosity_path = (here / args.viscosity).resolve()
    conservation_path = (here / args.conservation).resolve()

    overall_ok = True

    print("=" * 70)
    print(f"1. Профиль Пуазейля ({profile_path.name})")
    print("=" * 70)
    if profile_path.exists():
        y, u, rho = read_profile(profile_path)
        A, b, u_fit, r2, H_eff = fit_parabola(y, u)
        print(f"  H_eff (расстояние между стенками) = {H_eff:.1f}")
        print(f"  A (коэффициент)                   = {A:.6e}")
        print(f"  bias                              = {b:.6e}")
        print(f"  R^2                               = {r2:.6f}")
        print(f"  u_max (sim)                       = {u.max():.6f} на y={int(y[u.argmax()])}")
        print(f"  u_max (fit at H/2)                = {A * (H_eff/2.0)**2 + b:.6f}")
        if r2 > 0.99:
            print("  [OK] R^2 > 0.99 — профиль корректно параболический.")
        elif r2 > 0.95:
            print("  [WARN] R^2 в [0.95, 0.99] — статистика слабовата.")
            overall_ok = False
        else:
            print("  [FAIL] R^2 < 0.95 — профиль не параболический.")
            overall_ok = False

        if args.plot and HAVE_MPL:
            fig, ax = plt.subplots(figsize=(7, 4))
            ax.plot(y, u, "o", label="simulation", markersize=4)
            ax.plot(y, u_fit, "-", label=f"parabola fit (R²={r2:.4f})")
            ax.set_xlabel("y")
            ax.set_ylabel("u_x")
            ax.set_title("Поток Пуазейля: симуляция vs парабола")
            ax.legend()
            ax.grid(True, alpha=0.3)
            fig.tight_layout()
            fig.savefig("parabola_fit.png", dpi=120)
            print("  Сохранён parabola_fit.png")
    else:
        print(f"  [SKIP] Файл не найден: {profile_path}")

    print()
    print("=" * 70)
    print(f"2. Кинематическая вязкость ({viscosity_path.name})")
    print("=" * 70)
    if viscosity_path.exists():
        vd = parse_viscosity(viscosity_path)
        for key in ("collision_mode", "d_mean", "u_max", "F (per unit mass)",
                    "g(d)", "nu_measured", "nu_theoretical", "relative_error_%"):
            if key in vd:
                print(f"  {key:20s} = {vd[key]}")
        if "nu_measured" in vd and "nu_theoretical" in vd:
            try:
                nu_m = float(vd["nu_measured"])
                nu_t = float(vd["nu_theoretical"])
                if nu_t > 0:
                    err_pct = abs(nu_m - nu_t) / nu_t * 100.0
                    Ma_str = vd.get("Mach = u/c_s", "")
                    Ma_msg = f" (Ma={Ma_str})" if Ma_str else ""
                    if err_pct < 15.0:
                        print(f"  [OK] |dnu|/nu_theor = {err_pct:.1f}%{Ma_msg} — линейный режим, теория совпадает.")
                    elif err_pct < 50.0:
                        print(f"  [WARN] |dnu|/nu_theor = {err_pct:.1f}%{Ma_msg} — Mach-correction (~Ma^2). Уменьшите BODY_FORCE_PROB_VAL для более чистого замера.")
                    else:
                        print(f"  [FAIL] |dnu|/nu_theor = {err_pct:.1f}%{Ma_msg} — слишком высокий Ma либо ошибка в реализации.")
                        overall_ok = False
            except (ValueError, UnicodeEncodeError):
                pass
    else:
        print(f"  [SKIP] Файл не найден: {viscosity_path}")

    print()
    print("=" * 70)
    print(f"3. Сохранение массы и импульса ({conservation_path.name})")
    print("=" * 70)
    if conservation_path.exists():
        result = check_conservation(conservation_path)
        if result:
            mass_drift = result["mass_max"] - result["mass_min"]
            px_drift = result["px_max"] - result["px_min"]
            py_drift = result["py_max"] - result["py_min"]
            print(f"  samples              = {result['n_samples']}")
            print(f"  mass [min, max]      = [{result['mass_min']}, {result['mass_max']}]   (drift = {mass_drift})")
            print(f"  px   [min, max]      = [{result['px_min']}, {result['px_max']}]   (drift = {px_drift})")
            print(f"  py   [min, max]      = [{result['py_min']}, {result['py_max']}]   (drift = {py_drift})")
            if mass_drift == 0 and px_drift == 0 and py_drift == 0:
                print("  [OK] Все три инварианта — строго константы.")
            else:
                print("  [FAIL] Есть дрейф инварианта — баг в коллизиях или streaming.")
                overall_ok = False
        else:
            print("  [SKIP] Файл пуст.")
    else:
        print(f"  [SKIP] Файл не найден: {conservation_path}")
        print("  (это нормально, если симуляция запускалась без MASS_MOMENTUM_TEST)")

    print()
    print("=" * 70)
    print("ИТОГ:", "OK" if overall_ok else "ЕСТЬ ПРОБЛЕМЫ")
    print("=" * 70)
    return 0 if overall_ok else 1


if __name__ == "__main__":
    sys.exit(main())
