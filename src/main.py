
from __future__ import annotations

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

Y_SCALE = 0.866025  # √3/2 — высота гексагонального ряда

CG_BLOCK = 4


def load_meta() -> dict:
    """Параметры симуляции из simulation_meta.txt"""
    defaults = dict(WIDTH=384, HEIGHT=96, OBSTACLE_RADIUS=16,
                    OBSTACLE_CX=128, OBSTACLE_CY=48, ENABLE_OBSTACLE=1)
    if not os.path.exists("simulation_meta.txt"):
        return defaults
    out = {}
    with open("simulation_meta.txt", encoding="utf-8") as mf:
        for line in mf:
            if "=" not in line:
                continue
            k, v = line.split("=", 1)
            k, v = k.strip(), v.strip()
            try:
                out[k] = int(v)
            except ValueError:
                try:
                    out[k] = float(v)
                except ValueError:
                    out[k] = v
    for k, default in defaults.items():
        out.setdefault(k, default)
    return out


def load_walls(meta: dict) -> np.ndarray | None:
    """Маска стен из wall.csv, если она совпадает по размерам с симуляцией"""
    if not os.path.exists("wall.csv"):
        return None
    rows = []
    with open("wall.csv") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([int(x) for x in line.split(",") if x.strip() in ("0", "1")])
    if not rows:
        return None
    arr = np.array(rows, dtype=int)
    if arr.shape != (meta["HEIGHT"], meta["WIDTH"]):
        return None
    return arr


def dilate_2d(mask: np.ndarray, iters: int = 1) -> np.ndarray:
    out = mask.astype(bool).copy()
    for _ in range(iters):
        nb = np.zeros_like(out)
        nb[:-1, :] |= out[1:, :]
        nb[1:, :]  |= out[:-1, :]
        nb[:, :-1] |= out[:, 1:]
        nb[:, 1:]  |= out[:, :-1]
        out = out | nb
    return out


def filter_in_walls(df: pd.DataFrame, walls: np.ndarray,
                    buffer_cells: int = 1) -> pd.DataFrame:
    if walls is None or df.empty:
        return df
    H, W = walls.shape
    inflated = dilate_2d(walls > 0, iters=buffer_cells) if buffer_cells > 0 \
               else (walls > 0)
    keep = []
    for x, y in zip(df["X"].values, df["Y"].values):
        x0 = int(round(x))
        y0 = int(round(y / Y_SCALE))
        if x0 < 0 or y0 < 0 or x0 >= W or y0 >= H:
            keep.append(False)
            continue
        x1 = min(W, x0 + CG_BLOCK)
        y1 = min(H, y0 + CG_BLOCK)
        block = inflated[y0:y1, x0:x1]
        keep.append(not block.any())
    return df[keep].reset_index(drop=True)


def draw_obstacle(ax, meta: dict, walls: np.ndarray | None) -> None:
    if walls is not None and meta.get("ENABLE_OBSTACLE"):
        H, W = walls.shape
        interior = walls.astype(float).copy()
        interior[0, :] = 0
        interior[-1, :] = 0

        xx = np.arange(W)
        yy = np.arange(H) * Y_SCALE
        Xg, Yg = np.meshgrid(xx, yy)

        ax.contourf(Xg, Yg, interior, levels=[0.5, 1.5],
                    colors=["#bdbdbd"], antialiased=True, zorder=2)
        ax.contour(Xg, Yg, interior, levels=[0.5],
                   colors=["#202020"], linewidths=1.0,
                   antialiased=True, zorder=2.5)

        ax.axhline(0,            color="black", lw=0.8, zorder=4)
        ax.axhline(H * Y_SCALE,  color="black", lw=0.8, zorder=4)
    elif meta.get("ENABLE_OBSTACLE"):
        circle = Circle(
            (meta["OBSTACLE_CX"], meta["OBSTACLE_CY"] * Y_SCALE),
            meta["OBSTACLE_RADIUS"],
            facecolor="#bdbdbd", edgecolor="#202020",
            linewidth=1.2, zorder=2,
        )
        ax.add_patch(circle)


def draw_vector_field(df: pd.DataFrame, meta: dict,
                      title: str, save_path: str,
                      target_arrows_x: int = 90) -> None:
    walls = load_walls(meta)
    df = filter_in_walls(df, walls)

    H, W = meta["HEIGHT"], meta["WIDTH"]
    n_x_in_df = max(1, W // CG_BLOCK)
    skip = max(1, round(n_x_in_df / target_arrows_x))

    if skip > 1:
        xs = df["X"].values
        ys = df["Y"].values
        mx = np.round(xs / CG_BLOCK).astype(int)
        my = np.round(ys / (CG_BLOCK * Y_SCALE)).astype(int)
        mask = (mx % skip == 0) & (my % skip == 0)
        if mask.sum() < 20:
            mask = (np.arange(len(df)) % (skip * skip) == 0)
        df = df[mask].reset_index(drop=True)

    arrow_spacing = skip * CG_BLOCK

    mag = df["Magnitude"].values
    p95 = float(np.percentile(mag, 95)) if mag.size else 1.0
    if p95 < 1e-6:
        p95 = 1.0
    desired_len = arrow_spacing * 1.4
    scale = p95 / desired_len

    aspect = W / (H * Y_SCALE)
    fig_w = 16.0
    fig_h = max(3.5, fig_w / aspect)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor="white")
    ax.set_facecolor("white")

    q = ax.quiver(
        df["X"].values, df["Y"].values,
        df["U_x"].values, df["U_y"].values,
        mag,
        cmap="jet",
        scale=scale, scale_units="xy", angles="xy",
        width=0.0024,
        headwidth=4.5, headlength=5.5, headaxislength=4.5,
        pivot="middle", minshaft=1.2, minlength=0.0,
        zorder=3,
    )

    draw_obstacle(ax, meta, walls)

    ax.set_xlim(-1, W + 1)
    ax.set_ylim(H * Y_SCALE + 1, -1)
    ax.set_aspect("equal")
    ax.set_title(title)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.grid(False)

    cbar = plt.colorbar(q, ax=ax, label="|U|", shrink=0.9, pad=0.01)
    cbar.outline.set_visible(False)

    plt.tight_layout()
    plt.savefig(save_path, dpi=180, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    plt.close(fig)


def draw_vorticity(df: pd.DataFrame, meta: dict,
                   title: str, save_path: str) -> bool:
    if df.empty:
        return False

    pivot_ux = df.pivot_table(index="Y", columns="X", values="U_x",
                               aggfunc="mean")
    pivot_uy = df.pivot_table(index="Y", columns="X", values="U_y",
                               aggfunc="mean")
    xs = pivot_ux.columns.values.astype(float)
    ys = pivot_ux.index.values.astype(float)
    ux = pivot_ux.values.astype(float)
    uy = pivot_uy.values.astype(float)
    if ux.shape[0] < 3 or ux.shape[1] < 3:
        return False
    ux = np.nan_to_num(ux, nan=0.0)
    uy = np.nan_to_num(uy, nan=0.0)

    try:
        from scipy.ndimage import gaussian_filter
        ux = gaussian_filter(ux, sigma=1.5, mode="nearest")
        uy = gaussian_filter(uy, sigma=1.5, mode="nearest")
    except ImportError:
        for _ in range(3):
            ux = (ux + np.roll(ux, 1, 0) + np.roll(ux, -1, 0)
                     + np.roll(ux, 1, 1) + np.roll(ux, -1, 1)) / 5.0
            uy = (uy + np.roll(uy, 1, 0) + np.roll(uy, -1, 0)
                     + np.roll(uy, 1, 1) + np.roll(uy, -1, 1)) / 5.0

    dx = float(xs[1] - xs[0]) if len(xs) > 1 else 1.0
    dy = float(ys[1] - ys[0]) if len(ys) > 1 else 1.0
    duy_dx = np.gradient(uy, dx, axis=1)
    dux_dy = np.gradient(ux, dy, axis=0)
    vort = duy_dx - dux_dy

    walls = load_walls(meta)
    if walls is not None:
        ix = np.clip(np.round(xs).astype(int), 0, walls.shape[1] - 1)
        iy = np.clip(np.round(ys / Y_SCALE).astype(int), 0, walls.shape[0] - 1)
        inflated = dilate_2d(walls > 0, iters=1)
        sub = inflated[np.ix_(iy, ix)]
        vort = np.ma.masked_where(sub, vort)

    abs_max = float(np.nanpercentile(np.abs(vort.compressed()
                                            if hasattr(vort, "compressed")
                                            else vort), 98))
    if abs_max < 1e-9:
        abs_max = 1.0

    H, W = meta["HEIGHT"], meta["WIDTH"]
    aspect = W / (H * Y_SCALE)
    fig_w = 16.0
    fig_h = max(3.5, fig_w / aspect)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor="white")
    ax.set_facecolor("white")

    Xg, Yg = np.meshgrid(xs, ys)
    pcm = ax.pcolormesh(Xg, Yg, vort,
                        cmap="RdBu_r",
                        vmin=-abs_max, vmax=abs_max,
                        shading="gouraud",
                        zorder=1)

    draw_obstacle(ax, meta, walls)

    ax.set_xlim(0, W)
    ax.set_ylim(H * Y_SCALE, 0)  # invert Y
    ax.set_aspect("equal")
    ax.set_title(title)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    cbar = plt.colorbar(pcm, ax=ax,
                        label=r"завихренность $\omega_z = \partial_x u_y - \partial_y u_x$",
                        shrink=0.9, pad=0.01)
    cbar.outline.set_visible(False)
    plt.tight_layout()
    plt.savefig(save_path, dpi=180, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    plt.close(fig)
    return True


def draw_poiseuille(save_path: str) -> bool:
    if not os.path.exists("liquid_poiseuille_profile.csv"):
        return False
    df = pd.read_csv("liquid_poiseuille_profile.csv")
    fig, ax = plt.subplots(figsize=(6, 7), facecolor="white")
    ax.plot(df["MacroVelocity_X"], df["Y"],
            marker="o", linestyle="-", color="#101010",
            markersize=4, linewidth=1.5)
    ax.set_title("1D профиль скорости u_x(y)")
    ax.set_xlabel(r"скорость $u_x$")
    ax.set_ylabel("y")
    ax.invert_yaxis()
    ax.grid(True, alpha=0.25)
    plt.tight_layout()
    plt.savefig(save_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return True


def main() -> None:
    meta = load_meta()
    print("Geometry: {}x{}, obstacle r={} at ({}, {})".format(
        meta["WIDTH"], meta["HEIGHT"],
        meta.get("OBSTACLE_RADIUS", 0),
        meta.get("OBSTACLE_CX", 0),
        meta.get("OBSTACLE_CY", 0)))

    draw_poiseuille("poiseuille_profile.png")

    for csv_in, png_vec, png_vort, title_vec, title_vort in [
        ("vector_field.csv",
            "vector_field.png", "vorticity.png",
            "Усреднённое по времени поле скоростей",
            "Усреднённая по времени завихренность"),
        ("vector_field_snapshot.csv",
            "vector_field_snapshot.png", "vorticity_snapshot.png",
            "Мгновенное поле — видны вихри Кармана",
            "Мгновенная завихренность — дорожка Кармана"),
    ]:
        if not os.path.exists(csv_in):
            continue
        df = pd.read_csv(csv_in)
        draw_vector_field(df, meta, title_vec, png_vec)
        df_raw = pd.read_csv(csv_in)
        draw_vorticity(df_raw, meta, title_vort, png_vort)


if __name__ == "__main__":
    main()
