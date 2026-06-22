"""HTTP-сервер конвейера FHP-III: редактор -> компиляция CA.cpp -> симуляция -> картинки.

Запуск: python src/run_pipeline.py (откроет http://127.0.0.1:8765/). Каждый прогон
складывается в отдельную папку runs/<timestamp>/, старое не перезаписывается. Ctrl+C - стоп.
"""
from __future__ import annotations

import http.server
import json
import os
import re
import socketserver
import subprocess
import sys
import threading
import time
import webbrowser
from urllib.parse import urlparse

PORT = 8765
HOST = os.environ.get("FHP_HOST", "127.0.0.1")

SRC_DIR  = os.path.dirname(os.path.abspath(__file__))
ROOT     = os.path.abspath(os.path.join(SRC_DIR, os.pardir))
RUNS_DIR = os.path.join(ROOT, "runs")

GPP = os.environ.get("FHP_GPP", "g++")

sys.path.insert(0, SRC_DIR)
from compare_st import compute_strouhal_metrics, REFERENCE_ST_TUREK
import numpy as np

_NUM_RE = re.compile(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")
_C_S_FHP3 = (3.0 / 7.0) ** 0.5


def _utf8_env() -> dict:
    return {**os.environ, "MPLBACKEND": "Agg", "PYTHONIOENCODING": "utf-8"}


def _parse_kv_file(path):
    result = {}
    if not os.path.exists(path):
        return result
    try:
        with open(path, encoding="utf-8") as f:
            for line in f:
                if "=" not in line:
                    continue
                key_part, value_part = line.split("=", 1)
                key_tokens = key_part.split()
                if not key_tokens:
                    continue
                key = key_tokens[0]
                m = _NUM_RE.search(value_part)
                if not m:
                    continue
                val_str = m.group(0)
                if "." in val_str or "e" in val_str.lower():
                    result[key] = float(val_str)
                else:
                    result[key] = int(val_str)
    except OSError:
        pass
    return result


def _derive_visc_fallback(run_dir, meta):
    derived = {"c_s": _C_S_FHP3}

    probe = os.path.join(run_dir, "probe_uy.csv")
    if os.path.exists(probe):
        try:
            data = np.loadtxt(probe, delimiter=",", skiprows=1)
            if data.ndim == 2 and data.shape[1] >= 5 and len(data) > 0:
                u_max = float(np.mean(data[:, 4]))
                if u_max > 0:
                    derived["u_max"] = u_max
                    derived["Mach"] = u_max / _C_S_FHP3
        except (OSError, ValueError):
            pass

    prof = os.path.join(run_dir, "liquid_poiseuille_profile.csv")
    d_mean = None
    if os.path.exists(prof):
        try:
            data = np.loadtxt(prof, delimiter=",", skiprows=1)
            if data.ndim == 2 and data.shape[1] >= 3 and len(data) > 0:
                rho_mean = float(np.mean(data[:, 2]))
                if rho_mean > 0:
                    d_mean = rho_mean / 7.0
        except (OSError, ValueError):
            pass
    if d_mean is None and meta.get("INITIAL_DENSITY"):
        d_mean = float(meta["INITIAL_DENSITY"])

    if d_mean and 0.0 < d_mean < 1.0:
        derived["d_mean"] = d_mean
        term = 28.0 * d_mean * (1.0 - d_mean) * (1.0 - 8.0 * d_mean * (1.0 - d_mean) / 7.0)
        if term > 0:
            derived["nu_theoretical"] = 1.0 / term - 1.0 / 8.0

    return derived


def _compute_metrics(run_dir):
    meta = _parse_kv_file(os.path.join(run_dir, "simulation_meta.txt"))
    visc = _parse_kv_file(os.path.join(run_dir, "viscosity.txt"))

    if not visc:
        visc = _derive_visc_fallback(run_dir, meta)

    D = 2.0 * meta.get("OBSTACLE_RADIUS", 0) if meta.get("OBSTACLE_RADIUS") else 0.0
    nu_theor = visc.get("nu_theoretical") or 0.0
    u_max = visc.get("u_max") or 0.0
    u_mean = (2.0 / 3.0) * u_max if u_max > 0 else 0.0
    Re = (u_mean * D / nu_theor) if (D > 0 and nu_theor > 0 and u_mean > 0) else None

    try:
        strouhal = compute_strouhal_metrics(run_dir, save_plot=False)
    except Exception as e:
        print(f"  warn: strouhal calc failed: {e}")
        strouhal = None

    def _r(v, n):
        return round(v, n) if isinstance(v, (int, float)) and v == v else None

    return {
        "reynolds":                _r(Re, 2),
        "strouhal":                _r(strouhal["St"] if strouhal else None, 4),
        "strouhal_ref_turek":      REFERENCE_ST_TUREK,
        "strouhal_deviation_pct":  _r(strouhal["deviation_pct"] if strouhal else None, 1),
        "f_peak":                  _r(strouhal["f_peak"] if strouhal else None, 6),
        "mach":                    _r(visc.get("Mach"), 4),
        "c_s":                     _r(visc.get("c_s"), 4),
        "nu_measured":             _r(visc.get("nu_measured"), 5),
        "nu_theoretical":          _r(nu_theor or None, 5),
        "u_max":                   _r(u_max or None, 4),
        "u_mean":                  _r(u_mean or None, 4),
        "obstacle_diameter":       int(D) if D > 0 else None,
        "density_d":               _r(visc.get("d_mean"), 4),
        "n_fluid_cells":           int(visc["n_fluid_cells"]) if "n_fluid_cells" in visc else None,
        "width":                   int(meta["WIDTH"]) if "WIDTH" in meta else None,
        "height":                  int(meta["HEIGHT"]) if "HEIGHT" in meta else None,
        "steps":                   int(meta["STEPS"]) if "STEPS" in meta else None,
        "body_force":              _r(meta.get("BODY_FORCE_PROB"), 6),
        "collision_mode":          int(meta["COLLISION_MODE"]) if "COLLISION_MODE" in meta else None,
    }


class Handler(http.server.SimpleHTTPRequestHandler):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=ROOT, **kwargs)

    def end_headers(self):
        self.send_header("Cache-Control", "no-store, no-cache, must-revalidate")
        self.send_header("Pragma", "no-cache")
        self.send_header("Expires", "0")
        super().end_headers()

    def do_GET(self):
        if self.path in ("", "/"):
            self.send_response(302)
            self.send_header("Location", "/src/obstacle_editor.html")
            self.end_headers()
            return
        return super().do_GET()

    def do_POST(self):
        if urlparse(self.path).path != "/api/run":
            self.send_response(404)
            self.end_headers()
            return

        try:
            length = int(self.headers["Content-Length"])
            data = json.loads(self.rfile.read(length).decode("utf-8"))
            W = int(data["W"])
            H = int(data["H"])
            walls = data["walls"]
            steps = int(data.get("steps", 8000))
            collision_mode = int(data.get("collision_mode", 1))
            body_force = float(data.get("body_force", 0.0012))
            initial_density    = float(data.get("initial_density", 0.3))
            relax_time         = int(data.get("relax_time", 0))
            enable_obstacle    = int(data.get("enable_obstacle", 1))
            mass_momentum_test = int(data.get("mass_momentum_test", 0))
            if len(walls) != W * H:
                raise ValueError(f"walls length {len(walls)} != {W*H}")
            if not (32 <= W <= 2048 and 32 <= H <= 512):
                raise ValueError(f"invalid dims {W}x{H}")
            if not (1000 <= steps <= 100000):
                raise ValueError("steps must be in [1000, 100000]")
            if collision_mode not in (0, 1):
                raise ValueError("collision_mode must be 0 or 1")
            if not (0.05 <= initial_density <= 0.95):
                raise ValueError("initial_density must be in [0.05, 0.95]")
            if relax_time != 0 and not (500 <= relax_time <= 100000):
                raise ValueError("relax_time must be 0 (auto) or in [500, 100000]")
            if enable_obstacle not in (0, 1):
                raise ValueError("enable_obstacle must be 0 or 1")
            if mass_momentum_test not in (0, 1):
                raise ValueError("mass_momentum_test must be 0 or 1")
        except Exception as e:
            return self._json(400, {"error": f"bad request: {e}"})

        ts = time.strftime("%Y-%m-%d_%H-%M-%S")
        run_id = f"{ts}_W{W}xH{H}_s{steps}"
        run_dir = os.path.join(RUNS_DIR, run_id)
        os.makedirs(run_dir, exist_ok=True)
        print(f"[{ts}] run_id={run_id}  walls={sum(walls)}/{W*H} cells")

        with open(os.path.join(run_dir, "wall.csv"), "w", encoding="utf-8") as f:
            f.write(f"# WIDTH={W} HEIGHT={H}\n")
            for y in range(H):
                row = ",".join(str(walls[y * W + x]) for x in range(W))
                f.write(row + "\n")

        relax = relax_time if relax_time > 0 else max(1000, steps // 5)
        exe_path = os.path.join(run_dir, "CA.exe")
        cmd = [
            GPP, "-std=c++17", "-O2",
            f"-DCOLLISION_MODE={collision_mode}",
            f"-DWIDTH_VAL={W}",
            f"-DHEIGHT_VAL={H}",
            f"-DSTEPS_VAL={steps}",
            f"-DRELAX_TIME_VAL={relax}",
            f"-DBODY_FORCE_PROB_VAL={body_force}",
            f"-DINITIAL_DENSITY_VAL={initial_density}",
            f"-DENABLE_OBSTACLE={enable_obstacle}",
            f"-DMASS_MOMENTUM_TEST={mass_momentum_test}",
            "-o", exe_path,
            os.path.join(SRC_DIR, "CA.cpp"),
        ]
        try:
            r = subprocess.run(cmd, check=True, capture_output=True,
                                text=True, timeout=120)
            if r.stderr:
                print("compile warnings:", r.stderr[:300])
        except subprocess.CalledProcessError as e:
            return self._json(500, {"error": f"compile failed:\n{e.stderr}"})
        except subprocess.TimeoutExpired:
            return self._json(500, {"error": "compile timed out"})

        print("  compiled OK, running CA.exe...")
        t0 = time.time()

        try:
            subprocess.run([exe_path], cwd=run_dir, check=True,
                            stdout=subprocess.DEVNULL, timeout=1800)
        except subprocess.CalledProcessError as e:
            return self._json(500, {"error": f"sim failed (code {e.returncode})"})
        except subprocess.TimeoutExpired:
            return self._json(500, {"error": "sim timed out (>30 min)"})

        print(f"  sim done in {time.time()-t0:.1f}s, rendering...")

        try:
            subprocess.run(
                [sys.executable, os.path.join(SRC_DIR, "main.py")],
                cwd=run_dir, check=True, env=_utf8_env(), timeout=120,
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
        except subprocess.CalledProcessError as e:
            return self._json(500, {"error": f"viz failed (code {e.returncode})"})

        ts_query = int(time.time())
        url_base = f"/runs/{run_id}"
        elapsed = round(time.time() - t0, 1)

        try:
            metrics = _compute_metrics(run_dir)
            if metrics.get("reynolds") is not None:
                print(f"  Re={metrics['reynolds']}  St={metrics.get('strouhal')}  Ma={metrics.get('mach')}")
        except Exception as e:
            print(f"  warn: metrics computation failed: {e}")
            metrics = None

        print(f"  total {elapsed}s")
        return self._json(200, {
            "status": "ok",
            "run_id": run_id,
            "elapsed_sec": elapsed,
            "images": {
                "snapshot":          f"{url_base}/vector_field_snapshot.png?t={ts_query}",
                "average":           f"{url_base}/vector_field.png?t={ts_query}",
                "vorticity_snapshot": f"{url_base}/vorticity_snapshot.png?t={ts_query}",
                "vorticity_average":  f"{url_base}/vorticity.png?t={ts_query}",
                "profile":           f"{url_base}/poiseuille_profile.png?t={ts_query}",
            },
            "metrics": metrics,
        })

    def _json(self, status, payload):
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *args, **kwargs):
        return


def main():
    os.makedirs(RUNS_DIR, exist_ok=True)
    socketserver.TCPServer.allow_reuse_address = True
    with socketserver.TCPServer((HOST, PORT), Handler) as srv:
        browse_host = "127.0.0.1" if HOST in ("0.0.0.0", "::") else HOST
        url = f"http://{browse_host}:{PORT}/"
        print(f"FHP-III pipeline server")
        print(f"  ROOT:    {ROOT}")
        print(f"  src/:    {SRC_DIR}")
        print(f"  runs/:   {RUNS_DIR}")
        print(f"  -> {url}\n")
        if os.environ.get("FHP_NO_BROWSER") != "1":
            threading.Thread(target=lambda: webbrowser.open(url), daemon=True).start()
        try:
            srv.serve_forever()
        except KeyboardInterrupt:
            print("\nостановлено")


if __name__ == "__main__":
    main()
