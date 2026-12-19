"""Regenerate the Monte Carlo frames listed in figures/pillar_mc_manifest.csv (the frames themselves are not tracked).

Each frame is run again by lib/pillarmc with the physical parameters of its manifest header (sticking coefficient, gap,
cavity, pillars, side walls, wall law, carrier gas, seed) and its end exposure, and with the time stepping of
run_pillar_mc.py: N_STEPS exposure steps E_end (k / N_STEPS)^2, PARTICLES test particles in all, ROWS rows written.
The gas field of a step is that of the coverage at its start, so the front has to advance by a small part of its own width
per step: with 200 steps the fronts of the 800-gap cavity needed 29 to 30 % more exposure than with 12800 steps at s = 0.2
(10 to 11 % at s = 0.025) and were up to 15 % too wide; the error in exposure falls as 1 / N_STEPS and is 0.8 % or less at
6400 steps, where the slope differs only by the counting noise (figures/pillar_mc_steps.csv, mode `steps`; seeds: mode `seeds`).
  PYTHONPATH=src .venv/bin/python docs/paper/pillar_mc_rerun.py run [family ...]   frames missing from figures/pillar_mc, families in the order given (all if none)
  PYTHONPATH=src .venv/bin/python docs/paper/pillar_mc_rerun.py manifest           rewrite the manifest from the frames present
  PYTHONPATH=src .venv/bin/python docs/paper/pillar_mc_rerun.py steps              step ladder at s = 0.2 and 0.025 in the 800-gap cavity -> figures/pillar_mc_steps.csv
  PYTHONPATH=src .venv/bin/python docs/paper/pillar_mc_rerun.py seeds              spread between three random seeds at s = 0.02 -> figures/pillar_mc_seeds.csv
  PYTHONPATH=src .venv/bin/python docs/paper/pillar_mc_rerun.py machball           ideal slit without gas against the ballistic code Machball -> figures/pillar_mc_machball.csv
"""
import sys, os, re, time, hashlib, subprocess
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(Path(__file__).parent))
import run_pillar_mc as rp
OUT = rp.OUT; MAN = ROOT / "figures/pillar_mc_manifest.csv"; KEYS = (("n_cos", "ncos", 1.0), ("f_spec", "fspec", 1.0), ("f_retro", "fretro", 1.0), ("lambda", "lambda", 1e6), ("p", "p", 1.0), ("T", "T", 1.0), ("m1", "m1", 1.0), ("m2", "m2", 1.0), ("d12", "d12", 1.0))


def family(name): return name.rsplit("_s", 1)[0]


def command(header, e_end, out, steps=None, particles=None, rows=None):
    h = dict(kv.split("=") for kv in header.split()); steps = steps or rp.N_STEPS; rows = rows or rp.rows_for(e_end); um = lambda k: f"{float(h[k]) * 1e6:.10g}"
    return [str(rp.EXE), h["s"], f"{e_end:g}", str(steps), str(int(round((particles or rp.PARTICLES) / steps))), um("H"), um("L"), um("a"), um("R"), um("W"), h["seed"], "8", str(out)] + \
           [f"{key}={float(h[name]) * f:.10g}" for name, key, f in KEYS if name in h] + [f"every={max(1, steps // rows)}"]


def run():
    rp.build(); man = pd.read_csv(MAN); only = sys.argv[2:]; man["family"] = man.file.map(lambda f: family(f[:-4]))
    order = only or list(dict.fromkeys(man.family)); todo = [r for fam in order for r in man[man.family == fam].itertuples() if not (OUT / r.file).exists()]
    print(len(todo), "frames to run", flush=True)
    for i, r in enumerate(todo):
        part = OUT / (r.file + ".part"); t0 = time.time()
        try:
            subprocess.check_call(command(r.header, r.E_end_Pa_s, part), stderr=subprocess.DEVNULL); os.replace(part, OUT / r.file); print(f"done {r.file} {time.time() - t0:.0f} s ({i + 1}/{len(todo)})", flush=True)
        except Exception as ex: print(f"FAIL {r.file} {ex}", flush=True)
    print("RERUN DONE", flush=True)


def manifest():
    rows = []
    for f in sorted(OUT.glob("*.csv")):
        text = f.read_text(); lines = [l for l in text.split("\n") if l and not l.startswith("#")]; head = text.split("\n")[0].lstrip("# ").strip()
        rows.append(dict(file=f.name, steps=len(lines), bins=lines[0].count(","), E_end_Pa_s=float(lines[-1].split(",")[0]), header=head, sha256=hashlib.sha256(text.encode()).hexdigest()[:16]))
    pd.DataFrame(rows).to_csv(MAN, index=False); print(len(rows), "frames listed")


def front_measure(x, y):
    """Half-thickness depth and front slope (0.5 over the distance between the levels 0.75 and 0.25) of a profile y(x)
    normalised to its plateau; each level is taken at its crossing nearest the entrance, so counting noise cannot move it.
    Other slope measures (least squares, 0.9 to 0.1, a fitted tanh) scatter between seeds by the same 1 to 2 %."""
    def cross(l):
        i = int(np.argmax(y < l)); return x[i - 1] + (y[i - 1] - l) / (y[i - 1] - y[i]) * (x[i] - x[i - 1])
    return cross(0.5), 0.5 / (cross(0.25) - cross(0.75))


def steps():
    """Exposure needed for a given half-thickness depth, and front slope there, against the number of steps (2e7 particles each)."""
    import mechanism_test as mt
    from scipy.optimize import brentq
    D = ROOT / "figures/pillar_mc_steps"; D.mkdir(exist_ok=True); rp.build(); head = "s={s} H=5e-07 L=0.0004 a=4.9e-05 R=2e-06 W=9e-05 seed=1 n_cos=1 f_spec=0 f_retro=0 lambda=0 p=300 T=573.15 m1=72.09 m2=28.0134 d12=4.825"; rows = []
    def load(f):
        d = np.loadtxt(f, delimiter=",", comments="#"); return d[:, 0], d[:, 1:], np.arange(d.shape[1] - 1) + 0.5
    def shape(run, e, fill, spot):
        xx = np.arange(1.0, 0.9 * run[2][-1], 0.5); y = mt.cumulative(run, e, fill, xx, spot, 0.92); return front_measure(xx, y / y[:4].mean())
    for s in (0.2, 0.025):
        R = {}
        for n in (200, 800, 3200, 6400, 12800):
            f = D / f"s{s:g}_N{n}.csv"
            if not f.exists(): subprocess.check_call(command(head.format(s=s), 24.0, f, steps=n, particles=2e7, rows=800 if n >= 800 else 200), stderr=subprocess.DEVNULL)
            R[n] = load(f)
        for fill, spot, tag in ((0.0, 0.0, "single exposure"), (0.05, 2.0, "filled 0.05, spot 1 um"), (0.09, 2.0, "filled 0.09, spot 1 um"), (0.19, 11.0, "filled 0.19, spot 5.5 um"), (0.38, 11.0, "filled 0.38, spot 5.5 um")):
            for z50 in (150, 250, 350):
                v = {}
                for n, run in R.items():
                    e = 10 ** brentq(lambda le: shape(run, 10 ** le, fill, spot)[0] - z50, np.log10(run[0][5]), np.log10(run[0][-2]), xtol=1e-6); v[n] = (e, shape(run, e, fill, spot)[1])
                for n in R: rows.append(dict(s=s, profile=tag, half_depth_gaps=z50, steps=n, exposure_over_12800=round(v[n][0] / v[12800][0], 4), slope_over_12800=round(v[n][1] / v[12800][1], 4)))
    d = pd.DataFrame(rows); d.to_csv(ROOT / "figures/pillar_mc_steps.csv", index=False); print(d.groupby(["s", "profile", "steps"])[["exposure_over_12800", "slope_over_12800"]].agg(["min", "max"]).to_string())


def seeds():
    """Spread of the exposure needed for a given half-thickness depth, and of the front slope there, between the three
    random seeds of the carrier-gas frame at s = 0.02 (same profiles and measures as `steps`)."""
    import mechanism_test as mt
    from scipy.optimize import brentq
    def load(f):
        d = np.loadtxt(f, delimiter=",", comments="#"); return d[:, 0], d[:, 1:], np.arange(d.shape[1] - 1) + 0.5
    def shape(run, e, fill, spot):
        xx = np.arange(1.0, 0.9 * run[2][-1], 0.5); y = mt.cumulative(run, e, fill, xx, spot, 0.92); return front_measure(xx, y / y[:4].mean())
    R = {1: load(OUT / "gas300_s0.02.csv"), 2: load(OUT / "gas300seed2_s0.02.csv"), 3: load(OUT / "gas300seed3_s0.02.csv")}; rows = []
    for fill, spot, tag in ((0.0, 0.0, "single exposure"), (0.05, 2.0, "filled 0.05, spot 1 um"), (0.09, 2.0, "filled 0.09, spot 1 um"), (0.19, 11.0, "filled 0.19, spot 5.5 um"), (0.38, 11.0, "filled 0.38, spot 5.5 um")):
        for z50 in (100, 150, 200, 250):
            v = {}
            for sd, run in R.items():
                g = lambda le: shape(run, 10 ** le, fill, spot)[0] - z50; a, b = np.log10(run[0][5]), np.log10(run[0][-2])
                if g(a) * g(b) > 0: break
                e = 10 ** brentq(g, a, b, xtol=1e-6); v[sd] = (e, shape(run, e, fill, spot)[1])
            if len(v) < 3: continue
            em, sm = np.mean([x[0] for x in v.values()]), np.mean([x[1] for x in v.values()])
            for sd in R: rows.append(dict(s=0.02, profile=tag, half_depth_gaps=z50, seed=sd, exposure_over_mean=round(v[sd][0] / em, 5), slope_over_mean=round(v[sd][1] / sm, 5)))
    d = pd.DataFrame(rows); d.to_csv(ROOT / "figures/pillar_mc_seeds.csv", index=False)
    print(d.groupby("profile")[["exposure_over_mean", "slope_over_mean"]].agg(["min", "max"]).to_string())
    print("largest deviation from the mean of three seeds: exposure %.2f %%, slope %.2f %%" % (100 * (d.exposure_over_mean - 1).abs().max(), 100 * (d.slope_over_mean - 1).abs().max()))


def machball():
    """Single-exposure fronts of the ideal slit without gas (family `ideal`) against the ballistic view-factor code Machball
    (figures/ballistic_frames, docs/paper/ballistic_frames.py) at the same sticking coefficient and exposure: half-coverage
    depth and front slope (`front_measure`) at Machball depths of 100 to 250 gaps."""
    shape = front_measure
    rows = []
    for s, nz in ((0.004, 1100), (0.01, 1200), (0.0158, 1200), (0.04, 1200)):
        b = np.load(ROOT / f"figures/ballistic_frames/s_{s:g}_Nz{nz}.npz"); zb, Eb = b["z"], b["exposure_Pa_s"]; hb = np.array([shape(zb, c)[0] for c in b["cov"]])
        d = np.loadtxt(OUT / f"ideal_s{s:g}.csv", delimiter=",", comments="#"); E, TH = d[:, 0], d[:, 1:]; z = np.arange(TH.shape[1]) + 0.5
        for z50 in (100, 150, 200, 250):
            if not hb.min() < z50 < hb.max(): continue
            e = float(np.interp(z50, hb, Eb))
            if not E[0] < e < E[-1]: continue
            cb = np.array([np.interp(e, Eb, b["cov"][:, j]) for j in range(len(zb))]); cm = np.array([np.interp(e, E, TH[:, j]) for j in range(len(z))])
            (zB, sB), (zM, sM) = shape(zb, cb), shape(z, cm)
            rows.append(dict(s=s, machball_half_depth_gaps=round(zB, 1), exposure_Pa_s=round(e, 4), depth_over_machball=round(zM / zB, 4), slope_over_machball=round(sM / sB, 4)))
    d = pd.DataFrame(rows); d.to_csv(ROOT / "figures/pillar_mc_machball.csv", index=False); print(d.to_string())
    print("largest difference: depth %.1f %%, slope %.1f %%" % (100 * (d.depth_over_machball - 1).abs().max(), 100 * (d.slope_over_machball - 1).abs().max()))


if __name__ == "__main__":
    {"run": run, "manifest": manifest, "steps": steps, "seeds": seeds, "machball": machball}[sys.argv[1]]()
