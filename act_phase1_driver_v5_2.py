#!/usr/bin/env python3
import os, argparse, json, re, numpy as np
from numpy.linalg import inv, pinv

try:
    from scipy.signal import savgol_filter
    _HAS_SCIPY = True
except Exception:
    _HAS_SCIPY = False

_num_re = re.compile(r'^[\+\-]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][\+\-]?\d+)?$')

def _to_floats_from_line(line):
    line = line.replace('D','E').replace('d','E')
    parts = [p for p in re.split(r'[,\s]+', line.strip()) if p]
    vals = []
    for p in parts:
        if _num_re.match(p):
            try: vals.append(float(p))
            except: pass
    return vals

def load_bandpowers_any(path):
    lower = path.lower()
    if lower.endswith(".npy"):
        arr = np.load(path, allow_pickle=False)
        if arr.ndim == 1:
            return None, arr.astype(float)
        if arr.ndim == 2 and arr.shape[1] >= 2:
            return arr[:,0].astype(float), arr[:,-1].astype(float)
        return None, arr.ravel().astype(float)
    if lower.endswith(".npz"):
        npz = np.load(path, allow_pickle=False)
        for Lkey in ["L","Lb","ell","ells","L_b","Lbin"]:
            for Ckey in ["Cb","Clkk","C_kk","clkk","cl_b","bandpower"]:
                if Lkey in npz and Ckey in npz:
                    return npz[Lkey].astype(float), npz[Ckey].astype(float)
        one_d = [k for k in npz.keys() if npz[k].ndim==1]
        if one_d:
            return None, npz[one_d[0]].astype(float)
        raise ValueError(f"Could not parse .npz bandpowers from {path}. Keys: {list(npz.keys())}")
    rows = []
    with open(path,'r') as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith('#'): 
                continue
            vals = _to_floats_from_line(s)
            if len(vals)>=1:
                rows.append(vals)
    if not rows:
        raise ValueError(f"Unexpected format in {path}")
    arr = np.array(rows, dtype=float)
    if arr.ndim==1: return None, arr
    if arr.shape[1]==1: return None, arr[:,0]
    if arr.shape[1]>=3:
        Lmin, Lmax = arr[:,0], arr[:,1]
        return 0.5*(Lmin+Lmax), arr[:,-1]
    return arr[:,0], arr[:,1]

def load_cov(path):
    lower = path.lower()
    if lower.endswith(".npy"):
        C = np.load(path, allow_pickle=False)
        if C.ndim!=2 or C.shape[0]!=C.shape[1]:
            raise ValueError(f"Unexpected covariance shape in {path}")
        return C
    if lower.endswith(".npz"):
        npz = np.load(path, allow_pickle=False)
        for key in ["Cov","cov","Cov_kk","cov_kk","Covariance","covariance"]:
            if key in npz:
                A = npz[key].astype(float)
                if A.ndim==2 and A.shape[0]==A.shape[1]:
                    return A
        for key in npz.keys():
            A = npz[key]
            if A.ndim==2 and A.shape[0]==A.shape[1]:
                return A.astype(float)
        raise ValueError(f"Could not parse covariance from {path}. Keys: {list(npz.keys())}")
    rows = []
    with open(path,'r') as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith('#'): 
                continue
            s = s.replace('D','E').replace('d','E')
            parts = [p for p in re.split(r'[,\s]+', s) if p]
            try: rows.append([float(p) for p in parts])
            except: continue
    C = np.array(rows, dtype=float)
    if C.ndim!=2 or C.shape[0]!=C.shape[1]:
        raise ValueError(f"Unexpected covariance shape in {path}")
    return C

def load_binning_matrix(path):
    rows = []
    with open(path,'r') as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith('#'): 
                continue
            s = s.replace('D','E').replace('d','E')
            parts = [p for p in re.split(r'[,\s]+', s) if p]
            try: rows.append([float(p) for p in parts])
            except: continue
    M = np.array(rows, dtype=float)
    if M.ndim!=2: raise ValueError(f"Unexpected binning matrix format in {path}")
    return M

def compute_L_from_binning(M):
    w = M.sum(axis=1); w = np.where(w==0, 1.0, w)
    ell = np.arange(M.shape[1], dtype=float)
    return (M @ ell) / w

def smooth_baseline(L, C):
    if _HAS_SCIPY and len(C)>=15:
        from scipy.signal import savgol_filter
        win = (len(C)//5)*2+1
        win = max(7, min(win, len(C)-(1-len(C)%2)))
        base = savgol_filter(C, window_length=win, polyorder=3)
    else:
        k = max(5, min(21, (len(C)//7)*2+1))
        pad = k//2
        padded = np.pad(C, (pad,pad), mode='edge')
        base = np.convolve(padded, np.ones(k)/k, mode='valid')
    return np.clip(base, 1e-30, None)

def build_theory_baseline(lensphi_cls, M):
    rows = []
    with open(lensphi_cls,'r') as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith('#'): continue
            vals = _to_floats_from_line(s)
            if len(vals)>=2: rows.append(vals)
    arr = np.array(rows, dtype=float)
    ell_in = arr[:,0]
    Dpp = arr[:,1]  # CAMB lenspotentialCls: D_ell^{phiphi} = 4*Ckk/2pi
    Ckk_ell = (2.0*np.pi/4.0) * Dpp
    ell_target = np.arange(M.shape[1], dtype=float)
    Ckk_interp = np.interp(ell_target, ell_in, Ckk_ell, left=Ckk_ell[0], right=Ckk_ell[-1])
    return M @ Ckk_interp

def sfv_template(L, A_eff, sigma_k, kcut, chi_pivot):
    k = (L + 0.5) / chi_pivot
    lnratio = np.log(np.clip(k/kcut, 1e-9, 1e9))
    return 1.0 + A_eff * np.exp(-0.5 * (lnratio/sigma_k)**2)

def chi2(d, m, Cov):
    try: iC = inv(Cov)
    except Exception: iC = pinv(Cov)
    r = d - m
    return float(r.T @ iC @ r)

def apply_priors(A_eff, sigma_k, cal, priors):
    lp = 0.0
    if "A_eff" in priors and priors["A_eff"].get("type")=="normal":
        mu, sig = priors["A_eff"]["mu"], priors["A_eff"]["sigma"]
        lp += -0.5*((A_eff-mu)/sig)**2
    if "cal" in priors and priors["cal"].get("type")=="normal":
        mu, sig = priors["cal"]["mu"], priors["cal"]["sigma"]
        lp += -0.5*((cal-mu)/sig)**2
    if "sigma_k" in priors and priors["sigma_k"].get("type")=="lognormal":
        mu, sig = priors["sigma_k"]["mu"], priors["sigma_k"]["sigma"]
        if sigma_k<=0: return -np.inf
        lp += -0.5*((np.log(sigma_k)-mu)/sig)**2
    return lp

def grid_search(L, Cb, Cov, base, kcut, chi_pivot, priors, grids, fixed=None, cal_log=None):
    s_min, s_max, s_n = grids["s"]
    A_min, A_max, A_n = grids["A"]
    fixed = fixed or {}
    A_grid = np.linspace(A_min, A_max, A_n)
    s_grid = np.linspace(s_min, s_max, s_n)
    if cal_log:
        cal_vals = np.logspace(cal_log[0], cal_log[1], cal_log[2])
    else:
        c_min, c_max, c_n = grids["cal"]
        cal_vals = np.linspace(c_min, c_max, c_n)
    best = {"chi2": 1e99}
    for A in A_grid:
        if fixed.get("A") is not None and abs(A-fixed["A"])>1e-12: 
            continue
        for s in s_grid:
            if fixed.get("sigma") is not None and abs(s-fixed["sigma"])>1e-12:
                continue
            T = sfv_template(L, A, s, kcut, chi_pivot)
            for cal in cal_vals:
                if fixed.get("cal") is not None and abs(cal-fixed["cal"])>1e-12:
                    continue
                model = cal * base * T
                c2 = chi2(Cb, model, Cov)
                lp = apply_priors(A, s, cal, priors)
                c2_eff = c2 - 2.0*lp
                if c2_eff < best["chi2"]:
                    best = {"chi2": c2_eff, "A_eff": A, "sigma_k": s, "cal": cal}
    return best

def profile_A(L, Cb, Cov, base, kcut, chi_pivot, priors, grids, A_vals, cal_log=None):
    s_min, s_max, s_n = grids["s"]
    s_grid = np.linspace(s_min, s_max, s_n)
    if cal_log:
        cal_vals = np.logspace(cal_log[0], cal_log[1], cal_log[2])
    else:
        c_min, c_max, c_n = grids["cal"]
        cal_vals = np.linspace(c_min, c_max, c_n)
    out = []
    for A in A_vals:
        best = {"chi2": 1e99, "A_eff": A, "sigma_k": None, "cal": None}
        for s in s_grid:
            T = sfv_template(L, A, s, kcut, chi_pivot)
            for cal in cal_vals:
                model = cal * base * T
                c2 = chi2(Cb, model, Cov)
                lp = apply_priors(A, s, cal, priors)
                c2_eff = c2 - 2.0*lp
                if c2_eff < best["chi2"]:
                    best = {"chi2": c2_eff, "A_eff": A, "sigma_k": s, "cal": cal}
        out.append(best)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--act_bundle", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", default="./act_phase1_out")
    ap.add_argument("--band_file", required=True)
    ap.add_argument("--cov_file",  required=True)
    ap.add_argument("--binning_matrix", required=True)
    ap.add_argument("--baseline", default="smooth", choices=["smooth","theory"])
    ap.add_argument("--lensphi_cls", default=None, help="Path to lenspotentialCls.dat (for theory baseline)")
    # Linear grids
    ap.add_argument("--grid_A_min", type=float, default=0.0)
    ap.add_argument("--grid_A_max", type=float, default=1.0)
    ap.add_argument("--grid_A_n",   type=int,   default=201)
    ap.add_argument("--grid_s_min", type=float, default=0.05)
    ap.add_argument("--grid_s_max", type=float, default=0.35)
    ap.add_argument("--grid_s_n",   type=int,   default=121)
    ap.add_argument("--grid_cal_min", type=float, default=0.7)
    ap.add_argument("--grid_cal_max", type=float, default=1.3)
    ap.add_argument("--grid_cal_n",   type=int,   default=121)
    # LOG calibration grid (dominates if set)
    ap.add_argument("--cal_log10_min", type=float, default=None, help="If set, scan cal=10^x with x in [min,max]")
    ap.add_argument("--cal_log10_max", type=float, default=None)
    ap.add_argument("--cal_log10_n",   type=int,   default=241)
    # Fixing
    ap.add_argument("--force_A", type=float, default=None)
    ap.add_argument("--force_sigma", type=float, default=None)
    ap.add_argument("--force_cal", type=float, default=None)
    ap.add_argument("--profile_A_vals", default="0,0.25,0.5,0.75,1.0,2.75")
    ap.add_argument("--chi_pivot_hMpc_inv", type=float, default=None)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    with open(args.config,"r") as f:
        cfg = json.load(f)
    chi_pivot = args.chi_pivot_hMpc_inv if args.chi_pivot_hMpc_inv is not None else cfg["fit"].get("chi_pivot_hMpc^-1", 3000.0)
    kcut = cfg["fit"]["fixed_params"]["kcut"]
    priors = cfg["fit"]["priors"]
    # Load essentials
    M = load_binning_matrix(args.binning_matrix)
    L_b = compute_L_from_binning(M)
    L_in, Cb = load_bandpowers_any(args.band_file)
    Cov = load_cov(args.cov_file)
    if Cov.shape[0] != Cov.shape[1] or Cov.shape[0] != len(Cb):
        raise ValueError(f"Dimension mismatch: Cov is {Cov.shape}, bandpower length is {len(Cb)}")
    if M.shape[0] != len(Cb):
        raise ValueError(f"Binning matrix rows ({M.shape[0]}) != bandpower length ({len(Cb)})")
    # Cov diagnostics
    diag = np.diag(Cov)
    dmin, dmed, dmax = float(diag.min()), float(np.median(diag)), float(diag.max())
    print(f"[cov] diag min/med/max: {dmin:.3e}, {dmed:.3e}, {dmax:.3e}")
    print(f"[cov] typical sigma ~ sqrt(median(diag)) = {np.sqrt(dmed):.3e}")
    # Build baseline
    if args.baseline == "theory":
        if not args.lensphi_cls:
            raise ValueError("--lensphi_cls is required when baseline=theory")
        base = build_theory_baseline(args.lensphi_cls, M)
    else:
        base = smooth_baseline(L_b, Cb)
    # Determine cal grid mode
    cal_log = None
    if args.cal_log10_min is not None and args.cal_log10_max is not None:
        cal_log = (args.cal_log10_min, args.cal_log10_max, args.cal_log10_n)
    grids = {
        "A":   (args.grid_A_min, args.grid_A_max, args.grid_A_n),
        "s":   (args.grid_s_min, args.grid_s_max, args.grid_s_n),
        "cal": (args.grid_cal_min, args.grid_cal_max, args.grid_cal_n),
    }
    fixed = {"A": args.force_A, "sigma": args.force_sigma, "cal": args.force_cal}
    best = grid_search(L_b, Cb, Cov, base, kcut, chi_pivot, priors, grids, fixed=fixed, cal_log=cal_log)
    A_list = [float(x) for x in args.profile_A_vals.split(",") if x.strip()!=""]
    prof = profile_A(L_b, Cb, Cov, base, kcut, chi_pivot, priors, grids, A_list, cal_log=cal_log)
    chi2_A0 = next((p["chi2"] for p in prof if abs(p["A_eff"])<1e-12), None)
    chi2_A275 = next((p["chi2"] for p in prof if abs(p["A_eff"]-2.75)<1e-6), None)
    result = {
        "best_fit": best,
        "fixed": {"kcut_hMpc^-1": kcut, "chi_pivot_hMpc^-1": chi_pivot},
        "cov_stats": {"diag_min": dmin, "diag_median": dmed, "diag_max": dmax, "sigma_median": float(np.sqrt(dmed))},
        "profiling": {
            "A_vals": A_list,
            "entries": prof,
            "chi2_A0": chi2_A0,
            "chi2_A275": chi2_A275,
            "Delta_chi2_best_vs_A0": None if chi2_A0 is None else (chi2_A0 - best["chi2"]),
            "Delta_chi2_A275_vs_A0": None if (chi2_A0 is None or chi2_A275 is None) else (chi2_A275 - chi2_A0),
        }
    }
    out_json = os.path.join(args.out, "phase1_bestfit_v5_2.json")
    with open(out_json,"w") as f:
        json.dump(result, indent=2, fp=f)
    prof_path = os.path.join(args.out, "profile_A.txt")
    with open(prof_path,"w") as f:
        f.write("# A_eff  chi2_eff  sigma_k  cal\n")
        for p in prof:
            f.write(f"{p['A_eff']:.6g}  {p['chi2']:.6f}  {p['sigma_k']:.6g}  {p['cal']:.6g}\n")
    print(json.dumps(result, indent=2))
    print(f"\nWrote: {out_json}")
    print(f"Wrote: {prof_path}")

if __name__ == "__main__":
    main()
