"""Analyse Schwinger Monte Carlo production files without modifying raw data."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

OBS = ("rho_d", "rho_d_sqr", "q", "q_sqr", "U_p", "U_p_sqr",
       "rho_m", "rho_m_sqr", "chiral", "chiral_sqr")
COLUMNS = ("mc_step", *OBS, "sign", *("sign_" + x for x in OBS))

def read_series(path):
    meta = {}
    columns = None
    with Path(path).open(encoding="utf-8-sig") as f:
        for line in f:
            if not line.startswith("#"):
                break
            line = line[1:].strip()
            if line.startswith("columns:"):
                columns = tuple(line.split(":", 1)[1].split())
            elif "=" in line:
                key, value = line.split("=", 1)
                meta[key.strip()] = value.strip()
    if columns != COLUMNS:
        raise ValueError(f"{path}: unexpected column names")
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != len(COLUMNS) or not np.isfinite(data).all():
        raise ValueError(f"{path}: invalid data shape or non-finite values")
    if len(data) < 2 or np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError(f"{path}: MC steps must increase")
    if not np.all(np.abs(data[:, 11]) == 1):
        raise ValueError(f"{path}: expected configuration signs ±1")
    if not np.allclose(data[:, 12:], data[:, 1:11]*data[:, 11, None],
                       rtol=1e-12, atol=1e-14):
        raise ValueError(f"{path}: inconsistent sign-weighted columns")
    return meta, data

def tau_int(x):
    """Initial positive adjacent-pair window; units: saved measurements."""
    x = np.asarray(x, dtype=float)
    y = x - x.mean()
    n = len(y)
    if n < 4 or np.dot(y, y) == 0:
        return None
    size = 1 << (2*n - 1).bit_length()
    fft = np.fft.rfft(y, n=size)
    ac = np.fft.irfft(fft*fft.conjugate(), n=size)[:n]
    ac /= ac[0]
    tau = 0.5
    for k in range(1, min(n-1, n//2), 2):
        pair = ac[k] + ac[k+1]
        if pair <= 0:
            break
        tau += pair
    return float(tau)

def block_ratio(numerator, sign, block_size):
    """Ratio of means and delete-one-contiguous-block jackknife."""
    n = len(sign)//block_size*block_size
    k = n//block_size
    if k < 2:
        raise ValueError("at least two complete blocks are required")
    x = np.asarray(numerator[:n], dtype=float)
    s = np.asarray(sign[:n], dtype=float)
    xb = x.reshape(k, block_size).sum(axis=1)
    sb = s.reshape(k, block_size).sum(axis=1)
    sx, ss = xb.sum(), sb.sum()
    if ss == 0:
        return None, None, n, k
    estimate = float(sx/ss)
    denominators = ss-sb
    # A sign change or zero in a leave-one-block denominator makes the
    # ratio jackknife unreliable; do not silently report an error bar.
    if np.any(denominators*ss <= 0):
        return estimate, None, n, k
    replicas = (sx-xb)/denominators
    err = np.sqrt((k-1)/k * np.sum((replicas-replicas.mean())**2))
    return estimate, float(err), n, k

def analyse(meta, data, block_size):
    if block_size < 1:
        raise ValueError("block size must be positive")
    n = len(data)//block_size*block_size
    if n//block_size < 2:
        raise ValueError("at least two complete blocks are required")
    s = data[:n, 11]
    sign_mean, sign_error, _, blocks = block_ratio(s, np.ones(n), block_size)
    warnings = []
    if blocks < 20:
        warnings.append("Fewer than 20 blocks; uncertainty estimate may be unstable.")
    if sign_error is not None and abs(sign_mean) <= 3*sign_error:
        warnings.append("Mean sign is compatible with zero at three standard errors; ratio estimates may be unreliable.")
    if sign_mean == 0:
        warnings.append("Zero mean sign: reweighted estimates are undefined.")
    if n != len(data):
        warnings.append(f"Discarded {len(data)-n} trailing measurements to form equal blocks.")
    if not np.allclose(np.diff(data[:,0]), np.diff(data[:,0])[0]):
        warnings.append("Unequal MC spacing: autocorrelation estimates are in row units only.")
    estimates = {}
    for i, obs in enumerate(OBS):
        x = data[:n, 12+i]
        mean, error, _, _ = block_ratio(x, s, block_size)
        # Delta-method influence series for the ratio of correlated means.
        tau = tau_int(x-mean*s) if mean is not None else None
        estimates[obs] = {"mean": mean, "jackknife_se": error,
                          "tau_int_measurements": tau,
                          "approx_ess": min(n, n/(2*tau)) if tau else None}
        if error is None:
            warnings.append(f"{obs}: no reliable jackknife uncertainty.")
        if tau is not None and block_size < 5*tau:
            warnings.append(f"{obs}: block size < 5 estimated autocorrelation times.")
    return {"metadata": meta, "total_rows": len(data), "used_rows": n,
            "block_size": block_size, "blocks": blocks, "mean_sign": sign_mean,
            "mean_sign_se": sign_error, "observables": estimates, "warnings": warnings}

def plot_diagnostics(data, result, destination):
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), constrained_layout=True)
    steps = data[:,0]
    axes[0].plot(steps, data[:,3], linewidth=0.7)
    axes[0].set(ylabel="Raw q estimator", xlabel="Monte Carlo step")
    axes[1].plot(steps, np.cumsum(data[:,11])/np.arange(1,len(data)+1))
    axes[1].set(ylabel="Running mean sign", xlabel="Monte Carlo step")
    fig.savefig(destination/"diagnostics.png", dpi=160)
    plt.close(fig)
    # A block-size sweep makes the choice of statistical error inspectable.
    sizes = [2**i for i in range(len(data).bit_length()) if len(data)//(2**i)>=8]
    fig, ax = plt.subplots(figsize=(7,4), constrained_layout=True)
    for name in ("q","U_p","rho_d"):
        i = OBS.index(name)
        points = [(b, block_ratio(data[:,12+i],data[:,11],b)[1]) for b in sizes]
        points = [(b,e) for b,e in points if e is not None]
        if points:
            ax.plot(*zip(*points), marker="o", label=name)
    ax.set(xscale="log", xlabel="Block size (measurements)", ylabel="Jackknife standard error")
    if ax.lines:
        ax.legend()
    fig.savefig(destination/"blocking.png", dpi=160)
    plt.close(fig)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("series", type=Path)
    parser.add_argument("--block-size", type=int, default=256)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    meta, data = read_series(args.series)
    result = analyse(meta,data,args.block_size)
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    with (args.output/"observables.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f, fieldnames=["observable","mean","jackknife_se","tau_int_measurements","approx_ess"])
        writer.writeheader()
        for name, row in result["observables"].items():
            writer.writerow({"observable":name,**row})
    plot_diagnostics(data,result,args.output)
    for warning in result["warnings"]:
        print("Warning:",warning)

if __name__ == "__main__":
    main()
