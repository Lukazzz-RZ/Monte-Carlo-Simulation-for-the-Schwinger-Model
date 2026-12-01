"""Run independent short Schwinger chains and retain raw data and diagnostics."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from time import perf_counter
from analyze_series import read_series, analyse, tau_int

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[12345,23456])
    p.add_argument("--masses",type=float,nargs="+",default=[0.,1.])
    p.add_argument("--angles",type=float,nargs="+",default=[0.,.5,1.])
    a=p.parse_args()
    exe=a.executable.resolve()
    a.output.mkdir(parents=True,exist_ok=True)
    rows=[]
    for mass in a.masses:
        for angle in a.angles:
            for seed in a.seeds:
                dest=a.output/f"m{mass:g}_theta{angle:g}_seed{seed}"
                dest.mkdir(exist_ok=False)
                start=perf_counter()
                with (dest/"run.log").open("w") as log:
                    subprocess.run([str(exe),"--pilot",str(mass),str(angle),"--seed",str(seed)],
                                   cwd=dest,stdout=log,stderr=subprocess.STDOUT,check=True)
                elapsed=perf_counter()-start
                path,=list((dest/"Results").glob("Series_*.dat"))
                meta,data=read_series(path)
                result=analyse(meta,data,32)
                (dest/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
                q=result["observables"]["q"]
                sign_tau=tau_int(data[:,11])
                rows.append(dict(Nx=meta["Nx"],Nt=meta["Nt"],beta=meta["beta"],mass_over_g=mass,
                    theta_over_pi=angle,seed=seed,rows=len(data),seconds=elapsed,
                    mean_sign=result["mean_sign"],mean_sign_se=result["mean_sign_se"],
                    sign_tau_int=sign_tau,sign_only_cost_proxy=result["mean_sign"]**2,
                    q=q["mean"],q_se=q["jackknife_se"],q_tau_int=q["tau_int_measurements"],
                    q_ess=q["approx_ess"],q_ess_per_wall_second=(q["approx_ess"]/elapsed if q["approx_ess"] is not None else None),
                    warnings="; ".join(result["warnings"])))
    with (a.output/"pilot_summary.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

if __name__=="__main__":
    main()
