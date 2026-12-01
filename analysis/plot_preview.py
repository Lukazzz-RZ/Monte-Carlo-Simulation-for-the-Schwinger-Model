"""Replot the rounded historical thesis preview (not raw MC data)."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    data=np.loadtxt(ROOT/"docs/data/topological_response_preview.csv",delimiter=",",comments="#",skiprows=3,ndmin=2)
    if data.shape[1]!=5 or not np.isfinite(data).all():
        raise ValueError("invalid preview data")
    args.output.mkdir(parents=True,exist_ok=True)
    fig,ax=plt.subplots(figsize=(7,4),constrained_layout=True)
    for i,m in enumerate((0.25,0.50,0.75,1.00),start=1):
        ax.plot(data[:,0],data[:,i],marker=".",label=f"m/g = {m:.2f}")
    ax.set(xlabel=r"$\theta/\pi$",ylabel=r"$10^3\langle q\rangle$",title="Rounded thesis preview: 12 × 12, β = 14.4")
    ax.legend()
    fig.savefig(args.output/"preview_curves.svg")
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,3),constrained_layout=True)
    image=ax.imshow(data[:,1:].T,aspect="auto",interpolation="nearest",origin="lower",
                   extent=(data[0,0]-.02,data[-1,0]+.02,-.5,3.5),cmap="coolwarm")
    ax.set(yticks=range(4),yticklabels=["0.25","0.50","0.75","1.00"],xlabel=r"$\theta/\pi$",ylabel="m/g")
    fig.colorbar(image,ax=ax,label=r"$10^3\langle q\rangle$")
    fig.savefig(args.output/"preview_heatmap.svg")
    plt.close(fig)

if __name__=="__main__":
    main()
