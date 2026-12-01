"""Run two short fixed-seed simulations in isolated temporary directories."""
import math
import pathlib
import subprocess
import sys
import tempfile

exe = pathlib.Path(sys.argv[1]).resolve()

def run(root):
    subprocess.run([str(exe), "--quick", "--seed", "12345"], cwd=root,
                   check=True, timeout=90)
    files = list((root / "Results").glob("Series_*.dat"))
    assert len(files) == 1, files
    lines = files[0].read_text().splitlines()
    assert "# seed = 12345" in lines
    rows = [line.split() for line in lines if line and not line.startswith("#")]
    assert len(rows) == 256
    assert all(len(row) == 22 for row in rows)
    assert all(math.isfinite(float(x)) for row in rows for x in row)
    thermal = list((root / "Results").glob("Thermalization_*.txt"))
    assert len(thermal) == 1 and thermal[0].stat().st_size > 0
    return rows

with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
    assert run(pathlib.Path(a)) == run(pathlib.Path(b)), "Fixed-seed runs differ"
print("PASS: finite measurements, expected shape and repeatability on this build.")
