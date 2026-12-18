"""Replay the three supplied programs on copies and compare the supplied tables."""
import csv
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import scipy

SOURCE = Path(__file__).resolve().parents[2] / "QK-Joint-Law-Checks"


def replay(work):
    print("Python", sys.version.split()[0], "NumPy", np.__version__, "SciPy", scipy.__version__)
    for path in SOURCE.glob("*.py"):
        shutil.copyfile(path, work / path.name)
    for program in ("primary.py", "matching_check.py", "cycle_check.py"):
        result = subprocess.run([sys.executable, "-EsB", program], cwd=work,
                                text=True, stdout=subprocess.PIPE, check=True)
        print(program, result.stdout, sep="\n", end="")
    for name in ("primary.csv", "dynamics.csv", "matching.csv"):
        def read(base):
            with (base / name).open(newline="") as f:
                return list(csv.reader(f))
        src, got = read(SOURCE), read(work)
        assert src[0] == got[0] and len(src) == len(got)
        if name == "primary.csv":
            assert src == got
            print(name, len(got)-1, "exact rows")
            continue
        a, b = [np.array(table[1:], float) for table in (src, got)]
        discrete = [0, 14, 15] if name == "dynamics.csv" else [0]
        assert np.array_equal(a[:, discrete], b[:, discrete])
        err = np.abs(a-b)/np.maximum(1, np.abs(a))
        print(name, len(got)-1, "rows; max |diff|/max(1,|source|) =", err.max())
        assert err.max() < 1e-7


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
