"""Offline guard tests. No cohort inputs, external requests or empirical fits."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
ext = root / "scripts/03_external_validation/code"
sys.path.insert(0, str(ext))
from exclusions import load_exclusions

def expect_rejection(cwd, args, expected):
    p = subprocess.run(["bash", "run_all.sh", *args], cwd=cwd, capture_output=True, text=True)
    if p.returncode == 0 or expected not in p.stderr:
        raise RuntimeError("Guard failed " + repr(args) + p.stderr)

with tempfile.TemporaryDirectory() as tmp:
    folder = Path(tmp)
    config = folder / "sensitivity keys"
    # Values below only exercise the parser and are unrelated to study keys.
    os.environ["MADRC_EXCLUSIONS"] = str(config)
    r_test = 'source("exclusions.R");stopifnot(identical(read_exclusions(c(801L,902L)),c(801L,902L)))'
    for value, valid in [(None,False),("801\n902\n",True),("801\n",False),
                         ("801\n801\n",False),("801\n903\n",False),
                         ("801\n902.0\n",False),("801\n902\n911\n",False)]:
        if value is not None:
            config.write_text(value)
        try:
            passed = load_exclusions([801,902]) == [801,902]
        except (OSError,ValueError):
            passed = False
        r = subprocess.run(["Rscript","--vanilla","-e",r_test],cwd=ext,capture_output=True)
        if passed != valid or (r.returncode == 0) != valid:
            raise RuntimeError("Inconsistent private configuration guards")
    local = folder / "source copy"
    manifest = "manifests/SHA256SUMS_code.txt"
    for item in [manifest] + [x.split("  ",1)[1] for x in (root/manifest).read_text().splitlines()]:
        (local/item).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(root/item,local/item)
    expect_rejection(local,["--stage","fit-msbb"],"--allow-fit")
    expect_rejection(local,["--stage","synthetic","--allow-fit"],"--allow-fit")
    expect_rejection(local,["--stage","seaad"],"--reference-dir")
    expect_rejection(local,["--stage","all","--reference-dir",str(folder)],"Offline stages")
    expect_rejection(local,["--stage","all","--out-dir",str(local/"scripts")],"separate output")
    (local/"code/test_equal.R").write_text("# altered")
    expect_rejection(local,["--stage","synthetic"],"Integrity failure")
print("PASS Python/R exclusion contract (7 cases) and 6 launcher guards")
