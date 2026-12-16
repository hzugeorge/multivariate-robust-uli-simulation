"""
Run the whole Experiment 1 workflow (Steps 1-6) in one command.

    python run_experiment1.py --n_subj 50 --n_iter 1000 --outdir run_N50
    python run_experiment1.py --variant equal --n_subj 50 --outdir run_equal_N50

It only calls the step scripts in this folder, in order, inside a fresh output
directory, and moves the intermediate files to the folders that Steps 2-6 expect
(`multivariate_simulation_stats/` and `multivariate_simulation_merged/`).
Nothing in the step scripts is changed by this driver.
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

p = argparse.ArgumentParser()
p.add_argument("--n_subj", type=int, default=50)
p.add_argument("--n_iter", type=int, default=1000)
p.add_argument("--seed", type=int, default=None)
p.add_argument("--variant", choices=["unequal", "equal"], default="unequal",
               help="'unequal' = main grid (Var X1, Var X2 vary independently); "
                    "'equal' = component variances constrained to be equal")
p.add_argument("--outdir", default="experiment1_output")
a = p.parse_args()

out = os.path.abspath(a.outdir)
os.makedirs(out, exist_ok=True)
step1 = "step1_simulation.py" if a.variant == "unequal" else "step1_simulation_equal_variance.py"


def run(script, *args):
    cmd = [sys.executable, os.path.join(HERE, script), *map(str, args)]
    print("\n>>>", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=out, check=True)


step1_args = ["--n_subj", a.n_subj, "--n_iter", a.n_iter]
if a.seed is not None:
    step1_args += ["--seed", a.seed]
run(step1, *step1_args)

stats_dir = os.path.join(out, "multivariate_simulation_stats")
os.makedirs(stats_dir, exist_ok=True)
for f in glob.glob(os.path.join(out, "multivariate_simulation_stats_*.csv")):
    shutil.move(f, stats_dir)

run("step2_merge_batches.py")

merged_dir = os.path.join(out, "multivariate_simulation_merged")
os.makedirs(merged_dir, exist_ok=True)
for f in glob.glob(os.path.join(out, "multivariate_simulation_merged_Batch_*.csv")):
    shutil.move(f, merged_dir)

for s in ["step3_P_rhoRes_gt_rhoDif.py", "step4_mean_difference.py",
          "step5_P_rhoRes_ge_threshold.py", "step6_P_rhoDif_ge_threshold.py"]:
    run(s)

print("\nDone. Result tables are in:", out)
