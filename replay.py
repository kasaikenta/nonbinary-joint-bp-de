"""Print the local C++ command for one archived history. Output is a new file."""
import argparse
import json
from pathlib import Path
import shlex

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("history", help="raw/... path listed in raw/index.json")
parser.add_argument("output", help="new output path")
args = parser.parse_args()
key = (root/args.history).resolve().relative_to(root).as_posix()
row = next((r for r in json.loads((root/"raw/index.json").read_text()) if r["path"]==key),None)
if row is None:
    parser.error("History is absent from raw/index.json")
out = Path(args.output).resolve()
if out.exists() or out.is_relative_to(root):
    parser.error("Choose a new output file outside the extracted archive.")
d = json.loads((root/key).read_text())
src = root/"src"/row["family"]
common = ["--e",row["m"],"--p",row["p"],"--seed",row["seed"],"--iters",row["cap"],
          "--eval-every",row["cadence"],"--target",d["target"],"--output",out]
if row["method"]=="ordinary":
    exe="de_engine"
    options=["--J",2,"--L",6,"--pop",d["population"],"--eval-samples",d["eval_samples"]]
else:
    exe="weighted_shape_de"
    options=["--proposals",d["proposals"],"--bin-cap",d["bin_cap"],"--bin-width",d["log2_beta_bin_width"],
             "--eval-samples",row["eval_samples"]]
print(shlex.join(["clang++","-std=c++17","-O3",str(src/(exe+".cpp")),"-o",str(src/exe)]))
print(shlex.join(map(str,[src/exe]+common+options)))
