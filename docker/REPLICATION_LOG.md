---
venue: ICRA
year: 2024
repo: EmilioOlivastri__IPC
url: https://github.com/EmilioOlivastri/IPC
commit: 96656a7
paper: "IPC: Incremental Probabilistic Consensus-based Consistent Set Maximization for SLAM Backends"
languages: C++, Python
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/run_demo.sh, docker/robust_baseline.cpp, docker/ate.py
base_image: ubuntu:20.04
gpu_required: "no"
data: "downloaded authors' 2D pose graphs + SE-Sync GT (README Google Drive folder, ~2 MB: INTEL, CSAIL, MIT, FR079, FRH, M3500)"
demo: spoil INTEL/CSAIL/MIT/FR079 with 50%/100% vertigo outliers, run IPC (ipc_tester_2D) and g2o DCS/GM/Huber baselines, report precision/recall/F1/ATE/RPE/time
run_command: docker build --progress=plain -t osrr/emilioolivastri__ipc:demo . && docker run --rm --cpus=3 --name osrr_ipc osrr/emilioolivastri__ipc:demo
result: success
result_detail: "default demo PASS (IPC mean P=0.998 R=0.939 F1=0.967 over 8 cases); sweep 5 datasets x 20/60/100% x 2 seeds: IPC F1=0.945 vs g2o DCS 0.48 / GM 0.67 / Huber 0.63; ACTxC 0.008-0.056 s (paper 0.042-0.11 s); IPC ATE small on CSAIL/INTEL but large on FRH/MIT"
fixes: CMakeLists hard-codes G2O_ROOT (rely on FindG2O /usr/local fallback); cs.h not found (CPATH=/usr/include/suitesparse); cfg/*.yaml lack s_factor/k_buddies/use_best_k_buddies/use_recovery keys required by readConfig (generated yaml); FR079.graph info matrix in TORO order (awk conversion); datasets via gdown
image_size: 831 MB
build_minutes: 4
work_minutes: 40
date: "2026-12-06"
---

## Summary

IPC builds against g2o `20201223_git` on Ubuntu 20.04 and runs CPU-only. The image downloads the
authors' 2D benchmark graphs and SE-Sync ground truth from the README's public Google Drive folder.
The default `docker run` spoils four of these graphs with random outlier loop closures, using the
upstream vertigo `generateDataset.py`. It then runs the upstream `ipc_tester_2D` and three g2o
robust-kernel baselines (DCS, Geman-McClure, Huber), and prints precision, recall, F1, ATE, RPE
and time, ending with `[demo] RESULT: PASS`.

IPC's inlier-set quality matches the paper's claims. Over 30 cases its mean F1 is 0.945, against
0.89-0.91 in the paper's Table I. Its precision is about 0.99 even at 100% outliers. Its time per
constraint, 0.01-0.06 s, is in the range of Table II.

Two results differ from the paper:
- Trajectory accuracy is only good on CSAIL, FR079 and INTEL. On FRH and MIT, a handful of
  accepted false positives (or local minima from the odometry initialisation) gives ATE of tens of
  metres.
- The results depend strongly on the `s_factor` and threshold parameters (see Steps).

## Repository

- C++14 library and testers (`src/`, `examples/ipc_tester_{2D,3D}.cpp`, `graph_fixer.cpp`),
  built on g2o, yaml-cpp, glog, Eigen and Boost.
- `scripts/generateDataset.py` (vertigo outlier injection) and `scripts/plotATERPET.py`.
- `bash/ipc_experiments_{2D,3D}.sh`: the authors' Monte Carlo drivers. They use `yq` to add keys
  to the per-dataset `params.yaml`: `s_factor=10`, `k_buddies=2`, `use_recovery=true`,
  thresholds 10.64.
- `cfg/2D|3D/*.yaml`: the `canonic_inliers` counts match the Drive datasets (INTEL 256, CSAIL 128,
  MIT 20, M3500 1954).
- No Dockerfile and no ROS. RViz was only used offline for figures.
- The datasets are not in the repo; they are in the README Drive link (2D only, with `GT.txt`).

## Steps

1. Read the README, CMakeLists and sources.
   - `CMakeLists.txt` hard-codes `set(G2O_ROOT /home/slam-emix/...)`. `cmake/FindG2O.cmake`
     falls back to `/usr/local`, so g2o is installed there.
   - `readConfig` requires the keys `s_factor`, `k_buddies`, `use_best_k_buddies` and
     `use_recovery`, which are missing from every shipped `cfg/*.yaml`. yaml-cpp would throw, so
     the demo writes complete yaml files.
   - `k_buddies` and `use_recovery` are read but not used anywhere in this version of the code.
   - Ground-truth labelling: `splitProblemConstraints` iterates `optimizer.edges()`, a
     pointer-ordered `std::set`, and treats the first `canonic_inliers` loops as inliers. My
     baseline tool checks that this order equals file order: `edgeset_vs_file_order_mismatches=0`
     in all 90 checks.
2. Wrote the `Dockerfile`: apt dependencies, g2o 20201223_git built with `-j3` (apps and examples
   off), and IPC built with `-j3`.
   - First build failed:
     `/usr/local/include/g2o/solvers/csparse/csparse_extension.h:27:10: fatal error: cs.h: No such file or directory`.
     `utils.cpp` includes the csparse solver header. Fixed with `CPATH=/usr/include/suitesparse`.
     The second build succeeded.
3. First data attempt: the SE-Sync repository's g2o files.
   - These differ from the authors' versions (SE-Sync `intel.g2o` has 785 loops, not 256).
   - IPC gave recall 0.43 and ATE 12 m on INTEL with 10% outliers.
   - Switched to the README's Google Drive folder, downloaded with `gdown --folder`. It contains
     the authors' graphs plus SE-Sync `GT.txt` for CSAIL, FR079, FRH, INTEL, M3500 and MIT, all
     2D.
   - `FR079.graph` stores the information matrix in TORO order (I11 I12 I22 I33 I13 I23). It is
     reordered to g2o order with awk at build time; after that, the clean-graph least-squares
     ATE against GT is 0.039 m.
4. Wrote `docker/robust_baseline.cpp`:
   - Initialises from odometry, attaches a g2o robust kernel (DCS, GM or Huber, width 1) to the
     loop closures, and optimises (100 iterations).
   - Classifies a loop as an inlier when its final chi2 < 5.991, the paper's rule for methods that
     do not classify.
   - With `none` it serves as a clean-graph sanity check against GT. `lm_var` fell into a local
     minimum on clean INTEL (ATE 6 m); `dl_var`, the solver IPC uses, gives 0.07 m, so it is the
     default.
   - Wrote `docker/ate.py`: SE(2) Umeyama-aligned translational ATE (RMSE) and RPE (delta = 1).
5. Parameter sensitivity, IPC F1 at 50% outliers:

   | s_factor / threshold | CSAIL | INTEL |
   |---|---|---|
   | 1 / 10.64 | 0.36 | 0.37 |
   | 3 / 6.251 (paper's s, cfg threshold) | 0.39 | 0.98 |
   | 10 / 10.64 (authors' bash script) | 1.00 | 0.93 |
   | 10 / 6.251 | 1.00 | 0.90 |

   The demo defaults to the bash-script values (s = 10, thresholds 10.64), although the paper's
   text says s = 3.
6. Default demo: 8 cases in about 1 minute, PASS. Full sweep: INTEL, CSAIL, MIT, FR079, FRH ×
   20/60/100% outliers × 2 seeds = 30 IPC runs plus 90 baseline runs, about 16 minutes, PASS.
   - Host load at the start of the default demo: 5.5 / 14.5 / 14.2.
   - Host load during the sweep: from 5.19 / 12.33 / 13.49 at the start to 4.63 / 5.75 / 8.60 at
     the end.
   - The container uses about 1 core (single-threaded), under the `--cpus=3` cap.
   - M3500 was not run: about 0.6 s per test × ~3000-4000 candidates is 30-40 minutes per run.
     It is available with `-e DATASETS=M3500`.

## Result

Default demo (`docker run --rm --cpus=3 osrr/emilioolivastri__ipc:demo`):
```
dataset  outl%  run  method  precision  recall  F1     ATE      RPE     time_s
INTEL    50     0    IPC     1.000      0.875   0.933  0.2780   0.0152  12.08
INTEL    50     0    DCS     1.000      0.012   0.023  9.5593   0.0164  0.04
INTEL    100    0    IPC     1.000      0.879   0.936  0.2185   0.0152  20.46
CSAIL    50     0    IPC     1.000      1.000   1.000  0.0420   0.0042  3.99
CSAIL    100    0    IPC     1.000      1.000   1.000  0.0420   0.0042  5.20
CSAIL    100    0    GM      1.000      0.984   0.992  0.0252   0.0035  0.15
MIT      100    0    IPC     1.000      0.900   0.947  20.3967  0.1635  0.58
FR079    100    0    IPC     0.991      0.978   0.985  3.5108   0.0151  7.60
FR079    100    0    DCS     1.000      0.996   0.998  0.0384   0.0045  0.06
[demo] mean over all cases:
[demo]   IPC     P=0.998 R=0.939 F1=0.967 ATE=5.832 RPE=0.0485 time=6.97s  (n=8)
[demo]   DCS     P=0.750 R=0.312 F1=0.353 ATE=23.614 RPE=0.0204 time=0.06s  (n=8)
[demo]   GM      P=0.750 R=0.547 F1=0.585 ATE=23.157 RPE=0.0204 time=0.20s  (n=8)
[demo]   Huber   P=0.941 R=0.635 F1=0.742 ATE=30.397 RPE=0.2760 time=0.21s  (n=8)
[demo] RESULT: PASS (IPC mean F1 >= 0.8)
```

Sweep: 5 datasets × 20/60/100% outliers × 2 seeds, per-dataset means.

| dataset | IPC P / R / F1 | IPC ATE (median) [m] | DCS F1 | GM F1 | Huber F1 | clean LS ATE vs GT [m] |
|---|---|---|---|---|---|---|
| INTEL | 0.991 / 0.784 / 0.859 | 2.20 | 0.023 | 0.350 | 0.579 | 0.070 |
| CSAIL | 1.000 / 1.000 / 1.000 | 0.042 | 0.383 | 0.992 | 0.920 | 0.042 |
| MIT | 0.979 / 0.850 / 0.909 | 20.4 | 0.000 | 0.000 | 0.754 | 19.6 (local min.) |
| FR079 | 0.996 / 0.983 / 0.990 | 1.09 | 0.998 | 0.996 | 0.860 | 0.039 |
| FRH | 0.999 / 0.934 / 0.966 | 53.6 | 1.000 | 1.000 | 0.043 | 0.0004 |
| all (n = 30) | 0.993 / 0.910 / 0.945 | - | 0.481 | 0.668 | 0.631 | |

Mean F1 by outlier level:

| method | 20% | 60% | 100% |
|---|---|---|---|
| IPC | 0.971 | 0.910 | 0.953 |
| DCS | 0.48 | 0.48 | 0.48 |
| GM | 0.67 | 0.67 | 0.67 |
| Huber | 0.76 | 0.61 | 0.53 |

IPC's average time per tested constraint (`Avg Time x test`) on this host, against the paper's
Table II (20-100% outliers, Xeon Gold 5220):

| dataset | this host [s] | paper [s] |
|---|---|---|
| INTEL | 0.025-0.040 | 0.051-0.058 |
| CSAIL | 0.019-0.021 | 0.042-0.043 |
| MIT | 0.008-0.014 | 0.044-0.053 |
| FR079 | 0.013-0.017 | 0.041-0.043 |
| FRH | 0.041-0.056 | 0.095-0.109 |

Comparison with the paper (Table I, averages over datasets):
- IPC F1: paper 0.91 at 50% and 0.89 at 100% outliers; here 0.91-0.97. The replication confirms
  high precision and robustness to the outlier ratio.
- Paper baseline F1 (gtsam DCS 0.80/0.66, GM 0.80/0.65, Huber 0.71/0.55): my untuned g2o
  baselines are lower on INTEL and MIT, where they get stuck from the odometry initialisation.
  They are near-perfect on FR079 and FRH, and on CSAIL for GM.
- Paper IPC RPE 0.05-0.07; here mean RPE 0.04. ATE is low on CSAIL and INTEL, but on FRH (and MIT)
  IPC's final least-squares solution is far from GT despite precision ≥ 0.999: a few accepted
  false positives with large information matrices distort it.

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/EmilioOlivastri__IPC.git
cd EmilioOlivastri__IPC
docker build --progress=plain -t osrr/emilioolivastri__ipc:demo .
docker run --rm --cpus=3 --name osrr_ipc osrr/emilioolivastri__ipc:demo        # ~1 min, PASS/FAIL line
# sweep used above (~16 min); results kept in ./out/summary.tsv
docker run --rm --cpus=3 --name osrr_ipc -v $PWD/out:/out -e WORK=/out \
    -e DATASETS="INTEL CSAIL MIT FR079 FRH" -e OUTLIERS="20 60 100" -e RUNS=2 osrr/emilioolivastri__ipc:demo
# paper's s=3 instead of the bash-script value
docker run --rm --cpus=3 -e S_FACTOR=3.0 -e TH=6.251 osrr/emilioolivastri__ipc:demo
```
Build logs and run outputs were kept locally
(`build*.log`, `demo_default.log`, `demo_sweep.log`, `out_sweep/`).

## Limitations / notes

- 2D only. The 3D tester (`ipc_tester_3D`) builds, but the Drive folder has no 3D graphs or GT, so
  it was not run.
- Results are very sensitive to `s_factor` and the chi2 thresholds. The paper's s = 3 performs
  badly on CSAIL (F1 0.39 at 50%). The authors' bash-script settings (s = 10, 10.64) were used.
- Baselines are my own g2o robust-kernel runs: DCS, GM and Huber with kernel width 1, odometry
  initialisation, dog-leg, 100 iterations, inlier if chi2 < 5.991. They are untuned and are not
  the paper's gtsam/Kimera/OpenSLAM implementations. PCM, GNC, Max-Mixtures and ADAPT were not
  run: they need gtsam, Kimera-RPGO or the OpenSLAM MaxMix code, which was beyond the time box.
- ATE uses my own SE(2) alignment script, not the authors' modified srrg2-hipe, so absolute
  values (especially RPE units) may not match the paper's figures.
- MIT: even the clean graph converges to a local minimum from the odometry initialisation (ATE
  19.6 m against the SE-Sync GT), so ATE on MIT reflects initialisation rather than outlier
  rejection.
- With the same seed, the first k outliers are identical across outlier levels, so some rows
  repeat.
- Only 2 Monte Carlo seeds per level; the paper uses 10.
- The Drive download (`gdown`, unpinned folder contents) is the main point of fragility for
  future builds.
