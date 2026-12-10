# IPC: Incremental Probabilistic Consensus-based Consistent Set Maximization for SLAM Backends
# (Olivastri & Pretto, ICRA 2024) -- replication image, CPU only, no ROS.
#
# Build:   docker build --progress=plain -t osrr/emilioolivastri__ipc:demo .
#
# Demo (default CMD): spoil the authors' INTEL / CSAIL / MIT / FR079 pose graphs (downloaded at build time)
# with 50% and 100% random outlier loop closures (upstream scripts/generateDataset.py), run IPC
# (build/ipc_tester_2D) and g2o robust-kernel baselines (DCS, Geman-McClure, Huber), print
# precision / recall / F1 / ATE / RPE / time and "[demo] RESULT: PASS|FAIL":
#          docker run --rm --cpus=3 --name osrr_ipc osrr/emilioolivastri__ipc:demo
#
# Knobs (env): DATASETS="INTEL CSAIL MIT FR079 FRH M3500"  OUTLIERS="10 50 100"  RUNS=3
#              BASELINES="DCS GM Huber"  S_FACTOR=10.0  TH=10.64  WORK=/out (keep results with -v)
#          docker run --rm --cpus=3 -e OUTLIERS="20 60 100" -e RUNS=2 -v $PWD/out:/out -e WORK=/out \
#              osrr/emilioolivastri__ipc:demo
#
# Raw tool (README step 5): docker run --rm -it osrr/emilioolivastri__ipc:demo bash
#          /ipc/build/ipc_tester_2D -c my_params.yaml   (yaml needs s_factor, k_buddies,
#          use_best_k_buddies, use_recovery keys in addition to those in cfg/*.yaml)
FROM ubuntu:20.04

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake git ca-certificates curl bc bsdmainutils \
        libeigen3-dev libsuitesparse-dev libyaml-cpp-dev libgoogle-glog-dev libboost-system-dev \
        python3 python3-numpy \
    && rm -rf /var/lib/apt/lists/*

# g2o at the tag required by the README (20201223_git), installed in /usr/local
RUN git clone --depth 1 --branch 20201223_git https://github.com/RainerKuemmerle/g2o.git /opt/g2o \
    && cmake -S /opt/g2o -B /opt/g2o/build -DCMAKE_BUILD_TYPE=Release \
         -DG2O_BUILD_APPS=OFF -DG2O_BUILD_EXAMPLES=OFF -DG2O_USE_OPENGL=OFF -DBUILD_WITH_MARCH_NATIVE=OFF \
    && cmake --build /opt/g2o/build -j3 && cmake --install /opt/g2o/build \
    && rm -rf /opt/g2o/build && ldconfig

# The authors' 2D datasets + SE-Sync ground truth (README "Select your favorite dataset" link,
# public Google Drive folder, ~2 MB): /data/2D/{CSAIL,FR079,FRH,INTEL,M3500,MIT}/{graph.g2o,GT.txt}.
# FR079.graph stores the information matrix in TORO order (I11 I12 I22 I33 I13 I23): converted to g2o order.
RUN apt-get update && apt-get install -y --no-install-recommends python3-pip && rm -rf /var/lib/apt/lists/* \
    && pip3 install --no-cache-dir gdown==5.2.0 \
    && mkdir -p /data && cd /data \
    && gdown --folder https://drive.google.com/drive/folders/1bMYu5dSELykgortOJl90zLbYxSAJXZP1 \
    && awk '$1=="EDGE_SE2"{print $1,$2,$3,$4,$5,$6,$7,$8,$11,$9,$12,$10; next} {print}' \
         2D/FR079/FR079.graph > 2D/FR079/graph.g2o \
    && ls -lR /data/2D

COPY . /ipc
WORKDIR /ipc
# Upstream CMakeLists hard-codes G2O_ROOT to the author's home; FindG2O.cmake falls back to /usr/local.
# cs.h (included through utils.cpp) lives in /usr/include/suitesparse on Ubuntu.
RUN CPATH=/usr/include/suitesparse cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && CPATH=/usr/include/suitesparse cmake --build build -j3 \
    && g++ -O3 -std=c++14 docker/robust_baseline.cpp -o build/robust_baseline \
         -I/usr/local/include -I/usr/include/eigen3 -L/usr/local/lib \
         -lg2o_types_slam2d -lg2o_solver_eigen -lg2o_core -lg2o_stuff \
    && chmod +x docker/run_demo.sh docker/ate.py

CMD ["/ipc/docker/run_demo.sh"]
