// Replication helper (not part of upstream IPC).
// Optimizes a 2D g2o pose graph from the odometry initial guess, optionally with a
// robust kernel on the loop closures (DCS, Huber, GM = Geman-McClure, Cauchy), and
// classifies each loop closure as inlier when its final chi2 < chi2_th
// (paper: "chi2 error below the threshold at alpha=0.95" for methods that do not classify).
//
// Usage: robust_baseline <in.g2o> <kernel:none|DCS|Huber|GM|Cauchy> <kernel_width>
//                        <n_true_inliers> <out_traj.txt> [iterations=100] [chi2_th=5.991] [solver=dl_var|gn_var|lm_var]
// The first n_true_inliers loop closures in file order are the true inliers (the vertigo
// generateDataset.py script appends the outliers at the end).
// With kernel=none on the clean graph, out_traj.txt is the reference (ground-truth) trajectory.
#include <chrono>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "g2o/core/factory.h"
#include "g2o/core/optimization_algorithm_factory.h"
#include "g2o/core/robust_kernel_impl.h"
#include "g2o/core/sparse_optimizer.h"
#include "g2o/types/slam2d/types_slam2d.h"

G2O_USE_TYPE_GROUP(slam2d);
G2O_USE_OPTIMIZATION_LIBRARY(eigen);

using namespace g2o;
using namespace std;

int main(int argc, char** argv) {
  if (argc < 6) {
    cerr << "usage: robust_baseline in.g2o kernel width n_inliers out.txt [iters] [chi2_th]\n";
    return 1;
  }
  string in = argv[1], kname = argv[2], out = argv[5];
  double width = atof(argv[3]);
  int n_in = atoi(argv[4]);
  int iters = argc > 6 ? atoi(argv[6]) : 100;
  double chi2_th = argc > 7 ? atof(argv[7]) : 5.991;
  string solver = argc > 8 ? argv[8] : (getenv("RB_SOLVER") ? getenv("RB_SOLVER") : "dl_var");

  SparseOptimizer opt;
  OptimizationAlgorithmProperty prop;
  opt.setAlgorithm(OptimizationAlgorithmFactory::instance()->construct(solver, prop));
  ifstream ifs(in);
  if (!ifs || !opt.load(ifs)) { cerr << "cannot load " << in << endl; return 1; }

  // Edges in file order: g2o assigns increasing ids? No -> keep load order via a re-read of the file.
  // We identify edges by (from,to) pairs in file order.
  vector<pair<int, int>> file_loops;
  {
    ifstream f(in);
    string tag;
    while (f >> tag) {
      if (tag == "EDGE_SE2") {
        int a, b; f >> a >> b;
        if (abs(b - a) > 1) file_loops.push_back({a, b});
      }
      f.ignore(1 << 20, '\n');
    }
  }
  multimap<pair<int, int>, EdgeSE2*> loops_by_pair;
  vector<EdgeSE2*> odom;
  size_t set_idx = 0, order_mismatch = 0;  // does the EdgeSet (pointer-ordered) iteration follow file order?
  for (auto* e : opt.edges()) {
    auto* es = dynamic_cast<EdgeSE2*>(e);
    if (!es) continue;
    int a = es->vertices()[0]->id(), b = es->vertices()[1]->id();
    if (abs(b - a) > 1) {
      loops_by_pair.insert({{a, b}, es});
      if (set_idx < file_loops.size() && file_loops[set_idx] != make_pair(a, b)) ++order_mismatch;
      ++set_idx;
    } else odom.push_back(es);
  }
  // IPC labels the first canonic_inliers loops of this iteration order as true inliers.
  cout << "edgeset_vs_file_order_mismatches=" << order_mismatch << endl;
  // odometry initialization (chain), as IPC does
  sort(odom.begin(), odom.end(), [](EdgeSE2* x, EdgeSE2* y) { return x->vertices()[0]->id() < y->vertices()[0]->id(); });
  for (auto* e : odom) {
    auto* v0 = static_cast<VertexSE2*>(e->vertices()[0]);
    auto* v1 = static_cast<VertexSE2*>(e->vertices()[1]);
    if (v1->id() == v0->id() + 1) v1->setEstimate(v0->estimate() * e->measurement());
  }
  vector<pair<bool, EdgeSE2*>> loops;  // (true inlier?, edge)
  for (size_t i = 0; i < file_loops.size(); ++i) {
    auto it = loops_by_pair.find(file_loops[i]);
    if (it == loops_by_pair.end()) { cerr << "edge not found\n"; return 1; }
    loops.push_back({(int)i < n_in, it->second});
    loops_by_pair.erase(it);
  }
  for (auto& l : loops) {
    RobustKernel* k = nullptr;
    if (kname == "DCS") k = new RobustKernelDCS();
    else if (kname == "Huber") k = new RobustKernelHuber();
    else if (kname == "GM") k = new RobustKernelGemanMcClure();
    else if (kname == "Cauchy") k = new RobustKernelCauchy();
    if (k) { k->setDelta(width); l.second->setRobustKernel(k); }
  }
  opt.vertex(0)->setFixed(true);
  opt.initializeOptimization();
  auto t0 = chrono::steady_clock::now();
  opt.optimize(iters);
  double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

  int tp = 0, fp = 0, fn = 0, tn = 0;
  for (auto& l : loops) {
    l.second->computeError();
    bool acc = l.second->chi2() < chi2_th;
    if (l.first && acc) ++tp; else if (l.first) ++fn; else if (acc) ++fp; else ++tn;
  }
  double P = tp + fp ? tp / double(tp + fp) : 0, R = tp + fn ? tp / double(tp + fn) : 0;
  ofstream o(out);
  for (size_t i = 0; i < opt.vertices().size(); ++i) {
    auto* v = static_cast<VertexSE2*>(opt.vertex(i));
    o << v->estimate()[0] << " " << v->estimate()[1] << " " << v->estimate()[2] << "\n";
  }
  cout << "kernel=" << kname << " loops=" << loops.size() << " tp=" << tp << " fp=" << fp
       << " fn=" << fn << " tn=" << tn << " precision=" << P << " recall=" << R
       << " time_s=" << dt << " final_chi2=" << opt.activeRobustChi2() << endl;
  return 0;
}
