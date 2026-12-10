#!/usr/bin/env python3
"""Replication helper: ATE / RPE between two 2D trajectories (x y theta per line, same vertex order).
ATE: RMSE of translation after SE(2) least-squares alignment (Umeyama, no scale).
RPE: mean translational error of consecutive relative poses (delta=1).
Usage: ate.py gt.txt est.txt   -> prints 'ATE=<m> RPE=<m>'"""
import sys
import numpy as np

def load(p):
    a = np.loadtxt(p, ndmin=2)
    return a[:, :3]

gt, es = load(sys.argv[1]), load(sys.argv[2])
n = min(len(gt), len(es))
gt, es = gt[:n], es[:n]
if not np.all(np.isfinite(es)):
    print("ATE=nan RPE=nan"); sys.exit(0)
P, Q = es[:, :2], gt[:, :2]
mp, mq = P.mean(0), Q.mean(0)
H = (P - mp).T @ (Q - mq)
U, S, Vt = np.linalg.svd(H)
D = np.diag([1, np.sign(np.linalg.det(Vt.T @ U.T))])
R = Vt.T @ D @ U.T
Pa = (R @ (P - mp).T).T + mq
ate = np.sqrt(np.mean(np.sum((Pa - Q) ** 2, 1)))

def rel(t):
    c, s = np.cos(t[:-1, 2]), np.sin(t[:-1, 2])
    d = t[1:, :2] - t[:-1, :2]
    return np.stack([c * d[:, 0] + s * d[:, 1], -s * d[:, 0] + c * d[:, 1]], 1)
rpe = np.mean(np.linalg.norm(rel(es) - rel(gt), axis=1))
print(f"ATE={ate:.4f} RPE={rpe:.4f}")
