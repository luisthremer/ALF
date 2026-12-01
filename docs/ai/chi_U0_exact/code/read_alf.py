"""Read ALF legacy-text SpinZ_localtau (OBS_LEGACY build): returns list of bins, each (coords[N,2], m[N, Ntau])."""
import numpy as np, re

def read_localtau(path):
    toks = open(path).read().split("\n")
    bins, i = [], 0
    while i < len(toks) and toks[i].strip():
        hdr = toks[i].split(); i += 1
        N, Ntau = int(hdr[2]), int(hdr[3])
        xy = np.zeros((N, 2)); m = np.zeros((N, Ntau), complex)
        for s in range(N):
            xy[s] = [float(v) for v in toks[i].split()]; i += 1
            for nt in range(Ntau):
                re_, im_ = re.findall(r"[-+0-9.Ee]+", toks[i]); i += 1
                m[s, nt] = float(re_) + 1j * float(im_)
        bins.append((xy, m))
    return bins
