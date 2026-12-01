# Oracle: rank-r block representation  G_RR = G0_RR + G0_RS K G0_SR, G_RS = G0_RS A, G_SR = B G0_SR, G_SS kept exactly.
import numpy as np
rng = np.random.default_rng(1)
def run(N, nv, r, cplx):
    def rnd(*s):
        x = rng.standard_normal(s)
        return x + 1j*rng.standard_normal(s) if cplx else x
    Bm = np.eye(N) + 0.3*rnd(N, N)/np.sqrt(N)
    G0 = np.linalg.inv(np.eye(N) + Bm)
    verts = []
    for _ in range(nv):
        P = rng.choice(N, size=r, replace=False)           # sites of the vertex (may overlap with other vertices)
        Ew = np.eye(r) + 0.2*rnd(r, r)                      # wrap factor on P
        Dl = 0.3*rnd(r, r)                                  # update Delta on P  (B -> (1+Delta) B)
        acc = rng.random() < 0.6
        verts.append((P, Ew, Dl, acc))
    S = sorted(set(int(p) for v in verts for p in v[0])); m = len(S); ix = {s: i for i, s in enumerate(S)}
    # --- block algorithm (host side, m x m only) ---
    Gss = G0[np.ix_(S, S)].copy(); A = np.eye(m, dtype=G0.dtype); Bl = np.eye(m, dtype=G0.dtype); K = np.zeros((m, m), dtype=G0.dtype)
    for P, Ew, Dl, acc in verts:
        p = [ix[int(s)] for s in P]
        E = np.eye(m, dtype=G0.dtype); E[np.ix_(p, p)] = Ew; Ei = np.linalg.inv(E)
        Gss = E @ Gss @ Ei; A = A @ Ei; Bl = E @ Bl                       # wrap (K unchanged)
        if acc:
            Gpp = Gss[np.ix_(p, p)]; IG = np.eye(len(p)) - Gpp
            Z = np.linalg.solve(np.eye(len(p)) + Dl @ IG, Dl)              # (1 + Delta (1-G)_PP)^-1 Delta
            ep = np.zeros((m, len(p)), dtype=G0.dtype); ep[p, np.arange(len(p))] = 1
            IGPS = np.eye(m, dtype=G0.dtype)[p, :] - Gss[p, :]             # (1-G)(P,S)
            Gsp = Gss[:, p]
            Anew = A @ (np.eye(m) - ep @ Z @ IGPS)                         # G_RS' = G_RS (1 - e_P Z (1-G)_PS)
            Bnew = (np.eye(m) + Gsp @ Z @ ep.T) @ Bl                       # G_SR' = (1 + G_SP Z e_P^T) G_SR
            K = K + A @ ep @ Z @ ep.T @ Bl                                  # uses A, B before the update
            Gss = Gss - Gsp @ Z @ IGPS
            A, Bl = Anew, Bnew
    # --- assemble ---
    R = [i for i in range(N) if i not in ix]
    Gn = np.zeros((N, N), dtype=G0.dtype)
    G0RS = G0[np.ix_(R, S)]; G0SR = G0[np.ix_(S, R)]
    Gn[np.ix_(R, R)] = G0[np.ix_(R, R)] + G0RS @ K @ G0SR
    Gn[np.ix_(R, S)] = G0RS @ A; Gn[np.ix_(S, R)] = Bl @ G0SR; Gn[np.ix_(S, S)] = Gss
    # --- reference: full B matrix tracked, G = inv(1+B) ---
    Bf = Bm.copy()
    for P, Ew, Dl, acc in verts:
        E = np.eye(N, dtype=G0.dtype); E[np.ix_(P, P)] = Ew
        Bf = E @ Bf @ np.linalg.inv(E)
        if acc:
            D = np.eye(N, dtype=G0.dtype); D[np.ix_(P, P)] += Dl
            Bf = D @ Bf
    Gref = np.linalg.inv(np.eye(N) + Bf)
    return np.abs(Gn - Gref).max(), m
for (N, nv, r, c) in [(24, 6, 2, False), (40, 20, 2, True), (60, 30, 1, True), (60, 25, 3, True)]:
    print(N, nv, r, c, run(N, nv, r, c))
