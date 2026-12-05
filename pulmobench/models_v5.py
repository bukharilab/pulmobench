"""
Learned rankers for the PulmoBench v5 robustness check.

DistMult and ComplEx (as in v4), plus two stronger baselines requested in
review: RotatE, and an R-GCN encoder with a DistMult decoder (the best
architecture in KG-bench). All four are standard; none is tuned here.
Hyperparameters were fixed before any v5 result was seen and are shared across
graphs.

Every model is trained on the same three-relation schema with uniform tail
corruption, binary cross-entropy, Adam, and scores (candidate drug, INDICATION,
disease) at the end.
"""
import math

import numpy as np
import torch

HP = {
    "distmult": {"dim": 128, "epochs": 60, "lr": 0.01},
    "complex": {"dim": 128, "epochs": 60, "lr": 0.01},
    "rotate": {"dim": 128, "epochs": 60, "lr": 0.01, "gamma": 6.0},
    "rgcn": {"dim": 64, "layers": 2, "steps": 300, "lr": 0.01, "batch": 16384},
}
NEG, BATCH = 8, 8192
N_REL = 3


class Shallow(torch.nn.Module):
    def __init__(self, n_ent, model, dim, gamma=None):
        super().__init__()
        self.model, self.dim, self.gamma = model, dim, gamma
        mult = 1 if model == "distmult" else 2
        self.e = torch.nn.Embedding(n_ent, dim * mult)
        torch.nn.init.xavier_uniform_(self.e.weight)
        if model == "rotate":
            self.r = torch.nn.Embedding(N_REL, dim)
            torch.nn.init.uniform_(self.r.weight, -math.pi, math.pi)
        else:
            self.r = torch.nn.Embedding(N_REL, dim * mult)
            torch.nn.init.xavier_uniform_(self.r.weight)

    def score(self, h, r, t):
        he, re_, te = self.e(h), self.r(r), self.e(t)
        d = self.dim
        if self.model == "distmult":
            return (he * re_ * te).sum(-1)
        hr, hi, tr, ti = he[..., :d], he[..., d:], te[..., :d], te[..., d:]
        if self.model == "complex":
            rr, ri = re_[..., :d], re_[..., d:]
            return (rr * hr * tr + rr * hi * ti + ri * hr * ti - ri * hi * tr).sum(-1)
        c, s = torch.cos(re_), torch.sin(re_)
        dr = hr * c - hi * s - tr
        di = hr * s + hi * c - ti
        return self.gamma - torch.sqrt(dr ** 2 + di ** 2 + 1e-9).sum(-1) / d


class RGCN(torch.nn.Module):
    """Two-layer R-GCN (Schlichtkrull et al., 2018) over the training graph,
    with inverse relations and a self-loop, and a DistMult decoder."""

    def __init__(self, n_ent, triples, dim, layers):
        super().__init__()
        self.n = n_ent
        self.x = torch.nn.Embedding(n_ent, dim)
        torch.nn.init.xavier_uniform_(self.x.weight)
        T = torch.tensor(triples, dtype=torch.long)
        self.adj = []
        for rel in range(N_REL):
            m = T[T[:, 1] == rel]
            for src, dst in ((m[:, 0], m[:, 2]), (m[:, 2], m[:, 0])):
                deg = torch.bincount(dst, minlength=n_ent).clamp(min=1).float()
                vals = 1.0 / deg[dst]
                self.adj.append(torch.sparse_coo_tensor(
                    torch.stack([dst, src]), vals, (n_ent, n_ent)).coalesce())
        k = len(self.adj)
        self.w = torch.nn.ParameterList(
            [torch.nn.Parameter(torch.empty(k + 1, dim, dim)) for _ in range(layers)])
        for p in self.w:
            torch.nn.init.xavier_uniform_(p)
        self.rel = torch.nn.Embedding(N_REL, dim)
        torch.nn.init.xavier_uniform_(self.rel.weight)

    def encode(self):
        h = self.x.weight
        for li, W in enumerate(self.w):
            out = h @ W[-1]
            for a, Wr in zip(self.adj, W[:-1]):
                out = out + torch.sparse.mm(a, h @ Wr)
            h = torch.relu(out) if li < len(self.w) - 1 else out
        return h

    def score_with(self, H, h, r, t):
        return (H[h] * self.rel(r) * H[t]).sum(-1)


def train_and_score(triples, n_ent, model, seed, cand_idx, disease_idx):
    torch.manual_seed(seed)
    np.random.seed(seed)
    gen = torch.Generator().manual_seed(seed)
    T = torch.tensor(triples, dtype=torch.long)
    bce = torch.nn.BCEWithLogitsLoss()
    c = torch.tensor(cand_idx, dtype=torch.long)
    if model == "rgcn":
        hp = HP["rgcn"]
        m = RGCN(n_ent, triples, hp["dim"], hp["layers"])
        opt = torch.optim.Adam(m.parameters(), lr=hp["lr"])
        for _ in range(hp["steps"]):
            idx = torch.randint(0, len(T), (min(hp["batch"], len(T)),), generator=gen)
            b = T[idx]
            H = m.encode()
            h, r, t = b[:, 0], b[:, 1], b[:, 2]
            pos = m.score_with(H, h, r, t)
            neg = m.score_with(H, h.repeat(NEG), r.repeat(NEG),
                               torch.randint(0, n_ent, (len(t) * NEG,), generator=gen))
            loss = bce(torch.cat([pos, neg]),
                       torch.cat([torch.ones_like(pos), torch.zeros_like(neg)]))
            opt.zero_grad()
            loss.backward()
            opt.step()
        m.eval()
        with torch.no_grad():
            H = m.encode()
            return m.score_with(H, c, torch.full_like(c, 2),
                                torch.full_like(c, disease_idx)).numpy()
    hp = HP[model]
    m = Shallow(n_ent, model, hp["dim"], hp.get("gamma"))
    opt = torch.optim.Adam(m.parameters(), lr=hp["lr"])
    for _ in range(hp["epochs"]):
        perm = torch.randperm(len(T), generator=gen)
        for i in range(0, len(T), BATCH):
            b = T[perm[i:i + BATCH]]
            h, r, t = b[:, 0], b[:, 1], b[:, 2]
            pos = m.score(h, r, t)
            neg = m.score(h.repeat(NEG), r.repeat(NEG),
                          torch.randint(0, n_ent, (len(t) * NEG,), generator=gen))
            loss = bce(torch.cat([pos, neg]),
                       torch.cat([torch.ones_like(pos), torch.zeros_like(neg)]))
            opt.zero_grad()
            loss.backward()
            opt.step()
    m.eval()
    with torch.no_grad():
        return m.score(c, torch.full_like(c, 2), torch.full_like(c, disease_idx)).numpy()
