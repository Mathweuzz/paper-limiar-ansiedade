# simulacao do paper: limiar de corte em escala de autorrelato 0..x
import numpy as np
from scipy import stats, optimize, special
from multiprocessing import Pool
import itertools, json, sys

# ---------- modelos geradores ----------
from pathlib import Path
RAIZ = Path(__file__).resolve().parent.parent
RES = RAIZ / "results"
FIG = RAIZ / "paper" / "fig"

def cortes(x, delta):
    # pontos de corte fixos na escala latente (nao dependem de delta),
    # assim o corte otimo muda com a separacao e nao cai sempre no meio
    return np.linspace(-0.6, 4.4, x)

def probs_probit(x, delta):
    t = np.concatenate(([-np.inf], cortes(x, delta), [np.inf]))
    f0 = np.diff(stats.norm.cdf(t))
    f1 = np.diff(stats.norm.cdf(t - delta))
    return f0, f1

def probs_bb(x, delta):
    # mixtura beta-binomial; delta controla a separacao das medias
    m0, m1 = 0.2, 0.2 + 0.2 * delta
    phi = 6.0  # precisao a+b
    f0 = stats.betabinom.pmf(np.arange(x + 1), x, m0 * phi, (1 - m0) * phi)
    f1 = stats.betabinom.pmf(np.arange(x + 1), x, m1 * phi, (1 - m1) * phi)
    return f0, f1

def youden_curve(f0, f1):
    x = len(f0) - 1
    se = np.array([f1[c:].sum() for c in range(1, x + 1)])
    sp = np.array([f0[:c].sum() for c in range(1, x + 1)])
    return se + sp - 1  # indice c-1 -> corte c

def c_otimo(f0, f1):
    return int(np.argmax(youden_curve(f0, f1))) + 1

# ---------- estimadores ----------
def corte_lr(f0, f1):
    # menor c tal que f1(k) >= f0(k) para todo k >= c (regra LR >= 1)
    x = len(f0) - 1
    j = youden_curve(f0, f1)
    return int(np.argmax(j)) + 1

def em_binomial(n, x, iters=500, tol=1e-9):
    # n = vetor de contagens em 0..x
    k = np.arange(x + 1)
    N = n.sum()
    best = None
    for p0, p1, w in [(0.2, 0.7, 0.2), (0.3, 0.6, 0.4), (0.1, 0.5, 0.1)]:
        ll_old = -np.inf
        for _ in range(iters):
            a = (1 - w) * stats.binom.pmf(k, x, p0)
            b = w * stats.binom.pmf(k, x, p1)
            mix = a + b + 1e-300
            r = b / mix
            ll = (n * np.log(mix)).sum()
            w = (n * r).sum() / N
            p1 = (n * r * k).sum() / max((n * r).sum() * x, 1e-12)
            p0 = (n * (1 - r) * k).sum() / max((n * (1 - r)).sum() * x, 1e-12)
            if abs(ll - ll_old) < tol:
                break
            ll_old = ll
        if best is None or ll > best[0]:
            best = (ll, p0, p1, w)
    ll, p0, p1, w = best
    if p0 > p1:
        p0, p1, w = p1, p0, 1 - w
    return dict(ll=ll, f0=stats.binom.pmf(k, x, p0), f1=stats.binom.pmf(k, x, p1), w=w, p0=p0, p1=p1)

def bb_logpmf(k, x, a, b):
    return (special.gammaln(x + 1) - special.gammaln(k + 1) - special.gammaln(x - k + 1)
            + special.betaln(k + a, x - k + b) - special.betaln(a, b))

def ml_betabinom(n, x):
    k = np.arange(x + 1)
    def nll(th):
        a0, b0, a1, b1 = np.exp(th[:4])
        w = special.expit(th[4])
        l0 = np.log1p(-w) + bb_logpmf(k, x, a0, b0)
        l1 = np.log(w) + bb_logpmf(k, x, a1, b1)
        return -(n * np.logaddexp(l0, l1)).sum()
    best = None
    for m0, m1, w in [(0.2, 0.7, 0.2), (0.3, 0.6, 0.35), (0.15, 0.5, 0.1)]:
        phi = 5.0
        th = np.log([m0 * phi, (1 - m0) * phi, m1 * phi, (1 - m1) * phi]).tolist() + [special.logit(w)]
        r = optimize.minimize(nll, th, method="L-BFGS-B", bounds=[(-5, 6)] * 4 + [(-6, 6)])
        if best is None or r.fun < best.fun:
            best = r
    a0, b0, a1, b1 = np.exp(best.x[:4])
    w = special.expit(best.x[4])
    f0 = np.exp(bb_logpmf(k, x, a0, b0)); f1 = np.exp(bb_logpmf(k, x, a1, b1))
    if a0 / (a0 + b0) > a1 / (a1 + b1):
        f0, f1, w = f1, f0, 1 - w
    return dict(ll=-best.fun, f0=f0, f1=f1, w=w)

def youden_empirico(X, D, x):
    if D.sum() == 0 or (1 - D).sum() == 0:
        return None
    n1 = np.bincount(X[D == 1], minlength=x + 1) / D.sum()
    n0 = np.bincount(X[D == 0], minlength=x + 1) / (1 - D).sum()
    return c_otimo(n0, n1)

def estimar(X, D, x, pi, frac_val, rng):
    out = {}
    out["youden_total"] = youden_empirico(X, D, x)
    m = max(int(round(frac_val * len(X))), 1)
    idx = rng.choice(len(X), m, replace=False)
    c = youden_empirico(X[idx], D[idx], x)
    out["youden_valid"] = c if c is not None else int(np.ceil(x / 2))
    out["falha_valid"] = int(c is None)
    n = np.bincount(X, minlength=x + 1)
    fb = em_binomial(n, x)
    out["mist_binom"] = corte_lr(fb["f0"], fb["f1"])
    if x >= 6:
        fbb = ml_betabinom(n, x)
        out["mist_bb"] = corte_lr(fbb["f0"], fbb["f1"])
    # percentil com prevalencia conhecida
    sob = np.array([(X >= c).mean() for c in range(1, x + 1)])
    out["percentil"] = int(np.argmin(np.abs(sob - pi))) + 1
    out["media_dp"] = int(min(max(np.ceil(X.mean() + X.std(ddof=1)), 1), x))
    out["ponto_medio"] = int(np.ceil(x / 2))
    return out

METODOS = ["youden_total", "youden_valid", "mist_binom", "mist_bb", "percentil", "media_dp", "ponto_medio"]

def rodar_cenario(args):
    dgp, x, pi, delta, N, R, seed = args
    rng = np.random.default_rng(seed)
    f0, f1 = (probs_probit if dgp == "probit" else probs_bb)(x, delta)
    J = youden_curve(f0, f1)
    cstar = int(np.argmax(J)) + 1
    res = {m: [] for m in METODOS}
    falhas = 0
    for _ in range(R):
        D = (rng.random(N) < pi).astype(int)
        X = np.where(D == 1, rng.choice(x + 1, N, p=f1), rng.choice(x + 1, N, p=f0))
        e = estimar(X, D, x, pi, 0.2, rng)
        falhas += e.pop("falha_valid")
        for m, c in e.items():
            if c is not None:
                res[m].append(c)
    resumo = {}
    for m, cs in res.items():
        if not cs:
            continue
        cs = np.array(cs)
        resumo[m] = dict(acerto=float((cs == cstar).mean()),
                         erro_abs=float(np.abs(cs - cstar).mean()),
                         vies=float((cs - cstar).mean()),
                         regret=float((J[cstar - 1] - J[cs - 1]).mean()))
    return dict(dgp=dgp, x=x, pi=pi, delta=delta, N=N, cstar=cstar, Jstar=float(J[cstar - 1]),
                falhas_valid=falhas / R, metodos=resumo)

if __name__ == "__main__":
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    cen = []
    s = 20261204
    for dgp, x, pi, delta, N in itertools.product(["probit", "bb"], [4, 10], [0.10, 0.25], [1.5, 2.5], [100, 500, 2000]):
        s += 1
        cen.append((dgp, x, pi, delta, N, R, s))
    with Pool(11) as p:
        out = p.map(rodar_cenario, cen)
    json.dump(out, open(RES / "resultados_simulacao.json", "w"), indent=1)
    print("ok", len(out))
