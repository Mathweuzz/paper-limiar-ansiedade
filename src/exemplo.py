# exemplo ilustrativo (dados simulados): N=800, escala 0..10, pi=0,20, subamostra de validacao m=160
import numpy as np, json
import matplotlib
from pathlib import Path
RAIZ = Path(__file__).resolve().parent.parent
RES = RAIZ / "results"
FIG = RAIZ / "paper" / "fig"

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import simulacao as s

plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.grid": True,
                     "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "savefig.bbox": "tight", "legend.frameon": False})
AZ, LA, VE = "#257de0", "#f47230", "#00b894"

rng = np.random.default_rng(42)
x, pi, delta, N, m = 10, 0.20, 2.5, 800, 160
f0, f1 = s.probs_probit(x, delta)
D = (rng.random(N) < pi).astype(int)
X = np.where(D == 1, rng.choice(x + 1, N, p=f1), rng.choice(x + 1, N, p=f0))
n = np.bincount(X, minlength=x + 1)
k = np.arange(x + 1)
res = {}
res["n"] = n.tolist(); res["n1"] = int(D.sum())
res["media"] = float(X.mean()); res["dp"] = float(X.std(ddof=1))
Jv = s.youden_curve(f0, f1); res["cstar"] = int(np.argmax(Jv) + 1); res["Jverd"] = Jv.tolist()
res["Se_verd"] = [float(f1[c:].sum()) for c in range(1, x + 1)]
res["Sp_verd"] = [float(f0[:c].sum()) for c in range(1, x + 1)]

# ajuste das misturas
fb = s.em_binomial(n, x); fbb = s.ml_betabinom(n, x)
ll1 = float((n * stats.binom.logpmf(k, x, X.mean() / x)).sum())
# beta-binomial de uma componente
from scipy import optimize, special
def nll1(th):
    a, b = np.exp(th); return -(n * s.bb_logpmf(k, x, a, b)).sum()
r1 = optimize.minimize(nll1, [0, 0.5])
llbb1 = -r1.fun
bic = lambda ll, p: -2 * ll + p * np.log(N)
res["bic"] = dict(binom1=bic(ll1, 1), binom2=bic(fb["ll"], 3), bb1=bic(llbb1, 2), bb2=bic(fbb["ll"], 5))
res["ll"] = dict(binom1=ll1, binom2=fb["ll"], bb1=llbb1, bb2=fbb["ll"])
res["mist_binom"] = dict(p0=fb["p0"], p1=fb["p1"], w=fb["w"], c=s.corte_lr(fb["f0"], fb["f1"]))
res["mist_bb"] = dict(w=float(fbb["w"]), c=s.corte_lr(fbb["f0"], fbb["f1"]))
post = fbb["w"] * fbb["f1"] / (fbb["w"] * fbb["f1"] + (1 - fbb["w"]) * fbb["f0"])
res["post_bb"] = post.tolist()

# bootstrap parametrico para o LRT 1 vs 2 componentes (beta-binomial)
lrt_obs = 2 * (fbb["ll"] - llbb1)
a1, b1 = np.exp(r1.x)
B = 199; cont = 0
for b in range(B):
    nb = np.bincount(rng.choice(x + 1, N, p=np.exp(s.bb_logpmf(k, x, a1, b1))), minlength=x + 1)
    r = optimize.minimize(lambda th: -(nb * s.bb_logpmf(k, x, *np.exp(th))).sum(), [0, 0.5])
    lr = 2 * (s.ml_betabinom(nb, x)["ll"] + r.fun)
    cont += lr >= lrt_obs
res["lrt"] = dict(est=float(lrt_obs), p=(cont + 1) / (B + 1), B=B)

# subamostra de validacao
idx = rng.choice(N, m, replace=False)
Xv, Dv = X[idx], D[idx]
res["m1"] = int(Dv.sum())
se_v = [float((Xv[Dv == 1] >= c).mean()) for c in range(1, x + 1)]
sp_v = [float((Xv[Dv == 0] < c).mean()) for c in range(1, x + 1)]
Jh = np.array(se_v) + np.array(sp_v) - 1
res["Se_v"] = se_v; res["Sp_v"] = sp_v; res["J_v"] = Jh.tolist(); res["c_v"] = int(np.argmax(Jh) + 1)

# bootstrap estratificado do corte e de J
cb, Jb = [], []
i1, i0 = np.where(Dv == 1)[0], np.where(Dv == 0)[0]
for b in range(2000):
    ii = np.concatenate([rng.choice(i1, len(i1)), rng.choice(i0, len(i0))])
    cb.append(s.youden_empirico(Xv[ii], Dv[ii], x))
    j = np.array([(Xv[ii][Dv[ii] == 1] >= c).mean() + (Xv[ii][Dv[ii] == 0] < c).mean() - 1 for c in range(1, x + 1)])
    Jb.append(j.max())
cb = np.array(cb)
res["boot_c"] = {int(c): float((cb == c).mean()) for c in np.unique(cb)}
res["boot_J_ic"] = np.percentile(Jb, [2.5, 97.5]).tolist()
json.dump(res, open(RES / "resultados_exemplo.json", "w"), indent=1)

# ---- figura 1: distribuicao observada e as duas misturas ajustadas ----
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.7), sharey=True)
for ax, fit, tit in [(axs[0], fb, "Mistura binomial"), (axs[1], fbb, "Mistura beta-binomial")]:
    cc = s.corte_lr(fit["f0"], fit["f1"])
    ax.bar(k, n / N, width=0.8, color="#d9d9d9", edgecolor="white", linewidth=1, label="Observado")
    ax.plot(k, (1 - fit["w"]) * fit["f0"], "-o", color=AZ, lw=1.6, ms=3.5, label=r"$(1-\hat\pi)\hat f_0$")
    ax.plot(k, fit["w"] * fit["f1"], "-s", color=LA, lw=1.6, ms=3.5, label=r"$\hat\pi\hat f_1$")
    ax.axvline(cc - 0.5, color="#191919", ls="--", lw=0.9)
    ax.text(cc - 0.35, 0.215, r"$\hat c=%d$" % cc, fontsize=8)
    ax.set_xticks(k); ax.set_xlabel("Escore declarado $X$"); ax.set_title(tit, fontsize=9)
    ax.legend(loc="upper right", fontsize=7)
axs[0].set_ylabel("Proporção")
fig.tight_layout(); fig.savefig(FIG / "fig1_mistura.pdf"); plt.close(fig)

# ---- figura 2: ROC empirica da validacao vs verdadeira ----
fig, axs = plt.subplots(1, 2, figsize=(5.8, 2.7))
ax = axs[0]
fpr_v = [1] + [1 - v for v in sp_v] + [0]; tpr_v = [1] + se_v + [0]
fpr_t = [1] + [1 - v for v in res["Sp_verd"]] + [0]; tpr_t = [1] + res["Se_verd"] + [0]
ax.plot(fpr_t, tpr_t, "-", color="#999999", lw=1.2, label="Populacional")
ax.plot(fpr_v, tpr_v, "-o", color=AZ, lw=1.6, ms=3.5, label="Validação ($m=160$)")
cv = res["c_v"]
ax.plot(1 - sp_v[cv - 1], se_v[cv - 1], "o", ms=8, mfc="none", mec=LA, mew=1.5)
ax.annotate(r"$c=%d$" % cv, (1 - sp_v[cv - 1], se_v[cv - 1]), xytext=(6, -14), textcoords="offset points", fontsize=8)
ax.plot([0, 1], [0, 1], ":", color="#bbbbbb", lw=0.8)
ax.set_xlabel("1 $-$ especificidade"); ax.set_ylabel("Sensibilidade"); ax.set_aspect("equal")
ax.legend(loc="lower right", fontsize=7)
ax = axs[1]
cs = np.arange(1, x + 1)
ax.plot(cs, Jv, "-o", color="#999999", lw=1.2, ms=3, label="$J(c)$ populacional")
ax.plot(cs, Jh, "-o", color=AZ, lw=1.6, ms=3.5, label=r"$\hat J(c)$ validação")
ax.set_xticks(cs); ax.set_xlabel("Corte $c$"); ax.set_ylabel("Índice de Youden")
ax.legend(loc="upper right", fontsize=7)
fig.tight_layout(); fig.savefig(FIG / "fig2_roc.pdf"); plt.close(fig)

# ---- figura 3: corte de Bayes em funcao de prevalencia e custo ----
fig, ax = plt.subplots(figsize=(5.2, 2.6))
pis = np.linspace(0.02, 0.6, 300)
LR = f1 / f0
for r, cor, nome in [(1, AZ, r"$C_{FN}/C_{FP}=1$"), (3, LA, r"$C_{FN}/C_{FP}=3$"), (10, VE, r"$C_{FN}/C_{FP}=10$")]:
    cc = []
    for p in pis:
        tau = (1 - p) / (r * p)
        ok = np.where(LR >= tau)[0]
        cc.append(ok.min() if len(ok) else x + 1)
    ax.step(pis, cc, where="post", color=cor, lw=1.6, label=nome)
ax.axhline(res["cstar"], color="#191919", ls="--", lw=0.8)
ax.text(0.47, res["cstar"] + 0.25, "corte de Youden", fontsize=7.5)
ax.set_xlabel(r"Prevalência $\pi$"); ax.set_ylabel(r"Corte ótimo $c^*_\tau$")
ax.set_yticks(range(0, x + 2)); ax.legend(loc="upper right", fontsize=7.5)
fig.savefig(FIG / "fig3_bayes.pdf"); plt.close(fig)
print(json.dumps({k_: v for k_, v in res.items() if k_ not in ("Jverd",)}, indent=0)[:3000])
