# figura e tabela do estudo de simulacao
import json, numpy as np
import matplotlib
from pathlib import Path
RAIZ = Path(__file__).resolve().parent.parent
RES = RAIZ / "results"
FIG = RAIZ / "paper" / "fig"

matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.grid": True,
                     "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "savefig.bbox": "tight", "legend.frameon": False})

r = json.load(open(RES / "resultados_simulacao.json"))
met = ["youden_total", "youden_valid", "mist_binom", "mist_bb", "percentil", "media_dp", "ponto_medio"]
nome = {"youden_total": "Youden (padrão-ouro completo)", "youden_valid": "Youden (validação 20%)",
        "mist_binom": "Mistura binomial", "mist_bb": "Mistura beta-binomial",
        "percentil": "Percentil de $\\pi$", "media_dp": "Média + 1 DP", "ponto_medio": "Ponto médio"}
cores = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
marc = ["o", "s", "^", "v", "D", "P", "X"]
Ns = [100, 500, 2000]

fig, axs = plt.subplots(2, 2, figsize=(6.4, 4.8), sharex=True)
for a, (dgp, x) in zip(axs.flat, [("probit", 4), ("probit", 10), ("bb", 4), ("bb", 10)]):
    for i, m in enumerate(met):
        ys = []
        for N in Ns:
            v = [c["metodos"][m]["regret"] for c in r if c["dgp"] == dgp and c["x"] == x and c["N"] == N and m in c["metodos"]]
            ys.append(np.mean(v) if v else np.nan)
        if not np.all(np.isnan(ys)):
            a.plot(Ns, ys, "-", marker=marc[i], color=cores[i], lw=1.4, ms=4, label=nome[m])
    a.set_xscale("log"); a.set_xticks(Ns); a.set_xticklabels(Ns)
    a.set_title(("Probit ordinal" if dgp == "probit" else "Beta-binomial") + f", $x={x}$", fontsize=9)
    a.set_ylim(bottom=0)
for a in axs[1]: a.set_xlabel("Tamanho da amostra $N$")
for a in axs[:, 0]: a.set_ylabel("Regret médio em $J$")
h, l = axs[0, 1].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, -0.11))
fig.tight_layout(); fig.savefig(FIG / "fig4_simulacao.pdf"); plt.close(fig)

# tabela latex: N=500, por cenario
L = []
for dgp in ["probit", "bb"]:
    for x in [4, 10]:
        for d in [1.5, 2.5]:
            for pi in [0.10, 0.25]:
                c = [c for c in r if c["dgp"] == dgp and c["x"] == x and c["delta"] == d and c["pi"] == pi and c["N"] == 500][0]
                cel = []
                for m in met:
                    if m in c["metodos"]:
                        q = c["metodos"][m]
                        cel.append(f"{100*q['regret']:.1f} ({100*q['acerto']:.0f})".replace(".", "{,}"))
                    else:
                        cel.append("n.i.")
                g = "PO" if dgp == "probit" else "BB"
                L.append(f"{g} & {x} & {d:.1f} & {pi:.2f} & {c['cstar']} & {100*c['Jstar']:.1f} & " .replace(".", "{,}") + " & ".join(cel) + r" \\")
            L.append(r"\addlinespace[2pt]")
open(RES / "tab_simulacao.tex", "w").write("\n".join(L[:-1]))

# resumo agregado para o texto
agg = {}
for m in met:
    for N in Ns:
        v = [c["metodos"][m] for c in r if c["N"] == N and m in c["metodos"]]
        agg[f"{m}_{N}"] = dict(regret=float(np.mean([q["regret"] for q in v])), acerto=float(np.mean([q["acerto"] for q in v])),
                               vies=float(np.mean([q["vies"] for q in v])))
    for dgp in ["probit", "bb"]:
        for x in [4, 10]:
            v = [c["metodos"][m] for c in r if c["dgp"] == dgp and c["x"] == x and m in c["metodos"]]
            if v:
                agg[f"{m}_{dgp}_{x}"] = dict(regret=float(np.mean([q["regret"] for q in v])), vies=float(np.mean([q["vies"] for q in v])))
agg["falhas"] = {f"{c['dgp']}_{c['x']}_{c['pi']}_{c['delta']}_{c['N']}": c["falhas_valid"] for c in r if c["falhas_valid"] > 0}
json.dump(agg, open(RES / "resumo_simulacao.json", "w"), indent=1)
for k, v in agg.items(): print(k, v)
