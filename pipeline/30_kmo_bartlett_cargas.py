# 30 — Diagnóstico da PCA por dimensão (M2, K=3): KMO, esfericidade de Bartlett e estabilidade das cargas.
# Entradas (gravadas pelo programa 03 e pelo bootstrap do programa 16): segmentos_completo.csv, boot_matrizes.npy, boot_matrizes_colunas.txt.
# Também mede a influência de segmentos extremos (retirada de um segmento por vez).
# Saídas: tab_kmo_cargas.tex (tabela do Capítulo 6) e kmo_cargas.json.
# Uso: roda dentro da pasta da variante (como os demais programas do pipeline) ou, com argumento, python 30_kmo_bartlett_cargas.py pasta_da_variante
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

D = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
SEED = 42
seg = pd.read_csv(D / "segmentos_completo.csv")
cols = [c.strip() for c in (D / "boot_matrizes_colunas.txt").read_text(encoding="utf-8").splitlines() if c.strip()]
B = np.load(D / "boot_matrizes.npy")                      # (réplicas, 49, 30): matrizes A de cada réplica do bootstrap
A = seg[cols].astype(float).values
assert A.shape == (49, 30) and not np.isnan(A).any(), "a matriz de referência deve estar completa"
DIMS = {"D1": (0, 8, 1), "D2": (8, 12, 1), "D3": (12, 26, 2), "D4": (26, 30, 1)}   # (primeira coluna, última+1, componentes retidos)

def padroniza(M):                                          # média 0 e desvio 1 (ddof=0), como o StandardScaler
    return (M - M.mean(0)) / M.std(0)

def cargas(Z, k):                                          # autovetores da matriz de correlação (cargas unitárias)
    w, V = np.linalg.eigh(np.cov(Z, rowvar=False))
    return V[:, np.argsort(w)[::-1]][:, :k]

def kmo(R):
    Ri = np.linalg.inv(R); P = -Ri / np.sqrt(np.outer(np.diag(Ri), np.diag(Ri)))
    np.fill_diagonal(P, 0); R0 = R.copy(); np.fill_diagonal(R0, 0)
    return (R0**2).sum() / ((R0**2).sum() + (P**2).sum()), (R0**2).sum(0) / ((R0**2).sum(0) + (P**2).sum(0))

def tucker(V0, Vb, j):                                     # congruência do componente j da referência com o mais próximo da réplica
    return max(abs(V0[:, j] @ Vb[:, m]) / (np.linalg.norm(V0[:, j]) * np.linalg.norm(Vb[:, m])) for m in range(Vb.shape[1]))

rng = np.random.default_rng(SEED); n = A.shape[0]; out = {}
for dn, (a, b, k) in DIMS.items():
    Zd = padroniza(A[:, a:b]); R = np.corrcoef(Zd, rowvar=False); p = b - a
    tot, per = kmo(R); chi = -(n - 1 - (2 * p + 5) / 6) * np.log(np.linalg.det(R)); gl = p * (p - 1) // 2
    V0 = cargas(Zd, k)
    boot = [[] for _ in range(k)]; sub = [[] for _ in range(k)]; loo = [[] for _ in range(k)]
    for r in range(B.shape[0]):                            # réplicas do bootstrap de domicílios (célula ausente -> 0 antes de padronizar, como no programa 16)
        Mb = np.nan_to_num(B[r][:, a:b], nan=0.0)
        if (Mb.std(0) == 0).any(): continue
        Vb = cargas(padroniza(Mb), k)
        for j in range(k): boot[j].append(tucker(V0, Vb, j))
    for _ in range(1000):                                  # subamostras de 80% dos segmentos
        idx = rng.choice(n, int(0.8 * n), replace=False); Vs = cargas(padroniza(A[idx][:, a:b]), k)
        for j in range(k): sub[j].append(tucker(V0, Vs, j))
    for i in range(n):                                     # retirada de um segmento por vez (influência de extremos)
        Vl = cargas(padroniza(np.delete(A, i, axis=0)[:, a:b]), k)
        for j in range(k): loo[j].append(tucker(V0, Vl, j))
    out[dn] = {"variaveis": p, "KMO": float(tot), "KMO_min": float(per.min()), "var_KMO_min": cols[a + int(per.argmin())],
               "bartlett_chi2": float(chi), "gl": gl, "p_bartlett": float(stats.chi2.sf(chi, gl)),
               "componentes": [{"boot_media": float(np.mean(boot[j])), "boot_p5": float(np.percentile(boot[j], 5)), "boot_min": float(np.min(boot[j])),
                                "sub_media": float(np.mean(sub[j])), "sub_p5": float(np.percentile(sub[j], 5)), "sub_min": float(np.min(sub[j])),
                                "loo_min": float(np.min(loo[j])), "loo_seg_min": f"{seg.a01ra[int(np.argmin(loo[j]))]} -- {seg.a01subpopulacao[int(np.argmin(loo[j]))]}"} for j in range(k)]}
(D / "kmo_cargas.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")

f = lambda v, d=2: f"{v:.{d}f}".replace(".", ",")
L = ["\\begin{table}[htbp]", "\\centering",
     "\\caption{Adequação das correlações à PCA e estabilidade das cargas, por dimensão (M2)}", "\\label{tab:kmo_cargas}", "\\small\\setlength{\\tabcolsep}{4pt}",
     "\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{l c c c c c c}", "\\hline",
     "\\textbf{Componente} & \\textbf{KMO} & \\textbf{Bartlett $\\chi^2$ (gl)} & \\textbf{Menor KMO por variável} & \\textbf{Congruência, \\textit{bootstrap}} & \\textbf{Congruência, subamostras} & \\textbf{Mínimo sem um segmento} \\\\ \\hline"]
for dn, (a, b, k) in DIMS.items():
    o = out[dn]
    for j, c in enumerate(o["componentes"]):
        rot = f"$D_{dn[1]}$ PC{j+1}"
        if j == 0:
            L.append(f"{rot} & {f(o['KMO'])} & {f(o['bartlett_chi2'],1)} ({o['gl']}) & {f(o['KMO_min'])} & {f(c['boot_media'],3)} [{f(c['boot_p5'],3)}] & {f(c['sub_media'],3)} [{f(c['sub_p5'],3)}] & {f(c['loo_min'],3)} \\\\")
        else:
            L.append(f"{rot} & \\multicolumn{{3}}{{c}}{{(mesma matriz da dimensão)}} & {f(c['boot_media'],3)} [{f(c['boot_p5'],3)}] & {f(c['sub_media'],3)} [{f(c['sub_p5'],3)}] & {f(c['loo_min'],3)} \\\\")
L += ["\\hline", "\\end{tabular}}",
      "\\par\\footnotesize Fonte: elaboração própria. Todos os testes de Bartlett têm $p<0{,}001$. Congruência: coeficiente de Tucker entre as cargas da referência e as da réplica, com média e, entre colchetes, o percentil 5 (200 réplicas do \\textit{bootstrap} de domicílios e 1.000 subamostras de 80\\% dos segmentos). Último valor: menor congruência quando cada um dos 49 segmentos é retirado por vez.",
      "\\end{table}", ""]
Path(D / "tab_kmo_cargas.tex").write_text("\n".join(L), encoding="utf-8")
print(json.dumps({k: {"KMO": round(v["KMO"], 3), "KMO_min": round(v["KMO_min"], 3), "var": v["var_KMO_min"], "chi2": round(v["bartlett_chi2"], 1)} for k, v in out.items()}))
