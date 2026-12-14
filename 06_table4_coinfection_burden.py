"""
06: Supplementary Table 1C（Baseline characteristics by infection burden）＋ Kruskal-Wallis。

2026-08-12 改訂（共著者）
--------------------------
  - 表番号: 旧 Table 4 → 旧 Supplementary Table 1 → **Supplementary Table 1C**
  - 見出しの "co-infection burden" → **"infection burden"**
    （PWH では anti-HBc 陽性の大半が既往感染、TPHA 陽性は治療済みを含む生涯曝露であり、
      「現在同時に活動性の感染がある」を含意する co-infection は不正確。
      定義文には「4感染の既往または現在の血清学的証拠の個数」と明記する。）

共著者からの改訂指示（共著者からの改訂指示）:
  - 右上「検定」= 群間の統計学的検定（p値）を追加
  - CD8+ / CD4-8 ratio の2行を各群に追加（現状 Age と CD4 のみ）

3群（No infection 94 / Single 159 / Multiple>=2 221）は順序のない多群なので
Mann-Whitney（2群用）ではなく **Kruskal-Wallis** を使う。

Kruskal-Wallis は「3群のどれかが違う」までしか言わない。本文（Results/Discussion）は
「multiple は single "および" none より高齢」というペアごとの主張をしているので、
それを licence するには事後検定が要る → **Dunn の事後検定（Bonferroni補正）**。
2026-07-16 の判断で採用。Methods でも宣言すること。

Dunn は scikit-posthocs を使わず scipy のみで実装している（statsmodels/seaborn を
引き込まないため）。scikit_posthocs.posthoc_dunn(p_adjust='bonferroni') と
小数第6位まで一致することを確認済み（2026-07-16）。

出力: analysis/output/numbers/table4_coinfection_burden.csv
      analysis/output/numbers/table4_dunn_posthoc.csv
"""

import itertools
import sys

import numpy as np
import pandas as pd
from scipy.stats import kruskal, norm, rankdata

from config import NUM_DIR, OUT

FAILURES = []

# 独立集計で確定済みの値
EXPECTED_P = {"Age": 0.002, "CD4": 0.087, "CD8": 0.662, "CD4_CD8_ratio": 0.359}
# Dunn 事後検定（Age のみ。Bonferroni補正後）
EXPECTED_DUNN = {
    ("No infection", "Multiple>=2"): 0.007,
    ("Single", "Multiple>=2"): 0.017,
    ("No infection", "Single"): 1.000,
}
EXPECTED_MEDIAN = {
    "Age": ["49 (39–58)", "49 (42–55)", "53 (46–59)"],
    "CD4": ["576 (464–732)", "642 (461–796)", "572 (434–757)"],
    "CD8": ["731 (550–947)", "748 (568–894)", "688 (515–957)"],
}


def med_iqr(s, dec=0):
    s = pd.to_numeric(s, errors="coerce").dropna()
    f = f"{{:.{dec}f}}"
    return f"{f.format(s.median())} ({f.format(s.quantile(.25))}–{f.format(s.quantile(.75))})"


def dunn_bonferroni(samples, labels):
    """Dunn の事後検定（Bonferroni補正）。scipy のみで実装。

        z_ij = (R̄_i − R̄_j) / sqrt( [N(N+1)/12 − Σ(t³−t)/(12(N−1))] * (1/n_i + 1/n_j) )

    R̄ は全群をプールした順位の群平均、Σ(t³−t) は同順位の補正項。
    p は両側 → 比較数（3ペア）で Bonferroni 補正。
    """
    allv = np.concatenate(samples)
    N = len(allv)
    ranks = rankdata(allv)
    mean_ranks, ns, idx = [], [], 0
    for s in samples:
        mean_ranks.append(ranks[idx:idx + len(s)].mean())
        ns.append(len(s))
        idx += len(s)
    _, cnt = np.unique(allv, return_counts=True)
    tie = ((cnt ** 3 - cnt).sum()) / (12.0 * (N - 1))
    sigma2_base = N * (N + 1) / 12.0 - tie
    m = len(samples) * (len(samples) - 1) // 2
    out = {}
    for i, j in itertools.combinations(range(len(samples)), 2):
        se = np.sqrt(sigma2_base * (1.0 / ns[i] + 1.0 / ns[j]))
        z = (mean_ranks[i] - mean_ranks[j]) / se
        out[(labels[i], labels[j])] = (z, min(2 * norm.sf(abs(z)) * m, 1.0))
    return out


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:22s} got={str(got):<18} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")

    hav = df["HAV_infection"] == 1
    hbv = df["HBV_evidence"] == 1
    hcv = df["antiHCV_pos"] == 1
    syp = df["TPHA_pos"] == 1
    n_inf = hav.astype(int) + hbv.astype(int) + hcv.astype(int) + syp.astype(int)

    grp = pd.cut(n_inf, bins=[-1, 0, 1, 99],
                 labels=["No infection", "Single", "Multiple>=2"])
    groups = ["No infection", "Single", "Multiple>=2"]

    print("[06] 群サイズ")
    for g in groups:
        print(f"  {g:14s} n = {int((grp == g).sum())}")
    check("n No infection", int((grp == "No infection").sum()), 94)
    check("n Single", int((grp == "Single").sum()), 159)
    check("n Multiple>=2", int((grp == "Multiple>=2").sum()), 221)

    rows = []
    print("\n[06] Kruskal-Wallis（3群・順序なし多群）")
    for var, label, dec in [("年齢", "Age", 0), ("CD4", "CD4", 0),
                            ("CD8", "CD8", 0), ("CD4_CD8_ratio", "CD4_CD8_ratio", 2)]:
        samples = [pd.to_numeric(df.loc[grp == g, var], errors="coerce").dropna() for g in groups]
        stat, p = kruskal(*samples)
        row = {"Variable": label}
        for g, s in zip(groups, samples):
            row[f"{g} (n={len(s)})"] = med_iqr(s, dec)
        row["p (Kruskal-Wallis)"] = round(p, 3)
        rows.append(row)
        print(f"  {label:14s} H={stat:6.3f}  p={p:.3f}")
        check(f"p {label}", round(p, 3), EXPECTED_P[label])

    # Kruskal-Wallis が有意だった変数について Dunn の事後検定
    print("\n[06] Dunn 事後検定（Bonferroni補正）— Kruskal-Wallis が有意な変数のみ")
    dunn_rows = []
    for var, label in [("年齢", "Age"), ("CD4", "CD4"), ("CD8", "CD8"),
                       ("CD4_CD8_ratio", "CD4_CD8_ratio")]:
        samples = [pd.to_numeric(df.loc[grp == g, var], errors="coerce").dropna().values
                   for g in groups]
        _, p_kw = kruskal(*samples)
        if p_kw >= 0.05:
            print(f"  {label:14s} KW p={p_kw:.3f} → 有意でないため事後検定なし")
            continue
        for (a, b), (z, p) in dunn_bonferroni(samples, groups).items():
            dunn_rows.append({"Variable": label, "Group 1": a, "Group 2": b,
                              "z": round(z, 3), "p (Dunn, Bonferroni)": round(p, 3)})
            print(f"  {label:6s} {a:14s} vs {b:14s}  z={z:+.3f}  p={p:.3f}")
            if label == "Age":
                check(f"Dunn {a} vs {b}", round(p, 3), EXPECTED_DUNN[(a, b)])

    dunn = pd.DataFrame(dunn_rows)
    dunn.to_csv(NUM_DIR / "table4_dunn_posthoc.csv", index=False, encoding="utf-8-sig")
    print(f"  → {NUM_DIR / 'table4_dunn_posthoc.csv'}")

    print("\n[06] 中央値 (IQR) の照合")
    for label, wants in EXPECTED_MEDIAN.items():
        r = next(x for x in rows if x["Variable"] == label)
        got = [r[k] for k in r if k.startswith(("No infection", "Single", "Multiple"))]
        check(f"median {label}", got, wants)

    t4 = pd.DataFrame(rows)
    t4.to_csv(NUM_DIR / "table4_coinfection_burden.csv", index=False, encoding="utf-8-sig")
    print("\n" + t4.to_string(index=False))
    print(f"\n[06] → {NUM_DIR / 'table4_coinfection_burden.csv'}")

    print("\n[06] 注記")
    print("  - Age のみ p=0.002 で有意（多重感染群が高齢: 53 vs 49/49）。")
    print("  - Dunn: multiple vs none p=0.007 / multiple vs single p=0.017 / none vs single p=1.00")
    print("    → none と single は年齢が同一。勾配ではなく「2つ以上で高齢側にジャンプ」。")
    print("  - CD4/CD8/CD4-8比 はいずれも有意でない → 「免疫状態は群間で差なし」と書ける。")
    print("  - 多重比較は2階建て。混同しないこと:")
    print("      1階: Table 4 の4変数 → 補正なし（exploratory）。ただし Age は Bonferroni")
    print("           （α=0.0125）でも有意なので、その旨を1文添えれば突っ込まれない。")
    print("      2階: Age の3ペア → Dunn が Bonferroni 込み（上の値は補正後）。")

    if FAILURES:
        print("\n[06] ✗ 検証に失敗:", file=sys.stderr)
        for f_ in FAILURES:
            print("   -", f_, file=sys.stderr)
        return 1
    print("\n[06] ✓ 確定値と一致")
    return 0


if __name__ == "__main__":
    sys.exit(main())
