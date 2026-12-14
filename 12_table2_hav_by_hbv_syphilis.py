"""
12: Table 2 — HBV / 梅毒の既往パターン別にみた HAV 自然感染。

2026-08-28 追加（共著者の指示）
--------------------------------
Results の「多い順の列挙」（HBV+梅毒 116 例、HAV+梅毒 13 例 …）を、
**両陰性を参照群にした 4 群比較**（Neither / Syphilis only / HBV only / HBV + syphilis）
に置き換え、オッズ比と p 値を持つ Table 2 にする。

設計上のポイント
  * アウトカムは **HAV 自然感染**（ワクチン免疫は除外。05/11 と同一定義）
  * 参照群 = HBV 既往なし かつ 梅毒なし
  * 日本では HAV 抗体保有率が年齢とともに急峻に上がるため、
      Panel A: 全年齢 N=474（年齢調整ロジスティック回帰を併記）
      Panel B: 60歳未満 n=384（年齢の出生コホート効果を限定で除去）
    の二段構えにする。
  * **"still susceptible"（抗HAV抗体陰性）列**を持たせる。オッズ比は「すでに感染して
    免疫がある」オッズであってこれから罹るリスクではないため、ワクチン接種の
    議論につなぐにはこの列が必要（曝露の高さ × 感受性者の実数）。
  * 交互作用（HBV × 梅毒）も検定するが、イベント数が少なく検出力は低い。

出力:
  analysis/output/numbers/table2_hav_by_hbv_syphilis.csv
  analysis/output/numbers/table2_adjusted_models.csv
"""

import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import fisher_exact

from config import NUM_DIR, OUT

AGE_CUTOFF = 60
AGE_BINS = [0, 40, 50, 60, 70, 200]
AGE_LABELS = ["<40", "40-49", "50-59", "60-69", ">=70"]
GROUPS = ["Neither", "Syphilis only", "HBV only", "HBV + syphilis"]
FAILURES = []


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:38s} got={str(got):<18} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


def assign_groups(df):
    hbv = df["HBV_evidence"].astype(bool)
    syp = df["TPHA_pos"].astype(bool)
    return np.select(
        [~hbv & ~syp, syp & ~hbv, hbv & ~syp, hbv & syp],
        GROUPS,
        default="NA",
    )


def panel(df, label):
    """1パネル分の集計を DataFrame で返し、標準出力にも整形して出す。"""
    df = df.copy()
    df["g"] = assign_groups(df)
    hav = df["HAV_infection"].astype(bool)
    ref = df["g"] == "Neither"
    a0, b0 = int((ref & hav).sum()), int((ref & ~hav).sum())

    rows = []
    for g in GROUPS:
        m = df["g"] == g
        n = int(m.sum())
        a, b = int((m & hav).sum()), int((m & ~hav).sum())
        sus = int((~df.loc[m, "antiHAV_pos"].astype(bool)).sum())
        if g == "Neither":
            or_s, p_s = "1.00 (reference)", ""
        else:
            orv = (a * b0) / (b * a0)
            se = np.sqrt(1 / a + 1 / b + 1 / a0 + 1 / b0)
            lo, hi = np.exp(np.log(orv) - 1.96 * se), np.exp(np.log(orv) + 1.96 * se)
            p = fisher_exact([[a, b], [a0, b0]])[1]
            or_s = f"{orv:.2f} ({lo:.2f}-{hi:.2f})"
            p_s = f"{p:.3f}" if p >= 0.001 else "<0.001"
        rows.append(
            {
                "panel": label,
                "group": g,
                "n": n,
                "HAV_natural_infection": f"{a} ({a / n * 100:.1f})",
                "crude_OR_95CI": or_s,
                "p": p_s,
                "still_susceptible_antiHAV_neg": f"{sus} ({sus / n * 100:.1f})",
            }
        )

    # --- 年齢調整ロジスティック回帰（参照 = Neither）---
    X = pd.get_dummies(df["g"])[GROUPS[1:]].astype(int)
    X["age"] = df["年齢"].values
    X = sm.add_constant(X).astype(float)
    fit = sm.Logit(hav.astype(int).values, X).fit(disp=0)
    o, ci = np.exp(fit.params), np.exp(fit.conf_int())

    adj = []
    for k in GROUPS[1:] + ["age"]:
        pp = fit.pvalues[k]
        adj.append(
            {
                "panel": label,
                "term": k,
                "aOR_95CI": f"{o[k]:.2f} ({ci.loc[k, 0]:.2f}-{ci.loc[k, 1]:.2f})",
                "p": f"{pp:.3f}" if pp >= 0.001 else "<0.001",
            }
        )

    # --- 傾向性検定（0 = 両陰性 / 1 = 単独 / 2 = 併存、年齢調整）---
    ordmap = {"Neither": 0, "Syphilis only": 1, "HBV only": 1, "HBV + syphilis": 2}
    Xt = sm.add_constant(
        pd.DataFrame({"trend": df["g"].map(ordmap).values, "age": df["年齢"].values})
    ).astype(float)
    ft = sm.Logit(hav.astype(int).values, Xt).fit(disp=0)
    p_trend = ft.pvalues["trend"]
    adj.append(
        {"panel": label, "term": "P for trend (age-adj)", "aOR_95CI": "", "p": f"{p_trend:.4f}"}
    )

    # --- 交互作用（HBV × 梅毒、年齢調整）※検出力は低い ---
    hbv = df["HBV_evidence"].astype(bool).astype(int).values
    syp = df["TPHA_pos"].astype(bool).astype(int).values
    Xi = sm.add_constant(
        pd.DataFrame({"hbv": hbv, "syphilis": syp, "hbv_x_syphilis": hbv * syp,
                      "age": df["年齢"].values})
    ).astype(float)
    fi = sm.Logit(hav.astype(int).values, Xi).fit(disp=0)
    pi = fi.pvalues["hbv_x_syphilis"]
    adj.append(
        {"panel": label, "term": "P for HBV x syphilis interaction (age-adj)",
         "aOR_95CI": f"{np.exp(fi.params['hbv_x_syphilis']):.2f}", "p": f"{pi:.3f}"}
    )

    # --- 表示 ---
    tab = pd.DataFrame(rows)
    print(f"\n===== {label} (N={len(df)}) =====")
    hdr = f"{'group':<16}{'n':>5}{'HAV nat inf n(%)':>19}{'crude OR (95%CI)':>26}{'p':>9}{'still susceptible':>20}"
    print(hdr)
    for r in rows:
        print(f"{r['group']:<16}{r['n']:>5}{r['HAV_natural_infection']:>19}"
              f"{r['crude_OR_95CI']:>26}{r['p']:>9}{r['still_susceptible_antiHAV_neg']:>20}")
    print("  --- age-adjusted (ref = Neither) ---")
    for r in adj:
        print(f"    {r['term']:<44} {r['aOR_95CI']:<22} p={r['p']}")
    return tab, pd.DataFrame(adj)


def robustness(df):
    """年齢の扱いを変えても HBV+梅毒 の aOR が動かないことを示す（査読先回り）。

    2026-08-28: 「60歳で切るのが適切か、70歳か、全年齢＋調整か」という問いへの答え。
    結論: 10通りのどれでも有意で、aOR は 2.60-4.03 に収まる。
    とくに <70歳 (3.46) と 全年齢 (3.48) がほぼ同一 = 70歳以上の出生コホートは
    結果を駆動していない → 年齢による限定そのものが不要。
    """
    rows = []
    print("\n=== 感度分析: 年齢の扱いによる HBV+syphilis の aOR の変動 ===")
    print(f"{'population':<16}{'age term':<16}{'N':>5}{'events':>8}{'aOR (95%CI)':>24}{'p':>10}")
    for lab, sub in [("Whole cohort", df),
                     ("Aged <70", df[df["年齢"] < 70]),
                     ("Aged <60", df[df["年齢"] < 60])]:
        sub = sub.copy()
        sub["g"] = assign_groups(sub)
        age = sub["年齢"].values
        for spec, sname in [("none", "unadjusted"), ("linear", "linear"), ("quadratic", "quadratic")]:
            X = pd.get_dummies(sub["g"])[GROUPS[1:]].astype(int)
            if spec != "none":
                X["age"] = age
            if spec == "quadratic":
                X["age2"] = age ** 2
            X = sm.add_constant(X).astype(float)
            fit = sm.Logit(sub["HAV_infection"].astype(int).values, X).fit(disp=0)
            o, ci = np.exp(fit.params), np.exp(fit.conf_int())
            k = "HBV + syphilis"
            s_or = f"{o[k]:.2f} ({ci.loc[k, 0]:.2f}-{ci.loc[k, 1]:.2f})"
            ev = int(sub["HAV_infection"].astype(bool).sum())
            print(f"{lab:<16}{sname:<16}{len(sub):>5}{ev:>8}{s_or:>24}{fit.pvalues[k]:>10.4f}")
            rows.append({"population": lab, "age_term": sname, "N": len(sub), "events": ev,
                         "aOR_95CI": s_or, "p": round(fit.pvalues[k], 4)})
    # 年齢を 5 区分（<40, 40-49, 50-59, 60-69, >=70）のカテゴリで入れたモデル（全年齢のみ）。
    # 年齢で限定した部分集団では空の区分が出て当てはめられないため、全年齢でだけ行う。
    sub = df.copy()
    sub["g"] = assign_groups(sub)
    X = pd.get_dummies(sub["g"])[GROUPS[1:]].astype(int)
    agecat = pd.cut(sub["年齢"], bins=AGE_BINS, right=False, labels=AGE_LABELS).astype(str)
    for lab in AGE_LABELS[1:]:                    # 参照は <40
        X["age " + lab] = (agecat == lab).astype(int).values
    X = sm.add_constant(X).astype(float)
    fit = sm.Logit(sub["HAV_infection"].astype(int).values, X).fit(disp=0)
    o, ci = np.exp(fit.params), np.exp(fit.conf_int())
    k = "HBV + syphilis"
    s_or = f"{o[k]:.2f} ({ci.loc[k, 0]:.2f}-{ci.loc[k, 1]:.2f})"
    ev = int(sub["HAV_infection"].astype(bool).sum())
    print(f"{'Whole cohort':<16}{'categorical':<16}{len(sub):>5}{ev:>8}{s_or:>24}{fit.pvalues[k]:>10.4f}")
    rows.insert(3, {"population": "Whole cohort", "age_term": "categorical (5 groups)", "N": len(sub),
                    "events": ev, "aOR_95CI": s_or, "p": round(fit.pvalues[k], 4)})

    r = pd.DataFrame(rows)
    lo = min(float(x.split(" ")[0]) for x in r["aOR_95CI"])
    hi = max(float(x.split(" ")[0]) for x in r["aOR_95CI"])
    print(f"  → aOR range {lo:.2f}-{hi:.2f}; all P < 0.05: {bool((r['p'] < 0.05).all())}")
    return r


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")
    tabs, adjs = [], []
    for sub, label in [(df, "A. Whole cohort"),
                       (df[df["年齢"] < AGE_CUTOFF], f"B. Aged <{AGE_CUTOFF} years")]:
        t, a = panel(sub, label)
        tabs.append(t)
        adjs.append(a)

    tab = pd.concat(tabs, ignore_index=True)
    adj = pd.concat(adjs, ignore_index=True)
    rob = robustness(df)
    rob.to_csv(NUM_DIR / "table2_age_robustness.csv", index=False, encoding="utf-8-sig")
    tab.to_csv(NUM_DIR / "table2_hav_by_hbv_syphilis.csv", index=False, encoding="utf-8-sig")
    adj.to_csv(NUM_DIR / "table2_adjusted_models.csv", index=False, encoding="utf-8-sig")

    # --- 確定値との照合（Supple Table 1B / 11_ と一致すること）---
    print("\n[12] 確定値照合")
    b = tab[tab["panel"].str.startswith("B.")].set_index("group")
    a = tab[tab["panel"].str.startswith("A.")].set_index("group")
    check("<60 HBV+syphilis n", int(b.loc["HBV + syphilis", "n"]), 143)
    check("<60 HBV+syphilis HAV nat inf", b.loc["HBV + syphilis", "HAV_natural_infection"], "39 (27.3)")
    check("<60 Neither n", int(b.loc["Neither", "n"]), 89)
    check("<60 Neither HAV nat inf", b.loc["Neither", "HAV_natural_infection"], "10 (11.2)")
    check("<60 HBV+syphilis crude OR", b.loc["HBV + syphilis", "crude_OR_95CI"], "2.96 (1.39-6.30)")
    check("whole HBV+syphilis HAV nat inf", a.loc["HBV + syphilis", "HAV_natural_infection"], "55 (29.6)")
    check("whole Neither HAV nat inf", a.loc["Neither", "HAV_natural_infection"], "10 (9.4)")
    check("whole HBV+syphilis crude OR", a.loc["HBV + syphilis", "crude_OR_95CI"], "4.03 (1.96-8.31)")
    # 年齢調整と、年齢の扱いを変えた感度分析（Supplementary Table S1B）
    adj_a = adj[adj["panel"].str.startswith("A.")].set_index("term")
    check("whole HBV+syphilis age-adj OR", adj_a.loc["HBV + syphilis", "aOR_95CI"], "3.48 (1.67-7.25)")
    check("whole P for trend (age-adj)", adj_a.loc["P for trend (age-adj)", "p"], "0.0001")
    rb = rob.set_index(["population", "age_term"])["aOR_95CI"]
    check("S1B whole quadratic", rb[("Whole cohort", "quadratic")], "3.55 (1.70-7.41)")
    check("S1B whole categorical", rb[("Whole cohort", "categorical (5 groups)")], "3.62 (1.73-7.57)")
    check("S1B <70 linear", rb[("Aged <70", "linear")], "3.46 (1.66-7.23)")
    check("S1B <60 linear", rb[("Aged <60", "linear")], "2.60 (1.21-5.59)")
    check("S1B <60 quadratic", rb[("Aged <60", "quadratic")], "3.19 (1.44-7.10)")

    print(f"\n[12] → {NUM_DIR / 'table2_hav_by_hbv_syphilis.csv'}")
    print(f"[12] → {NUM_DIR / 'table2_adjusted_models.csv'}")
    if FAILURES:
        print("\n[12] ✗ 確定値と不一致:")
        for f in FAILURES:
            print("   -", f)
        sys.exit(1)
    print("\n[12] ✓ Table 2 を確定値どおり構築（Supple Table 1B と整合）")


if __name__ == "__main__":
    main()
