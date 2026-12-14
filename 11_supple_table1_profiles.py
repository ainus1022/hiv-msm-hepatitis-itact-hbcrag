"""
11: Supplementary Table 1A / 1B — 感染プロファイル表。

2026-08-12 追加（共著者の指示）
--------------------------------
A. 旧 Table 3（Co-infection patterns, 全年齢 N=474）→ **Supplementary Table 1A**
   タイトル/脚注の "co-infection" は **"past or present infection"** に改める。
   PWH において anti-HBc 陽性の大半は既往感染、TPHA 陽性は治療済みを含む生涯曝露であり、
   「現在同時に活動性の感染がある」ことを含意する co-infection は不正確なため。
B. **Supplementary Table 1B — 60歳未満に限定した同じ表**（新規）。
   共著者の仮説：「60歳以上は HA-IgG が高い曝露世代なので、60歳未満に限れば
   HBV＋梅毒群の HAV 感染リスクがより純粋に見えるはず」。
   → 同じ集計に加え、HBV/梅毒の状態別に「HAV 自然感染」の頻度と Fisher 検定を出す。

集合の定義は 05（Venn）と同一：
  HAV = 自然感染のみ（ワクチン免疫は除外）／ HBV = HBsAg+ and/or anti-HBc+ ／ 梅毒 = TPHA+
  HCV = anti-HCV+

出力:
  analysis/output/numbers/supple_table1A_profiles_all.csv
  analysis/output/numbers/supple_table1B_profiles_under60.csv
  analysis/output/numbers/supple_table1B_hav_by_hbv_syphilis.csv
"""

import itertools
import sys

import pandas as pd
from scipy.stats import chi2_contingency, fisher_exact

from config import EXPECTED, NUM_DIR, OUT

AGE_CUTOFF = 60
MARKERS = ["HAV", "HBV", "HCV", "Syphilis"]

FAILURES = []


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:34s} got={str(got):<6} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


def flags_of(sub):
    return pd.DataFrame({
        "HAV": sub["HAV_infection"] == 1,      # 自然感染のみ
        "HBV": sub["HBV_evidence"] == 1,
        "HCV": sub["antiHCV_pos"] == 1,
        "Syphilis": sub["TPHA_pos"] == 1,
    }, index=sub.index)


def profile_table(sub, label):
    """感染プロファイル表（No infection / Single / Two / Three / Four ＋ 内訳）。"""
    n = len(sub)
    fl = flags_of(sub)
    cnt = fl.sum(axis=1)

    rows = [{"Infection profile": "No infection", "n": int((cnt == 0).sum()),
             "%": round(100 * (cnt == 0).mean(), 1)}]
    names = {1: "Single infection", 2: "Two infections", 3: "Three infections",
             4: "Four infections"}
    for k in (1, 2, 3, 4):
        idx = cnt == k
        rows.append({"Infection profile": names[k], "n": int(idx.sum()),
                     "%": round(100 * idx.mean(), 1)})
        for combo in itertools.combinations(MARKERS, k):
            m = idx.copy()
            for c in MARKERS:
                m &= (fl[c] == (c in combo))
            if m.sum() == 0:
                continue
            rows.append({"Infection profile": "  " + " + ".join(combo),
                         "n": int(m.sum()), "%": round(100 * m.sum() / n, 1)})

    t = pd.DataFrame(rows)
    print(f"\n[11] {label} (N = {n})")
    print(t.to_string(index=False))
    return t, n


def hav_by_hbv_syphilis(sub, label):
    """HBV / 梅毒の状態別に HAV 自然感染の頻度＋ Fisher 検定。"""
    fl = flags_of(sub)
    n = len(sub)
    cells = [
        ("HBV+ and syphilis+", fl.HBV & fl.Syphilis),
        ("HBV+ only", fl.HBV & ~fl.Syphilis),
        ("Syphilis+ only", ~fl.HBV & fl.Syphilis),
        ("Neither", ~fl.HBV & ~fl.Syphilis),
    ]
    rows = []
    for name, m in cells:
        hav = int((fl.HAV & m).sum())
        rows.append({"Group": name, "n": int(m.sum()), "HAV infection, n": hav,
                     "%": round(100 * hav / int(m.sum()), 1)})
    t = pd.DataFrame(rows)

    both, neither = rows[0], rows[3]
    or_bn, p_bn = fisher_exact([[both["HAV infection, n"], both["n"] - both["HAV infection, n"]],
                                [neither["HAV infection, n"], neither["n"] - neither["HAV infection, n"]]])
    others_n = sum(r["n"] for r in rows[1:])
    others_h = sum(r["HAV infection, n"] for r in rows[1:])
    or_bo, p_bo = fisher_exact([[both["HAV infection, n"], both["n"] - both["HAV infection, n"]],
                                [others_h, others_n - others_h]])
    chi2, p_chi, _, _ = chi2_contingency(
        [[r["HAV infection, n"], r["n"] - r["HAV infection, n"]] for r in rows])

    print(f"\n[11] {label} — naturally acquired HAV by HBV/syphilis status (N = {n})")
    print(t.to_string(index=False))
    print(f"     both vs neither : OR = {or_bn:.2f}, Fisher P = {p_bn:.4g}")
    print(f"     both vs others  : OR = {or_bo:.2f}, Fisher P = {p_bo:.4g}")
    print(f"     4 groups        : chi-square P = {p_chi:.4g}")

    t = pd.concat([t, pd.DataFrame([
        {"Group": "both vs neither: OR", "n": round(or_bn, 2), "HAV infection, n": None,
         "%": None, "P": round(p_bn, 5)},
        {"Group": "both vs others: OR", "n": round(or_bo, 2), "HAV infection, n": None,
         "%": None, "P": round(p_bo, 5)},
        {"Group": "4-group chi-square", "n": None, "HAV infection, n": None,
         "%": None, "P": round(p_chi, 5)},
    ])], ignore_index=True)
    return t


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")
    df["年齢"] = pd.to_numeric(df["年齢"], errors="coerce")
    if df["年齢"].isna().any():
        print("[11] ⚠ 年齢が欠測の行があります", file=sys.stderr)

    # ---------------------------------------------------- A: 全年齢
    t_all, n_all = profile_table(df, "Supplementary Table 1A (all ages)")
    t_all.to_csv(NUM_DIR / "supple_table1A_profiles_all.csv", index=False, encoding="utf-8-sig")

    print("\n[11] 1A を確定値と照合（旧 Table 3 / 数値再計算サマリー）")
    g = t_all.set_index("Infection profile")["n"]
    check("No infection", int(g["No infection"]), EXPECTED["none4"])
    check("Single infection", int(g["Single infection"]), 159)
    check("Two infections", int(g["Two infections"]), 149)
    check("Three infections", int(g["Three infections"]), 66)
    check("Four infections", int(g["Four infections"]), 6)
    check("  HBV + Syphilis", int(g["  HBV + Syphilis"]), 116)
    check("  HAV + HBV + Syphilis", int(g["  HAV + HBV + Syphilis"]), 49)
    check("合計", int(t_all[t_all["Infection profile"].isin(
        ["No infection", "Single infection", "Two infections",
         "Three infections", "Four infections"])]["n"].sum()), EXPECTED["N"])

    hav_by_hbv_syphilis(df, "All ages (reference)")

    # ---------------------------------------------------- B: 60歳未満
    sub = df[df["年齢"] < AGE_CUTOFF]
    t_u60, n_u60 = profile_table(sub, f"Supplementary Table 1B (age < {AGE_CUTOFF})")
    t_u60.to_csv(NUM_DIR / "supple_table1B_profiles_under60.csv",
                 index=False, encoding="utf-8-sig")

    t_hav = hav_by_hbv_syphilis(sub, f"Age < {AGE_CUTOFF}")
    t_hav.to_csv(NUM_DIR / "supple_table1B_hav_by_hbv_syphilis.csv",
                 index=False, encoding="utf-8-sig")

    print(f"\n[11] N: all = {n_all}, age<{AGE_CUTOFF} = {n_u60}, "
          f"age>={AGE_CUTOFF} = {n_all - n_u60}")

    if FAILURES:
        print("\n[11] ✗ 検証に失敗:", file=sys.stderr)
        for f_ in FAILURES:
            print("   -", f_, file=sys.stderr)
        return 1
    print("\n[11] ✓ 1A が旧 Table 3 の確定値と一致。1B を新規生成")
    return 0


if __name__ == "__main__":
    sys.exit(main())
