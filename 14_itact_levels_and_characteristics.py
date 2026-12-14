"""
14: iTACT-HBcrAg 陽性者の測定値の要約と、陽性・陰性の背景の比較（Results の本文）。

  (1) 陽性 19 例の iTACT-HBcrAg の範囲
  (2) 陽性のうち HBsAg 陽性（従来法）15 例の iTACT-HBcrAg 中央値 (IQR) と HBsAg の範囲
  (3) 検査した 264 例を陽性 19 / 陰性 245 に分け、年齢・CD4・ALT を Mann-Whitney U で比較

陽性例が少なく、19 例中 15 例が HBsAg 陽性なので、(3) は探索的な比較。多重比較の補正はしない。
四分位は pandas 既定の線形補間。

出力:
  analysis/output/numbers/itact_levels.csv
  analysis/output/numbers/itact_pos_vs_neg.csv
"""

import sys

import pandas as pd
from scipy.stats import mannwhitneyu

from config import EXPECTED, NUM_DIR, OUT

FAILURES = []

# 本文の値。データから出した値と照合する。
EXPECTED_LEVELS = {
    "iTACT range, positive (n=19)": "2.2–7.1",
    "iTACT median (IQR), HBsAg-positive (n=15)": "4.00 (2.80–4.55)",
    "HBsAg range, HBsAg-positive (n=15)": "0.13–68856.01",
}
EXPECTED_COMPARISON = {          # 陽性の中央値, 陰性の中央値, P
    "Age, years": ("54", "52", "0.29"),
    "CD4 count, cells/uL": ("560", "589", "0.81"),
    "ALT, U/L": ("20", "22", "0.99"),
}


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:44s} got={str(got):<22} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")
    tested = df[df["iTACT_tested"] == 1]
    pos = tested[tested["iTACT_positive"] == 1]
    neg = tested[tested["iTACT_positive"] == 0]
    check("tested", len(tested), EXPECTED["iTACT_tested"])
    check("positive", len(pos), EXPECTED["iTACT_positive"])
    check("negative", len(neg), EXPECTED["iTACT_negative"])

    # ---------------------------------------------------------- (1)(2) 測定値の要約
    print("\n[14] iTACT-HBcrAg の測定値")
    lv = pd.to_numeric(pos["iTACT_HBcrAg_logU"], errors="coerce")
    sag_pos = pos[pos["HBsAg_pos"] == 1]
    check("HBsAg-positive among positive", len(sag_pos), EXPECTED["itact_HBsAg_pos_conventional"])
    lv_s = pd.to_numeric(sag_pos["iTACT_HBcrAg_logU"], errors="coerce")
    sag = pd.to_numeric(sag_pos["HBsAg"], errors="coerce")
    levels = {
        "iTACT range, positive (n=19)": f"{lv.min():.1f}–{lv.max():.1f}",
        "iTACT median (IQR), HBsAg-positive (n=15)":
            # 第3四分位がちょうど 4.55 になり、小数1桁では丸めが環境に左右されるので2桁で出す
            f"{lv_s.median():.2f} ({lv_s.quantile(.25):.2f}–{lv_s.quantile(.75):.2f})",
        "HBsAg range, HBsAg-positive (n=15)": f"{sag.min():.2f}–{sag.max():.2f}",
    }
    for k, v in levels.items():
        check(k, v, EXPECTED_LEVELS[k])
    pd.DataFrame(levels.items(), columns=["item", "value"]).to_csv(
        NUM_DIR / "itact_levels.csv", index=False, encoding="utf-8-sig")

    # ---------------------------------------------------------- (3) 陽性 vs 陰性
    print("\n[14] iTACT-HBcrAg 陽性 vs 陰性（Mann-Whitney U、両側）")
    rows = []
    for label, col in [("Age, years", "年齢"), ("CD4 count, cells/uL", "CD4"), ("ALT, U/L", "ALT")]:
        a = pd.to_numeric(pos[col], errors="coerce").dropna()
        b = pd.to_numeric(neg[col], errors="coerce").dropna()
        p = mannwhitneyu(a, b, alternative="two-sided").pvalue
        got = (f"{a.median():.0f}", f"{b.median():.0f}", f"{p:.2f}")
        rows.append({"Characteristic": label, "n_positive": len(a), "n_negative": len(b),
                     "positive, median (IQR)": f"{a.median():.0f} ({a.quantile(.25):.0f}–{a.quantile(.75):.0f})",
                     "negative, median (IQR)": f"{b.median():.0f} ({b.quantile(.25):.0f}–{b.quantile(.75):.0f})",
                     "P": round(p, 3)})
        check(label, got, EXPECTED_COMPARISON[label])
    t = pd.DataFrame(rows)
    t.to_csv(NUM_DIR / "itact_pos_vs_neg.csv", index=False, encoding="utf-8-sig")
    print(t.to_string(index=False))

    if FAILURES:
        print("\n[14] ✗ 検証に失敗:", file=sys.stderr)
        for f in FAILURES:
            print("   -", f, file=sys.stderr)
        return 1
    print("\n[14] ✓ 全項目が確定値と一致")
    return 0


if __name__ == "__main__":
    sys.exit(main())
