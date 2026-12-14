"""
02: 本文・Table・図が共有する数値をすべてここで計算して CSV に出す。

ここが出した数値以外を本文に書かない、という運用にすれば
「本文 475 / 図 474」のようなズレは構造的に起きなくなる。

出力（analysis/output/numbers/）
  table1_prevalence.csv        … Table 1（有病率）
  venn_counts.csv              … 3集合Venn の各領域
  dual_infections.csv          … 4マーカーのうち丁度2つ
  infection_count_profile.csv  … 感染数別の年齢・CD4
  table1_baseline.csv          … Table 1（年齢・ART 期間・CD4・CD8・CD4/CD8 比）
  text_counts.csv              … 本文にだけ出てくる件数
  key_numbers.json             … 本文差し込み用の全数値
"""

import json
import sys

import numpy as np
import pandas as pd

from config import EXPECTED, NUM_DIR, OUT

FAILURES = []

# Table 1 の背景項目（中央値 (IQR), 集計に使えた人数）。02 がデータから出した値と照合する。
EXPECTED_BASELINE = [
    ("51 (44–57)", 474),          # Age
    ("13 (10–17)", 430),          # Duration of ART
    ("591 (448–765)", 474),       # CD4
    ("722 (545–936)", 474),       # CD8
    ("0.86 (0.61–1.10)", 474),    # CD4/CD8 ratio
]
EXPECTED_TEXT = {
    "vaccinated and anti-HAV IgG positive": 137,
    "vaccinated but anti-HAV IgG negative": 11,
    "anti-HAV IgG negative (no detectable HAV immunity)": 244,
    "HBsAg positive among anti-HBc positive": 17,
    "HBsAg positive but anti-HBc negative": 3,
    "no serological evidence of HBV infection": 197,
    "anti-HBs positive among those without evidence of HBV": 75,
}


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:32s} got={str(got):<18} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


def med_iqr(s):
    s = pd.to_numeric(s, errors="coerce").dropna()
    return f"{s.median():.0f} ({s.quantile(.25):.0f}–{s.quantile(.75):.0f})"


def pct(n, d):
    return round(100.0 * n / d, 1)


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")
    N = len(df)
    print(f"[02] N = {N}")

    # 4マーカー（Venn/重複感染の定義）
    #   HAV は「自然感染（青字93）」で定義する。ワクチン免疫は感染に含めない。
    hav = df["HAV_infection"] == 1
    hbv = df["HBV_evidence"] == 1
    hcv = df["antiHCV_pos"] == 1
    syp = df["TPHA_pos"] == 1

    # ------------------------------------------------------- Table 1
    print("\n[02] Table 1（有病率）")
    rows = [
        ("Anti-HAV IgG positive", int(df["antiHAV_pos"].sum())),
        ("  HAV natural infection (no vaccination)", int(hav.sum())),
        ("  HAV vaccinated", int((df["HAV_status"] == "vaccinated").sum())),
        ("Evidence of HBV infection (HBsAg+ and/or anti-HBc+)", int(hbv.sum())),
        ("  HBsAg positive (chronic HBV)", int(df["HBsAg_pos"].sum())),
        ("  Anti-HBc positive", int(df["antiHBc_pos"].sum())),
        ("  Isolated anti-HBc", int(df["isolated_antiHBc"].sum())),
        ("Anti-HCV positive", int(hcv.sum())),
        ("TPHA positive", int(syp.sum())),
    ]
    t1 = pd.DataFrame(rows, columns=["Marker", "n"])
    t1["%"] = t1["n"].apply(lambda n: pct(n, N))
    t1["denominator"] = N
    t1.to_csv(NUM_DIR / "table1_prevalence.csv", index=False, encoding="utf-8-sig")
    print(t1.to_string(index=False))

    check("antiHAV_pos", int(df["antiHAV_pos"].sum()), EXPECTED["antiHAV_pos"])
    check("HBsAg_pos", int(df["HBsAg_pos"].sum()), EXPECTED["HBsAg_pos"])
    check("isolated_antiHBc", int(df["isolated_antiHBc"].sum()), EXPECTED["isolated_antiHBc"])

    # ------------------------------------------------------- Table 1（背景：中央値と四分位範囲）
    # 四分位は pandas 既定の線形補間。ART 期間は欠測があるため、集計に使えた人数も出す。
    print("\n[02] Table 1（背景）")
    base = []
    for label, col, nd in [("Age, years", "年齢", 0), ("Duration of ART, years", "治療期間yr", 0),
                           ("CD4 count, cells/uL", "CD4", 0), ("CD8 count, cells/uL", "CD8", 0),
                           ("CD4/CD8 ratio", "CD4_CD8_ratio", 2)]:
        s = pd.to_numeric(df[col], errors="coerce").dropna()
        base.append({"Characteristic": label, "n_available": len(s),
                     "median (IQR)": f"{s.median():.{nd}f} ({s.quantile(.25):.{nd}f}–{s.quantile(.75):.{nd}f})"})
    tb = pd.DataFrame(base)
    tb.to_csv(NUM_DIR / "table1_baseline.csv", index=False, encoding="utf-8-sig")
    print(tb.to_string(index=False))
    for r_, want in zip(base, EXPECTED_BASELINE):
        check(r_["Characteristic"], r_["median (IQR)"], want[0])
        check(r_["Characteristic"] + " n", r_["n_available"], want[1])

    # ------------------------------------------------------- 本文にだけ出てくる件数
    print("\n[02] 本文中の件数")
    vacc = df["HAV_status"] == "vaccinated"
    ahav = df["antiHAV_pos"] == 1
    hbc = df["antiHBc_pos"] == 1
    text_n = {
        "vaccinated and anti-HAV IgG positive": int((vacc & ahav).sum()),
        "vaccinated but anti-HAV IgG negative": int((vacc & ~ahav).sum()),
        "anti-HAV IgG negative (no detectable HAV immunity)": int((~ahav).sum()),
        "HBsAg positive among anti-HBc positive": int((hbc & (df["HBsAg_pos"] == 1)).sum()),
        "HBsAg positive but anti-HBc negative": int((~hbc & (df["HBsAg_pos"] == 1)).sum()),
        "no serological evidence of HBV infection": int((~hbv).sum()),
        "anti-HBs positive among those without evidence of HBV": int((~hbv & (df["antiHBs_pos"] == 1)).sum()),
    }
    for k_, v_ in text_n.items():
        check(k_[:32], v_, EXPECTED_TEXT[k_])
    pd.DataFrame(text_n.items(), columns=["item", "n"]).to_csv(
        NUM_DIR / "text_counts.csv", index=False, encoding="utf-8-sig")

    # ------------------------------------------------------- Venn（3集合）
    print("\n[02] 3集合Venn（HAV自然感染 / HBV / 梅毒）")
    venn = {
        "HAV+HBV+syphilis (triple)": int((hav & hbv & syp).sum()),
        "HBV+syphilis": int((~hav & hbv & syp).sum()),
        "HAV+syphilis": int((hav & ~hbv & syp).sum()),
        "HAV+HBV": int((hav & hbv & ~syp).sum()),
        "HBV only": int((~hav & hbv & ~syp).sum()),
        "syphilis only": int((~hav & ~hbv & syp).sum()),
        "HAV only": int((hav & ~hbv & ~syp).sum()),
        "none of 3": int((~hav & ~hbv & ~syp).sum()),
    }
    v = pd.DataFrame(venn.items(), columns=["region", "n"])
    v["%"] = v["n"].apply(lambda n: pct(n, N))
    v.to_csv(NUM_DIR / "venn_counts.csv", index=False, encoding="utf-8-sig")
    print(v.to_string(index=False))
    assert v["n"].sum() == N, "Venn 領域の合計が N と一致しません"

    check("venn triple", venn["HAV+HBV+syphilis (triple)"], EXPECTED["venn_triple"])
    check("venn HBV+syphilis", venn["HBV+syphilis"], EXPECTED["venn_HBV_syphilis"])
    check("venn HAV+syphilis", venn["HAV+syphilis"], EXPECTED["venn_HAV_syphilis"])
    check("venn HAV+HBV", venn["HAV+HBV"], EXPECTED["venn_HAV_HBV"])
    check("venn HBV only", venn["HBV only"], EXPECTED["venn_HBV_only"])
    check("venn syphilis only", venn["syphilis only"], EXPECTED["venn_syphilis_only"])
    check("venn HAV only", venn["HAV only"], EXPECTED["venn_HAV_only"])
    check("venn none of 3", venn["none of 3"], EXPECTED["venn_none3"])

    # HCV も含めた真の none
    none4 = int((~hav & ~hbv & ~hcv & ~syp).sum())
    check("none of 4 (incl. HCV)", none4, EXPECTED["none4"])
    print("  ※ 論文の『none 96』は3マーカーでの none。HCVを含めた真の none は 94。")

    # ------------------------------------------------------- Dual（丁度2つ）
    print("\n[02] Dual infection（4マーカーのうち丁度2つ）")
    markers = {"HAV": hav, "HBV": hbv, "HCV": hcv, "syphilis": syp}
    n_inf = sum(m.astype(int) for m in markers.values())
    dual_rows = []
    names = list(markers)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            mask = (n_inf == 2) & markers[a] & markers[b]
            if int(mask.sum()) > 0:
                dual_rows.append((f"{a}+{b}", int(mask.sum())))
    dual_rows.sort(key=lambda x: -x[1])
    d = pd.DataFrame(dual_rows, columns=["Dual infection (exactly 2 of 4)", "n"])
    d["% of N"] = d["n"].apply(lambda n: pct(n, N))
    d.to_csv(NUM_DIR / "dual_infections.csv", index=False, encoding="utf-8-sig")
    print(d.to_string(index=False))

    # ------------------------------------------------------- 感染数別プロファイル
    print("\n[02] 感染数別の属性")
    grp = pd.cut(n_inf, bins=[-1, 0, 1, 99], labels=["none (0)", "single (1)", "multiple (>=2)"])
    prof = []
    for g in ["none (0)", "single (1)", "multiple (>=2)"]:
        sub = df[grp == g]
        prof.append({
            "group": g,
            "n": len(sub),
            "age median (IQR)": med_iqr(sub["年齢"]),
            "CD4 median (IQR)": med_iqr(sub["CD4"]),
        })
    p = pd.DataFrame(prof)
    p.to_csv(NUM_DIR / "infection_count_profile.csv", index=False, encoding="utf-8-sig")
    print(p.to_string(index=False))
    check("none(0) n", int((grp == "none (0)").sum()), 94)
    check("single(1) n", int((grp == "single (1)").sum()), 159)
    check("multiple(>=2) n", int((grp == "multiple (>=2)").sum()), 221)

    # ------------------------------------------------------- iTACT
    print("\n[02] iTACT-HBcrAg")
    n_hbc = int(df["antiHBc_pos"].sum())
    n_pos = int(df["iTACT_positive"].sum())
    print(f"  anti-HBc+ = {n_hbc} / 検査実施 = {EXPECTED['iTACT_tested']} / 陽性 = {n_pos}")
    print(f"  陽性率 = {pct(n_pos, EXPECTED['iTACT_tested'])}% （分母は検査実施数 {EXPECTED['iTACT_tested']}）")

    # ------------------------------------------------------- 本文差し込み用 JSON
    key = {
        "N": N,
        "table1": {r["Marker"]: {"n": int(r["n"]), "pct": float(r["%"])} for _, r in t1.iterrows()},
        "venn": {k: {"n": v_, "pct": pct(v_, N)} for k, v_ in venn.items()},
        "none_of_4": {"n": none4, "pct": pct(none4, N)},
        "dual": {r[0]: r[1] for r in dual_rows},
        "table1_baseline": base,
        "text_counts": text_n,
        "infection_count_profile": prof,
        "itact": {
            "anti_HBc_positive": n_hbc,
            "tested": EXPECTED["iTACT_tested"],
            "positive": n_pos,
            "positivity_pct": pct(n_pos, EXPECTED["iTACT_tested"]),
        },
        "anti_HBc_threshold_note": "実解析は >=1.0（境界例あり）。Methods を '>=1.0' に修正のこと。",
    }
    with open(NUM_DIR / "key_numbers.json", "w", encoding="utf-8") as f:
        json.dump(key, f, ensure_ascii=False, indent=2)
    print(f"\n[02] → {NUM_DIR}/ に 7ファイル出力")

    if FAILURES:
        print("\n[02] ✗ 検証に失敗:", file=sys.stderr)
        for f_ in FAILURES:
            print("   -", f_, file=sys.stderr)
        return 1
    print("[02] ✓ 全項目が確定値と一致")
    return 0


if __name__ == "__main__":
    sys.exit(main())
