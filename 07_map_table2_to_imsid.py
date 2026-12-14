"""
07: 論文 Table 2（iTACT-HBcrAg 陽性19例）の Patient No. を IMSID に同定する。

背景
----
`iTACT-HBcrAg陽性者.xlsx` は論文 Table 2 そのものだが IMSID が落とされている。
一方 `MSM全体.xlsx` は IMSID 付きの生エクスポート。両者を数値パターンで突き合わせる。

同定キー
--------
**血清3項目（HBsAg / HBs-Ab / HBc-Ab）＋ Age** で 19例すべてが一意に決まる。

AST/ALT・CD4 は同定キーに使わない。理由は2つ：
  1. Table 2 は **iTACT 測定時点** の値であり、コホート検査日とは時点が違う
     （論文 Table 2 の脚注に時点の明記あり＝仕様どおり。エラーではない）
  2. この xlsx は論文 Table 2 を**手で転記**したものであり、転記ミスが混入しうる
     （実例：No.8 の AST/ALT は xlsx 上 "150/15" だが、論文の正しい値は **15/10**）

したがって下の「時点の一致状況」は *参考情報* であって、不一致は異常を意味しない。

検証
----
同定した19 IMSID が master_merged の iTACT_positive=1 の19例と一致するかを確認する
（独立な2経路が同じ集合に到達する＝相互検証）。

出力: analysis/output/itact_table2_imsid_map.csv
"""

import sys

import numpy as np
import pandas as pd

from config import (EXPECTED, ITACT_MAP_CSV, ITACT_POS_XLSX, MSM_ALL_XLSX,
                    NUM_DIR, OUT)

FAILURES = []


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:32s} got={str(got):<8} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


def load_msm_all():
    m = pd.read_excel(MSM_ALL_XLSX)
    m["IMSID"] = m["IMSID"].astype(str).str.replace(r"\.0$", "", regex=True)
    # 年齢列が2つあり、1つ目は #REF!。実値は '年齢(20231231).1'
    m["Age"] = pd.to_numeric(m["年齢(20231231).1"], errors="coerce")
    m["検査日"] = pd.to_datetime(m["検査日"], errors="coerce")
    # クリーニング: 空白行除去 ＋ ID900 重複は早い受診日を採用（config.CLEANING と同一方針）
    m = m[(m["IMSID"].notna()) & (m["IMSID"] != "nan")]
    m = m.sort_values("検査日").drop_duplicates(subset="IMSID", keep="first")
    for src, dst in [("HBｓAg", "HBsAg"), ("HBｓAb", "HBsAb"), ("HBｃAb", "HBcAb"),
                     ("CD4数", "CD4"), ("GOT", "AST"), ("GPT", "ALT")]:
        m[dst] = pd.to_numeric(m[src], errors="coerce")
    return m


def load_table2():
    t2 = pd.read_excel(ITACT_POS_XLSX, skiprows=3, header=None)
    t2.columns = ["PatientNo", "Age", "iTACT_logU", "HBsAg", "HBsAb", "HBcAb",
                  "HBV_DNA", "genotype", "AST_ALT", "Treatment", "CD4"]
    t2 = t2.dropna(subset=["PatientNo"]).copy()
    t2["PatientNo"] = t2["PatientNo"].astype(int)
    t2[["AST", "ALT"]] = t2["AST_ALT"].str.split("/", expand=True).apply(
        pd.to_numeric, errors="coerce")
    return t2


def main():
    for p in (MSM_ALL_XLSX, ITACT_POS_XLSX):
        if not p.exists():
            print(f"[07] SKIP: {p.name} が見つかりません", file=sys.stderr)
            return 0

    m = load_msm_all()
    t2 = load_table2()
    print(f"[07] MSM全体 clean N = {len(m)} / Table 2 n = {len(t2)}")
    check("MSM全体 N", len(m), EXPECTED["N"])
    check("Table 2 n", len(t2), EXPECTED["iTACT_positive"])

    print("\n[07] 血清3項目＋Age で同定")
    rows = []
    for _, r in t2.iterrows():
        cand = m[(m["Age"] == r["Age"])
                 & np.isclose(m["HBsAg"], r["HBsAg"], atol=0.005)
                 & np.isclose(m["HBsAb"], r["HBsAb"], atol=0.005)
                 & np.isclose(m["HBcAb"], r["HBcAb"], atol=0.005)]
        if len(cand) != 1:
            FAILURES.append(f"Table2 No.{r['PatientNo']}: {len(cand)} 件マッチ（一意でない）")
            rows.append({"table2_no": r["PatientNo"], "IMSID": None, "n_match": len(cand)})
            continue
        c = cand.iloc[0]
        rows.append({
            "table2_no": int(r["PatientNo"]),
            "IMSID": c["IMSID"],
            "n_match": 1,
            "iTACT_logU": r["iTACT_logU"],
            "genotype": r["genotype"],
            "HBV_DNA": r["HBV_DNA"],
            # 時点の不一致を可視化するため両方を残す
            "CD4_table2": r["CD4"], "CD4_cohort": c["CD4"],
            "CD4_match": bool(r["CD4"] == c["CD4"]),
            "AST_table2": r["AST"], "AST_cohort": c["AST"],
            "ALT_table2": r["ALT"], "ALT_cohort": c["ALT"],
            "ASTALT_match": bool((r["AST"] == c["AST"]) and (r["ALT"] == c["ALT"])),
            "cohort_visit_date": c["検査日"].date() if pd.notna(c["検査日"]) else None,
        })
    mp = pd.DataFrame(rows)
    check("一意に同定できた件数", int((mp["n_match"] == 1).sum()), EXPECTED["iTACT_positive"])

    # ------------------------------------------------- 相互検証
    print("\n[07] master_merged の陽性フラグとの相互検証")
    master = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig", dtype=str)
    flagged = set(master.loc[master["iTACT_positive"] == "1", "IMSID"])
    matched = set(mp.loc[mp["n_match"] == 1, "IMSID"].dropna())
    check("同定した集合の大きさ", len(matched), EXPECTED["iTACT_positive"])
    same = matched == flagged
    print(f"  {'✓' if same else '✗'} 独立2経路が同一集合に到達  {same}")
    if not same:
        FAILURES.append(f"集合が不一致: {matched ^ flagged}")

    # ------------------------------------------------- 時点の一致状況（参考情報）
    n_cd4 = int(mp["CD4_match"].sum())
    n_lft = int(mp["ASTALT_match"].sum())
    print("\n[07] Table 2 と コホート検査日 の値の一致状況（参考）")
    print(f"  血清 (HBsAg/HBs-Ab/HBc-Ab) : 19/19 一致 ← 同定キーに使用")
    print(f"  CD4                        : {n_cd4}/19 一致")
    print(f"  AST/ALT                    : {n_lft}/19 一致")
    print("  → 不一致は異常ではない。Table 2 は iTACT 測定時点の値で、")
    print("     コホート検査日とは時点が違う（論文 Table 2 脚注に明記済み＝仕様どおり）。")
    print("     加えて本 xlsx は論文からの手転記のため転記ミスも混じりうる")
    print("     （既知: No.8 の AST/ALT は xlsx '150/15' → 論文の正は '15/10'）。")
    print("  ⚠ したがって Table 2 の AST/ALT・CD4 は本パイプラインの検証対象にしない。")
    print("     同定は血清3項目＋Age のみに依存しており、この転記ミスの影響を受けない。")

    mp.to_csv(ITACT_MAP_CSV, index=False, encoding="utf-8-sig")
    print(f"\n[07] → {ITACT_MAP_CSV}")

    if FAILURES:
        print("\n[07] ✗ 検証に失敗:", file=sys.stderr)
        for f_ in FAILURES:
            print("   -", f_, file=sys.stderr)
        return 1
    print("[07] ✓ Table 2 の19例を IMSID に一意同定・master_merged と一致")
    return 0


if __name__ == "__main__":
    sys.exit(main())
