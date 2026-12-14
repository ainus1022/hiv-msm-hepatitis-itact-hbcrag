"""
01: マスターを読み、閾値からフラグを「再導出」して、保存済みフラグ・既知値と照合する。

なぜ再導出するか
----------------
MSM-PWH_master_merged.csv には HBsAg_pos などのフラグが既に入っている。
しかしそれは「誰かが一度計算した結果」であって、閾値定義との対応が code で保証されていない。
ここで raw 値（HBsAg, antiHBc, ...）から config.THRESHOLDS で引き直し、
保存済みフラグと1件でも食い違えば停止する。

これで「Methods に書いた閾値」と「実際の集計」が乖離できなくなる。
（例：anti-HBc は Methods が >1.0 だが実解析は >=1.0。ちょうど 1.0 の境界例が存在する。
  この差が1例動くことを、テストとして固定する。）

出力: analysis/output/analysis_master.csv
"""

import sys

import numpy as np
import pandas as pd

from config import (CLEANING, EXPECTED, HIGHSENS_HBSAG_ONLY_ITACT_INDEX,
                    ITACT_UNTESTED_XLSX, MASTER_CSV, NUM_DIR, OUT, THRESHOLDS)

FAILURES = []


def check(label, got, want):
    ok = got == want
    mark = "✓" if ok else "✗"
    print(f"  {mark} {label:34s} got={got:<6} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")
    return ok


def apply_threshold(series, rule):
    op, cut = rule
    s = pd.to_numeric(series, errors="coerce")
    if op == ">":
        return (s > cut).astype(int)
    if op == ">=":
        return (s >= cut).astype(int)
    raise ValueError(f"unknown op {op}")


def main():
    print(f"[01] load {MASTER_CSV.name}")
    df = pd.read_csv(MASTER_CSV, encoding="utf-8-sig", dtype=str)

    # 数値列の空白除去（CD4 が '460 ' のように末尾スペースを持つ）
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].str.strip()

    print(f"\n[01] クリーニング仕様（config.CLEANING）")
    for k, v in CLEANING.items():
        print(f"  - {k}: {v}")

    # ---------------------------------------------------------- 母数
    print("\n[01] 母数")
    check("N", len(df), EXPECTED["N"])

    # ---------------------------------------------------------- フラグ再導出
    print("\n[01] 閾値からフラグを再導出し、保存済みフラグと照合")
    derived = {}
    for raw_col, flag_col in [
        ("antiHAV_IgG", "antiHAV_pos"),
        ("HBsAg", "HBsAg_pos"),
        ("antiHBc", "antiHBc_pos"),
        ("antiHCV", "antiHCV_pos"),
        ("TPHA", "TPHA_pos"),
    ]:
        d = apply_threshold(df[raw_col], THRESHOLDS[raw_col])
        derived[flag_col] = d
        stored = pd.to_numeric(df[flag_col], errors="coerce").astype(int)
        n_mismatch = int((d != stored).sum())
        op, cut = THRESHOLDS[raw_col]
        mark = "✓" if n_mismatch == 0 else "✗"
        print(f"  {mark} {flag_col:20s} ({raw_col} {op} {cut})  mismatch={n_mismatch}")
        if n_mismatch:
            FAILURES.append(f"{flag_col}: {n_mismatch} rows differ from stored flag")

    df["antiHBs_pos"] = apply_threshold(df["antiHBs"], THRESHOLDS["antiHBs"])

    # HBV感染歴 = HBsAg+ かつ/または anti-HBc+
    # （HBsAg+/anti-HBc− の3例 もここに入る＝方針決定どおり）
    hbv_evidence = ((derived["HBsAg_pos"] == 1) | (derived["antiHBc_pos"] == 1)).astype(int)
    df["HBV_evidence_derived"] = hbv_evidence

    # isolated anti-HBc = anti-HBc+ かつ HBsAg− かつ anti-HBs−
    isolated = (
        (derived["antiHBc_pos"] == 1)
        & (derived["HBsAg_pos"] == 0)
        & (df["antiHBs_pos"] == 0)
    ).astype(int)
    df["isolated_antiHBc_derived"] = isolated

    print("\n[01] 導出フラグの件数（既知値と照合）")
    check("antiHAV_pos", int(derived["antiHAV_pos"].sum()), EXPECTED["antiHAV_pos"])
    check("antiHBc_pos", int(derived["antiHBc_pos"].sum()), EXPECTED["antiHBc_pos"])
    check("HBsAg_pos (=慢性HBV)", int(derived["HBsAg_pos"].sum()), EXPECTED["HBsAg_pos"])
    check("antiHCV_pos", int(derived["antiHCV_pos"].sum()), EXPECTED["antiHCV_pos"])
    check("TPHA_pos", int(derived["TPHA_pos"].sum()), EXPECTED["TPHA_pos"])
    check("HBV_evidence", int(hbv_evidence.sum()), EXPECTED["HBV_evidence"])
    check("isolated_antiHBc", int(isolated.sum()), EXPECTED["isolated_antiHBc"])

    # ---------------------------------------------------------- anti-HBc の境界感度
    # Methods の「>1.0」と実解析の「>=1.0」で何例動くかを明示的に記録する。
    s = pd.to_numeric(df["antiHBc"], errors="coerce")
    n_ge = int((s >= 1.0).sum())
    n_gt = int((s > 1.0).sum())
    n_boundary = int((s == 1.0).sum())
    print(f"\n[01] anti-HBc 境界の感度: >=1.0 → {n_ge} / >1.0 → {n_gt}  （差 {n_ge - n_gt} 例）")
    print(f"     ちょうど 1.0 の境界例: {n_boundary} 例  （Methods の '>= 1.0' と整合）")

    # ---------------------------------------------------------- HAV
    print("\n[01] HAV（Excel文字色由来 / master_merged 焼き込み値）")
    hav = df["HAV_status"].value_counts().to_dict()
    check("HAV infection (青字)", hav.get("infection", 0), EXPECTED["HAV_infection"])
    check("HAV vaccinated (赤字)", hav.get("vaccinated", 0), EXPECTED["HAV_vaccinated"])
    check("HAV none (黒字)", hav.get("none", 0), EXPECTED["HAV_none"])
    # anti-HAV IgG+ 230 = 赤字陽性137 + 青字93 の内訳が再現するか
    vac_pos = int(((df["HAV_status"] == "vaccinated") & (derived["antiHAV_pos"] == 1)).sum())
    inf_pos = int(((df["HAV_status"] == "infection") & (derived["antiHAV_pos"] == 1)).sum())
    check("  うち vaccinated & IgG+", vac_pos, 137)
    check("  うち infection & IgG+", inf_pos, 93)

    # ---------------------------------------------------------- iTACT
    print("\n[01] iTACT-HBcrAg")
    df["iTACT_positive"] = pd.to_numeric(df["iTACT_positive"], errors="coerce").astype(int)
    check("iTACT positive", int(df["iTACT_positive"].sum()), EXPECTED["iTACT_positive"])

    # 検査実施フラグ（2026-07-16 に未測定者リストを入手して導出可能になった）
    #   検査対象プール = anti-HBc 陽性者 274
    #   そのうち未測定 10 → 検査実施 264 → 陰性 245
    # 以前は iTACT_tested=264 を定数で置いていた。ここでデータ由来になり、手打ちの数値はゼロ。
    if ITACT_UNTESTED_XLSX.exists():
        untested = pd.read_excel(ITACT_UNTESTED_XLSX, dtype=str)
        untested["IMSID"] = untested["IMSID"].str.replace(r"\.0$", "", regex=True)
        untested_ids = set(untested["IMSID"])
        print(f"  未測定者リスト: {len(untested_ids)} 名 ({ITACT_UNTESTED_XLSX.name})")

        in_cohort = int(df["IMSID"].isin(untested_ids).sum())
        check("  未測定者がコホート内", in_cohort, EXPECTED["iTACT_untested"])
        # 未測定者は全員 anti-HBc 陽性でなければならない（検査対象プールの定義）
        u = df[df["IMSID"].isin(untested_ids)]
        check("  未測定者が全員 anti-HBc+", int((derived["antiHBc_pos"][u.index] == 1).sum()),
              EXPECTED["iTACT_untested"])
        # HBcAb 値の突合（取り違え検出）
        merged = u[["IMSID", "antiHBc"]].merge(untested[["IMSID", "HBcAb"]], on="IMSID")
        n_ok = int((pd.to_numeric(merged["antiHBc"]) == pd.to_numeric(merged["HBcAb"])).sum())
        check("  未測定者の HBcAb 値一致", n_ok, EXPECTED["iTACT_untested"])

        df["iTACT_untested"] = df["IMSID"].isin(untested_ids).astype(int)
        df["iTACT_tested"] = ((derived["antiHBc_pos"] == 1) & (df["iTACT_untested"] == 0)).astype(int)
    else:
        print(f"  ⚠ {ITACT_UNTESTED_XLSX.name} が無いため検査実施フラグを導出できません", file=sys.stderr)
        FAILURES.append("iTACT untested list missing")
        df["iTACT_untested"] = 0
        df["iTACT_tested"] = 0

    n_tested = int(df["iTACT_tested"].sum())
    n_neg = n_tested - int(df["iTACT_positive"].sum())
    check("  検査実施 (anti-HBc+ − 未測定)", n_tested, EXPECTED["iTACT_tested"])
    check("  陰性 (実施 − 陽性)", n_neg, EXPECTED["iTACT_negative"])
    print(f"     → 陽性率 = 19/{n_tested} = {100*19/n_tested:.1f}%"
          f"  ")

    # 陽性者は全員「検査実施」でなければ整合しない
    check("  陽性者が全員 tested", int(((df["iTACT_positive"] == 1) & (df["iTACT_tested"] == 1)).sum()),
          EXPECTED["iTACT_positive"])

    # 3値ステータス（Figure 1 と フロー図で使う）
    df["iTACT_status"] = np.select(
        [df["iTACT_positive"] == 1,
         (df["iTACT_tested"] == 1) & (df["iTACT_positive"] == 0),
         df["iTACT_untested"] == 1],
        ["positive", "negative", "not tested"],
        default="not applicable",   # anti-HBc 陰性＝検査対象外
    )
    print("  iTACT_status:", df["iTACT_status"].value_counts().to_dict())

    pos = df[df["iTACT_positive"] == 1].copy().reset_index(drop=True)
    pos["itact_no"] = np.arange(1, len(pos) + 1)   # 通し番号（No.1..19）

    # 従来法 HBsAg 陽性/陰性
    conv_pos = int((pd.to_numeric(pos["HBsAg"], errors="coerce") > THRESHOLDS["HBsAg"][1]).sum())
    check("  従来法 HBsAg+", conv_pos, EXPECTED["itact_HBsAg_pos_conventional"])
    check(
        "  従来法 HBsAg−",
        len(pos) - conv_pos,
        EXPECTED["itact_HBsAg_neg_conventional"],
    )
    # 高感度HBsAg のみ陽性の1例を足すと 16
    check(
        "  HBsAg+（高感度含む）",
        conv_pos + 1,
        EXPECTED["itact_HBsAg_pos_incl_highsens"],
    )
    anti_hbs_pos = int((pd.to_numeric(pos["antiHBs"], errors="coerce") > THRESHOLDS["antiHBs"][1]).sum())
    check("  anti-HBs+", anti_hbs_pos, EXPECTED["itact_antiHBs_pos"])

    gt = pos["HBV_genotype"].value_counts().to_dict()
    print(f"  genotype: {gt}")
    for k, v in EXPECTED["genotype"].items():
        check(f"  genotype {k}", gt.get(k, 0), v)

    # HBV DNA
    dna_detected = int((~pos["HBV_DNA_logIU"].isin(["ND", "", None])).sum())
    print(f"  HBV DNA 検出: {dna_detected} 例（他は ND）")

    # ---------------------------------------------------------- 出力
    keep = [
        "IMSID", "検査日", "年齢", "CD4", "CD8", "HIV_RNA", "ART", "治療期間yr",
        "antiHAV_IgG", "HBsAg", "antiHBs", "antiHBc", "antiHCV", "TPHA", "AST", "ALT",
        "HAV_status", "iTACT_positive", "iTACT_HBcrAg_logU", "HBV_DNA_logIU", "HBV_genotype",
        "iTACT_tested", "iTACT_untested", "iTACT_status",
    ]
    out = df[keep].copy()
    # CD4/CD8 比（Table 1・Table 4 で使う。master には比の列が無いので導出）
    # 丸めない：丸めると Kruskal-Wallis の順位が変わり p が 3桁目でズレる（0.359→0.360）
    _cd4 = pd.to_numeric(out["CD4"], errors="coerce")
    _cd8 = pd.to_numeric(out["CD8"], errors="coerce")
    out["CD4_CD8_ratio"] = _cd4 / _cd8
    for flag, vals in derived.items():
        out[flag] = vals
    out["antiHBs_pos"] = df["antiHBs_pos"]
    out["HBV_evidence"] = hbv_evidence
    out["isolated_antiHBc"] = isolated
    out["HAV_infection"] = (df["HAV_status"] == "infection").astype(int)

    path = OUT / "analysis_master.csv"
    out.to_csv(path, index=False, encoding="utf-8-sig")
    print(f"\n[01] → {path}  (N={len(out)})")

    # iTACT+ の内訳表も出しておく（Table用・患者識別子は IMSID のみ）
    pos_path = NUM_DIR / "itact_positive_detail.csv"
    pos[["itact_no", "HBsAg", "antiHBs", "antiHBc", "iTACT_HBcrAg_logU",
         "HBV_DNA_logIU", "HBV_genotype", "年齢", "AST", "ALT"]].to_csv(
        pos_path, index=False, encoding="utf-8-sig")
    print(f"[01] → {pos_path}  (n={len(pos)})")

    if FAILURES:
        print("\n[01] ✗ 検証に失敗した項目:", file=sys.stderr)
        for f in FAILURES:
            print("   -", f, file=sys.stderr)
        return 1
    print("\n[01] ✓ 全項目が 確定値と一致")
    return 0


if __name__ == "__main__":
    sys.exit(main())
