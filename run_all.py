"""
全ステップを順に実行する。どこかで検証に失敗したら、そこで止める。

    python run_all.py

「止まる」ことが重要。数字が確定値からズレたまま図だけ出てしまう事故を防ぐ。
分母や閾値を意図的に変えたときは config.EXPECTED も更新すること
（＝数値を変えるには、変えたと明示的に宣言しないといけない）。
"""

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

STEPS = [
    ("00_extract_hav_vaccine_history.py", "HAVワクチン歴を Excel 文字色から抽出", True),   # xlsx 無ければ skip
    ("01_derive_and_validate.py", "閾値からフラグ再導出＋確定値と照合", False),
    ("02_compute_numbers.py", "Table1（有病率・背景）・本文中の件数・Venn・dual・感染数別プロファイル", False),
    ("03_figure_patient_flow.py", "Figure 2A パネル: 患者フロー", False),
    ("05_figure_coinfection_venn.py", "Figure 1: 重複感染 Venn", False),
    ("06_table4_coinfection_burden.py", "Supple Table 1C: 感染数別 baseline ＋ Kruskal-Wallis", False),
    ("07_map_table2_to_imsid.py", "Table 2 の Patient No. → IMSID 同定", False),
    ("08_supple_figure1_antiHBc_and_itact.py", "Supple Figure 1 A/B/C: anti-HBc・HBsAg × iTACT", False),
    ("09_figure2B_itact_bands.py", "Figure 2B パネル: iTACT 陽性率の帯グラフ", False),
    ("11_supple_table1_profiles.py", "Supple Table 1A/1B: 感染プロファイル（全年齢 / 60歳未満）", False),
    ("12_table2_hav_by_hbv_syphilis.py", "Table 2・Supple Table 1B: HBV/梅毒パターン別のHAV自然感染（OR・年齢調整・傾向性・年齢の感度分析）", False),
    ("13_figure2_flow_and_bands.py", "Figure 2: A(フローチャート)＋B(帯グラフ) の合成", False),
    ("14_itact_levels_and_characteristics.py", "iTACT 陽性者の測定値の要約と、陽性・陰性の背景比較", False),
]

# 2026-08-12 図表番号の改訂（共著者）
#   Figure 1 = 重複感染 Venn（旧 Figure 2）      … 05
#   Figure 2 = 患者フローチャート（旧 Figure 1） … 03
#   Supplementary Figure 2 = A/B/C 統合（旧 Figure 3 ＝ 旧 Fig3 ＋ 旧 Fig4）… 08
#     ※ 2026-08-26: 本文 Figure 3 → Supplementary Figure 2 へ移動（共著者コメント）。本文図は Fig 1/2 のみ。
#   2026-08-28: 旧 Supple Fig 1（帯グラフ, 09）→ **Figure 2B**（13 が 03 と合成）。
#     これに伴い Supple Fig 2（08）→ **Supplementary Figure 1** に繰り上げ。
#   Supplementary Figure 1 = iTACT 陽性率の帯グラフ（旧・2円の模式図を差し替え）… 09
#   Supplementary Table 1A = 旧 Table 3 / 1B = 60歳未満（新規）… 11
#   Supplementary Table 1C = 旧 Supplementary Table 1（＝旧 Table 4）… 06


def main():
    failed = []
    for script, desc, optional in STEPS:
        print("\n" + "=" * 78)
        print(f"▶ {script}  —  {desc}")
        print("=" * 78)
        r = subprocess.run([sys.executable, str(HERE / script)], cwd=HERE)
        if r.returncode != 0:
            if optional:
                print(f"  (optional step '{script}' returned {r.returncode} — 続行)")
            else:
                failed.append(script)
                print(f"\n✗ {script} が失敗しました。ここで停止します。", file=sys.stderr)
                break

    print("\n" + "=" * 78)
    if failed:
        print("✗ 失敗:", ", ".join(failed))
        return 1
    print("✓ 全ステップ完了")
    print(f"  数値 → {HERE / 'output' / 'numbers'}")
    print(f"  図   → {HERE / 'output' / 'figures'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
