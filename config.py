"""
共通設定：パス・閾値・検証用の既知値・BMC図体裁。

このファイルが解析全体の Single Source of Truth。
閾値や分母を変えるときは **ここだけ** を触る。
"""

from pathlib import Path

# ---------------------------------------------------------------- paths
ROOT = Path(__file__).resolve().parent.parent   # PWH肝炎論文/
OUT = ROOT / "analysis" / "output"
FIG_DIR = OUT / "figures"
NUM_DIR = OUT / "numbers"

# 入力（正典）
MASTER_CSV = ROOT / "MSM-PWH_master_merged.csv"   # N=474 クリーン済みマスター
DEDUP_CSV = ROOT / "MSM-PWH_dedup_full.csv"       # FileMaker 生エクスポート（N=475、検証用）

# 2026-07-16 追加。これで iTACT の検査実施フラグがデータから導けるようになった。
MSM_ALL_XLSX = ROOT / "MSM全体.xlsx"                        # 生エクスポート（476行）
ITACT_POS_XLSX = ROOT / "iTACT-HBcrAg陽性者.xlsx"            # = 論文 Table 2（Patient No.1-19、IMSID無し）
ITACT_UNTESTED_XLSX = ROOT / "iTACT-HBcrAg未測定者１０人.xlsx"  # anti-HBc+ だが iTACT 未測定の10名（IMSID有り）
ITACT_MAP_CSV = OUT / "itact_table2_imsid_map.csv"          # Table2 No. ↔ IMSID 対応（07 が生成）

# HAVワクチン歴の原本（文字色で符号化）。未配置なら 00_ をスキップ。
HAV_XLSX = ROOT / "HAV抗体価とワクチン歴用.xlsx"
HAV_DERIVED_CSV = OUT / "hav_vaccine_history_derived.csv"

for _d in (OUT, FIG_DIR, NUM_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- 閾値
# anti-HBc は「>1.0」ではなく「>=1.0」が実解析の定義
# （ちょうど 1.0 の境界例が存在する）。Methods もこの表記に修正すること。
THRESHOLDS = {
    "antiHAV_IgG": (">", 1.0),
    "HBsAg":       (">", 0.05),
    "antiHBs":     (">", 10.0),
    "antiHBc":     (">=", 1.0),   # ★ Methods 要修正ポイント
    "antiHCV":     (">", 1.0),
    "TPHA":        (">", 10.0),
}

# ---------------------------------------------------------------- クリーニング仕様
CLEANING = {
    "dedup": "1名が2回受診で2行 → 早い受診日の行を採用して1件化",
    "blank_row": "ID・検査値がすべて空の行を1件除外",
    "hbsag_anti_hbc_neg": "HBsAg+/anti-HBc− の3例は HBV感染歴あり かつ 慢性HBV に算入",
    "N": 474,
}

# ---------------------------------------------------------------- 検証用の既知値
# 独立に実施した集計で確定した値。
# パイプラインがこれを再現できなければ ERROR で停止する。
EXPECTED = {
    "N": 474,
    "antiHAV_pos": 230,
    "antiHBc_pos": 274,
    "HBsAg_pos": 20,          # コホート全体の HBsAg 陽性者数（20/474 = 4.2%）
    "HBV_evidence": 277,
    "antiHCV_pos": 32,
    "TPHA_pos": 277,
    "isolated_antiHBc": 34,   # ← 論文 35 ではなく 34
    "HAV_infection": 93,      # 青字＝自然感染
    "HAV_vaccinated": 148,    # 赤字＝ワクチン接種
    "HAV_none": 233,
    # iTACT-HBcrAg の検査対象プールは anti-HBc 陽性者。
    #   anti-HBc+ 274 − 未測定 10 = 検査実施 264 → 陰性 245
    # これらはすべて未測定者リストからデータとして導出し、定数として手入力していない。
    "iTACT_untested": 10,
    "iTACT_tested": 264,
    "iTACT_negative": 245,
    "iTACT_positive": 19,
    # Venn（3集合：HAV自然感染93 / HBV277 / 梅毒277）
    "venn_triple": 55,
    "venn_HBV_syphilis": 131,
    "venn_HAV_syphilis": 15,
    "venn_HAV_HBV": 13,
    "venn_HBV_only": 78,
    "venn_syphilis_only": 76,
    "venn_HAV_only": 10,
    "venn_none3": 96,
    "none4": 94,              # HCV も含めた真の none
    # iTACT+ 19例の内訳
    "itact_HBsAg_pos_conventional": 15,
    "itact_HBsAg_pos_incl_highsens": 16,
    "itact_antiHBs_pos": 2,
    "itact_isolated_antiHBc": 2,
    "itact_HBsAg_neg_conventional": 4,
    "genotype": {"A": 13, "C": 3, "unknown": 3},
}

# 高感度HBsAg のみ陽性（従来法では陰性）の症例。No.8 相当。
# master_merged では従来法 HBsAg=0 だが HBsAg陽性として扱う。
HIGHSENS_HBSAG_ONLY_ITACT_INDEX = 8   # iTACT+ 通し番号（1-origin）

# ---------------------------------------------------------------- BMC 図体裁
# https://link.springer.com/journal/12879/submission-guidelines
#   - width 85 mm (half page) / 170 mm (full page)
#   - max height 225 mm (図＋legend)
#   - 300 dpi at final size
#   - all fonts embedded / all lines > 0.25 pt
BMC = {
    "width_half_mm": 85.0,
    "width_full_mm": 170.0,
    "max_height_mm": 225.0,
    "dpi": 300,
    "min_linewidth_pt": 0.25,
    "formats": ("pdf", "tiff"),   # PDF=ベクタ, TIFF=LZW圧縮ラスタ
}

MM_PER_INCH = 25.4


def mm2in(mm: float) -> float:
    return mm / MM_PER_INCH
