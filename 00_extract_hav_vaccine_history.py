"""
00: HAVワクチン歴を Excel の「文字色」から抽出して1列にする。

背景
----
`HAV抗体価とワクチン歴用.xlsx` では、ワクチン歴がセルの塗りつぶしではなく
**数字（文字）の色** で符号化されている：

    青字 (ARGB FF0070C0) → 記録のある自然HAV感染歴   … 期待 93
    赤字 (ARGB FFFF0000) → HAVワクチン接種            … 期待 148
    黒字 / 色指定なし    → 感染歴・接種歴なし          … 期待 233

この「色 → 変数」の変換を機械可読にし、自然感染の定義を再現可能にする。

使い方
------
    python 00_extract_hav_vaccine_history.py --inspect   # 色の分布だけ見る（マッピング確認用）
    python 00_extract_hav_vaccine_history.py             # 抽出して CSV 出力＋既知値と照合

xlsx が未配置ならスキップする（01 以降は master_merged の HAV_status を使うため動く）。
"""

import argparse
import sys
from collections import Counter

import pandas as pd

from config import EXPECTED, HAV_DERIVED_CSV, HAV_XLSX

# ARGB → 意味。openpyxl は 'FF0070C0' 形式（先頭2桁 = alpha）で返す。
COLOR_MAP = {
    "FF0070C0": "infection",    # 青字
    "0070C0":   "infection",
    "FFFF0000": "vaccinated",   # 赤字
    "FF0000":   "vaccinated",
}
DEFAULT_LABEL = "none"          # 黒字・色指定なし


def _argb(cell):
    """セルの文字色を ARGB 文字列で返す。取得できなければ None。"""
    font = cell.font
    if font is None or font.color is None:
        return None
    color = font.color
    # theme/indexed 指定だと rgb が None になる。その場合は判別不能として返す。
    rgb = getattr(color, "rgb", None)
    if isinstance(rgb, str):
        return rgb.upper()
    return None


def _find_id_column(ws, header_row=1):
    """IMSID らしき列を探す。"""
    for cell in ws[header_row]:
        if cell.value and "ID" in str(cell.value).upper():
            return cell.column
    return 1  # 見つからなければ A 列


def load_cells(path):
    from openpyxl import load_workbook

    # 文字色が要るので data_only=False（書式を保持して読む）
    wb = load_workbook(path, data_only=False)
    ws = wb.active
    id_col = _find_id_column(ws)

    records = []
    for row in ws.iter_rows(min_row=2):
        id_cell = row[id_col - 1]
        if id_cell.value is None or str(id_cell.value).strip() == "":
            continue
        # 抗体価が入っている数値セルのうち、色が付いている最初のものを採用。
        # （色は抗体価の数字に乗っている＝メモの記載どおり）
        for cell in row:
            if cell is id_cell:
                continue
            if not isinstance(cell.value, (int, float)):
                continue
            records.append(
                {
                    "IMSID": str(id_cell.value).strip(),
                    "value": cell.value,
                    "argb": _argb(cell),
                    "col": cell.column_letter,
                }
            )
            break
    return records


def inspect(records):
    print(f"抽出セル数: {len(records)}")
    print("\n--- 文字色(ARGB)の分布 ---")
    for argb, n in Counter(r["argb"] for r in records).most_common():
        label = COLOR_MAP.get(argb, DEFAULT_LABEL if argb in (None, "FF000000", "000000") else "??? 未マップ")
        print(f"  {str(argb):12s}  n={n:4d}   → {label}")
    print("\n--- 参照した列 ---")
    print("  ", dict(Counter(r["col"] for r in records)))
    print(
        "\n期待値（独立集計による確定値）: "
        f"infection={EXPECTED['HAV_infection']} / vaccinated={EXPECTED['HAV_vaccinated']} / none={EXPECTED['HAV_none']}"
    )
    unmapped = {r["argb"] for r in records} - set(COLOR_MAP) - {None, "FF000000", "000000"}
    if unmapped:
        print(f"\n⚠ 未マップの色があります: {sorted(unmapped)}")
        print("  COLOR_MAP に追加してから本実行してください。")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inspect", action="store_true", help="色分布を表示するだけ（CSV を書かない）")
    ap.add_argument("--no-validate", action="store_true", help="既知値との照合をスキップ")
    args = ap.parse_args()

    if not HAV_XLSX.exists():
        print(f"[00] SKIP: {HAV_XLSX.name} が見つかりません。")
        print("     → HAV抗体価とワクチン歴用.xlsx をプロジェクト直下に置くと、色→変数の抽出を再現できます。")
        print("     → 未配置の間は master_merged.csv の HAV_status（既に焼き込み済み）を使用します。")
        return 0

    records = load_cells(HAV_XLSX)

    if args.inspect:
        inspect(records)
        return 0

    df = pd.DataFrame(records)
    df["HAV_status_from_color"] = df["argb"].map(COLOR_MAP).fillna(DEFAULT_LABEL)

    # 同一 ID が複数行ある場合は先頭を採用（01 側の dedup 方針と揃える）
    df = df.drop_duplicates(subset="IMSID", keep="first")

    counts = df["HAV_status_from_color"].value_counts().to_dict()
    print("[00] 抽出結果:", counts)

    if not args.no_validate:
        want = {
            "infection": EXPECTED["HAV_infection"],
            "vaccinated": EXPECTED["HAV_vaccinated"],
            "none": EXPECTED["HAV_none"],
        }
        bad = {k: (counts.get(k, 0), v) for k, v in want.items() if counts.get(k, 0) != v}
        if bad:
            print("\n[00] ✗ 既知値と一致しません（実測, 期待）:", bad, file=sys.stderr)
            print("     コホート474人への restrict / 重複除去 / 色マッピングを確認してください。", file=sys.stderr)
            print("     --inspect で色分布を確認できます。", file=sys.stderr)
            return 1
        print("[00] ✓ 既知値と一致 (infection=93 / vaccinated=148 / none=233)")

    df[["IMSID", "value", "argb", "HAV_status_from_color"]].to_csv(
        HAV_DERIVED_CSV, index=False, encoding="utf-8-sig"
    )
    print(f"[00] → {HAV_DERIVED_CSV}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
