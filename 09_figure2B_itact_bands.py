"""
09: Figure 2 パネル B — anti-HBc 陽性者における iTACT-HBcrAg 陽性率（帯グラフ）。

2026-08-12 改訂（共著者の指示）
--------------------------------
旧 Supplementary Figure 1（2円のオイラー図）を廃し、**Figure 2（フローチャート）の
最下層＝緑の太字の部分を視覚化する**図に差し替える。帯（band）方式を採用。

  1 ドット = 1人。塗り（赤）= iTACT-HBcrAg 陽性、中抜き = 検査したが陰性。
  未測定者は分母から除く（＝ドットを置かない）。フローチャートの "tested" と一致させる。

    HBsAg+ and anti-HBc+   tested 16   positive 15  (93.8%)
    isolated anti-HBc      tested 33   positive  2  ( 6.1%)
    Seroconversion         tested 215  positive  2  ( 0.9%)
                           ------------------------
                           tested 264  positive 19  ( 7.2%)

  旧ベン図にあった「HBsAg+ / anti-HBc-（n=3）」は anti-HBc 陰性で iTACT 検査対象外のため、
  この図には現れない（必要ならレジェンドで一言触れる）。

図中のタイトル・脚注は入れない（本文のフィギュアレジェンドに一本化）。
ただし **赤丸／白丸の凡例は図中に残す**。ドットの塗り分けは図だけでは意味が取れず、
凡例は「タイトル・注記」ではなく図を読むための最小限の鍵にあたるため。

2026-08-28 改訂（共著者の指示）
--------------------------------
「Supple Fig 1 はとても良いので Figure 2 の下に付けたい」との指示により、
本図は独立した Supplementary Figure ではなく **Figure 2 のパネル B** になった。
フローチャート（パネル A、03_）の最下層を拡大して見せる位置づけは変わらない。
完成品 Figure2.{pdf,png,tiff} の合成は 13_figure2_flow_and_bands.py が行う。

出力: analysis/output/figures/Figure2B_panel.{pdf,png}（合成材料。線画なので 600 dpi）
"""

import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle

import figstyle
from config import EXPECTED, FIG_DIR, OUT

FAILURES = []

C_POS = "#C0392B"     # iTACT-HBcrAg 陽性（塗り）
C_NEG_EDGE = "#8A8A8A"  # 検査したが陰性（中抜き）
EDGE = "#444444"

PER_ROW = 45          # 帯1行あたりのドット数


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:34s} got={str(got):<6} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")

    hbc = df["antiHBc_pos"] == 1
    hbsag = df["HBsAg_pos"] == 1
    hbs = df["antiHBs_pos"] == 1
    iso = df["isolated_antiHBc"] == 1

    # Figure 2（フローチャート）と同じ3分割。anti-HBc+ を過不足なく分ける。
    groups = [
        ("HBsAg+ and anti-HBc+", hbc & hbsag),
        ("isolated anti-HBc", iso),
        ("Seroconversion\n(anti-HBs+ and HBsAg-)", hbc & ~hbsag & hbs),
    ]

    rows = []
    for name, m in groups:
        st = df.loc[m, "iTACT_status"]
        rows.append({
            "group": name.replace("\n", " "),
            "n": int(m.sum()),
            "tested": int(((st == "positive") | (st == "negative")).sum()),
            "positive": int((st == "positive").sum()),
            "negative": int((st == "negative").sum()),
            "not_tested": int((st == "not tested").sum()),
        })

    print("[09] 帯の数値を導出・照合")
    want = [(17, 16, 15), (34, 33, 2), (223, 215, 2)]
    for r, (wn, wt, wp) in zip(rows, want):
        check(f"{r['group'][:30]} n", r["n"], wn)
        check(f"{r['group'][:30]} tested", r["tested"], wt)
        check(f"{r['group'][:30]} positive", r["positive"], wp)
    check("3群の合計 = anti-HBc+", sum(r["n"] for r in rows), EXPECTED["antiHBc_pos"])
    check("tested の合計", sum(r["tested"] for r in rows), EXPECTED["iTACT_tested"])
    check("positive の合計", sum(r["positive"] for r in rows), EXPECTED["iTACT_positive"])
    check("not tested の合計", sum(r["not_tested"] for r in rows), EXPECTED["iTACT_untested"])

    # ------------------------------------------------------------ 作図
    figstyle.apply()
    # 帯の行数から必要な高さを決める（3群 = 1 + 1 + 5 行）
    n_rows_total = sum(int(np.ceil(r["tested"] / PER_ROW)) for r in rows)
    height_mm = 16 + n_rows_total * 4.6 + len(rows) * 6.0
    fig = figstyle.new_figure(width="full", height_mm=height_mm)
    ax = fig.add_subplot(111)

    r_dot = 0.34          # ドット半径（x単位。1ドット間隔 = 1.0）
    y = 0.0
    yticks, ylabels = [], []

    for (name, _), r in zip(groups, rows):
        n_rows = int(np.ceil(r["tested"] / PER_ROW))
        band_w = min(r["tested"], PER_ROW) * 1.0 + 0.4
        band_h = n_rows * 1.0 + 0.5

        ax.add_patch(Rectangle((0, y - band_h + 0.25), band_w, band_h,
                               fill=False, ec=EDGE, lw=0.6, zorder=1))

        for i in range(r["tested"]):
            row, col = divmod(i, PER_ROW)
            cx = 0.5 + col * 1.0
            cy = y - 0.35 - row * 1.0
            positive = i < r["positive"]
            ax.add_patch(Circle((cx, cy), r_dot,
                                facecolor=C_POS if positive else "white",
                                edgecolor=C_POS if positive else C_NEG_EDGE,
                                linewidth=0.5, zorder=2))

        pct = 100 * r["positive"] / r["tested"]
        ax.text(band_w + 1.2, y - band_h / 2 + 0.25,
                f"{r['positive']}/{r['tested']} ({pct:.1f}%)",
                va="center", ha="left", fontsize=8)

        yticks.append(y - band_h / 2 + 0.25)
        ylabels.append(name)
        y -= band_h + 1.5

    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=8)
    ax.tick_params(axis="y", length=0)
    ax.set_xticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlim(-0.6, PER_ROW + 10.5)
    ax.set_ylim(y + 1.0, 1.6)
    ax.set_aspect("equal")

    # 赤丸/白丸の凡例（図中に残す最小限の鍵）
    handles = [
        Line2D([0], [0], marker="o", linestyle="none", markersize=4.5,
               markerfacecolor=C_POS, markeredgecolor=C_POS, markeredgewidth=0.5,
               label="iTACT-HBcrAg positive"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=4.5,
               markerfacecolor="white", markeredgecolor=C_NEG_EDGE, markeredgewidth=0.5,
               label="iTACT-HBcrAg negative"),
    ]
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 1.0),
              ncol=2, frameon=False, fontsize=7.5, handletextpad=0.4,
              columnspacing=1.4, borderaxespad=0)

    PANEL_DPI = 600
    for ext in ("pdf", "png"):
        out = FIG_DIR / f"Figure2B_panel.{ext}"
        fig.savefig(out, dpi=PANEL_DPI)
        print(f"[09] → {out}")

    # ------------------------------------------------------------ レジェンド転記用
    total_t = sum(r["tested"] for r in rows)
    total_p = sum(r["positive"] for r in rows)
    print("\n[09] Supplementary Figure 1 レジェンドに転記する値")
    print(f"     anti-HBc-positive individuals tested: n = {total_t}"
          f"（未測定 {EXPECTED['iTACT_untested']} を除外）")
    for r in rows:
        print(f"     {r['group']:34s} {r['positive']}/{r['tested']} "
              f"({100*r['positive']/r['tested']:.1f}%)")
    print(f"     overall {total_p}/{total_t} ({100*total_p/total_t:.1f}%)")

    if FAILURES:
        print("\n[09] ✗ 検証に失敗:", file=sys.stderr)
        for f_ in FAILURES:
            print("   -", f_, file=sys.stderr)
        return 1
    print("\n[09] ✓ 帯の数値はすべてデータから導出・整合")
    return 0


if __name__ == "__main__":
    sys.exit(main())
