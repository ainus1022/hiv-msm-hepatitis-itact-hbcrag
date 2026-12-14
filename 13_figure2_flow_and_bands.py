"""
13: Figure 2 — 患者フローチャート（A）＋ iTACT-HBcrAg 陽性率の帯グラフ（B）の合成。

2026-08-28 新規（共著者の指示）
--------------------------------
> 「suppl figure 1 ですが、とても良いと思うので、Fig 2 を Fig 2A として、
>   suppl Fig 1 を Fig 2B として下につけませんか？」

パネル A = 03_figure_patient_flow.py が出す Figure2A_panel.png（graphviz, 600 dpi）
パネル B = 09_figure2B_itact_bands.py が出す Figure2B_panel.png（matplotlib, 600 dpi）

A の最下層（HBsAg+/anti-HBc+・isolated anti-HBc・seroconversion の 3 群と
それぞれの iTACT 陽性数）を B が 1 人 1 ドットに展開する、という入れ子関係なので、
縦積みで A の直下に B を置くのが読み順に合う。

合成は matplotlib 上で行い、パネルラベル A / B は本文と同じ書体で描く
（PIL で描くとフォントが埋め込まれず BMC/OFID の "all fonts embedded" に反するため）。
線画なので出力は 600 dpi（BMC/OFID とも line art は 600 dpi 推奨）。

出力: analysis/output/figures/Figure2.{pdf,png,tiff}
"""

import sys

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

import figstyle
from config import BMC, FIG_DIR, mm2in

PANEL_DPI = 600
GAP_MM = 3.0        # A と B のあいだの余白
LABEL_MM = 4.5      # パネルラベル（A / B）の帯の高さ
WIDTH_MM = BMC["width_full_mm"]

FAILURES = []


def check(label, ok, detail=""):
    print(f"  {'✓' if ok else '✗'} {label}{(' — ' + detail) if detail else ''}")
    if not ok:
        FAILURES.append(label)


def load_trimmed(path):
    """白フチを落として読み込む。縦積みの間隔を余白まかせにしないため。"""
    im = Image.open(path).convert("RGB")
    arr = np.asarray(im)
    non_white = (arr < 250).any(axis=2)
    if not non_white.any():
        return im
    ys, xs = np.where(non_white)
    return im.crop((xs.min(), ys.min(), xs.max() + 1, ys.max() + 1))


def main():
    pa, pb = FIG_DIR / "Figure2A_panel.png", FIG_DIR / "Figure2B_panel.png"
    for p in (pa, pb):
        if not p.exists():
            print(f"[13] ✗ {p.name} がありません。03_ と 09_ を先に実行してください。",
                  file=sys.stderr)
            return 1

    ia, ib = load_trimmed(pa), load_trimmed(pb)

    # 幅を 170 mm に揃えたときの各パネルの高さ(mm)
    ha_mm = WIDTH_MM * ia.height / ia.width
    hb_mm = WIDTH_MM * ib.height / ib.width
    total_mm = LABEL_MM + ha_mm + GAP_MM + LABEL_MM + hb_mm

    print(f"[13] panel A {ia.width}x{ia.height}px → {WIDTH_MM:.0f} x {ha_mm:.1f} mm")
    print(f"[13] panel B {ib.width}x{ib.height}px → {WIDTH_MM:.0f} x {hb_mm:.1f} mm")
    print(f"[13] 合成後 {WIDTH_MM:.0f} x {total_mm:.1f} mm（BMC 上限 {BMC['max_height_mm']:.0f} mm）")

    figstyle.apply()
    fig = plt.figure(figsize=(mm2in(WIDTH_MM), mm2in(total_mm)))

    def frac(mm):
        return mm / total_mm

    # 上から: ラベルA / パネルA / 余白 / ラベルB / パネルB
    y_a = 1.0 - frac(LABEL_MM) - frac(ha_mm)
    y_b = 0.0
    ax_a = fig.add_axes([0.0, y_a, 1.0, frac(ha_mm)])
    ax_b = fig.add_axes([0.0, y_b, 1.0, frac(hb_mm)])
    for ax, im in ((ax_a, ia), (ax_b, ib)):
        ax.imshow(im, interpolation="none", aspect="auto")
        ax.set_axis_off()

    fig.text(0.0, y_a + frac(ha_mm) + frac(LABEL_MM) * 0.15, "A",
             fontsize=9, fontweight="bold", va="bottom", ha="left")
    fig.text(0.0, y_b + frac(hb_mm) + frac(LABEL_MM) * 0.15, "B",
             fontsize=9, fontweight="bold", va="bottom", ha="left")

    written = []
    for ext in ("pdf", "png"):
        out = FIG_DIR / f"Figure2.{ext}"
        fig.savefig(out, dpi=PANEL_DPI)
        written.append(out)
    plt.close(fig)

    tif = FIG_DIR / "Figure2.tiff"
    Image.open(FIG_DIR / "Figure2.png").convert("RGB").save(
        tif, format="TIFF", compression="tiff_lzw", dpi=(PANEL_DPI, PANEL_DPI))
    written.append(tif)
    for w in written:
        print(f"[13] → {w}")

    print("\n[13] 体裁チェック")
    check("幅は BMC/OFID の full width", abs(WIDTH_MM - 170.0) < 0.01, f"{WIDTH_MM:.0f} mm")
    check("高さが上限内", total_mm <= BMC["max_height_mm"],
          f"{total_mm:.1f} / {BMC['max_height_mm']:.0f} mm")
    check("解像度は line art 推奨の 600 dpi", PANEL_DPI >= 600, f"{PANEL_DPI} dpi")

    if FAILURES:
        print("\n[13] ✗ " + " / ".join(FAILURES), file=sys.stderr)
        return 1
    print("\n[13] ✓ Figure 2（A: フローチャート ＋ B: 帯グラフ）を合成")
    return 0


if __name__ == "__main__":
    sys.exit(main())
