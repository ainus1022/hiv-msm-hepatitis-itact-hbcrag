"""
05: 重複感染 3集合Venn（R1-2用）。

集合の定義（ここが査読の焦点）
------------------------------
  HAV = **自然感染のみ**（Excel 青字 93）。ワクチン免疫（赤字 148）は含めない。
        anti-HAV IgG 陽性 230 = 赤字陽性 137 + 青字 93 なので、
        「IgG陽性」で HAV 集合を作ると 230 になり、感染ではなく免疫を数えてしまう。
  HBV = HBsAg+ and/or anti-HBc+（277）
  梅毒 = TPHA+（277）

HCV（32）は3集合Venn には入らないため、注記で補う。
  3マーカーでの none = 96
  HCV を含めた真の none = 94   ← 論文の「none 96」は前者

出力: analysis/output/figures/Figure1.{pdf,tiff}

2026-08-12 改訂（共著者コメント）
----------------------------------
  - 図番号 Figure 2 → **Figure 1**
  - 図中のタイトル・注記枠・脚注はすべて削除 → 本文のフィギュアレジェンドへ
  - 集合ラベル "HAV infection" → "HAV"（HBV / Syphilis と語形を揃える）
"""

import sys

import pandas as pd
from matplotlib_venn import venn3, venn3_circles

import figstyle
from config import EXPECTED, FIG_DIR, OUT

FAILURES = []


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:28s} got={got:<6} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")
    N = len(df)

    hav = df["HAV_infection"] == 1     # 青字＝自然感染のみ
    hbv = df["HBV_evidence"] == 1
    hcv = df["antiHCV_pos"] == 1
    syp = df["TPHA_pos"] == 1

    print(f"[05] N={N} / HAV(自然感染)={int(hav.sum())} / HBV={int(hbv.sum())} / 梅毒={int(syp.sum())}")

    # venn3 の領域コード: '100'=Aのみ, '110'=A&B, '111'=A&B&C ...  A=HAV, B=HBV, C=syphilis
    regions = {
        "100": int((hav & ~hbv & ~syp).sum()),
        "010": int((~hav & hbv & ~syp).sum()),
        "001": int((~hav & ~hbv & syp).sum()),
        "110": int((hav & hbv & ~syp).sum()),
        "101": int((hav & ~hbv & syp).sum()),
        "011": int((~hav & hbv & syp).sum()),
        "111": int((hav & hbv & syp).sum()),
    }
    none3 = int((~hav & ~hbv & ~syp).sum())
    none4 = int((~hav & ~hbv & ~hcv & ~syp).sum())

    print("\n[05] 各領域を確定値と照合")
    check("HAV only", regions["100"], EXPECTED["venn_HAV_only"])
    check("HBV only", regions["010"], EXPECTED["venn_HBV_only"])
    check("syphilis only", regions["001"], EXPECTED["venn_syphilis_only"])
    check("HAV+HBV", regions["110"], EXPECTED["venn_HAV_HBV"])
    check("HAV+syphilis", regions["101"], EXPECTED["venn_HAV_syphilis"])
    check("HBV+syphilis", regions["011"], EXPECTED["venn_HBV_syphilis"])
    check("triple", regions["111"], EXPECTED["venn_triple"])
    check("none of 3", none3, EXPECTED["venn_none3"])
    check("none of 4", none4, EXPECTED["none4"])
    check("合計", sum(regions.values()) + none3, N)

    # ---------------------------------------------------------- 作図
    figstyle.apply()
    fig = figstyle.new_figure(width="half", height_mm=80)
    ax = fig.add_subplot(111)

    colors = ("#4E79A7", "#F28E2B", "#59A14F")   # HAV / HBV / syphilis
    v = venn3(subsets=regions,
              set_labels=(f"HAV\n(n={int(hav.sum())})",
                          f"HBV\n(n={int(hbv.sum())})",
                          f"Syphilis\n(n={int(syp.sum())})"),
              set_colors=colors, alpha=0.45, ax=ax)
    c = venn3_circles(subsets=regions, ax=ax, linewidth=0.7, color="#444444")

    # 各領域に n と % を出す
    for code in regions:
        lbl = v.get_label_by_id(code)
        if lbl is None:
            continue
        n = regions[code]
        lbl.set_text(f"{n}\n({100*n/N:.1f}%)")
        lbl.set_fontsize(6.5)
        lbl.set_linespacing(1.15)

    for t in v.set_labels:
        if t:
            t.set_fontsize(7)
            t.set_fontweight("bold")

    # 2026-08-12 共著者: 図中のタイトル・注記・脚注はすべて削除し、本文のレジェンドへ移す。
    #   - タイトル "Co-infection patterns among MSM living with HIV (N = 474)" → 削除
    #   - "None of the three / None of four / Anti-HCV positive" のノート枠 → 削除（レジェンドへ）
    #   - "HAV = serologically confirmed natural infection only..." の脚注 → 削除（レジェンドへ）
    # レジェンドに入れる値はここで出力しておき、本文執筆時に転記する。
    print(f"\n[05] レジェンドに転記する値:")
    print(f"     N = {N}")
    print(f"     None of the three:        {none3} ({100*none3/N:.1f}%)")
    print(f"     None of four (incl. HCV): {none4} ({100*none4/N:.1f}%)")
    print(f"     Anti-HCV positive:        {int(hcv.sum())} ({100*int(hcv.sum())/N:.1f}%)")

    written = figstyle.save(fig, "Figure1")
    for w in written:
        print(f"[05] → {w}")

    if FAILURES:
        print("\n[05] ✗ 検証に失敗:", file=sys.stderr)
        for f_ in FAILURES:
            print("   -", f_, file=sys.stderr)
        return 1
    print("\n[05] ✓ 全領域が確定値と一致")
    return 0


if __name__ == "__main__":
    sys.exit(main())
