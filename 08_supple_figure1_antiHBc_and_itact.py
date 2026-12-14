"""
08: Supplementary Figure 1 — anti-HBc 抗体価・HBsAg と iTACT-HBcrAg の関係（3パネル A/B/C）。

2026-08-12 改訂（共著者の口頭指示）
------------------------------------
旧 Figure 3（anti-HBc 箱ひげ）と旧 Figure 4（相関散布図 2枚）を
**Supplementary Figure 1 の A / B / C** として1枚に統合する。
2026-08-26: 本文 Figure 3 → Supplementary Figure 2 へ移動（共著者コメント）。
2026-08-28: 旧 Supple Fig 1（帯グラフ）が Figure 2B に昇格したため、繰り上げて **Supplementary Figure 1**。

  A: anti-HBc 抗体価を iTACT-HBcrAg 陽性/陰性で比較（Mann-Whitney U）
  B: iTACT-HBcrAg × anti-HBc（Spearman）
  C: iTACT-HBcrAg × HBsAg（Spearman）

B・C は **X軸とY軸を入れ替える**。A が「X = iTACT 状態、Y = anti-HBc」なので、
B・C も X = iTACT-HBcrAg (log U/mL) に揃えると A と同じ読み筋になる
（旧 Figure 4 は X = anti-HBc / HBsAg、Y = iTACT だった）。

また、**図中のタイトル・統計注記・脚注はすべて削除**し、本文のフィギュアレジェンドへ移す
（Figure 1・Supplementary Figure 1 と同じ方針）。パネル letter A/B/C のみ残す。
レジェンドに転記する数値は実行時に標準出力へ出す。

比較対象（パネルA）
------------------
  検査実施 264 = 陽性 19 vs 陰性 245
  （未測定10・検査対象外＝anti-HBc陰性200 は除外）

論旨（R1-10）
-------------
anti-HBc 抗体価は残存ウイルス活性のサロゲートにならない。A と B が同じ主張を別角度から示す。

出力: analysis/output/figures/Supplementary_Figure1.{pdf,tiff}
"""

import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

import figstyle
from config import EXPECTED, NUM_DIR, OUT, THRESHOLDS

HBSAG_LOD = THRESHOLDS["HBsAg"][1]   # 0.05 IU/mL

FILL, EDGE = "#4E79A7", "#2A4E6E"


def med_iqr(s):
    return f"{s.median():.1f} ({s.quantile(.25):.1f}-{s.quantile(.75):.1f})"


def panel_a(ax, pos, neg, p):
    """anti-HBc 抗体価 by iTACT-HBcrAg status（箱ひげ＋個票）。"""
    data = [neg.values, pos.values]
    labels = [f"Negative\n(n={len(neg)})", f"Positive\n(n={len(pos)})"]
    colors = ["#BFBFBF", FILL]

    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#B00020", linewidth=1.0),
                    boxprops=dict(linewidth=0.6), whiskerprops=dict(linewidth=0.6),
                    capprops=dict(linewidth=0.6))
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c)
        patch.set_alpha(0.55)
        patch.set_edgecolor("#333333")

    # 個票を重ねる（n が少ない側の分布が箱だけだと読めないため）
    rng = np.random.default_rng(42)   # 再現性のため seed 固定
    for i, arr in enumerate(data, start=1):
        x = rng.normal(i, 0.055, size=len(arr))
        ax.scatter(x, arr, s=6, facecolor="#333333", alpha=0.35, linewidth=0, zorder=3)

    ax.set_xticks([1, 2])
    ax.set_xticklabels(labels)
    ax.set_xlabel("iTACT-HBcrAg")
    ax.set_ylabel("Anti-HBc (S/CO)")

    # 有意差ブラケット（P 値そのものはレジェンドへ。ブラケットだけ残すと
    # 「差がある」と誤読されるので、ns/P はここでは描かず両群の位置関係のみ示す）
    ymax = max(pos.max(), neg.max())
    ax.set_ylim(0, ymax * 1.08)


def panel_b(ax, y_itact, hbc):
    """B: X = iTACT-HBcrAg (log U/mL), Y = anti-HBc (S/CO)。旧 Fig4A の軸を入れ替えたもの。"""
    ax.scatter(y_itact, hbc, s=20, facecolor=FILL, edgecolor=EDGE, linewidth=0.6, zorder=3)
    ax.set_xlabel("iTACT-HBcrAg (log U/mL)")
    ax.set_ylabel("Anti-HBc (S/CO)")
    ax.grid(alpha=0.25, linewidth=0.4, zorder=0)


def panel_c(ax, y_itact, sag, detectable, n_det, n_nd):
    """C: X = iTACT-HBcrAg (log U/mL), Y = HBsAg (log10 IU/mL)。旧 Fig4B の軸を入れ替えたもの。

    従来法 HBsAg 陰性の 4例は LoD 位置（Y軸側）に白丸で置く。軸を入れ替えたので
    LoD の破線は縦線から **横線** になる。
    """
    ax.scatter(y_itact[detectable], np.log10(sag[detectable]), s=20,
               facecolor=FILL, edgecolor=EDGE, linewidth=0.6, zorder=3,
               label=f"HBsAg detectable (n={n_det})")

    lod_y = np.log10(HBSAG_LOD)
    jitter = np.linspace(-0.05, 0.05, n_nd)
    ax.scatter(y_itact[~detectable], np.full(n_nd, lod_y) + jitter, s=24,
               facecolor="white", edgecolor=EDGE, linewidth=0.7, zorder=4,
               label=f"HBsAg negative (n={n_nd})")
    ax.axhline(lod_y, color="#B00020", linestyle="--", linewidth=0.7, zorder=1)
    # LoD ラベルは左端・線の上に置く（右端は白丸／凡例と当たる）。
    # 白丸は lod_y ± jitter に散るので、jitter 上端からさらに 5pt 上げてマーカーとの
    # 重なりを避ける（2026-08-28 共著者コメント: 白丸に被って読めない）。
    ax.annotate(" LoD 0.05", xy=(ax.get_xlim()[0], lod_y + jitter.max()),
                xytext=(0, 5), textcoords="offset points",
                color="#B00020", fontsize=5.5, ha="left", va="bottom")

    # 下付き文字 (log₁₀) は Liberation Sans に字形が無く、埋め込み時に欠落する。
    # BMC は「all fonts must be embedded」なので ASCII で書く。
    ax.set_xlabel("iTACT-HBcrAg (log U/mL)")
    ax.set_ylabel("HBsAg (log10 IU/mL)")
    # 左上の凡例ぶん、上に余白を足す
    y0, y1 = ax.get_ylim()
    ax.set_ylim(y0, y1 + (y1 - y0) * 0.22)
    # 白丸/塗り丸の意味は図だけでは読み取れないので、凡例は図中に残す
    # （タイトル・統計注記とは別。レジェンドにも同じ内容を書く）
    # 凡例は左上（データ点は右上がりに分布するので左上が空く）。LoD ラベルとも当たらない。
    ax.legend(loc="upper left", frameon=False, handlelength=1.0,
              handletextpad=0.4, borderaxespad=0.2, fontsize=5.5)
    ax.grid(alpha=0.25, linewidth=0.4, zorder=0)


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")
    if "iTACT_status" not in df.columns:
        print("[08] iTACT_status がありません。01 を先に実行してください。", file=sys.stderr)
        return 1

    print("[08] iTACT_status:", df["iTACT_status"].value_counts().to_dict())

    # ---------------------------------------------------------- パネルA の統計
    pos = pd.to_numeric(df.loc[df["iTACT_status"] == "positive", "antiHBc"], errors="coerce").dropna()
    neg = pd.to_numeric(df.loc[df["iTACT_status"] == "negative", "antiHBc"], errors="coerce").dropna()

    ok = True
    for label, got, want in [("positive n", len(pos), EXPECTED["iTACT_positive"]),
                             ("negative n", len(neg), EXPECTED["iTACT_negative"])]:
        mark = "✓" if got == want else "✗"
        print(f"  {mark} {label:12s} got={got:<5} want={want}")
        ok &= got == want

    u, p_mw = mannwhitneyu(pos, neg, alternative="two-sided")
    print(f"\n[08] (A) Mann-Whitney U = {u:.1f}, P = {p_mw:.3f}")
    print(f"     anti-HBc (S/CO) median (IQR)")
    print(f"       iTACT-HBcrAg positive (n={len(pos)}): {med_iqr(pos)}")
    print(f"       iTACT-HBcrAg negative (n={len(neg)}): {med_iqr(neg)}")

    pd.DataFrame([{
        "comparison": "anti-HBc (S/CO), iTACT-HBcrAg positive vs negative",
        "n_positive": len(pos), "n_negative": len(neg),
        "median_IQR_positive": med_iqr(pos), "median_IQR_negative": med_iqr(neg),
        "test": "Mann-Whitney U (two-sided)", "U": round(float(u), 1), "p": round(float(p_mw), 4),
        "excluded_not_tested": EXPECTED["iTACT_untested"],
        "excluded_not_applicable_antiHBc_neg": int((df["iTACT_status"] == "not applicable").sum()),
    }]).to_csv(NUM_DIR / "suppleFig1A_antiHBc_by_itact_stats.csv", index=False, encoding="utf-8-sig")

    # ---------------------------------------------------------- パネルB/C の統計
    ipos = df[df["iTACT_positive"] == 1].copy().reset_index(drop=True)
    y_itact = pd.to_numeric(ipos["iTACT_HBcrAg_logU"], errors="coerce")
    hbc_p = pd.to_numeric(ipos["antiHBc"], errors="coerce")
    sag_p = pd.to_numeric(ipos["HBsAg"], errors="coerce")
    detectable = sag_p > HBSAG_LOD
    n_det, n_nd = int(detectable.sum()), int((~detectable).sum())

    rho_b, p_b = spearmanr(hbc_p, y_itact)
    rho_c, p_c = spearmanr(np.log10(sag_p[detectable]), y_itact[detectable])
    print(f"\n[08] (B) iTACT x anti-HBc : rho={rho_b:.2f}, P={p_b:.2f} (n={len(ipos)})")
    print(f"[08] (C) iTACT x HBsAg    : rho={rho_c:.2f}, P={p_c:.2f} (n={n_det}; HBsAg 陰性 {n_nd} は LoD に表示)")

    for label, got, want in [("(B) rho", round(rho_b, 2), 0.03), ("(B) P", round(p_b, 2), 0.90),
                             ("(C) rho", round(rho_c, 2), 0.44), ("(C) P", round(p_c, 2), 0.10)]:
        mark = "✓" if got == want else "✗"
        print(f"  {mark} {label:9s} got={got:<6} want={want}")
        ok &= got == want

    # ---------------------------------------------------------- 作図
    figstyle.apply()
    fig = figstyle.new_figure(width="full", height_mm=62)
    axes = fig.subplots(1, 3)

    panel_a(axes[0], pos, neg, p_mw)
    panel_b(axes[1], y_itact, hbc_p)
    panel_c(axes[2], y_itact, sag_p, detectable, n_det, n_nd)

    for ax, letter in zip(axes, "ABC"):
        ax.set_title(letter, loc="left", fontweight="bold")

    fig.tight_layout(w_pad=1.6)

    bad = figstyle.check_linewidths(fig)
    if bad:
        print("[08] ⚠ BMC 下限 0.25pt 以下の線:", bad, file=sys.stderr)

    for w in figstyle.save(fig, "Supplementary_Figure1"):
        print(f"[08] → {w}")

    # ---------------------------------------------------------- レジェンド転記用
    ptxt = "P < 0.001" if p_mw < 0.001 else f"P = {p_mw:.3f}"
    print("\n[08] Supplementary Figure 1 レジェンドに転記する値")
    print(f"     (A) tested {EXPECTED['iTACT_tested']} (positive {len(pos)} vs negative {len(neg)}); "
          f"{EXPECTED['iTACT_untested']} not tested were excluded; {ptxt}, Mann-Whitney U test")
    print(f"     (B) n = {len(ipos)}; Spearman rho = {rho_b:.2f}, P = {p_b:.2f}")
    print(f"     (C) n = {n_det} with detectable HBsAg (Spearman rho = {rho_c:.2f}, P = {p_c:.2f}); "
          f"{n_nd} HBsAg-negative plotted at the limit of detection (0.05 IU/mL)")
    print("     Exploratory analyses; no adjustment for multiple comparisons.")

    if not ok:
        print("\n[08] ✗ 確定値と一致しない項目があります", file=sys.stderr)
        return 1
    print("\n[08] ✓ Supplementary Figure 1 (A/B/C) を確定値どおり再構築")
    return 0


if __name__ == "__main__":
    sys.exit(main())
