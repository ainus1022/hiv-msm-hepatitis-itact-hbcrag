"""
BMC Infectious Diseases の図体裁に合わせる matplotlib スタイル。

- フォント埋め込み（pdf.fonttype=42 / TrueType）
- 線幅は全て > 0.25 pt
- 85mm(half) / 170mm(full)、300 dpi
- 保存は PDF（ベクタ）＋ TIFF（LZW、可逆圧縮）
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from config import BMC, FIG_DIR, mm2in

# BMC は「投稿された図を最終寸法へリサイズする」ため、最初から最終寸法で作る。
# フォントは Type3 だと埋め込み扱いにならない環境があるので 42 (TrueType) 固定。
_RC = {
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    # Helvetica/Arial は Linux 環境に無いことが多い。metric 互換の Liberation Sans を先に置く。
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7,
    "axes.labelsize": 7,
    "axes.titlesize": 8,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    # 線幅は全て BMC 下限 0.25pt を上回らせる
    "axes.linewidth": 0.6,
    "grid.linewidth": 0.4,
    "lines.linewidth": 0.9,
    "patch.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": BMC["dpi"],
    "savefig.dpi": BMC["dpi"],
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
}


def apply():
    plt.rcParams.update(_RC)


def new_figure(width="half", height_mm=None):
    """BMC 規定幅で Figure を作る。width: 'half'(85mm) | 'full'(170mm) | 数値(mm)"""
    if width == "half":
        w_mm = BMC["width_half_mm"]
    elif width == "full":
        w_mm = BMC["width_full_mm"]
    else:
        w_mm = float(width)

    h_mm = height_mm if height_mm is not None else w_mm * 0.75
    if h_mm > BMC["max_height_mm"]:
        raise ValueError(f"height {h_mm}mm exceeds BMC max {BMC['max_height_mm']}mm")

    return plt.figure(figsize=(mm2in(w_mm), mm2in(h_mm)))


def save(fig, stem, formats=None):
    """FIG_DIR/<stem>.{pdf,tiff} に保存し、書き出したパスを返す。"""
    formats = formats or BMC["formats"]
    written = []
    for fmt in formats:
        path = FIG_DIR / f"{stem}.{fmt}"
        kw = {}
        if fmt == "tiff":
            # LZW は可逆。BMC の推奨（decreases file size without decreasing quality）。
            kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(path, format=fmt, dpi=BMC["dpi"], **kw)
        written.append(path)
    plt.close(fig)
    return written


def check_linewidths(fig, min_pt=None):
    """BMC 下限 0.25pt を下回る線が無いか確認（見つかれば警告文字列を返す）。"""
    min_pt = min_pt or BMC["min_linewidth_pt"]
    bad = []
    for ax in fig.get_axes():
        for ln in ax.get_lines():
            if 0 < ln.get_linewidth() <= min_pt:
                bad.append(f"line {ln.get_label()}: {ln.get_linewidth()}pt")
        for sp in ax.spines.values():
            if 0 < sp.get_linewidth() <= min_pt:
                bad.append(f"spine: {sp.get_linewidth()}pt")
    return bad
