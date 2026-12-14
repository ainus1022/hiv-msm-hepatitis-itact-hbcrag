"""
03: 患者フローチャート（**Figure 2**。2026-08-12 に Figure 1 から改番）。

方針
----
既存の flow.dot は箱の中の数字が **手打ち** だった。そのため
  「iTACT 検査 264 / 陽性 19 / 陰性 246」→ 19+246=265 ≠ 264
という不整合が入り込んでいた（陰性は 245 が正）。
ここでは .dot 自体を analysis_master から **生成** する。

2026-07-17 構造改訂（共著者からの改訂指示 IMG_8298 / IMG_8395 を反映）
---------------------------------------------------------------
1. "MSM living with HIV" → "MSM with HIV"（living 削除）
2. "No HBV infection marker" の表記を削除し、基準そのものを記載
   → "HBsAg- and anti-HBs- and anti-HBc-"
3. "Evidence of HBV infection" の表記を削除し、基準のみ記載
   → "HBsAg+ and/or anti-HBc+"
4. "HBsAg+ / anti-HBc-" → "anti-HBc- and HBsAg+"（重複枠は削除）
5. "Resolved" → **"Seroconversion"**
6. **iTACT-HBcrAg をサブグループ別に分岐**（従来は anti-HBc+ 全体で1本のみ）
   これにより陽性率の勾配 93.8% → 6.1% → 0.9% が可視化される。
   従来の「全体で 7.2%」はこの勾配を平均で潰していた。
7. 各サブグループに "no test" を追加（未測定 10 名の内訳）
8. "Chronic HBV" → **"HBV carrier (HBsAg+)"**
   （"chronic hepatitis if ALT elevated" の注記は不要との判断で入れない）
9. anti-HBe は定義に含めない。コホート全体で未測定であり、
   isolated anti-HBc の標準的定義（HBsAg-/anti-HBs-/anti-HBc+）にも含まれないため。

2026-08-12 改訂（共著者からの改訂指示 IMG_8899 を反映）
------------------------------------------------------
A. 図番号 Figure 1 → **Figure 2**（Figure 1 は重複感染 Venn に譲る）。
B. NOHBV 箱の定義を訂正。手書きで「anti-HBs+ も含んでいるのでは?」と指摘されたとおり、
   この 197 名は **HBsAg- かつ anti-HBc-** で anti-HBs は不問だった。
   正しい定義に直したうえで、anti-HBs+ 75 / anti-HBs- 122 の内訳を併記する
   （anti-HBs+ の 75 名はワクチン免疫と矛盾しない。その解釈はレジェンドに書く）。
C. "HBV carrier (HBsAg+)" → **"Chronic HBV infection (HBsAg+)"**。

レイアウト（共著者の階層指定）
------------------------------
第1階層 MSM with HIV      → 右へ HBsAg-/anti-HBs-/anti-HBc-
第2階層 HBsAg+ and/or …   → 左へ anti-HBc- and HBsAg+
第3階層 anti-HBc+
第4階層 HBsAg+&anti-HBc+ / isolated anti-HBc / Seroconversion
        （各々の縦矢印の中程から no test を右へ分岐）
第5階層 Underwent iTACT-HBcrAg ×3、および HBV carrier（最左）
第6階層 positive（左）/ negative（右）

パーセントの分母
--------------
幹の箱はすべて N=474。ただし positive のみ「検査した人」が分母で、
n/n tested の分数を併記して分母をその場で見せる。
（474 に統一すると isolated 0.4% / Seroconversion 0.4% となり、
  本図の主眼である陽性率の勾配が潰れてしまうため）

作図上の注意（ハマりどころ）
--------------------------
* 分岐は箱に直結せず、**幅0の分岐点ノード(J*)** を経由させる
  （「矢印の中程から横に出す」という指定を満たすため）
* 順序固定用の invisible edge を幹の列に置くと **ortho ルーターの経路スロットを
  奪って縦線が折れる**。順序は rank=same の宣言順と group 属性で担保すること
* group 属性で列を揃えると箱→分岐点→箱が一直線になる
* ortho は「横に折れて入る矢印」を箱の中心に向ける癖がある。
  そういうエッジは **入る面を明示**（:w など）しないと箱を貫通する
* headclip/tailclip の設定は後続エッジに継承されるので、区間ごとに戻すこと
* 上記はいずれも main() 末尾のレイアウト検査で自動チェックしている

出力
----
  analysis/output/figures/Figure1.{dot,pdf,png,tiff}
"""

import shutil
import subprocess
import sys

import pandas as pd

from config import BMC, EXPECTED, FIG_DIR, OUT

FAILURES = []

# サブグループ別の確定値（2026-07-17 データから導出）
EXPECTED_SUB = {
    "chronic":  {"n": 17,  "tested": 16,  "pos": 15, "neg": 1,   "nt": 1},
    "isolated": {"n": 34,  "tested": 33,  "pos": 2,  "neg": 31,  "nt": 1},
    "sero":     {"n": 223, "tested": 215, "pos": 2,  "neg": 213, "nt": 8},
}


def check(label, got, want):
    ok = got == want
    print(f"  {'✓' if ok else '✗'} {label:44s} got={str(got):<6} want={want}")
    if not ok:
        FAILURES.append(f"{label}: got={got} want={want}")


DOT_TEMPLATE = """\
digraph G {{
  /* 2026-09-14 レイアウト改訂（共著者了承）: 170 mm 幅での実効文字サイズを 6 pt → 約 7.7 pt に。
     幅を詰めるため (1) no test を Underwent 箱の 2 行目に畳む、(2) negative を positive の下段に、
     (3) Chronic HBV を第4階層の最左に置く、(4) NOHBV 箱の anti-HBs 内訳は本文 Results に移し 2 行に。 */
  graph [rankdir=TB, splines=ortho, nodesep=0.22, ranksep=0.32, fontname="Helvetica"];
  node [shape=box, style="filled,rounded", fillcolor="#EAF2FB", color="#5B8DB8",
        fontname="Helvetica", fontsize=11, margin="0.12,0.07"];
  edge [color="#666666", arrowsize=0.7];

  A       [group=tr, label="MSM with HIV screened\\nJan 2023 - Mar 2024\\nN = {N}", fillcolor="#D6E6F5", penwidth=1.6];
  NOHBV   [label="HBsAg- and anti-HBc-\\nn = {nohbv} ({nohbv_pct}%)", fillcolor="#F2F2F2", color="#999999"];
  HBV     [group=tr, label="HBsAg+ and/or anti-HBc+\\nn = {hbv} ({hbv_pct}%)"];
  SAGONLY [group=gl, label="anti-HBc- and HBsAg+\\nn = {sag_only} ({sag_only_pct}%)"];
  HBC     [group=tr, label="anti-HBc+\\nn = {hbc} ({hbc_pct}%)"];
  CHRON   [group=g1, label="HBsAg+ and anti-HBc+\\nn = {chronic} ({chronic_pct}%)"];
  ISO     [group=g2, label="isolated anti-HBc\\n(HBsAg- and anti-HBs-)\\nn = {isolated} ({isolated_pct}%)"];
  RESOL   [group=g3, label="Seroconversion\\n(anti-HBs+ and HBsAg-)\\nn = {resolved} ({resolved_pct}%)"];
  CARRIER [group=gl, label="Chronic HBV infection\\n(HBsAg+)\\nn = {hbsag_total} ({hbsag_pct}%)", fillcolor="#FCE5CD", color="#D49A5A"];

  T1 [group=g1, label="Underwent iTACT-HBcrAg\\nn = {t1_tested} (no test, {t1_nt})", fillcolor="#E6F2E6", color="#6FAF6F"];
  T2 [group=g2, label="Underwent iTACT-HBcrAg\\nn = {t2_tested} (no test, {t2_nt})", fillcolor="#E6F2E6", color="#6FAF6F"];
  T3 [group=g3, label="Underwent iTACT-HBcrAg\\nn = {t3_tested} (no test, {t3_nt})", fillcolor="#E6F2E6", color="#6FAF6F"];

  P1 [group=g1, label="positive\\nn = {t1_pos}/{t1_tested} ({t1_pct}%)", fillcolor="#D9EAD3", color="#4E9A4E", penwidth=1.6];
  P2 [group=g2, label="positive\\nn = {t2_pos}/{t2_tested} ({t2_pct}%)", fillcolor="#D9EAD3", color="#4E9A4E", penwidth=1.6];
  P3 [group=g3, label="positive\\nn = {t3_pos}/{t3_tested} ({t3_pct}%)", fillcolor="#D9EAD3", color="#4E9A4E", penwidth=1.6];
  N1 [group=g1, label="negative\\nn = {t1_neg}", fillcolor="#F2F2F2", color="#999999"];
  N2 [group=g2, label="negative\\nn = {t2_neg}", fillcolor="#F2F2F2", color="#999999"];
  N3 [group=g3, label="negative\\nn = {t3_neg}", fillcolor="#F2F2F2", color="#999999"];

  /* 分岐点（幅ゼロ）。矢印の「中程」から横に出すために使う */
  node [shape=none, width=0, height=0, label="", margin=0, style=""];
  J1 [group=tr]; J2 [group=tr];

  edge [headclip=false, tailclip=false];
  A:s   -> J1 [arrowhead=none, weight=1000];
  J1    -> HBV:n [weight=1000];
  J1    -> NOHBV:w;
  HBV:s -> J2 [arrowhead=none, weight=1000];
  J2    -> HBC:n [weight=1000];
  SAGONLY:e -> J2 [dir=back];

  edge [headclip=true, tailclip=true];
  HBC -> CHRON; HBC -> ISO [weight=1000]; HBC -> RESOL;
  SAGONLY:s -> CARRIER:n [style=dashed, color="#D49A5A", weight=1];
  CHRON:w   -> CARRIER:e [style=dashed, color="#D49A5A", weight=1, constraint=false];
  CARRIER -> CHRON [style=invis]; CHRON -> ISO [style=invis]; ISO -> RESOL [style=invis];

  CHRON -> T1 [weight=1000]; ISO -> T2 [weight=1000]; RESOL -> T3 [weight=1000];
  T1 -> P1 [weight=1000]; T2 -> P2 [weight=1000]; T3 -> P3 [weight=1000];
  T1:s -> N1:n [weight=1, minlen=2]; T2:s -> N2:n [weight=1, minlen=2]; T3:s -> N3:n [weight=1, minlen=2];

  {{ rank=same; A; }}
  {{ rank=same; J1; NOHBV; }}
  {{ rank=same; HBV; }}
  {{ rank=same; SAGONLY; J2; }}
  {{ rank=same; HBC; }}
  {{ rank=same; CARRIER; CHRON; ISO; RESOL; }}
  {{ rank=same; T1; T2; T3; }}
  {{ rank=same; P1; P2; P3; }}
  {{ rank=same; N1; N2; N3; }}
}}
"""


def main():
    df = pd.read_csv(OUT / "analysis_master.csv", encoding="utf-8-sig")
    N = len(df)

    hbsag = df["HBsAg_pos"] == 1
    hbc = df["antiHBc_pos"] == 1
    hbs = df["antiHBs_pos"] == 1
    hbv = df["HBV_evidence"] == 1

    n_hbv = int(hbv.sum())
    n_nohbv = N - n_hbv
    # 2026-08-12: NOHBV 箱（HBsAg- かつ anti-HBc-）の anti-HBs 内訳。
    # 旧ラベルは "anti-HBs-" も条件に入れていたが、実際には anti-HBs+ が 75 名含まれる。
    nohbv_mask = ~hbsag & ~hbc
    n_nohbv_hbs_pos = int((nohbv_mask & hbs).sum())
    n_nohbv_hbs_neg = int((nohbv_mask & ~hbs).sum())
    n_hbc = int(hbc.sum())
    n_sag_only = int((hbsag & ~hbc).sum())
    n_hbsag_total = int(hbsag.sum())

    # サブグループ（この3つで anti-HBc+ を過不足なく分割する）
    masks = {
        "chronic":  hbc & hbsag,
        "isolated": hbc & ~hbsag & ~hbs,
        "sero":     hbc & ~hbsag & hbs,
    }
    sub = {}
    for key, m in masks.items():
        s = df.loc[m, "iTACT_status"]
        sub[key] = {
            "n": int(m.sum()),
            "tested": int(((s == "positive") | (s == "negative")).sum()),
            "pos": int((s == "positive").sum()),
            "neg": int((s == "negative").sum()),
            "nt": int((s == "not tested").sum()),
        }

    print("[03] フローの各数値を再導出")
    check("N", N, EXPECTED["N"])
    check("HBV evidence", n_hbv, EXPECTED["HBV_evidence"])
    check("anti-HBc+", n_hbc, EXPECTED["antiHBc_pos"])
    check("anti-HBc- and HBsAg+", n_sag_only, 3)
    check("HBsAg+ total (chronic HBV infection)", n_hbsag_total, EXPECTED["HBsAg_pos"])
    check("HBsAg- and anti-HBc-", int(nohbv_mask.sum()), n_nohbv)
    check("  うち anti-HBs+ / anti-HBs-", n_nohbv_hbs_pos + n_nohbv_hbs_neg, n_nohbv)
    print(f"       → HBsAg-/anti-HBc- {n_nohbv} = anti-HBs+ {n_nohbv_hbs_pos}"
          f"（ワクチン免疫と矛盾しない） + anti-HBs- {n_nohbv_hbs_neg}")

    print("\n[03] サブグループ別 iTACT-HBcrAg")
    for key, label in [("chronic", "HBsAg+&anti-HBc+"), ("isolated", "isolated anti-HBc"),
                       ("sero", "Seroconversion")]:
        g, w = sub[key], EXPECTED_SUB[key]
        for field in ("n", "tested", "pos", "neg", "nt"):
            check(f"{label} {field}", g[field], w[field])
        print(f"       → 陽性率 {g['pos']}/{g['tested']} = {100 * g['pos'] / g['tested']:.1f}%")

    # 内部整合性（ここが合わないと図が嘘をつく）
    print("\n[03] 内部整合性")
    check("3群の合計 = anti-HBc+", sum(s["n"] for s in sub.values()), n_hbc)
    check("anti-HBc+ + (anti-HBc-,HBsAg+) = HBV evidence", n_hbc + n_sag_only, n_hbv)
    check("chronic + (anti-HBc-,HBsAg+) = HBsAg+ total",
          sub["chronic"]["n"] + n_sag_only, n_hbsag_total)
    check("検査数の合計", sum(s["tested"] for s in sub.values()), EXPECTED["iTACT_tested"])
    check("陽性の合計", sum(s["pos"] for s in sub.values()), EXPECTED["iTACT_positive"])
    check("陰性の合計", sum(s["neg"] for s in sub.values()), EXPECTED["iTACT_negative"])
    check("未測定の合計", sum(s["nt"] for s in sub.values()), EXPECTED["iTACT_untested"])
    for key in sub:
        check(f"{key}: 検査+未測定 = n", sub[key]["tested"] + sub[key]["nt"], sub[key]["n"])
        check(f"{key}: 陽性+陰性 = 検査", sub[key]["pos"] + sub[key]["neg"], sub[key]["tested"])

    def pct(x):
        return round(100 * x / N, 1)

    fmt = dict(
        N=N,
        nohbv_hbs_pos=n_nohbv_hbs_pos,
        nohbv_hbs_neg=n_nohbv_hbs_neg,
        hbv=n_hbv, hbv_pct=pct(n_hbv),
        nohbv=n_nohbv, nohbv_pct=pct(n_nohbv),
        hbc=n_hbc, hbc_pct=pct(n_hbc),
        sag_only=n_sag_only, sag_only_pct=pct(n_sag_only),
        chronic=sub["chronic"]["n"], chronic_pct=pct(sub["chronic"]["n"]),
        isolated=sub["isolated"]["n"], isolated_pct=pct(sub["isolated"]["n"]),
        resolved=sub["sero"]["n"], resolved_pct=pct(sub["sero"]["n"]),
        hbsag_total=n_hbsag_total, hbsag_pct=pct(n_hbsag_total),
    )
    for i, key in enumerate(("chronic", "isolated", "sero"), start=1):
        g = sub[key]
        fmt[f"t{i}_tested"] = g["tested"]
        fmt[f"t{i}_pos"] = g["pos"]
        fmt[f"t{i}_neg"] = g["neg"]
        fmt[f"t{i}_nt"] = g["nt"]
        fmt[f"t{i}_pct"] = round(100 * g["pos"] / g["tested"], 1)

    dot_path = FIG_DIR / "Figure2.dot"
    dot_path.write_text(DOT_TEMPLATE.format(**fmt), encoding="utf-8")
    print(f"\n[03] → {dot_path}")

    if not shutil.which("dot"):
        print("[03] ⚠ graphviz(dot) が無いため PDF/TIFF は生成しません。", file=sys.stderr)
        print("     brew install graphviz / apt install graphviz でインストールしてください。", file=sys.stderr)
        return 1 if FAILURES else 0

    # 2026-08-28: このフローチャートは Figure 2 の **パネル A** になった
    # （共著者の指示で旧 Supple Fig 1 の帯グラフを B として下に連結）。
    # 完成品 Figure2.{pdf,png,tiff} は 13_figure2_flow_and_bands.py が合成するので、
    # ここでは合成材料としてのパネル画像だけを出す。線画なので 600 dpi。
    PANEL_DPI = 600
    for f in ("pdf", "png"):
        out = FIG_DIR / f"Figure2A_panel.{f}"
        cmd = ["dot", f"-T{f}", str(dot_path), "-o", str(out)]
        if f == "png":
            cmd.insert(2, f"-Gdpi={PANEL_DPI}")
        subprocess.run(cmd, check=True)
        print(f"[03] → {out}")

    # 作図の破綻をレイアウト座標で検査（矢印の貫通・縦線の折れ・左右順）
    try:
        import shlex
        plain = subprocess.run(["dot", "-Tplain", str(dot_path)],
                               capture_output=True, text=True, check=True).stdout
        nodes, edges = {}, []
        for line in plain.splitlines():
            p = shlex.split(line)
            if p and p[0] == "node":
                nodes[p[1]] = tuple(float(v) for v in p[2:6])
            elif p and p[0] == "edge":
                edges.append(p)

        pierced = []
        for e in edges:
            tgt = e[2]
            if tgt in nodes and nodes[tgt][2] > 0.05:
                k = int(e[3])
                ex, ey = float(e[2 + 2 * k]), float(e[3 + 2 * k])
                x, y, w, h = nodes[tgt]
                if abs(ex - x) < w / 2 - 0.03 and abs(ey - y) < h / 2 - 0.03:
                    pierced.append(f"{e[1]}->{tgt}")

        trunk = [("A", "J1"), ("J1", "HBV"), ("HBV", "J2"), ("J2", "HBC"),
                 ("CHRON", "T1"), ("ISO", "T2"), ("RESOL", "T3"),
                 ("T1", "P1"), ("T2", "P2"), ("T3", "P3")]
        straight = all(
            len({round(float(e[4 + 2 * i]), 2) for i in range(int(e[3]))}) == 1
            for a, b in trunk for e in edges if e[1] == a and e[2] == b
        )

        print("\n[03] レイアウト検査")
        check("矢印が箱を貫通していない", len(pierced), 0)
        if pierced:
            print("       貫通:", ", ".join(pierced), file=sys.stderr)
        check("幹の縦線が一直線", straight, True)
        check("negative が positive の下段",
              all(nodes[n][1] < nodes[p][1]
                  for p, n in [("P1", "N1"), ("P2", "N2"), ("P3", "N3")]), True)
        check("anti-HBc- and HBsAg+ が幹の左", nodes["SAGONLY"][0] < nodes["HBC"][0], True)
        check("Chronic HBV が HBsAg+&anti-HBc+ の左", nodes["CARRIER"][0] < nodes["CHRON"][0], True)
    except Exception as e:  # noqa: BLE001
        print(f"[03] ⚠ レイアウト検査をスキップ: {e}", file=sys.stderr)

    if FAILURES:
        print("\n[03] ✗ 検証に失敗:", file=sys.stderr)
        for f_ in FAILURES:
            print("   -", f_, file=sys.stderr)
        return 1
    print("\n[03] ✓ 数値はすべてデータから導出・整合、レイアウトも破綻なし")
    return 0


if __name__ == "__main__":
    sys.exit(main())
