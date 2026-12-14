*! 検算用：Python(SciPy) が出した検定統計量を Stata で独立に再計算して突き合わせる
*!
*! 使い方
*!   1. python run_all.py   （analysis/output/analysis_master.csv を生成）
*!   2. Stata で:  do verify_in_stata.do
*!   3. 下の「期待値」と一致するか目視
*!
*! この .do が検証すること / しないこと
*! ------------------------------------
*!  ✔ 検証する: 検定統計量そのもの（ranksum / kwallis / dunntest / spearman）
*!              → SciPy の使い方を誤っていないか（両側/片側、tie 補正など）を捕まえられる
*!  ✘ 検証しない: 導出チェーン（クリーニング・閾値・HAV青字定義・iTACT検査実施フラグ）
*!              → analysis_master.csv を入力にしている以上、そこは共通の前提になる
*!
*! 導出まで独立に検算したいなら MSM全体.xlsx から Stata 側で作り直す必要があるが、
*! それは Python 側を見ずに書かないと「翻訳」になって検算にならない点に注意。
*! なお導出チェーンは既に2経路で一致している:
*!   (a) 独立に実施した集計
*!   (b) analysis/01 の再導出（閾値から引き直し）
*!   さらに Table2→IMSID 同定が master_merged の陽性フラグ19例を独立に再現している。

clear all
set more off

* ------------------------------------------------------------------ 読み込み
* パスは環境に合わせて変更
import delimited "output/analysis_master.csv", clear encoding("utf-8") case(preserve)

destring antiHBc CD4 CD8 CD4_CD8_ratio, replace force
rename 年齢 age
destring age, replace force

di as txt _n "=== N ===  期待: 474"
count

* ================================================================== Figure 1
* anti-HBc (S/CO) を iTACT 陽性(19) vs 陰性(245) で比較
* 未測定10・検査対象外200 は除外
di as txt _n "=== Figure 1: Mann-Whitney U (ranksum) ==="
di as txt "期待: n(pos)=19, n(neg)=245, P = 0.586"
di as txt "  ※ Stata の ranksum は正規近似 z を返す。SciPy の U=2502.5 と直接は比べられないが"
di as txt "     P 値が一致すればよい（両側・tie 補正あり）。"

preserve
keep if inlist(iTACT_status, "positive", "negative")
gen byte itact_pos = (iTACT_status == "positive")
tab itact_pos
ranksum antiHBc, by(itact_pos)
restore

* ================================================================== Table 4
* 感染数3群（none / single / multiple>=2）の Kruskal-Wallis
* 期待: Age p=0.002, CD4 p=0.087, CD8 p=0.662, CD4/8 ratio p=0.359
* Age が有意 → 直後に Dunn の事後検定を行う
di as txt _n "=== Table 4: Kruskal-Wallis ==="

* 4マーカーで感染数を作る（HAV は自然感染=青字のみ。ワクチン免疫は含めない）
gen byte n_inf = HAV_infection + HBV_evidence + antiHCV_pos + TPHA_pos
gen byte burden = 0
replace burden = 1 if n_inf == 1
replace burden = 2 if n_inf >= 2
label define bl 0 "No infection" 1 "Single" 2 "Multiple>=2"
label values burden bl

di as txt "期待の群サイズ: 94 / 159 / 221"
tab burden

foreach v of varlist age CD4 CD8 CD4_CD8_ratio {
    di as txt _n "--- `v' ---"
    kwallis `v', by(burden)
}

* ------------------------------------------------------------------ Dunn 事後検定
* Kruskal-Wallis が有意なのは age のみ。本文は「multiple は single および none より
* 高齢」というペアごとの主張をしているので、それを裏づける事後検定。
* 期待（Bonferroni補正後）:
*   No infection vs Multiple>=2  p = 0.007   (z = -3.045)
*   Single       vs Multiple>=2  p = 0.017   (z = -2.773)
*   No infection vs Single       p = 1.000   (z = -0.666)
*
* dunntest は user-written。未導入なら:  ssc install dunntest
di as txt _n "=== Table 4: Dunn 事後検定（age のみ・Bonferroni）==="
capture which dunntest
if _rc {
    di as error "  dunntest が未導入です。 ssc install dunntest を実行してください。"
}
else {
    dunntest age, by(burden) ma(bonferroni)
}

* ================================================================== 散布図
* iTACT 陽性19例における Spearman
* 期待: (A) anti-HBc x iTACT   rho=0.03, p=0.90  (n=19)
*       (B) log10(HBsAg) x iTACT rho=0.44, p=0.10  (n=15, HBsAg>0.05 のみ)
di as txt _n "=== Spearman ==="

preserve
keep if iTACT_positive == 1
destring iTACT_HBcrAg_logU HBsAg, replace force
count
di as txt _n "--- (A) anti-HBc x iTACT-HBcrAg  期待 rho=0.03, p=0.90, n=19 ---"
spearman antiHBc iTACT_HBcrAg_logU, stats(rho p obs)

di as txt _n "--- (B) log10(HBsAg) x iTACT-HBcrAg  期待 rho=0.44, p=0.10, n=15 ---"
gen double log10_HBsAg = log10(HBsAg) if HBsAg > 0.05
spearman log10_HBsAg iTACT_HBcrAg_logU, stats(rho p obs)
restore

* ================================================================== Table 2 / Supplementary Table S1B
* HAV 自然感染を、HBV・梅毒の4群（参照 = 両方陰性）でロジスティック回帰
* 期待（HBV + syphilis の OR）:
*   年齢調整（連続）      3.48 (1.67-7.25)
*   年齢 + 年齢^2         3.55 (1.70-7.41)
*   年齢5区分             3.62 (1.73-7.57)
*   70歳未満・年齢調整    3.46 (1.66-7.23)
*   60歳未満・年齢調整    2.60 (1.21-5.59)
di as txt _n "=== Table 2 / S1B: logistic ==="
gen byte grp = 0
replace grp = 1 if HBV_evidence == 0 & TPHA_pos == 1
replace grp = 2 if HBV_evidence == 1 & TPHA_pos == 0
replace grp = 3 if HBV_evidence == 1 & TPHA_pos == 1
di as txt "--- 年齢調整（連続）  期待 3.48 (1.67-7.25)"
logistic HAV_infection i.grp age
di as txt "--- 年齢 + 年齢^2  期待 3.55 (1.70-7.41)"
logistic HAV_infection i.grp c.age c.age#c.age
di as txt "--- 年齢5区分  期待 3.62 (1.73-7.57)"
egen agecat = cut(age), at(0 40 50 60 70 200) icodes
logistic HAV_infection i.grp i.agecat
di as txt "--- 70歳未満  期待 3.46 (1.66-7.23)"
logistic HAV_infection i.grp age if age < 70
di as txt "--- 60歳未満  期待 2.60 (1.21-5.59)"
logistic HAV_infection i.grp age if age < 60

* ================================================================== iTACT 陽性 vs 陰性
* 検査した 264 例（陽性 19 / 陰性 245）の年齢・CD4・ALT
* 期待: age P=0.29 (54 vs 52), CD4 P=0.81 (560 vs 589), ALT P=0.99 (20 vs 22)
di as txt _n "=== iTACT-HBcrAg positive vs negative: ranksum ==="
preserve
keep if inlist(iTACT_status, "positive", "negative")
gen byte itact_pos = (iTACT_status == "positive")
destring ALT, replace force
foreach v in age CD4 ALT {
    di as txt "--- `v'"
    tabstat `v', by(itact_pos) stat(n p50)
    ranksum `v', by(itact_pos)
}
restore

di as txt _n "=== 完了。上記の期待値と食い違う項目があれば報告してください ==="
