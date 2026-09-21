## RStudioに移動する前の準備
* UniProtから、遺伝子コード（AGI）の対応表を取得（デスクトップにダウンロード済み）
* 表計算ソフト上で、UniProt Accession / Swiss-Prot IDを、AGIコードに変換
  * AGIコードが、AT0G12345、形式になっているか確認。必要に応じて変換（t→T, g→G）。
* 全検出タンパク質の一覧AGIコード表（一列）を、新しいシートにコピー＆ペースト、csvとして保存
  * ファイル名は例えば、背景（バックグラウンド）集合として、"background_proteins.csv"
* サンプルごとの一覧AGIコード表（一列）を、新しいシートにコピー＆ペースト、csvとして保存
* Rで扱うフォルダ（ディレクトリ）にカット（またはコピー）＆ペースト

* [AGIコード変換](https://docs.google.com/spreadsheets/d/1HlHEoXRvvepjqxDQ2cA06H0lRb_jZDGn/edit?usp=share_link&ouid=103764082179146062462&rtpof=true&sd=true)
## RStudioに移動
* ディレクトリの確認
```r
getwd()
```
* （必要に応じて）ディレクトリの移動
```r
setwd(　ここにディレクトリを入力　)
```
* 【左下】Rマークの右の現ディレクトリを確認
* 【右下】「Files」から、csvファイルが、同じディレクトリにあることを確認

## csvファイルの読み込み
* パッケージの読み込み
```r
library(readr)
library(clusterProfiler)
library(org.At.tair.db)
```
* 解析対象タンパク質の読み込み
```r
proteins_df <- read_csv("**ファイル名**.csv")
```
* ベクトルに変換
```r
proteins_of_interest <- unique(proteins_df$AGI)
head(proteins_of_interest)
```
* 背景集合を読み込み
```r
bg_df <- read_csv("background_proteinss.csv")
universe_bg <- unique(bg_df$AGI)
head(universe_bg)
```

## GO解析
* enrichGOの実行
```r
ego <- enrichGO(
  gene          = proteins_of_interest,
  universe      = universe_bg,       # 背景（指定しない場合は全遺伝子が背景）
  OrgDb         = org.At.tair.db,
  keyType       = "TAIR",            # AGIコードを使う
  ont           = "BP",               # BP, CC, MF
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05
)

# 結果を確認
head(as.data.frame(ego))
```
* 結果の描画
```r
BiocManager::install("enrichplot")
library(enrichplot)

# ドットプロット
dotplot(ego, showCategory = 20)

# バープロット
barplot(ego, showCategory = 20)
```