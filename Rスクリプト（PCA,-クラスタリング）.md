> **【重要】Mascotの Score について**
> Mascot の Score は、ペプチドの同定の確からしさをもとにした値で、**タンパク質の量を表す定量値ではありません**。
> ここでは、Rでの一連の解析フロー（ファイルの結合 → Venn図 → PCA → 階層的クラスタリング）を体験することを目的に、**Score を便宜的に強度の代わりに使います**。
> 結果の生物学的な解釈には使わないでください。また、Score が 0 のタンパク質は「そのサンプルでは同定されなかった」ことを意味します。

## Rの準備

- パッケージの読み込み

```r
# パッケージのインストール（初回のみ、先頭の「#」を消して実行）
# install.packages(c("tidyverse", "VennDiagram", "pheatmap"))

library(tidyverse)     # dplyr, readr, purrr, ggplot2 などをまとめて読み込む
library(VennDiagram)
library(pheatmap)
```

- ディレクトリの確認（ここにファイルがダウンロードされます）

```r
getwd()
# setwd("ここにディレクトリを入力")   # 必要に応じて
```

## Mascot結果のダウンロード

- Mascotの結果（csv）は、[[こちら](https://github.com/yoshida1983/protc2026)](https://github.com/yoshida1983/protc2026)からもダウンロードできます（Rからのダウンロードは下記）
- 表計算ソフトは使わず、Rだけで進めます

```r
# Mascot結果（zip）をダウンロードして展開
url <- "https://raw.githubusercontent.com/yoshida1983/protc2026/main/data/mascot_results.zip"
download.file(url, destfile = "mascot_results.zip", mode = "wb")
unzip("mascot_results.zip", exdir = "mascot")

# 展開されたファイルを確認
list.files("mascot")
```

## csvファイルの読み込みと結合

- Mascotのcsvから「Accession」と「Score」だけを取り出す関数を定義（実行するだけでOK）

```r
read_mascot <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")

  # 「Accession」「Score」の見出し行を探す（Mascot標準の prot_acc / prot_score でもよい）
  start <- which(grepl("Accession|prot_acc", lines) & grepl("Score|prot_score", lines))[1]
  if (is.na(start)) stop("見出し行が見つかりません: ", path)

  # 見出し行から次の空行まで（＝タンパク質の表の部分）だけを使う
  block <- lines[start:length(lines)]
  blank <- which(trimws(block) == "")
  if (length(blank) > 0) block <- block[seq_len(blank[1] - 1)]

  df <- read.csv(text = paste(block, collapse = "\n"), check.names = FALSE)
  acc <- intersect(c("Accession", "prot_acc"), names(df))[1]
  scr <- intersect(c("Score", "prot_score"), names(df))[1]

  tibble(Accession = as.character(df[[acc]]),
         Score     = as.numeric(df[[scr]])) |>
    group_by(Accession) |>
    summarise(Score = max(Score, na.rm = TRUE))   # 同じAccessionが重複していれば最大値
}
```

- csvファイルの一覧と、サンプル名（ファイル名から拡張子を除いたもの）

```r
files <- list.files("mascot", pattern = "\\.csv$", full.names = TRUE)
sample_names <- tools::file_path_sans_ext(basename(files))
sample_names
```

- 各ファイルを読み込み、Score列の名前をサンプル名に変更

```r
dfs <- lapply(seq_along(files), function(i) {
  d <- read_mascot(files[i])
  colnames(d) <- c("Accession", sample_names[i])
  d
})
```

- 「Accession」列で結合

```r
merged <- reduce(dfs, full_join, by = "Accession")
```

- 空欄（NA）を0で置換

```r
merged[is.na(merged)] <- 0
```

- 中身を確認

```r
head(merged)
dim(merged)     # タンパク質数 × (1 + サンプル数)
```

- 結合結果の保存（ファイル名は任意）

```r
write_csv(merged, "merged_proteome.csv")
```

## Venn図でサンプル間比較

- 検出されたタンパク質（Score > 0）のリストを、サンプルごとに作成
  - Venn図は**最大5サンプル**まで。比較したいサンプルを選んでください

```r
venn_samples <- sample_names[1:4]     # ← 比較したいサンプルを選ぶ
sets <- lapply(venn_samples, function(s) merged$Accession[merged[[s]] > 0])
names(sets) <- venn_samples
```

- Venn図の描画

```r
# VennDiagramがログファイルを作らないようにする設定
invisible(futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger"))

venn.plot <- venn.diagram(
  x = sets,
  filename = NULL,      # ファイルに保存せず、メモリ上に保持
  fill = c("skyblue", "pink1", "mediumorchid", "lightgreen", "orange")[seq_along(sets)],
  alpha = 0.5,
  cex = 1.2,
  cat.cex = 1.2,
  main = "Proteome Overlap"
)

grid.newpage()
grid.draw(venn.plot)
```

### 【参考】Rにおける色指定

- [[統計グラフの色（三重大学名誉教授 奥村晴彦 先生）](https://okumuralab.org/~okumura/stat/colors.html)](https://okumuralab.org/~okumura/stat/colors.html)

## PCA解析

- 行列に変換 → Log2変換 → 全サンプルで同じ値のタンパク質を除外

```r
# タンパク質 × サンプルの行列（行名 = Accession）
score_mat <- merged |>
  column_to_rownames("Accession") |>
  as.matrix()

# Log2変換（+1 は log(0) を避けるため）
log_mat <- log2(score_mat + 1)

# 全サンプルで同じ値のタンパク質は標準化できないので除く
log_mat <- log_mat[apply(log_mat, 1, sd) > 0, , drop = FALSE]
dim(log_mat)
```

- 行／列を入れ換え（行 = サンプル）、分散をそろえてPCAを実行

```r
pca_res <- prcomp(t(log_mat), center = TRUE, scale. = TRUE)
summary(pca_res)
```

- PCA結果の図示

```r
pca_df <- as.data.frame(pca_res$x)
pca_df$Sample <- rownames(pca_res$x)

pct <- round(summary(pca_res)$importance[2, 1:2] * 100, 1)   # PC1, PC2 の寄与率（%）

ggplot(pca_df, aes(x = PC1, y = PC2, color = Sample, label = Sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1.2, size = 4) +
  theme_minimal() +
  labs(
    title = "PCA of Proteome Data (log2 + scaled)",
    x = paste0("PC1 (", pct[1], "%)"),
    y = paste0("PC2 (", pct[2], "%)")
  )
```

## 階層的クラスタリング

- 階層的クラスタリングの図示

```r
pheatmap(
  log_mat,
  scale = "row",                       # 行方向のz-score（パターン重視）
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  clustering_method = "average",
  show_rownames = FALSE
)
```

- 階層的クラスタリングの図示（2サンプル以上で検出されたタンパク質のみ）

```r
# 検出されたサンプル数（Score > 0）を数える
det_cnt <- rowSums(score_mat[rownames(log_mat), ] > 0)

# 2サンプル以上で検出されたタンパク質だけを残す
mat_2 <- log_mat[det_cnt >= 2, , drop = FALSE]

pheatmap(
  mat_2,
  scale = "row",
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  clustering_method = "average",
  show_rownames = FALSE,
  annotation_row = data.frame(Detected = det_cnt[rownames(mat_2)])
)
```