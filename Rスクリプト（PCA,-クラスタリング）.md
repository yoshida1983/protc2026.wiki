> **【重要】Mascotの Score について**
> Mascot の Score は、ペプチドの同定の確からしさをもとにした値で、**タンパク質の量を表す定量値ではありません**。
> ここでは、Rでの一連の解析フロー（ファイルの結合 → Venn図 → PCA → 階層的クラスタリング）を体験することを目的に、**Score を便宜的に強度の代わりに使います**。
> 結果の生物学的な解釈には使わないでください。また、Score が 0 のタンパク質は「そのサンプルでは同定されなかった」ことを意味します。

## Mascot結果の準備

表計算ソフトは使わず、Rだけで進めます。

1. RStudio で新しいプロジェクトを、デスクトップに作成
   - File → New Project → New Directory → New Project
   - Directory name：適宜（半角英数字がおすすめ。例：`protc2026`）
   - Create project as subdirectory of：Desktop
2. 1つ前のコマでダウンロードした **csvファイル（8サンプル分）** を、作成したプロジェクトのフォルダにコピー＆ペースト
3. RStudio の【右下】「Files」に、csvファイルが表示されていることを確認
   - 表示されない場合は、Files の更新ボタン（丸い矢印）を押す
4. File → New File → R Script でスクリプトを開き、以下のコードを貼り付けて、上から順に実行（Ctrl + Enter）

> プロジェクトを作成すると、そのフォルダが作業ディレクトリになります。`setwd()` は不要です。

## Rの準備

- パッケージの読み込み

```r
# パッケージのインストール（初回のみ、先頭の「#」を消して実行）
# install.packages(c("tidyverse", "VennDiagram", "pheatmap"))

library(tidyverse)     # dplyr, readr, purrr, ggplot2 などをまとめて読み込む
library(VennDiagram)
library(pheatmap)
```

- 作業ディレクトリの確認（プロジェクトのフォルダになっているはず）

```r
getwd()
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

- csvファイルの一覧を確認（8ファイル分が表示されればOK）

```r
files <- list.files(pattern = "\\.csv$")

# 後で保存する結合結果（merged_proteome.csv）は入力ではないので除く
files <- setdiff(files, "merged_proteome.csv")
files
```

- サンプル名（ファイル名から「.csv」を除いたもの）

```r
sample_names <- tools::file_path_sans_ext(files)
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

## シロイヌナズナ以外・GFPを除く

Mascotの結果には、シロイヌナズナ以外のタンパク質（コンタミネーションなど）や、GFPが含まれていることがあります。まず結果を見て確認し、その後に除きます。

- Accessionの形を確認（先頭20個）

```r
head(merged$Accession, 20)
```

- シロイヌナズナのIDの形ではないもの、GFPを含むものを探す
  - シロイヌナズナのIDは、`AT` + 染色体番号（1〜5、葉緑体 `C`、ミトコンドリア `M`）+ `G` + 5桁の数字（例：`AT1G01010.1`）

```r
at_pattern <- "^AT[1-5CM]G[0-9]{5}"    # ← Accessionの形が違う場合は、上で確認した形に合わせて変更
is_at  <- str_detect(merged$Accession, at_pattern)
is_gfp <- str_detect(merged$Accession, regex("GFP", ignore_case = TRUE))

# 除かれるもの（どんなものか、内容を確認）
merged$Accession[!is_at | is_gfp]
```

- シロイヌナズナ以外とGFPを除く

```r
if (sum(is_at) == 0) stop("シロイヌナズナのIDが1つも見つかりません。at_pattern を確認してください")

merged <- merged[is_at & !is_gfp, ]
dim(merged)     # 除いた後のタンパク質数 × (1 + サンプル数)
```

- 結合結果の保存（ファイル名はこのまま。変えると、次に実行したときにcsvの一覧に混ざります）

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