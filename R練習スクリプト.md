## Palmer Penguins: PCA & Clustering 実習

### パッケージの準備
```r
install.packages(c("palmerpenguins", "tidyverse", "factoextra"))
library(palmerpenguins)
library(tidyverse)
library(factoextra)
```

### 1) データ準備
```r
# 数値変数だけを抽出し、NAを除去
peng <- penguins |>
  select(species, island, sex, bill_length_mm, bill_depth_mm,
         flipper_length_mm, body_mass_g) |>
  drop_na()

X <- peng |>
  select(bill_length_mm, bill_depth_mm, flipper_length_mm, body_mass_g)
```
### 2) PCA（主成分分析）
```r
# 標準化してPCA
pca <- prcomp(X, center = TRUE, scale. = TRUE)

# 寄与率の確認
summary(pca)

# スクリープロット（寄与率）
fviz_eig(pca)

# PCA 散布図（真のラベル=speciesで色分け）
fviz_pca_ind(pca,
             geom.ind = "point",
             col.ind  = peng$species, # 種で色分け
             legend.title = "Species",
             pointsize = 2)

# 変数の寄与（どの変数がどのPCに効いてるか）
fviz_pca_var(pca, col.var = "contrib")
```
### 3) k-means クラスタリング 
```r
# PCAのスコア（PC1, PC2）に対してクラスタリングするのが直感的
scores <- as.data.frame(pca$x[, 1:2])

# kの当たりをつける（エルボー法とシルエット）
fviz_nbclust(scores, kmeans, method = "wss")      # エルボー
fviz_nbclust(scores, kmeans, method = "silhouette") # シルエット

# 仮に k = 3 で実行
km <- kmeans(scores, centers = 3, nstart = 50)

# 結果の可視化（クラスタ色）
fviz_cluster(km, data = scores, geom = "point")

# 真の種（species）との対応をざっくり確認
table(Cluster = km$cluster, Species = peng$species)
```
### 4) 階層的クラスタリング 
```r
# 距離はユークリッド、結合法はWard.D2（よく使う組合せ）
d <- dist(scale(X))                 # 元の数値特徴を標準化して距離
hc <- hclust(d, method = "ward.D2")

# デンドログラム
plot(hc, labels = FALSE, hang = -1, main = "Hierarchical Clustering (Ward.D2)")

# k = 3 切断
grp <- cutree(hc, k = 3)

# PCA平面上で階層クラスタの結果を表示
scores$grp <- factor(grp)
ggplot(scores, aes(PC1, PC2, color = grp)) +
  geom_point(size = 2) +
  coord_equal() +
  theme_minimal() +
  labs(color = "HC group", title = "HC groups on PCA space")

# 真の種との対応
table(HC_Group = grp, Species = peng$species)
```