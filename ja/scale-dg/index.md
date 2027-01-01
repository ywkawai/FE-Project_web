---
layout: page
title: 領域・全球大気モデル SCALE-DG
lang: ja
---

SCALE-DG は、高次精度の不連続ガラーキン法に基づく力学コアと、SCALE ライブラリの物理過程の基盤を組み合わせた大気モデルです。領域・全球の両方の大気シミュレーションに柔軟に利用できます。

## 簡単な説明 {#brief-description}

### 特徴 {#features}

* SCALE-DG だけで、3次元の領域計算と全球計算の両方に対応
  * DG ライブラリが提供するモデルフレームワークにより実現
* スーパーコンピュータでの並列計算
  * プロセス並列には MPI ライブラリ（2次元領域分割）、スレッド並列には OpenMP を使用
* 理想実験用の初期値データの生成
* NetCDF ファイルによる入出力
* 領域・全球の多様な理想ベンチマークテストを提供

### 力学コア {#dynamical-core}
* 支配方程式: 3次元完全圧縮非静力学方程式系
* 格子システム: 六面体有限要素、水平曲線座標系
  * 全球計算では立方球面座標を使用
  * 地形は地形に沿った座標系で表現
* 空間離散化: 節点型不連続ガラーキン法（例: Hesthaven and Warburton, 2007）
  * 数値精度に関わる多項式次数は任意に選択可能
  * 数値フラックス: Rusanov フラックス
  * 安定化の仕組み: 数値フラックスに伴う数値散逸と、陽的なモードフィルター
* 時間離散化: 各種のルンゲ・クッタ (RK) スキーム
  * 完全陽解法（水平・鉛直ともに陽解法; HEVE）
    * 古典的な 4s4o RK スキーム（4s4o は4段4次精度を表す）
    * 強安定性保持 (SSP) RK スキーム: 3s3o、4s3o、5s3o (Higueras and Roldan, 2018)、10s4o (Ketcheson, 2008)
  * 水平陽解法・鉛直陰解法 (HEVI)
    * 陰的・陽的 RK スキーム: ARK232 (Giraldo et al., 2013)、ARK324 (Kennedy and Carpenter, 2003)
* トレーサー輸送
  * 節点型 DGM による空間離散化に、リミター (Light and Durran, 2016) と SSP RK スキームを組み合わせて非負性を保証

### 物理過程 {#physical-processes}

[SCALE ライブラリ](https://scale.riken.jp/ja/)が提供するスキームに加えて、FE-Project/FElib 内で実装した簡略化スキームを利用できます。

◦: SCALE ライブラリのコンポーネントを用いたスキーム

* 乱流過程
  * Smagorinsky (1963) および Lilly (1962) 型のサブグリッドスケールモデル（Brown et al. (1994) と Scotti et al. (1993) による補正）
  * MYNN レベル 2.0 境界層スキーム (Nakanishi and Niino, 2006)
* 雲微物理過程
  * 3-class 1モーメントバルクスキーム◦ (Kessler, 1969)
  * 6-class 1モーメントバルクスキーム◦ (Tomita, 2008)
  * 大規模凝結スキーム
* 積雲対流過程
  * 湿潤対流調節 (Manabe et al., 1965)
* 放射過程
  * 灰色長波放射スキーム (Byrne and O’Gorman, 2013; Frierson et al., 2006)
  * 長波2バンド・短波1バンドのスキーム (Geen et al., 2016; Vallis et al., 2018)
* 地表面過程
  * 海洋モデル: スラブ海洋、または初期値に固定した海面水温 (SST)
  * 地表面フラックススキーム
    - 理想実験向けに係数を一定とした、運動量・熱・潜熱フラックスの簡略化バルク式
    - 熱と水蒸気の地表面フラックスを一定とするオプション◦（運動量は簡略化バルク式）

## ドキュメント {#documents}

SCALE-DG の解説文書は、[ドキュメントのページ]({{ '/ja/documents/' | relative_url }})から入手できます。

## 数値実験の例 {#example-of-numerical-experiments}

傾圧波や Held-Suarez 実験などの標準的なテストケースのシミュレーション結果は、[ギャラリー]({{ '/ja/gallery/' | relative_url }})で紹介しています。
