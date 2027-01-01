---
layout: page
title: インストール手順
lang: ja
---

## 依存ソフトウェアのインストール {#dependency-installation}

### 必須のソフトウェア {#required-software}

* Fortran 2008 に対応した Fortran コンパイラ
* MPI ライブラリ
* LAPACK
* NetCDF
* [SCALE ライブラリ](https://scale.riken.jp/ja/)

### 任意のソフトウェア {#optional-software}

* 可視化
  * [Xarray](https://xarray.dev)、[matplotlib](https://matplotlib.org)
  * [gpview (GPhys)](http://ruby.gfd-dennou.org/products/gphys/)

## SCALE ライブラリのインストール {#install-scale-library}
[SCALE のユーザーズガイド](https://scale.riken.jp/ja/documents/)をご覧ください。

## FE-Project のビルド {#build-fe-project}

1. 準備

  - 環境変数 SCALE_FE_SYS を設定します（sysdef ディレクトリを参照）。

  `% export SCALE_FE_SYS=MacOSX-gnu-ompi`（例）

  - SCALE ライブラリのあるディレクトリを設定します。

  `% export SCALE="~/workspace/scale-5.4.5/"`（例）

  - 開発版の SCALE ライブラリを使う場合は、次の変数を設定します。

  `% export SCALE_DEVELOP=T`

  - OpenMP によるスレッド並列を有効にする場合は、次の変数を設定します。

  `% export SCALE_ENABLE_OPENMP=T`

  - 必要に応じて、NetCDF ライブラリのあるディレクトリを設定します。

  `% export NETCDF="/ap/netcdf4-fortran/4.7.3/"`（例）

2. FElib のディレクトリでライブラリをビルド

 `% cd rootdir/FElib/src/`

 `% make`

## 簡単なサンプルプログラムのコンパイルと実行 {#compile-and-run-simple-sample-programs}

 例えば sample/advect1d の場合は、次のようにします。

 `% cd rootdir/sample/advect1d/`

 `% make`

## 大気モデルのコンパイルと実行 {#compile-and-run-atmospheric-models}

 3次元非静力学大気モデルをビルドし、重力流などの理想実験を行う場合は、次のようにします。

 `% cd rootdir/model/atm_nonhydro3d/test/case/density_current`

 `% make`

 `% make run`

 'visualize' ディレクトリには、シミュレーション結果を可視化するための matplotlib を用いた Python スクリプトが用意されています。
