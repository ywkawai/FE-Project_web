---
layout: default
title: 不連続ガラーキン法ライブラリと大気モデル SCALE-DG
lang: ja
lead: "FE-Project は、不連続ガラーキン法 (DGM) のライブラリとサンプルプログラムを提供しています。さらに、DGM に基づく領域・全球力学コアを備えた大気モデル SCALE-DG も提供しています。"
---

{% include analytics.html %}

{% include home-intro.html %}

## 概要 {#overview}

![FE-Project の概要図]({{ '/assets/images/FE-project_top.png' | relative_url }})


## 貢献者 {#contributors}

- 主開発者
  - [河合 佑太](https://researchmap.jp/ykawai1988/)<sup>*1</sup>
- プロジェクトの設計・科学的判断
  - 河合 佑太<sup>*1</sup>、西澤 誠也<sup>*1</sup>、富田 浩文<sup>*1</sup>
- 計算性能の調査・改善
  - Xuanzhengbo Ren<sup>*2</sup>、片桐 孝洋<sup>*3</sup>

所属: \*1: [理化学研究所 計算科学研究センター](https://www.r-ccs.riken.jp/)、\*2: 東京大学、\*3: 名古屋大学

{% include home-cite.html %}

## 謝辞 {#acknowledgements}

本プロジェクトは、以下の支援を受けています。

- 文部科学省 科学研究費助成事業「[将来的な高解像度大気計算を見据えた高精度力学コアと物理過程の結合手法の開発](https://kaken.nii.ac.jp/ja/grant/KAKENHI-PROJECT-25K17471/)」（課題番号 25K17471、2025年度–）
- 文部科学省 次世代計算科学グランドリーチプログラム「[生成AI仕様駆動による気象気候モデリング基盤 SCALE の飛躍](https://spec-to-science.riken.jp/en/index.html)」（課題番号 JPMXP1920260210、2026年度–）
- JICA・JST 地球規模課題対応国際科学技術協力プログラム (SATREPS)（課題番号 JPMJSA2109、2021年度–）

また、過去に以下の支援を受けました。

- ムーンショット型研究開発事業 [目標8「2050年までに、激甚化しつつある台風や豪雨を制御し極端風水害の脅威から解放された安全安心な社会を実現」](https://www.jst.go.jp/moonshot/program/goal8/)（[局地的気象現象の蓋然性の推定を可能にする気象モデルの開発](https://moonshot8-modeldev.riken.jp)、2022–2024年度）
- 文部科学省 科学研究費助成事業 学術変革領域研究(B)「[DNA気候学](https://dna-climate.org/)」（課題番号 JP20H05731、2020–2023年度）

モデルの開発と検証実験には、東京大学のスーパーコンピュータ Oakbridge-CX および Wisteria と、理化学研究所のスーパーコンピュータ「富岳」を利用しました（課題番号: ra000005, hp200271, hp230278）。

SCALE ライブラリを維持管理している Team SCALE と、可視化ツールを提供している地球流体電脳倶楽部の開発者の皆様に感謝いたします。
また、有益なご意見とご提案をくださった三浦 裕亮 博士、石岡 圭一 博士、升本 順夫 博士に感謝いたします。
SCALE-DG の素晴らしいロゴは、吉田 龍二 博士に作成していただきました。
