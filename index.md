---
layout: default
title: FE-Project top page
lang: en
lead: "This project provides a library and sample programs for the discontinuous Galerkin methods (DGM). Furthermore, we provide an atmospheric model with a regional/global dynamical core based on DGM, SCALE-DG."
---

<!-- Global site tag (gtag.js) - Google Analytics -->
<script async src="https://www.googletagmanager.com/gtag/js?id=G-8KLNNQVBZF"></script>
<script>
  window.dataLayer = window.dataLayer || [];
  function gtag(){dataLayer.push(arguments);}
  gtag('js', new Date());

  gtag('config', 'G-8KLNNQVBZF');
</script>

{% include home-intro.html %}

## Overview

![Top Image]({{ '/assets/images/FE-project_top.png' | relative_url }})


## Contributors

- Main developers
  - [Yuta Kawai](https://researchmap.jp/ykawai1988/?lang=english)<sup>*1</sup> 
- Project design and Scientific decision 
  - Yuta Kawai<sup>*1</sup>, Seiya Nishizawa<sup>*1</sup> , and Hirofumi Tomita<sup>*1</sup>  
- Investigation and improvement of computational performance 
  - Xuanzhengbo Ren<sup>*2</sup> and Takahiro Katagiri <sup>*3</sup>

Affiliation: *1: [RIKEN Center for Computational Science](http://www.r-ccs.riken.jp/en/), Kobe in Japan; 2: The university of Tokyo, Tokyo in Japan; *3: Nagoya University, Nagoya in Japan; 

{% include home-cite.html %}

## Acknowledgements

This project is supported by 
[Developing strategies for coupling high-order dynamical core and physics processes considering future high-resolution atmospheric simulations](https://kaken.nii.ac.jp/ja/grant/KAKENHI-PROJECT-25K17471/)(MEXT KAKENHI Grant Number 25K17471; FY2025-), 
[Generative AI Spec-Driven Breakthrough of SCALE Modeling](https://spec-to-science.riken.jp/en/index.html)(MEXT Next-Generation Computational Science Global Reach
& Innovation Program; Grant Number JPMXP1920260210; FY2026-), and JICA and JST SATREPS (Grant Number: JPMJSA2109；FY2021-). 
The project was also supported by
[Moonshot Goal8 Realization of a society safe from the threat of extreme winds and rains by controlling and modifying the weather by 2050](https://www.jst.go.jp/moonshot/program/goal8/) ([Development of an atmospheric simulation model for probability estimation for local atmospheric phenomena](https://moonshot8-modeldev.riken.jp))(FY2022-FY2024) and [the Transformative Research Areas B: DNA Climate Science](https://dna-climate.org/) (MEXT KAKENHI Grant Number JP20H05731; FY2020-FY2023). 

The model development and validation experiments have been
performed using the supercomputers Oackbridge-CX and Wisteria at the University of Tokyo and Fugaku at RIKEN (Project ID: ra000005, hp200271, hp230278). 

The developers of FE-Project are grateful to Team SCALE for maintaining the SCALE library 
and developers of GFD-Dennou Club providing visualization tools. 
We also thank Dr. Hiroaki Miura, Keiichi Ishioka, and Yukio Masumoto 
for their valuable comments and suggestions. 
Dr. Ryuji Yoshida provides us a wonderful logo for SCALE-DG. 