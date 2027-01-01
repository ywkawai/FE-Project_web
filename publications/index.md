---
layout: page
title: FE-Project publications
---

{% comment %}
  Data: _data/publications.yml
  - general: reference papers to cite (BibTeX shown when `bibtex:` is given)
  - papers:  all publications, newest year first (entries with lang: ja are skipped)
{% endcomment %}

## General References

If you use FE-Project or SCALE-DG in your research, please cite the following papers.

<ul class="pub-list">
{% for paper in site.data.publications.general %}
  <li>{% include pub-card.html paper=paper %}</li>
{% endfor %}
</ul>

## Publications

{% assign papers = site.data.publications.papers | where_exp: "p", "p.lang != 'ja'" %}
{% include pub-list.html papers=papers %}

{% include bibtex-script.html %}
