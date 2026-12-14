---
layout: page
title: Gallery (under construction)
---

This page summarizes links to pages where we demonstrate results of various numerical experiments using our DG models. In each page, the experiment setup and model configuration are also provided in addition to the simulation results.

{% comment %} The list of experiments is defined in `catalog:` of _data/gallery.yml {% endcomment %}
{% for sec in site.data.gallery.catalog %}
<section class="gallery-section">
  <h2>{{ sec.section }}</h2>
  {% if sec.items %}
  <ul class="sim-grid">
    {% for item in sec.items %}
    <li>{% include sim-card.html item=item %}</li>
    {% endfor %}
  </ul>
  {% endif %}
  {% if sec.planned %}
  <div class="planned">
    <span>Coming soon</span>
    <ul class="planned-list">
      {% for p in sec.planned %}<li>{{ p }}</li>{% endfor %}
    </ul>
  </div>
  {% endif %}
</section>
{% endfor %}
