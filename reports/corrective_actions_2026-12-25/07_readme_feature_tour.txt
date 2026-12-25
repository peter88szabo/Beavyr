README FEATURE TOUR AND IMAGE PRESENTATION
==========================================
Status: RESOLVED after iterative user review.
Commits:
- 07da1d73f89ede5783cbb23c66a9dd724fbfd007
- eec68813a6550ce52d33841f49639e883ad57e14
- ee0a1df1b0b803eea53d842c3dca079ba30cc388
Report written retrospectively: 2026-12-25.

Problem
-------
The main GitHub page had excessive text, outdated screenshots, and an unappealing
structure. During revision, the original affiliation/installer header was
accidentally changed, Molecule Editor images became too small or vertically
squeezed, Methods needed more detail, and UV-Vis needed to be distinct from
Postprocessing.

Cause
-----
The page had grown into a manual rather than a short feature tour, and iterative
image/layout edits did not consistently preserve the original header or image
aspect ratios.

Correction
----------
- Restored the original upper header, affiliation, purpose, and installer table.
- Rebuilt the lower page as a concise capability tour using current Images/
  screenshots, with short capability descriptions rather than manual text.
- Expanded Methods sufficiently and presented all three Molecule Editor images
  as large stacked subsections.
- Used width-only image sizing without vertical squeezing/cropping.
- Separated UV-Vis Spectra from Postprocessing and ordered the remaining feature
  sections around conformer search, TS guesses, surfaces, and PES sampling.

Resolution and verification
---------------------------
The user reviewed successive rendered versions and explicitly approved the later
layout apart from the specifically requested corrections, which were then made.
The commits were pushed. The subsequent full scientific suite passed 1806 tests
with 0 failures and 63 ignored (evidence/fix3-full-suite-final.log). There is no
separate automated image-rendering test, so visual approval is not misreported as
one.

Remaining limitations
---------------------
This is intentionally a short feature tour, not comprehensive documentation.
Future screenshot or feature changes still require visual review.
