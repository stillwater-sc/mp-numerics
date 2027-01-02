# Changelog

All notable changes to mp-numerics are documented in this file.
Format follows [Conventional Commits](https://www.conventionalcommits.org/).
The file starts on 2027-01-01; earlier changes are in the git history.

## [Unreleased]

### Added

- **The QR and least-squares study covers 61 number types, up from 12** (#36, part of #14): cfloat at 14 sizes from 8 to 256 bits in three variants, lns, takum, `dd` and `qd`. Two report pages are new, on the number systems and on usable range against precision. `decompositions_study --jobs N` runs the types on N threads.
- **Studies can be reports of several pages on the documentation site** (#31). A study's `README.md` is the introduction, and each file under its `report/` is a page below the study's address. `CLAUDE.md` describes the layout and the rules for study pages.

### Changed

- **MTL5 5.23 is the minimum** (#36). Its `qr_factor` stores the reflector's β as the pivot, which a test relies on. An older installed MTL5 is passed over, and `main` is fetched.
- **`qr_factor_recomputed_pivot` replaces `qr_factor_stored_beta` and `householder_beta` in `householder_qr.hpp`** (#36). MTL5 now stores the pivot itself, so the header keeps the other form, for comparison.
- **The Givens/Householder study is a multi-page report** (#31, issue #30). An introduction with an index replaces the single long page. New figures carry the qualitative comparisons, and no table has more than 12 rows.
- **The QR and least-squares study is a multi-page report** (#33, issue #32). 11 pages, with five new figures and four short tables in place of 18 tables.
- **The Givens/Householder results come from current Universal** (#34). The earlier ones used a version with a wrong double-double square root and wrong limits for some types. The safe-scaled rotation is now accurate in `dd` and `qd`, and fails in 4 of 81 types, not 1. The page on defects found in Universal is removed.
- Each study's group in the site's sidebar is collapsed unless one of its pages is open (#33).

### Fixed

- **The QR and least-squares study said that the usable ranges of Householder and Givens QR differ by two decades or more in four types** (#33). They are within one decade of each other in every type. `summarize.py` rounded condition numbers down to a power of ten, so 9.98e5 printed as 1e5; it now prints two digits.
- The `plot.py` of both studies skips the report figures, with a message, when a run lacks the types they need, and in the QR study also when it lacks the matrix sizes, as a `--quick` run does (#31, #33).
