# Changelog

All notable changes to mp-numerics are documented in this file.
Format follows [Conventional Commits](https://www.conventionalcommits.org/).
The file starts on 2027-01-01; earlier changes are in the git history.

## [Unreleased]

### Added

- **The decompositions study covers the singular value decomposition, in 61 number types** (#40, part of #14), with three report pages. One-sided Jacobi keeps the small singular values of graded matrices, in takums too and in part in posits, and Golub-Kahan loses them. `decompositions_study --study svd` runs this part.
- `golub_kahan_svd.hpp`: an SVD by bidiagonalization and implicit QR, for any number type (#40). MTL5's generic `svd` is a Jacobi iteration, and this is the reference the study compares it with.
- `test_svd`: both methods across number types (#40).
- **The decompositions study covers the Hessenberg and Schur forms, in 61 number types** (#38, part of #14), with two report pages. Their backward error stays below 30 eps in every type but fixed point, whatever the condition number. `decompositions_study --study qr,schur` selects the parts to run.
- `test_schur`: `mtl::schur` in posits, takum and half precision (#38).
- **The QR and least-squares study covers 61 number types, up from 12** (#36, part of #14): cfloat at 14 sizes from 8 to 256 bits in three variants, lns, takum, `dd` and `qd`. Two report pages are new, on the number systems and on usable range against precision. `decompositions_study --jobs N` runs the types on N threads.
- **Studies can be reports of several pages on the documentation site** (#31). A study's `README.md` is the introduction, and each file under its `report/` is a page below the study's address. `CLAUDE.md` describes the layout and the rules for study pages.

### Changed

- **MTL5 5.31, the next release, is the minimum** (#36, #38, #40). Three tests rely on its `qr_factor`, which stores the reflector's β as the pivot, and on its corrected `schur` (mtl5#1231) and `svd` (mtl5#1236, mtl5#1239). An older installed MTL5 is passed over, and `main` is fetched.
- The QR and least-squares report is now titled "Orthogonal decompositions across number systems" (#38). Its address is the same.
- **`qr_factor_recomputed_pivot` replaces `qr_factor_stored_beta` and `householder_beta` in `householder_qr.hpp`** (#36). MTL5 now stores the pivot itself, so the header keeps the other form, for comparison.
- **The Givens/Householder study is a multi-page report** (#31, issue #30). An introduction with an index replaces the single long page. New figures carry the qualitative comparisons, and no table has more than 12 rows.
- **The QR and least-squares study is a multi-page report** (#33, issue #32). 11 pages, with five new figures and four short tables in place of 18 tables.
- **The Givens/Householder results come from current Universal** (#34). The earlier ones used a version with a wrong double-double square root and wrong limits for some types. The safe-scaled rotation is now accurate in `dd` and `qd`, and fails in 4 of 81 types, not 1. The page on defects found in Universal is removed.
- Each study's group in the site's sidebar is collapsed unless one of its pages is open (#33).

### Fixed

- `decompositions_study` ends with an error when it cannot write a result file, or when an option lacks its value (#38). It used to report success, or take the option for the output directory.
- **The QR and least-squares study said that the usable ranges of Householder and Givens QR differ by two decades or more in four types** (#33). They are within one decade of each other in every type. `summarize.py` rounded condition numbers down to a power of ten, so 9.98e5 printed as 1e5; it now prints two digits.
- The `plot.py` of both studies skips the report figures, with a message, when a run lacks the types they need, and in the QR study also when it lacks the matrix sizes, as a `--quick` run does (#31, #33).
