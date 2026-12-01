# Rules for Claude in FDR_itu_337

- MATLAB R2025b; use built-ins first (matlab-builtin-first). Functions take
  `app` first, use `arguments` blocks, `_revN` names, and `error()` with
  identifiers.
- Every function in `src/` has `tests/test_<name>.m` (class-based,
  inheriting `fdr_test_base`); expected values are worked by hand in comments.
  Commit tests before the code they test.
- Cite the ITU-R or CFR source for every mask breakpoint and constant.
- Public and cleared material only.
