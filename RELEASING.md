# Releasing

This repository has two public branches:

- `main` holds the released version. It changes only at a release.
- `dev` is where new features and fixes land first, including ones that are still being checked. Pull requests go to `dev`.

A change can go to `dev` once its tests pass and a review has passed it, with a line in `CHANGELOG.md` under "## Unreleased". A feature that is not finished can be on `dev` if the README and the help page mark it as experimental.

## Checklist: merging `dev` into `main`

A release merges all of `dev` into `main`. Every step is done on the exact commit that will be released.

1. **Tests and validation pass.** The unit tests pass on GitHub Actions (the `unit-tests` workflow) and locally. The validation scripts in `dev/validation/` run with every check passing.
2. **One review of the whole change.** A reviewer reads the full difference between `main` and `dev`, not each change on its own, because problems often come from how changes interact.
3. **The real app.** The `.JASPModule` files are built from this commit (the `build-bundles` workflow) and installed in JASP on Linux and Windows at least. Every analysis is run with every option on the example files, with screenshots. macOS is tested too whenever someone can.
4. **Old saved files still open.** A `.jasp` file saved with the previous release opens with the same settings and output. `tests/testthat/test-upgrades.R` checks the option renames; the app check opens the file itself.
5. **The texts are true.** The README, the help pages and the changelog are checked against the module's behaviour and their sources. Every claim has evidence.
6. **No new bugs.** No open issue with the `bug` label was caused by a change since the last release. Nothing experimental is shown to users without being marked as experimental.
7. **A short wait.** The release candidate stays on `dev` for about a week before the release, so the maintainer and early testers can try it.
8. **The release.** Bump the version in `DESCRIPTION`. Move the "## Unreleased" entries in `CHANGELOG.md` under the new version with the date. Merge `dev` into `main`, tag the commit `vX.Y.Z`, build the module files and publish the release with them.

## Urgent fixes

If a serious bug turns up in a release, the fix starts from `main` on its own branch. It goes out as a patch release after its tests and a review. Then `main` is merged back into `dev`.
