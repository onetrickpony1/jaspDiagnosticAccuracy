# Releasing

This repository has two public branches:

- `main` holds the released version. It changes only at a release.
- `dev` is where new features and fixes land first, including ones that are still being checked. Pull requests go to `dev`.

A change can go to `dev` once its tests pass and a review has passed it. A change that users will notice also gets a line in `CHANGELOG.md` under "## Unreleased". A feature that is not finished can be on `dev` if the README and the help page mark it as experimental.

## Checklist: merging `dev` into `main`

A release puts all of `dev` on `main`. Every step is done on the exact commit that will be released, so the release preparation comes first.

1. Prepare the release on `dev`. Bump the version in `DESCRIPTION`. If options were renamed since the last release, add a new `Upgrade` to `inst/Upgrades.qml` with `fromVersion` set to the last release and `toVersion` to the new version, holding those renames. Keep the existing entries unchanged: JASP applies the entry whose `fromVersion` matches the saved file's version, then the next ones in turn. Move the "## Unreleased" entries in `CHANGELOG.md` under the new version with the date. Commit this. It is the release candidate, and the steps below test it.
2. Tests and validation pass. The unit tests pass on GitHub Actions (the `unit-tests` workflow) and locally. The validation runs with every check passing: `Rscript dev/validation/reference.R` from the repository root, in an R that has pROC and ROCR (`dev/validation/README.md` says which versions and how).
3. One review of the whole change. A reviewer reads the full difference between `main` and `dev`, not each change on its own, because problems often come from how changes interact.
4. The real app. Build the `.JASPModule` files from this commit: Windows and macOS with the `build-bundles` workflow, Linux on a Linux machine with the JASP Flatpak (the workflow does not build it). Install them in JASP on Linux and Windows at least, and run ROC Curve with every option on the example files, with screenshots. Test macOS too whenever someone can.
5. Old saved files still open. A `.jasp` file saved with each earlier release opens with the same settings and output. `tests/testthat/test-upgrades.R` checks the option renames on the files in `tests/testthat`; the app check opens the files themselves. At each release, save the aSAH example with the new version, and add it to `tests/testthat` as `upgrade-X.Y.Z-aSAH.jasp` for the next one. `test-upgrades.R` checks every such file.
6. The texts are true. The README, the help pages and the changelog are checked against the module's behaviour and their sources. Every claim has evidence.
7. No new bugs. No open issue with the `bug` label was caused by a change since the last release. Nothing experimental is shown to users without being marked as experimental.
8. The maintainer's decision. There is no minimum time on `dev`. The maintainer decides when a release candidate goes to `main`, usually at the points `ROADMAP.md` marks as releases, and may try it in JASP first. If anything changes before then, the steps above start again on the new commit.
9. The release. Fast-forward `main` to the tested commit, so `main` gets no new merge commit. Tag it `vX.Y.Z`, and publish the release with the module files built in step 4.

## Urgent fixes

If a serious bug turns up in a release, the fix starts from `main`, on its own branch, and its pull request targets `main`, not `dev`. It goes out as a patch release after steps 1, 2, 4, 6 and 9 above; the full review of `dev`, the old-file check and step 8 are skipped. Then `main` is merged into `dev`.
