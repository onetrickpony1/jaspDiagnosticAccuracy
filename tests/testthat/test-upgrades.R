context("ROC Curve: upgrades of saved files")

# inst/Upgrades.qml renames options of older versions when JASP opens a saved file. JASP applies it (jasp-desktop
# QMLComponents/modules/upgrader); these tests cannot run that code, so they read the Upgrade entries the same way
# and apply them to the options saved in every upgrade-<version>-aSAH.jasp here (the aSAH example as saved with
# that version of the module).
#
# How JASP picks the entries (Upgrades::findClosestVersion, DynamicModule::upgradeOptions): it takes the entry for
# the analysis whose fromVersion is the saved version or, if there is none, the lowest fromVersion above it. After
# that entry the analysis has its toVersion, and JASP looks again from there, until no entry is left. An entry
# for "*" also counts, but these tests accept only "rocCurve": Upgrades::applyUpgrade looks up the entry by the
# analysis's own name, so an entry only for "*" breaks there. A ChangeRename whose old name is missing is skipped; one whose new name is
# already there is an error.

upgradesFile    <- function() testthat::test_path("..", "..", "inst", "Upgrades.qml")
descriptionFile <- function() testthat::test_path("..", "..", "DESCRIPTION")
exampleFiles    <- function() sort(Sys.glob(testthat::test_path("upgrade-*-aSAH.jasp")))

# JASP's Version: up to four numbers, missing ones count as 0, so "0.1" is the same as "0.1.0".
# Careful with a module version 1.0.0: Upgrader::_upgradeOptionsFromJaspFile reads a stored version "1" as 0.8.2
# when the analysis has no "module" key, as in these files, so a file saved with 1.0.0 would not upgrade as
# expected. The second test refuses upgrade-1.0.0-* files until that has been checked in JASP.
jaspVersion <- function(x) {
  x <- as.character(x)
  stopifnot(grepl("^[0-9]+(\\.[0-9]+){0,3}$", x))
  parts <- strsplit(x, ".", fixed = TRUE)[[1]]
  package_version(paste(c(parts, rep("0", 4 - length(parts))), collapse = "."))
}

# The text inside the braces that open at position `open` (the "{").
braceBlock <- function(text, open) {
  chars <- strsplit(substring(text, open), "")[[1]]
  depth <- cumsum((chars == "{") - (chars == "}"))
  end   <- which(depth == 0)[1]
  stopifnot(!is.na(end))
  paste(chars[seq(2, end - 1)], collapse = "")
}

# Every Upgrade entry, in file order: functionName, newFunctionName, fromVersion, toVersion, its ChangeRename
# pairs and the names of any other changes in it.
readUpgrades <- function() {
  lines <- readLines(upgradesFile(), warn = FALSE)
  qml   <- paste(sub("//.*$", "", lines), collapse = "\n")
  starts <- gregexpr("\\bUpgrade\\s*\\{", qml, perl = TRUE)[[1]]
  if (starts[1] == -1) return(list())
  lapply(seq_along(starts), function(i) {
    block <- braceBlock(qml, starts[i] + attr(starts, "match.length")[i] - 1)
    field <- function(name) {
      hit <- regmatches(block, regexec(paste0("\\b", name, ":\\s*\"([^\"]*)\""), block, perl = TRUE))[[1]]
      if (length(hit) == 2) hit[2] else NA_character_
    }
    renames  <- regmatches(block, gregexpr("ChangeRename\\s*\\{[^}]*\\}", block))[[1]]
    changes  <- regmatches(block, gregexpr("\\b[A-Z][A-Za-z]*(?=\\s*\\{)", block, perl = TRUE))[[1]]
    list(
      functionName    = field("functionName"),
      newFunctionName = field("newFunctionName"),
      fromVersion     = field("fromVersion"),
      toVersion       = field("toVersion"),
      from            = sub(".*\\bfrom:\\s*\"([^\"]+)\".*", "\\1", renames, perl = TRUE),
      to              = sub(".*\\bto:\\s*\"([^\"]+)\".*", "\\1", renames, perl = TRUE),
      otherChanges    = setdiff(changes, "ChangeRename"),
      conditional     = grepl("\\bcondition\\s*:", renames, perl = TRUE)
    )
  })
}

# The entries JASP applies, in order, to an analysis `functionName` saved with `version`.
upgradeChain <- function(upgrades, functionName, version) {
  chain   <- list()
  version <- jaspVersion(version)
  repeat {
    fits <- Filter(function(u) u$functionName %in% c(functionName, "*") && jaspVersion(u$fromVersion) >= version, upgrades)
    if (length(fits) == 0) break
    froms     <- do.call(c, lapply(fits, function(u) jaspVersion(u$fromVersion)))
    atClosest <- fits[froms == min(froms)]
    step <- Find(function(u) identical(u$functionName, functionName), atClosest, nomatch = atClosest[[1]])
    if (length(chain) > 20) stop("Upgrades.qml has a loop for ", functionName)
    chain[[length(chain) + 1]] <- step
    if (!is.na(step$newFunctionName) && step$newFunctionName != "") functionName <- step$newFunctionName
    version <- jaspVersion(step$toVersion)
  }
  chain
}

# The ChangeRename entries of `chain`, applied to `options` as JASP does.
applyChain <- function(options, chain) {
  for (step in chain)
    for (i in seq_along(step$from)) {
      if (!step$from[i] %in% names(options)) next
      if (step$to[i] %in% names(options))
        stop("Cannot rename '", step$from[i], "' to '", step$to[i], "': the options already have '", step$to[i], "'")
      options[[step$to[i]]]   <- options[[step$from[i]]]
      options[[step$from[i]]] <- NULL
    }
  options
}

readSavedAnalyses <- function(file) {
  dir <- tempfile()
  on.exit(unlink(dir, recursive = TRUE))
  utils::unzip(file, files = "analyses.json", exdir = dir)
  jsonlite::fromJSON(file.path(dir, "analyses.json"), simplifyVector = FALSE)[["analyses"]]
}

# Options added to the form since a release, by that release: a file saved with that version or an earlier one
# lacks them. JASP gives such an option its default when it opens the file: AnalysisForm::bindTo takes a saved
# value only when the file has the option's name, and JASPControl::_setInitialized binds a control without one to
# its default (createJson()) (jasp-desktop 1204d18, the commit of JASP 0.99.0: QMLComponents/analysisform.cpp
# lines 775 to 799, QMLComponents/controls/jaspcontrol.cpp line 920). So a new option with a default needs no
# Upgrade entry. A renamed option is not new: the file has it under its old name, which needs a ChangeRename.
optionsAddedSince <- list(
  "0.1.1" = c("comparisonTableCorrectionHolm")
)

# The options a file saved with `version` may lack: those added since that version or a later one.
optionsNewSince <- function(version) {
  keep <- vapply(names(optionsAddedSince), function(v) jaspVersion(v) >= jaspVersion(version), logical(1))
  unname(unlist(optionsAddedSince[keep]))
}

descriptionVersion <- function() package_version(read.dcf(descriptionFile(), fields = "Version")[1, 1])

# The names of all options of the form. Since jaspTools#91, analysisOptions() reads them from the QML form but
# leaves out the options whose default is an empty list, such as the variables list `tests` (jaspTools
# R/options.R, dropEmptyListOptions). Those come from jaspSyntax, which parses the same form, when it is there.
formOptionNames <- function() {
  known <- names(jaspTools::analysisOptions(analysisName))
  if (requireNamespace("jaspSyntax", quietly = TRUE)) {
    qml <- testthat::test_path("..", "..", "inst", "qml", "RocCurve.qml")
    parsed <- jaspSyntax::parseQmlOptions(qml, includeMeta = FALSE, includeTypeOptions = FALSE, isolated = FALSE)
    known <- union(known, names(parsed))
  }
  known
}

test_that("Upgrades.qml has well-formed entries, for rocCurve, up to the version in DESCRIPTION", {
  skip_if_not(file.exists(upgradesFile()) && file.exists(descriptionFile()))
  upgrades <- readUpgrades()
  expect_true(length(upgrades) > 0)
  formOptions <- formOptionNames()

  for (u in upgrades) {
    label <- paste0("Upgrade ", u$fromVersion, " to ", u$toVersion)
    expect_identical(u$functionName, analysisName, label = paste(label, "functionName"))
    expect_true(jaspVersion(u$fromVersion) < jaspVersion(u$toVersion), label = paste(label, "goes up"))
    expect_true(jaspVersion(u$toVersion) <= descriptionVersion(), label = paste(label, "toVersion <= DESCRIPTION"))
    # These tests only know ChangeRename; another kind of change needs the tests extended first.
    expect_identical(u$otherChanges, character(0), label = paste(label, "changes other than ChangeRename"))
    # A ChangeRename with a condition applies only to some files; these tests would apply it to all of them.
    expect_false(any(u$conditional), label = paste(label, "has a ChangeRename with a condition, which these tests do not handle"))
    expect_identical(length(u$from), length(u$to), label = paste(label, "from and to"))
    expect_false(anyDuplicated(u$from) > 0, label = paste(label, "renames each option once"))
  }

  # JASP refuses a second entry with the same fromVersion for the same analysis.
  keys <- vapply(upgrades, function(u) paste(u$functionName, format(jaspVersion(u$fromVersion))), character(1))
  expect_false(anyDuplicated(keys) > 0)

  # The last entry of the chain from the oldest entry ends at most at the version in DESCRIPTION.
  oldest <- min(do.call(c, lapply(upgrades, function(u) jaspVersion(u$fromVersion))))
  chain  <- upgradeChain(upgrades, analysisName, oldest)
  expect_true(length(chain) > 0)
  expect_true(jaspVersion(chain[[length(chain)]]$toVersion) <= descriptionVersion())

  # Each renamed option, followed through the rest of the chain, ends up with a name the form knows.
  for (k in seq_along(chain))
    for (old in chain[[k]]$from) {
      renamed <- names(applyChain(stats::setNames(list(TRUE), old), chain[k:length(chain)]))
      expect_true(renamed %in% formOptions, label = paste0("'", old, "' becomes '", renamed, "', an option of the form"))
    }

  first <- Filter(function(u) jaspVersion(u$fromVersion) == jaspVersion("0.1.0"), upgrades)
  expect_equal(length(first), 1L, label = "number of entries from 0.1.0")
  first <- first[[1]]
  expect_identical(first$fromVersion, "0.1.0")
  expect_identical(first$toVersion, "0.1.1")
  expect_identical(first$from, c("bootstrapReplicates", "compareMarkers"))
  expect_identical(first$to, c("bootstrapSamples", "comparisonTable"))
  expect_false(any(first$from %in% formOptions))
})

test_that("Every saved example file, upgraded as Upgrades.qml says, has only the form's options and runs", {
  skip_if_not(file.exists(upgradesFile()))
  files <- exampleFiles()
  expect_true(length(files) > 0)
  expect_true(any(basename(files) == "upgrade-0.1.0-aSAH.jasp"))
  upgrades    <- readUpgrades()
  formOptions <- jaspTools::analysisOptions(analysisName)
  lastTo      <- max(do.call(c, lapply(upgrades, function(u) jaspVersion(u$toVersion))))

  for (file in files) {
    label        <- basename(file)
    nameVersion  <- sub("^upgrade-(.*)-aSAH\\.jasp$", "\\1", label)
    if (jaspVersion(nameVersion) == jaspVersion("1"))
      stop(label, ": JASP reads a stored version 1 as 0.8.2 (see jaspVersion above); check this file in JASP and extend the test first")
    analyses     <- readSavedAnalyses(file)
    expect_equal(length(analyses), 1L, label = paste(label, "number of analyses"))
    analysis     <- analyses[[1]]
    expect_identical(analysis$dynamicModule$analysisEntry, analysisName, label = paste(label, "analysis"))
    savedVersion <- analysis$dynamicModule$moduleVersion
    expect_true(jaspVersion(savedVersion) == jaspVersion(nameVersion), label = paste(label, "saved version matches its name"))

    chain <- upgradeChain(upgrades, analysisName, savedVersion)
    # The chain reaches the newest renames: it ends at the last toVersion, or the file is newer than every entry.
    endVersion <- if (length(chain) > 0) jaspVersion(chain[[length(chain)]]$toVersion) else jaspVersion(savedVersion)
    expect_true(endVersion >= lastTo, label = paste(label, "chain reaches the last toVersion"))

    options <- analysis$options
    options[[".meta"]] <- NULL
    if (label == "upgrade-0.1.0-aSAH.jasp")
      expect_true(all(c("bootstrapReplicates", "compareMarkers") %in% names(options)), label = paste(label, "old names saved"))
    options <- applyChain(options, chain)
    unknown <- setdiff(names(options), formOptionNames())
    expect_identical(unknown, character(0), label = paste(label, "saved options the form does not know"))

    # Every option of the form is in the file, except options added since the file's version, which must have a
    # default in the form (optionsAddedSince). A renamed option that no ChangeRename covers fails here (its new
    # name is missing) and above (its old name is unknown).
    # formOptionNames(), not names(formOptions): analysisOptions() leaves out options whose default is an empty
    # list, such as `tests`, so a file without them would pass unnoticed.
    missing <- setdiff(formOptionNames(), names(options))
    allowed <- optionsNewSince(savedVersion)
    expect_identical(setdiff(missing, allowed), character(0),
                     label = paste(label, "options of the form missing from the file that are not new since its version"))
    for (name in intersect(missing, allowed))
      expect_false(is.null(formOptions[[name]]), label = paste(label, name, "has a default in the form"))

    if (label == "upgrade-0.1.0-aSAH.jasp") {
      expect_equal(options$bootstrapSamples, 2000)
      expect_true(isTRUE(options$comparisonTable))
    }

    # Options added after the file was saved get the form's defaults, as in JASP.
    for (name in setdiff(names(formOptions), names(options))) options[[name]] <- formOptions[[name]]
    options$outcome <- options$outcome$value
    options$tests   <- unlist(options$tests$value)
    results <- jaspTools::runAnalysis(analysisName, asahData(), options, quiet = TRUE)
    expectNoError(results)
    # The 0.1.0 example file has "Compare markers" on, so the comparison table must be there after the renames.
    if (label == "upgrade-0.1.0-aSAH.jasp")
      expect_equal(length(getRows(results, "comparisonTable")), 3L)
    # Options added later are off by default, so the comparison table keeps the columns it had: no Holm column.
    if (isTRUE(options$comparisonTable)) {
      fields <- vapply(getTableElement(results, "comparisonTable")[["schema"]][["fields"]], `[[`, "", "name")
      expect_identical(fields, c("marker1", "marker2", "n", "difference", "lower", "upper", "z", "p"),
                       label = paste(label, "comparison table columns"))
    }
  }
})

test_that("The list of options added since a release names options of the form that have a default", {
  formOptions <- jaspTools::analysisOptions(analysisName)
  for (version in names(optionsAddedSince)) {
    expect_true(jaspVersion(version) <= descriptionVersion(), label = paste(version, "is at most DESCRIPTION"))
    for (name in optionsAddedSince[[version]]) {
      expect_true(name %in% names(formOptions), label = paste(name, "is an option of the form"))
      expect_false(is.null(formOptions[[name]]), label = paste(name, "has a default"))
    }
  }
  # A file saved with 0.1.1 or 0.1.0 may lack the Holm option; a newer one may not.
  expect_true("comparisonTableCorrectionHolm" %in% optionsNewSince("0.1.0"))
  expect_true("comparisonTableCorrectionHolm" %in% optionsNewSince("0.1.1"))
  expect_false("comparisonTableCorrectionHolm" %in% optionsNewSince("0.1.2"))
})
