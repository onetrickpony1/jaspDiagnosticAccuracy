#
# Copyright (C) 2026 onetrickpony1
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

# Threshold digits ----
# JASP shows a number cell with the format "sf:d" in one of two ways (jasp-desktop Desktop/html/js/utils.js,
# formatColumn, upstream development at commit 4e7f434, lines 347-357; JASP 0.99.0, commit 1204d18, has the same
# lines):
# - when |x| >= 10^d or |x| >= 1e6 (utils.js line 250, fixed): Number.toExponential(d - 1). This rounds the
#   exact value of the double. A value exactly halfway goes away from zero (ECMAScript picks the larger n).
#   1234.55, the double 1234.549999999999954..., shows as 1.2345e+3 with d = 5.
# - otherwise, and for 0 (lines 343-345): formatPrecision (lines 52-58), Intl.NumberFormat with d significant
#   digits. ICU rounds the shortest decimal that reads back as the same double, halfway away from zero
#   (rounding mode "halfExpand"). 1234.55 shows as 1234.6 with d = 5, and 1.005 as 1.01 with d = 3.
# The functions below mirror both with decimal digits instead of doubles, so the check matches what users see.
# R's signif() differs: it gives 0.12 for 0.125 with d = 2, where JASP shows 0.13.
# With a fixed number of decimals set in JASP's preferences (dp, line 166; fixDecimals, line 170), JASP shows
# every number with those decimals instead (lines 349 and 357), and this rule does not apply.

# A decimal below is a list of: sign; exp, the exponent of the first significant digit; head, the first 15
# significant digits as a whole number; following, the 16th digit; and tail, whether any digit after the 15th
# is non-zero. Every field is a number, so a decimal costs little memory.

# Exact digits ----
# The exact decimal value of a double comes from integer arithmetic, not from sprintf, which does not print it
# on every platform: R 4.5.2 on Windows prints 9999.5 with "%.39e" as 9.9994999999999999995559...e+03. A positive
# double is m * 2^k, with m a whole number below 2^53 and 2^k the spacing of doubles at it. For k >= 0 its digits
# are those of the whole number m * 2^k. For k < 0 they are those of m * 5^-k, with the decimal point -k places
# from the right, as m * 2^k = m * 5^-k / 10^-k. The whole numbers are kept as limbs of 7 digits in doubles;
# every product below stays under 2^53, so the arithmetic is exact.

# m and k with a = m * 2^k for positive finite doubles a: k = e - 52 for 2^e <= a < 2^(e + 1), and -1074 for a
# subnormal a. log2() can be one off near a power of 2, so e is checked. The scaling by 2^(52 - e) is done in two
# halves, so neither power overflows.
.rocBinary <- function(a) {
  e <- floor(log2(a))
  e <- e - (a < 2^e) + (a >= 2^(e + 1))
  e <- pmax(e, -1022)
  h <- 52 - e
  h1 <- h %/% 2
  list(m = (a * 2^h1) * 2^(h - h1), k = e - 52)
}

# Multiplies whole numbers (the rows of `limbs`, base 10^7, least significant limb first, zero above limb `used`)
# by whole numbers f below 2^28 (one for all rows, or one per row), so that a limb times f plus the carry stays below 2^53. Returns the limbs and
# the number of limbs in use, which grows by at most two. floor(v / 1e7) can come out one too high when v / 1e7
# lies just below a whole number, and the remainder then shows it.
.rocLimbsMultiply <- function(limbs, used, f) {
  carry <- 0
  used <- min(used + 2, ncol(limbs))
  for (j in seq_len(used)) {
    v <- limbs[, j] * f + carry
    carry <- floor(v / 1e7)
    r <- v - carry * 1e7
    low <- r < 0
    carry <- carry - low
    limbs[, j] <- r + low * 1e7
  }
  list(limbs = limbs, used = used)
}

# The exact decimal digits of M * 2^(k - 1), where M = 2m + add, for whole numbers m below 2^54 (not 0) and add
# in {-1, 0, 1}: with add = 0 that is m * 2^k, the double itself; with add = -1 or 1 it is the midpoint between
# the double and its neighbour below or above. Only the first `keep` limbs (from the first non-zero one) are
# turned into digits; `more` says whether any digit after them is non-zero. Returns list(digits, exp, more):
# digits without leading zeros, and exp, the exponent of the first digit. Rows are done together in groups of
# k - 1 of the same sign within 64 of each other, each row with its own power, so values spread over many
# binary exponents need few groups.
.rocExactDigits <- function(m, k, add = 0, keep = 9) {
  n <- length(m)
  add <- rep_len(add, n)
  digits <- character(n)
  exp <- integer(n)
  more <- logical(n)
  pAll <- k - 1
  group <- ifelse(pAll >= 0, 1, -1) * (abs(pAll) %/% 64 + 1)
  for (g in unique(group)) {
    rows <- which(group == g)
    p <- pAll[rows]
    up <- g > 0
    # Enough limbs for M * 2^p (M below 2^55, so 17 digits) or M * 5^-p, plus two for the last multiplication.
    nLimbs <- ceiling((17 + max(abs(p)) * if (up) log10(2) else log10(5)) / 7) + 3
    limbs <- matrix(0, nrow = length(rows), ncol = nLimbs)
    mm <- m[rows]
    for (j in 1:3) {
      q <- floor(mm / 1e7)
      r <- mm - q * 1e7
      q <- q - (r < 0)
      limbs[, j] <- mm - q * 1e7
      mm <- q
    }
    # M = 2m + add. The lowest limb of 2m is even, so adding 1 needs no carry; subtracting 1 borrows through the
    # limbs that are 0 (m is not 0, so M stays positive).
    res <- .rocLimbsMultiply(limbs, 3, 2)
    limbs <- res$limbs
    used <- res$used
    plus <- add[rows] > 0
    limbs[plus, 1] <- limbs[plus, 1] + 1
    borrow <- add[rows] < 0
    for (j in seq_len(nLimbs)) {
      if (!any(borrow))
        break
      zero <- borrow & limbs[, j] == 0
      limbs[borrow & !zero, j] <- limbs[borrow & !zero, j] - 1
      limbs[zero, j] <- 1e7 - 1
      borrow <- zero
    }
    # Times 2^p, or times 5^-p with the decimal point -p places from the right. Each row takes its own power, in
    # steps that keep every factor below 2^28; a row that is done multiplies by 1.
    base <- if (up) 2 else 5
    maxStep <- if (up) 27 else 11
    q <- abs(p)
    while (any(q > 0)) {
      step <- pmin(q, maxStep)
      res <- .rocLimbsMultiply(limbs, used, base^step)
      limbs <- res$limbs
      used <- res$used
      q <- q - step
    }
    # The first non-zero limb of each row, its number of digits, and the limbs turned into digits.
    nonZero <- limbs != 0
    top <- max.col(nonZero * rep(seq_len(nLimbs), each = length(rows)), ties.method = "first")
    topDigits <- nchar(sprintf("%d", as.integer(limbs[cbind(seq_along(rows), top)])))
    last <- pmax(top - keep + 1, 1)
    width <- top - last + 1
    parts <- lapply(seq_len(min(keep, nLimbs)), function(i) {
      j <- top - i + 1
      ok <- i <= width
      out <- character(length(rows))
      out[ok] <- sprintf(if (i == 1) "%d" else "%07d", as.integer(limbs[cbind(which(ok), j[ok])]))
      out
    })
    digits[rows] <- do.call(paste0, parts)
    below <- nonZero & col(limbs) < last
    more[rows] <- rowSums(below) > 0
    # The value is M * 2^p (p >= 0) or M * 5^-p * 10^p, and the first digit sits at the top limb.
    exp[rows] <- as.integer(7L * (top - 1L) + topDigits - 1L + if (up) 0L else p)
  }
  list(digits = digits, exp = exp, more = more)
}

# The exact digits of the doubles, and m and k, for .rocDecimal and .rocShortestDecimal. Zero has no digits.
.rocExact <- function(x) {
  a <- abs(x)
  nz <- which(a != 0)
  out <- list(sign = sign(x), nz = nz, digits = rep("0", length(a)), exp = integer(length(a)),
              more = logical(length(a)), m = numeric(length(a)), k = numeric(length(a)))
  if (length(nz) > 0) {
    b <- .rocBinary(a[nz])
    ex <- .rocExactDigits(b$m, b$k)
    out$digits[nz] <- ex$digits
    out$exp[nz] <- ex$exp
    out$more[nz] <- ex$more
    out$m[nz] <- b$m
    out$k[nz] <- b$k
  }
  out
}

# A decimal (the list described above) from digits without leading zeros (at least 16 of them, or all), the
# exponent of the first, and whether a later digit is non-zero.
.rocDecimalFromDigits <- function(digits, exp, more, sign) {
  padded <- .rocPadDigits(digits, 16)
  list(sign = sign, exp = as.integer(exp), head = as.numeric(substr(padded, 1, 15)),
       following = as.integer(substr(padded, 16, 16)), tail = more | grepl("[1-9]", substring(padded, 16)))
}

# The exact decimal value of finite doubles (or of the result of .rocExact).
.rocDecimal <- function(x, exact = .rocExact(x)) {
  .rocDecimalFromDigits(exact$digits, exact$exp, exact$more, exact$sign)
}

# Digit strings padded with zeros on the right to at least `width` characters.
.rocPadDigits <- function(digits, width) {
  width <- rep_len(width, length(digits))
  short <- nchar(digits) < width
  if (any(short))
    digits[short] <- paste0(digits[short], strrep("0", width[short] - nchar(digits[short])))
  digits
}

# Compares positive decimals given as digits without leading zeros, the exponent of the first digit, and
# whether a digit after the given ones is non-zero: -1, 0 or 1. Digit strings of the same length compare as
# numbers when compared as text.
.rocCompareDigits <- function(d1, e1, d2, e2, more1 = FALSE, more2 = FALSE) {
  width <- pmax(nchar(d1), nchar(d2))
  p1 <- .rocPadDigits(d1, width)
  p2 <- .rocPadDigits(d2, width)
  byDigits <- ifelse(p1 == p2, as.integer(more1) - as.integer(more2), ifelse(p1 < p2, -1L, 1L))
  ifelse(e1 != e2, sign(e1 - e2), byDigits)
}

# Rounds positive decimals (digits without leading zeros, at least p + 1 of them where there are more than p;
# exponent of the first digit; whether a later digit is non-zero) to p significant digits: the nearest, with a
# tie to even as sprintf does, or with up = TRUE the next one up. Returns list(digits, exp), without trailing
# zeros. The p digits are handled in two parts of at most 9, so the arithmetic is exact.
.rocRoundDigits <- function(digits, exp, more, p, up = FALSE) {
  out <- list(digits = digits, exp = exp)
  long <- nchar(digits) > p | (more & up)
  if (any(long)) {
    d <- .rocPadDigits(digits[long], p + 1)
    kept <- substr(d, 1, p)
    nextDigit <- as.integer(substr(d, p + 1, p + 1))
    after <- more[long] | grepl("[1-9]", substring(d, p + 2))
    lastOdd <- as.integer(substr(kept, p, p)) %% 2 == 1
    roundUp <- if (up) nextDigit > 0 | after else nextDigit > 5 | (nextDigit == 5 & (after | lastOdd))
    newDigits <- kept
    newExp <- exp[long]
    if (any(roundUp)) {
      # Add 1 to the p digits.
      ku <- kept[roundUp]
      split <- max(p - 9, 0)
      hi <- if (split > 0) as.numeric(substr(ku, 1, split)) else rep(0, length(ku))
      lo <- as.numeric(substring(ku, split + 1)) + 1
      carry <- lo >= 10^(p - split)
      lo[carry] <- 0
      hi[carry] <- hi[carry] + 1
      upDigits <- if (split > 0) paste0(sprintf("%.0f", hi), formatC(lo, width = p - split, format = "d", flag = "0"))
                  else sprintf("%.0f", lo)
      # A carry to 10^p: the digits are 1 and zeros, one place up.
      over <- nchar(upDigits) > p | (split == 0 & carry)
      upDigits[over] <- "1"
      newDigits[roundUp] <- upDigits
      raised <- which(roundUp)[over]
      newExp[raised] <- newExp[raised] + 1L
    }
    out$digits[long] <- newDigits
    out$exp[long] <- newExp
  }
  out$digits <- sub("(.)0+$", "\\1", out$digits)
  out
}

# log10 of the distance between positive exact decimals (digits without leading zeros, exponent of the first)
# and their rounding to p significant digits, down (above = FALSE) or up (above = TRUE). In units of the p-th
# place the distance is the fraction formed by the digits after the p-th, or 1 minus it. That fraction is read
# from the next 40 digits: 15 of them from its first non-zero digit on give it to 1e-14 of its size. A fraction
# below 10^-40 counts as 0 (-Inf here); the room it is compared with is never below 10^-17 of the unit in the
# p-th place.
.rocLog10Distance <- function(digits, exp, p, above) {
  after <- substr(paste0(substring(digits, p + 1), strrep("0", 40)), 1, 40)
  # 1 minus the fraction: the nines' complement of each digit, which falls short of it by 10^-40.
  after[above] <- chartr("0123456789", "9876543210", after[above])
  first <- regexpr("[1-9]", after)
  out <- rep(-Inf, length(digits))
  some <- first > 0
  lead <- as.numeric(substr(after[some], first[some], first[some] + 14))
  out[some] <- log10(lead) - (first[some] - 1) - 15 + (exp[some] - p + 1)
  out
}

# The shortest decimal that reads back as the same double (at most 17 significant digits), as ICU uses it: of the
# shortest ones, the closest to the double. A decimal reads back as a = m * 2^k when it lies strictly between the
# midpoints to the neighbouring doubles, or on one of them when m is even (reading rounds a tie to even). The
# midpoints lie 2^(k - 1) away, or 2^(k - 2) below a power of 2, where the doubles below are twice as close. So no
# conversion back to a double is needed (R's as.numeric is not always correctly rounded: as.numeric("1e300") is
# not 1e300 in R 4.5.2 on macOS on Apple silicon).
# For a normal double (2^-1022 or more) at most three lengths need a try. When the nearest 15-digit decimal reads
# back, the shortest one has at most 15 digits and, padded with zeros, equals it: it lies within half a unit in
# the last place of the double (at most 1.2e-16 of its size), so closer than half the spacing of 15-digit
# decimals (at least 5e-16 of the size), and no other 15-digit decimal is that close. When it does not read back,
# no shorter decimal does either (by the same argument), so the shortest has 16 or 17 digits. Of one length the
# nearest decimal is tried, and for a power of 2, where the room above is twice that below, also the next one up.
# The nearest 17-digit decimal always reads back. A subnormal double has fewer bits, so every length from 1 to 17
# is tried in turn.
# The test compares logarithms first. Only when the distance to the double and the room to the midpoint are
# within a factor of 1.00001 are the exact digits of the midpoint worked out and compared.
.rocShortestDecimal <- function(x, exact = .rocExact(x)) {
  nz <- exact$nz
  digits <- rep("0", length(exact$digits))
  exp <- integer(length(exact$digits))
  if (length(nz) > 0) {
    exactDigits <- exact$digits[nz]
    exactExp <- exact$exp[nz]
    more <- exact$more[nz]
    m <- exact$m[nz]
    k <- exact$k[nz]
    powerOf2 <- m == 2^52 & k > -1074
    even <- m %% 2 == 0
    subnormal <- m < 2^52

    # TRUE where the candidates (digits d, exponent e) for the rows i read back.
    readsBack <- function(d, e, i, p) {
      side <- .rocCompareDigits(d, e, exactDigits[i], exactExp[i], FALSE, more[i])
      log10Distance <- .rocLog10Distance(exactDigits[i], exactExp[i], p, above = side > 0)
      log10Room <- ifelse(side < 0 & powerOf2[i], k[i] - 2, k[i] - 1) * log10(2)
      out <- side == 0 | log10Distance < log10Room
      unsure <- which(side != 0 & abs(log10Distance - log10Room) <= 1e-5 / log(10))
      if (length(unsure) > 0) {
        j <- i[unsure]
        below <- side[unsure] < 0
        # The midpoint on the side of the candidate, with all its digits: (2m + add) * 2^(k - 1), and below a
        # power of 2 (2 * (2m) - 1) * 2^((k - 1) - 1).
        twice <- below & powerOf2[j]
        mid <- .rocExactDigits(ifelse(twice, 2 * m[j], m[j]), ifelse(twice, k[j] - 1, k[j]), ifelse(below, -1, 1),
                               keep = Inf)
        toMid <- .rocCompareDigits(d[unsure], e[unsure], mid$digits, mid$exp, FALSE, mid$more)
        out[unsure] <- ifelse(below, toMid > 0, toMid < 0) | (toMid == 0 & even[j])
      }
      out
    }

    found <- rep(FALSE, length(nz))
    for (p in 1:17) {
      todo <- which(!found & (subnormal | p >= 15))
      if (length(todo) == 0)
        next
      r <- .rocRoundDigits(exactDigits[todo], exactExp[todo], more[todo], p)
      ok <- if (p == 17) rep(TRUE, length(todo)) else readsBack(r$digits, r$exp, todo, p)
      retry <- which(!ok & powerOf2[todo])
      if (length(retry) > 0) {
        r2 <- .rocRoundDigits(exactDigits[todo[retry]], exactExp[todo[retry]], more[todo[retry]], p, up = TRUE)
        ok2 <- readsBack(r2$digits, r2$exp, todo[retry], p)
        r$digits[retry[ok2]] <- r2$digits[ok2]
        r$exp[retry[ok2]] <- r2$exp[ok2]
        ok[retry[ok2]] <- TRUE
      }
      digits[nz[todo[ok]]] <- r$digits[ok]
      exp[nz[todo[ok]]] <- r$exp[ok]
      found[todo[ok]] <- TRUE
    }
  }
  .rocDecimalFromDigits(digits, exp, FALSE, exact$sign)
}

# Some elements of a decimal.
.rocDecimalAt <- function(x, i) {
  lapply(x, `[`, i)
}

# The value shown for x (a decimal) with d significant digits (4 to 15): round the decimal, halfway away from
# zero. The first d digits, plus one when the next digit is 5 or more; a carry to 10^d adds a digit. Every number
# here is a whole number below 2^53, so the arithmetic is exact.
.rocRoundDecimal <- function(x, d) {
  if (d < 15) {
    scale <- 10^(15 - d)
    head  <- x$head %/% scale
    nextDigit <- (x$head %/% (scale / 10)) %% 10
  } else {
    head <- x$head
    nextDigit <- x$following
  }
  head  <- head + (nextDigit >= 5)
  carry <- head >= 10^d
  head[carry] <- head[carry] / 10
  list(sign = x$sign, exp = x$exp + carry, head = head * 10^(15 - d), tail = rep(FALSE, length(head)))
}

# Compares two decimals exactly: -1, 0 or 1 for x < y, x = y, x > y.
.rocCompareDecimal <- function(x, y) {
  magnitude <- ifelse(x$exp != y$exp, sign(x$exp - y$exp),
                      ifelse(x$head != y$head, sign(x$head - y$head), as.integer(x$tail) - as.integer(y$tail)))
  ifelse(x$sign != y$sign, sign(x$sign - y$sign), ifelse(x$sign == 0, 0, x$sign * magnitude))
}

# The smallest number of significant digits, from 4 (JASP's default for numbers) to 15, with which every shown
# threshold, after JASP's rounding, lies strictly between the two observed values it separates and differs from
# the other shown thresholds. Then the threshold shown classifies every observed value as the threshold itself
# does. A threshold below 10^d and below 1e6 goes through Intl.NumberFormat; any other goes through
# toExponential. A threshold equal to an observed value (pROC uses one when two values are too close for a
# midpoint) must be shown exactly. Returns list(digits, exact): exact is FALSE when even 15 digits cannot do it
# (15 is used then).
# The digits are tried from low to high, and the first that passes is used. For each, the thresholds with the
# least room to their neighbours (relative to their size) are checked first: a number of digits that fails
# usually fails there, and then the other thresholds need no check.
.rocThresholdDigits <- function(thresholds, values, from = 4L, to = 15L) {
  t <- sort(unique(thresholds[is.finite(thresholds)]))
  n <- length(t)
  if (n == 0)
    return(list(digits = from, exact = TRUE))
  v <- sort(unique(values[is.finite(values)]))
  below <- findInterval(t, v, left.open = TRUE)  # the number of observed values below t
  atOrBelow <- findInterval(t, v)                # the number at or below t
  onValue <- atOrBelow > below
  hasLower <- below > 0
  hasUpper <- atOrBelow < length(v)
  # Only the observed values next to a threshold are converted, each once: for the few thresholds of a cut-off
  # that is a few values, not every observed value. .rocDecimal works value by value, so a subset gives the
  # same fields. A threshold without a lower (or upper) value is compared with an arbitrary one, and the
  # result is not used.
  if (length(v) == 0)
    v <- 0
  lowerAt <- pmax(below, 1)
  upperAt <- pmin(atOrBelow + 1, length(v))
  needed <- unique(c(lowerAt, upperAt))
  observed <- .rocDecimal(v[needed])
  lower <- .rocDecimalAt(observed, match(lowerAt, needed))
  upper <- .rocDecimalAt(observed, match(upperAt, needed))
  digitsOfT <- .rocExact(t)
  exact <- .rocDecimal(t, digitsOfT)
  shortest <- .rocShortestDecimal(t, digitsOfT)

  shownAt <- function(i, digits) {
    viaIntl <- abs(t[i]) < 10^digits & abs(t[i]) < 1e6
    shown <- .rocRoundDecimal(.rocDecimalAt(exact, i), digits)
    if (any(viaIntl)) {
      intl <- .rocRoundDecimal(.rocDecimalAt(shortest, i[viaIntl]), digits)
      for (field in names(shown))
        shown[[field]][viaIntl] <- intl[[field]]
    }
    shown
  }
  passes <- function(i, shown) {
    between <- (!hasLower[i] | .rocCompareDecimal(shown, .rocDecimalAt(lower, i)) > 0) &
               (!hasUpper[i] | .rocCompareDecimal(shown, .rocDecimalAt(upper, i)) < 0)
    all(ifelse(onValue[i], .rocCompareDecimal(shown, .rocDecimalAt(exact, i)) == 0, between))
  }

  # The room is only a guide to the order of the checks, so its rounding does not matter.
  room <- pmin(ifelse(hasLower, t - v[lowerAt], Inf), ifelse(hasUpper, v[upperAt] - t, Inf)) / abs(t)
  room[onValue] <- -Inf
  hardest <- order(room)[seq_len(min(n, 1000))]
  everything <- seq_len(n)
  for (digits in from:to) {
    if (!passes(hardest, shownAt(hardest, digits)))
      next
    shown <- shownAt(everything, digits)
    if (!passes(everything, shown))
      next
    # Both roundings are monotone in t, and the change from one to the other happens at a power of 10, which
    # both show exactly. So the shown values are sorted, and any equal ones are neighbours.
    if (n == 1 || all(.rocCompareDecimal(.rocDecimalAt(shown, -1), .rocDecimalAt(shown, -n)) != 0))
      return(list(digits = digits, exact = TRUE))
  }
  list(digits = to, exact = FALSE)
}

# The smallest number of significant digits, from 4 to 15, that shows every digit of a value you type (15
# significant digits at most). JASP rounds a value of at most 15 digits back to those digits either way: under
# toExponential (1e6 or more) and under Intl.NumberFormat.
.rocTypedDigits <- function(x, from = 4L, to = 15L) {
  if (!is.finite(x) || x == 0)
    return(from)
  mantissa <- sub("e.*", "", sprintf("%.15g", abs(x)))
  digits <- sub("0+$", "", sub("^0+", "", gsub(".", "", mantissa, fixed = TRUE)))
  as.integer(max(from, min(to, nchar(digits))))
}

# A threshold cell with the given number of significant digits (jaspBase::createMixedRow).
.rocThresholdCell <- function(threshold, digits) {
  jaspBase::createMixedRow(threshold, "number", list(sprintf("sf:%d", digits)))
}

# The cells of .rocThresholdCell for many thresholds with the same digits. jaspBase::createMixedRow checks the
# type and the format, which are the same for every cell, so one cell is made with it and the others copy that
# cell with their own value.
.rocThresholdCells <- function(thresholds, digits) {
  template <- .rocThresholdCell(0, digits)
  attrs <- attributes(template)
  data  <- unclass(template)[[1]]
  lapply(thresholds, function(threshold) {
    data[["value"]] <- threshold
    cell <- list(data)
    attributes(cell) <- attrs
    cell
  })
}

.rocRoundedThresholdsText <- function(marker) {
  gettextf("%s: the thresholds are rounded for display. Even 15 significant digits cannot show each of them between the two observed values it separates.",
           decodeColNames(marker))
}
