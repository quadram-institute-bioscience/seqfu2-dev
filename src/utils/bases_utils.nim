## Base composition types and utilities for seqfu bases.
## ======================================================

import strutils
import os
import ./utils_legacy


type
  BaseCounts* = object
    a*, c*, g*, t*, n*, other*, lower*: int


proc total*(bc: BaseCounts): int =
  bc.a + bc.c + bc.g + bc.t + bc.n + bc.other


proc `+=`*(a: var BaseCounts, b: BaseCounts) =
  a.a     += b.a
  a.c     += b.c
  a.g     += b.g
  a.t     += b.t
  a.n     += b.n
  a.other += b.other
  a.lower += b.lower


proc countBases*(s: cstring): BaseCounts =
  ## Single-pass count of A/C/G/T/N/other and lowercase over a null-terminated
  ## sequence. Safe to call with a nil pointer (returns zero counts).
  if s.isNil: return
  var i = 0
  while s[i] != '\0':
    let ch    = s[i]
    let upper = ch.toUpperAscii()
    if ch != upper:
      inc result.lower
    case upper
    of 'A': inc result.a
    of 'C': inc result.c
    of 'G': inc result.g
    of 'T': inc result.t
    of 'N': inc result.n
    else:   inc result.other
    inc i


proc fmtInt*(n: int, thousands: bool): string =
  ## Format an integer with optional thousands separator.
  if thousands: ($n).insertSep(',')
  else:         $n


type
  BaseCompOpts* = object
    rawCounts*, thousands*, basename*, abspath*, nice*, uppercase*: bool
    digits*: int

  FileComposition* = object
    name*:   string
    counts*: BaseCounts


proc toRow*(c: FileComposition, opts: BaseCompOpts): seq[string] =
  let tot = c.counts.total()

  # Column 1: filename
  result = if opts.abspath:   @[absolutePath(c.name)]
           elif opts.basename: @[extractFilename(c.name)]
           else:               @[c.name]

  # Column 2: total bases
  result.add(fmtInt(tot, opts.thousands))

  # Columns 3–8: A C G T N Other — raw counts or percentages
  let safeDiv = if tot > 0: 100.0 / float(tot) else: 0.0
  for n in [c.counts.a, c.counts.c, c.counts.g,
            c.counts.t, c.counts.n, c.counts.other]:
    if opts.rawCounts:
      result.add(fmtInt(n, opts.thousands))
    else:
      result.add(fmtFloat(float(n) * safeDiv, opts.digits))

  # Column 9: %GC
  result.add(fmtFloat(float(c.counts.g + c.counts.c) * safeDiv, opts.digits))

  # Column 10: %Uppercase (opt-in)
  if opts.uppercase:
    result.add(fmtFloat(float(tot - c.counts.lower) * safeDiv, opts.digits))


proc toTabViewerRow*(c: FileComposition, opts: BaseCompOpts): seq[string] =
  ## Row for interactive table mode: include both raw totals and percentages.
  let
    tot = c.counts.total()
    safeDiv = if tot > 0: 100.0 / float(tot) else: 0.0

  result = if opts.abspath:   @[absolutePath(c.name)]
           elif opts.basename: @[extractFilename(c.name)]
           else:               @[c.name]

  # Totals
  result.add($tot)
  for n in [c.counts.a, c.counts.c, c.counts.g,
            c.counts.t, c.counts.n, c.counts.other]:
    result.add($n)

  # Percentages
  for n in [c.counts.a, c.counts.c, c.counts.g,
            c.counts.t, c.counts.n, c.counts.other]:
    result.add(fmtFloat(float(n) * safeDiv, opts.digits))
  result.add(fmtFloat(float(c.counts.g + c.counts.c) * safeDiv, opts.digits))

  if opts.uppercase:
    result.add(fmtFloat(float(tot - c.counts.lower) * safeDiv, opts.digits))
