## Primer-matching utilities for seqfu primers.
##
## Implements cutadapt-like front/back matching with support for
## IUPAC-degenerate bases, optional read wildcards, and bounded
## edit-distance alignment.

import strutils


const
  UnknownMask = uint8(16)
  ExactIndelPenalty = 1_000_000

  MatchScore = 1
  MismatchScore = -1
  InsertionScore = -2
  DeletionScore = -2


type
  AdapterSpec* = object
    sequence*: string
    masks*: seq[uint8]
    nPrefix*: seq[int]
    allowedErrorsByLength*: seq[int]
    maxErrors*: int
    minOverlap*: int
    maxErrorRate*: float
    indels*: bool
    readWildcards*: bool
    adapterWildcards*: bool
    useKmerFilter*: bool
    kmers*: seq[string]

  TrimSpec* = object
    hasFront*: bool
    hasBack*: bool
    front*: AdapterSpec
    back*: AdapterSpec

  PrimerPairSpecs* = object
    r1*: TrimSpec
    r2*: TrimSpec

  TrimResult* = object
    start*: int
    stop*: int
    matched*: bool
    frontMatched*: bool
    backMatched*: bool
    errors*: int


type
  DpEntry = object
    cost: int
    score: int
    origin: int

  AlignScratch* = object
    prev, curr: seq[DpEntry]
    queryMasks: seq[uint8]

  Candidate = object
    found: bool
    refStop: int
    queryStop: int
    origin: int
    cost: int
    score: int

  MatchResult = object
    found: bool
    refStart: int
    refStop: int
    queryStart: int
    queryStop: int
    errors: int
    score: int


proc normalizePrimer*(s: string): string =
  var needsNormalization = false
  for c in s:
    if c == 'U' or c == 'u' or c == 'I' or c == 'i' or c != c.toUpperAscii():
      needsNormalization = true
      break
  if not needsNormalization:
    return s

  result = newString(s.len)
  for i, c in s:
    case c
    of 'a', 'A': result[i] = 'A'
    of 'c', 'C': result[i] = 'C'
    of 'g', 'G': result[i] = 'G'
    of 't', 'T', 'u', 'U': result[i] = 'T'
    of 'i', 'I': result[i] = 'N'
    else: result[i] = c.toUpperAscii()


proc iupacMask(c: char): uint8 {.inline.} =
  case c.toUpperAscii()
  of 'A': uint8(1)
  of 'C': uint8(2)
  of 'G': uint8(4)
  of 'T', 'U': uint8(8)
  of 'R': uint8(1 or 4)
  of 'Y': uint8(2 or 8)
  of 'S': uint8(2 or 4)
  of 'W': uint8(1 or 8)
  of 'K': uint8(4 or 8)
  of 'M': uint8(1 or 2)
  of 'B': uint8(2 or 4 or 8)
  of 'D': uint8(1 or 4 or 8)
  of 'H': uint8(1 or 2 or 8)
  of 'V': uint8(1 or 2 or 4)
  of 'N': uint8(1 or 2 or 4 or 8) or UnknownMask
  of 'X': uint8(0)
  else: uint8(0)


proc adapterMask(c: char, allowWildcards: bool): uint8 {.inline.} =
  if allowWildcards:
    return iupacMask(c)

  case c.toUpperAscii()
  of 'A': uint8(1)
  of 'C': uint8(2)
  of 'G': uint8(4)
  of 'T', 'U': uint8(8)
  else: uint8(0)


proc readMask(c: char, allowWildcards: bool): uint8 {.inline.} =
  if allowWildcards:
    return iupacMask(c)

  case c.toUpperAscii()
  of 'A': uint8(1)
  of 'C': uint8(2)
  of 'G': uint8(4)
  of 'T', 'U': uint8(8)
  else: UnknownMask


proc complementIupac(c: char): char {.inline.} =
  case c.toUpperAscii()
  of 'A': 'T'
  of 'T', 'U': 'A'
  of 'C': 'G'
  of 'G': 'C'
  of 'R': 'Y'
  of 'Y': 'R'
  of 'S': 'S'
  of 'W': 'W'
  of 'K': 'M'
  of 'M': 'K'
  of 'B': 'V'
  of 'D': 'H'
  of 'H': 'D'
  of 'V': 'B'
  of 'N': 'N'
  else: 'N'


proc revcompPrimer*(s: string): string =
  let n = s.len
  result = newString(n)
  for i in 0 ..< n:
    result[i] = complementIupac(s[n - 1 - i])


proc deduplicateStrings(items: seq[string]): seq[string] =
  for it in items:
    if it notin result:
      result.add(it)


proc makeKmers(sequence: string): seq[string] =
  if sequence.len < 4:
    return @[]
  let k = if sequence.len >= 12: 5 else: 4
  var kmers = newSeq[string]()
  for i in 0 .. sequence.len - k:
    kmers.add(sequence[i ..< i + k])
  deduplicateStrings(kmers)


proc toAdapterSpec*(
  sequence: string,
  minOverlap: int,
  maxErrorRate: float,
  indels: bool,
  readWildcards: bool,
  adapterWildcards: bool,
): AdapterSpec =
  result.sequence = normalizePrimer(sequence)
  if result.sequence.len == 0:
    return

  var useAdapterWildcards = adapterWildcards
  if useAdapterWildcards:
    var onlyAcgt = true
    for c in result.sequence:
      if c notin {'A', 'C', 'G', 'T'}:
        onlyAcgt = false
        break
    if onlyAcgt:
      useAdapterWildcards = false

  var normalizedError = maxErrorRate
  if normalizedError >= 1.0:
    var nonN = result.sequence.len - result.sequence.count('N')
    if nonN <= 0:
      nonN = result.sequence.len
    normalizedError = normalizedError / float(nonN)

  result.maxErrorRate = normalizedError
  result.minOverlap = max(1, min(minOverlap, result.sequence.len))
  result.indels = indels
  result.readWildcards = readWildcards
  result.adapterWildcards = useAdapterWildcards
  result.masks = newSeq[uint8](result.sequence.len)
  result.nPrefix = newSeq[int](result.sequence.len + 1)

  for i in 0 ..< result.sequence.len:
    let c = result.sequence[i]
    result.masks[i] = adapterMask(c, result.adapterWildcards)
    result.nPrefix[i + 1] = result.nPrefix[i] + (if c == 'N': 1 else: 0)

  result.allowedErrorsByLength = newSeq[int](result.sequence.len + 1)
  for len in 0 .. result.sequence.len:
    let raw = result.maxErrorRate * float(len) + 1e-12
    var allowed = int(raw)
    if float(allowed) < raw:
      inc(allowed)
    result.allowedErrorsByLength[len] = allowed

  let maxEffective =
    if result.adapterWildcards:
      max(0, result.sequence.len - result.nPrefix[result.sequence.len])
    else:
      result.sequence.len
  result.maxErrors = result.allowedErrorsByLength[maxEffective]

  result.useKmerFilter = (not result.adapterWildcards) and (not result.readWildcards)
  if result.useKmerFilter:
    result.kmers = makeKmers(result.sequence)


proc ensureScratch(scratch: var AlignScratch, size: int) {.inline.} =
  if scratch.prev.len < size:
    scratch.prev.setLen(size)
  if scratch.curr.len < size:
    scratch.curr.setLen(size)


proc ensureQueryMasks(scratch: var AlignScratch, query: string, allowWildcards: bool) {.inline.} =
  if scratch.queryMasks.len < query.len:
    scratch.queryMasks.setLen(query.len)
  for i in 0 ..< query.len:
    scratch.queryMasks[i] = readMask(query[i], allowWildcards)


proc kmersPresent(adapter: AdapterSpec, query: string, queryStart, queryStop: int): bool {.inline.} =
  if not adapter.useKmerFilter or adapter.kmers.len == 0:
    return true
  let
    startPos = max(0, min(queryStart, query.len))
    stopPos = max(startPos, min(queryStop, query.len))
  for kmer in adapter.kmers:
    let lastAllowed = stopPos - kmer.len
    if lastAllowed < startPos:
      continue
    let pos = query.find(kmer, startPos)
    if pos >= 0 and pos <= lastAllowed:
      return true
  false


proc betterCandidate(currentBest: Candidate, candidate: Candidate): bool {.inline.} =
  if not currentBest.found:
    return true

  if candidate.score > currentBest.score:
    return true
  if candidate.score < currentBest.score:
    return false

  if candidate.cost < currentBest.cost:
    return true
  if candidate.cost > currentBest.cost:
    return false

  let
    candQStart = if candidate.origin >= 0: candidate.origin else: 0
    bestQStart = if currentBest.origin >= 0: currentBest.origin else: 0
  candQStart < bestQStart


proc candidateAccepted(
  adapter: AdapterSpec,
  refStop: int,
  origin: int,
  cost: int,
): bool {.inline.} =
  if refStop <= 0:
    return false

  let refStart = if origin >= 0: 0 else: -origin
  let length = refStop - refStart
  if length < adapter.minOverlap:
    return false

  var effectiveLength = length
  if adapter.adapterWildcards:
    let nCount = adapter.nPrefix[refStop] - adapter.nPrefix[refStart]
    effectiveLength = length - nCount
  if effectiveLength <= 0:
    return false

  cost <= adapter.allowedErrorsByLength[effectiveLength]


proc maxErrorBudget(adapter: AdapterSpec): int {.inline.} =
  adapter.maxErrors


proc toMatchResult(best: Candidate): MatchResult {.inline.} =
  result.found = true
  result.refStop = best.refStop
  result.queryStop = best.queryStop
  result.score = best.score
  result.errors = best.cost

  if best.origin >= 0:
    result.refStart = 0
    result.queryStart = best.origin
  else:
    result.refStart = -best.origin
    result.queryStart = 0


proc alignSemiglobal(
  adapter: AdapterSpec,
  query: string,
  queryMasks: seq[uint8],
  queryStart: int,
  queryStop: int,
  startInReference: bool,
  startInQuery: bool,
  stopInReference: bool,
  stopInQuery: bool,
  scratch: var AlignScratch,
): MatchResult =
  let
    startPos = max(0, min(queryStart, query.len))
    stopPos = max(startPos, min(queryStop, query.len))
  if adapter.sequence.len == 0 or stopPos <= startPos:
    return

  if not kmersPresent(adapter, query, startPos, stopPos):
    return

  let
    m = adapter.sequence.len
    n = stopPos - startPos
    insCost = if adapter.indels: 1 else: ExactIndelPenalty
    delCost = if adapter.indels: 1 else: ExactIndelPenalty
    maxErrors = maxErrorBudget(adapter)
    blockedCost = maxErrors + 1

  ensureScratch(scratch, m + 1)
  var
    prev = scratch.prev
    curr = scratch.curr

  # Initialize DP column j=0.
  var
    prevLo = high(int)
    prevHi = -1
  for i in 0 .. m:
    if (not startInReference) and (not startInQuery):
      prev[i].cost = i * delCost
      prev[i].score = i * DeletionScore
      prev[i].origin = 0
    elif startInReference and (not startInQuery):
      prev[i].cost = 0
      prev[i].score = 0
      prev[i].origin = min(0, -i)
    elif (not startInReference) and startInQuery:
      prev[i].cost = i * delCost
      prev[i].score = i * DeletionScore
      prev[i].origin = 0
    else:
      prev[i].cost = 0
      prev[i].score = 0
      prev[i].origin = -i
    if prev[i].cost <= maxErrors:
      if prevLo > i:
        prevLo = i
      prevHi = i

  if prevHi < 0:
    return

  var best: Candidate

  for j in 1 .. n:
    let qMask = queryMasks[startPos + j - 1]

    curr[0].origin = prev[0].origin + (if startInQuery: 1 else: 0)
    curr[0].cost = prev[0].cost + (if startInQuery: 0 else: insCost)
    curr[0].score = prev[0].score + (if startInQuery: 0 else: InsertionScore)

    var
      currLo = high(int)
      currHi = -1
    if curr[0].cost <= maxErrors:
      currLo = 0
      currHi = 0

    let
      iMin = max(1, prevLo - 1)
    var i = iMin
    while i <= m:
      if i > prevHi + 1 and (i - 1 < currLo or i - 1 > currHi):
        break

      let matches = (adapter.masks[i - 1] and qMask) != 0
      var
        bestCost = blockedCost
        bestScore = 0
        bestOrigin = 0
        source = 0 # 0:none, 1:diag, 2:deletion, 3:insertion

      if i - 1 >= prevLo and i - 1 <= prevHi:
        let base = prev[i - 1]
        let diagCost = if matches: base.cost else: base.cost + 1
        if diagCost <= maxErrors:
          bestCost = diagCost
          bestScore = base.score + (if matches: MatchScore else: MismatchScore)
          bestOrigin = base.origin
          source = 1

      if i - 1 >= currLo and i - 1 <= currHi:
        let
          base = curr[i - 1]
          dele = base.cost + delCost
        if dele <= maxErrors and (source == 0 or dele < bestCost or (dele == bestCost and source == 3)):
          bestCost = dele
          bestScore = base.score + DeletionScore
          bestOrigin = base.origin
          source = 2

      if i >= prevLo and i <= prevHi:
        let
          base = prev[i]
          ins = base.cost + insCost
        if ins <= maxErrors and (source == 0 or ins < bestCost):
          bestCost = ins
          bestScore = base.score + InsertionScore
          bestOrigin = base.origin
          source = 3

      curr[i].cost = bestCost
      curr[i].score = bestScore
      curr[i].origin = bestOrigin
      if source != 0:
        if currLo > i:
          currLo = i
        currHi = i
      inc(i)

    if stopInQuery and m >= currLo and m <= currHi:
      let c = curr[m]
      if candidateAccepted(adapter, m, c.origin, c.cost):
        let cand = Candidate(
          found: true,
          refStop: m,
          queryStop: j,
          origin: c.origin,
          cost: c.cost,
          score: c.score,
        )
        if betterCandidate(best, cand):
          best = cand

    swap(prev, curr)
    prevLo = currLo
    prevHi = currHi
    if prevHi < 0:
      break

  if stopInReference and prevHi >= 0:
    for i in max(0, prevLo) .. min(m, prevHi):
      let c = prev[i]
      if candidateAccepted(adapter, i, c.origin, c.cost):
        let cand = Candidate(
          found: true,
          refStop: i,
          queryStop: n,
          origin: c.origin,
          cost: c.cost,
          score: c.score,
        )
        if betterCandidate(best, cand):
          best = cand
  elif not stopInQuery:
    let c = prev[m]
    if candidateAccepted(adapter, m, c.origin, c.cost):
      best = Candidate(
        found: true,
        refStop: m,
        queryStop: n,
        origin: c.origin,
        cost: c.cost,
        score: c.score,
      )

  if not best.found:
    return

  result = toMatchResult(best)
  scratch.prev = prev
  scratch.curr = curr


proc matchFrontNoIndels(adapter: AdapterSpec,
                        query: string,
                        queryMasks: seq[uint8],
                        queryStart: int,
                        queryStop: int): MatchResult =
  let
    startPos = max(0, min(queryStart, query.len))
    stopPos = max(startPos, min(queryStop, query.len))
  if adapter.sequence.len == 0 or stopPos <= startPos:
    return
  if not kmersPresent(adapter, query, startPos, stopPos):
    return

  let
    m = adapter.sequence.len
    n = stopPos - startPos
    budget = maxErrorBudget(adapter)

  var best: Candidate
  for origin in (-m + 1) .. (n - 1):
    let
      refStart = if origin >= 0: 0 else: -origin
      queryStartLocal = if origin >= 0: origin else: 0
      length = m - refStart
      queryStopLocal = queryStartLocal + length
    if length < adapter.minOverlap or queryStopLocal > n:
      continue

    var cost = 0
    for k in 0 ..< length:
      if (adapter.masks[refStart + k] and queryMasks[startPos + queryStartLocal + k]) == 0:
        inc(cost)
        if cost > budget:
          break

    if candidateAccepted(adapter, m, origin, cost):
      let cand = Candidate(
        found: true,
        refStop: m,
        queryStop: queryStopLocal,
        origin: origin,
        cost: cost,
        score: length - (2 * cost),
      )
      if betterCandidate(best, cand):
        best = cand

  if best.found:
    result = toMatchResult(best)


proc matchBackNoIndels(adapter: AdapterSpec,
                       query: string,
                       queryMasks: seq[uint8],
                       queryStart: int,
                       queryStop: int): MatchResult =
  let
    startPos = max(0, min(queryStart, query.len))
    stopPos = max(startPos, min(queryStop, query.len))
  if adapter.sequence.len == 0 or stopPos <= startPos:
    return
  if not kmersPresent(adapter, query, startPos, stopPos):
    return

  let
    m = adapter.sequence.len
    n = stopPos - startPos
    maxRefStop = min(m, n)
    budget = maxErrorBudget(adapter)

  var best: Candidate
  for refStop in 1 .. maxRefStop:
    let
      queryStartLocal = n - refStop
      origin = queryStartLocal

    var cost = 0
    for k in 0 ..< refStop:
      if (adapter.masks[k] and queryMasks[startPos + queryStartLocal + k]) == 0:
        inc(cost)
        if cost > budget:
          break

    if candidateAccepted(adapter, refStop, origin, cost):
      let cand = Candidate(
        found: true,
        refStop: refStop,
        queryStop: n,
        origin: origin,
        cost: cost,
        score: refStop - (2 * cost),
      )
      if betterCandidate(best, cand):
        best = cand

  if best.found:
    result = toMatchResult(best)


proc matchFront(adapter: AdapterSpec,
                query: string,
                queryMasks: seq[uint8],
                queryStart: int,
                queryStop: int,
                scratch: var AlignScratch): MatchResult =
  ## Equivalent to cutadapt FRONT end-skip flags:
  ##   start_in_reference = true
  ##   start_in_query     = true
  ##   stop_in_reference  = false
  ##   stop_in_query      = true
  if not adapter.indels:
    return matchFrontNoIndels(adapter, query, queryMasks, queryStart, queryStop)
  alignSemiglobal(
    adapter,
    query,
    queryMasks,
    queryStart,
    queryStop,
    startInReference = true,
    startInQuery = true,
    stopInReference = false,
    stopInQuery = true,
    scratch = scratch,
  )


proc matchBack(adapter: AdapterSpec,
               query: string,
               queryMasks: seq[uint8],
               queryStart: int,
               queryStop: int,
               scratch: var AlignScratch): MatchResult =
  ## Equivalent to cutadapt BACK end-skip flags:
  ##   start_in_reference = false
  ##   start_in_query     = true
  ##   stop_in_reference  = true
  ##   stop_in_query      = true
  if not adapter.indels:
    return matchBackNoIndels(adapter, query, queryMasks, queryStart, queryStop)
  alignSemiglobal(
    adapter,
    query,
    queryMasks,
    queryStart,
    queryStop,
    startInReference = false,
    startInQuery = true,
    stopInReference = true,
    stopInQuery = true,
    scratch = scratch,
  )


proc trimRead*(sequence: string, spec: TrimSpec, scratch: var AlignScratch): TrimResult =
  let normalized = normalizePrimer(sequence)
  let readWildcards =
    if spec.hasFront: spec.front.readWildcards
    elif spec.hasBack: spec.back.readWildcards
    else: false
  ensureQueryMasks(scratch, normalized, readWildcards)

  result.start = 0
  result.stop = normalized.len
  result.errors = 0

  var frontMatch: MatchResult
  if spec.hasFront:
    frontMatch = matchFront(spec.front, normalized, scratch.queryMasks, 0, normalized.len, scratch)
    if frontMatch.found:
      result.frontMatched = true
      result.start = frontMatch.queryStop
      result.errors += frontMatch.errors

  if spec.hasBack and result.start < normalized.len:
    let backMatch = matchBack(spec.back, normalized, scratch.queryMasks, result.start, normalized.len, scratch)
    if backMatch.found:
      result.backMatched = true
      result.stop = result.start + backMatch.queryStart
      result.errors += backMatch.errors

  if result.stop < result.start:
    result.stop = result.start

  result.matched = result.frontMatched or result.backMatched


proc trimRead*(sequence: string, spec: TrimSpec): TrimResult =
  var scratch: AlignScratch
  trimRead(sequence, spec, scratch)


proc makeSingleEndSpec*(
  fwdPrimer: string,
  revPrimer: string,
  minOverlap: int,
  maxErrorRate: float,
  indels: bool,
  readWildcards: bool,
  adapterWildcards: bool,
  r1FrontOverride = "",
  r1BackOverride = "",
): TrimSpec =
  let
    fwd = normalizePrimer(fwdPrimer)
    rev = normalizePrimer(revPrimer)
    r1Front = if r1FrontOverride.len > 0: normalizePrimer(r1FrontOverride) else: fwd
    r1Back = if r1BackOverride.len > 0: normalizePrimer(r1BackOverride) else: revcompPrimer(rev)

  if r1Front.len > 0:
    result.hasFront = true
    result.front = toAdapterSpec(
      r1Front, minOverlap, maxErrorRate, indels, readWildcards, adapterWildcards
    )
  if r1Back.len > 0:
    result.hasBack = true
    result.back = toAdapterSpec(
      r1Back, minOverlap, maxErrorRate, indels, readWildcards, adapterWildcards
    )


proc makePairedSpecs*(
  fwdPrimer: string,
  revPrimer: string,
  minOverlap: int,
  maxErrorRate: float,
  indels: bool,
  readWildcards: bool,
  adapterWildcards: bool,
  r1FrontOverride = "",
  r1BackOverride = "",
  r2FrontOverride = "",
  r2BackOverride = "",
): PrimerPairSpecs =
  let
    fwd = normalizePrimer(fwdPrimer)
    rev = normalizePrimer(revPrimer)
    r1Front = if r1FrontOverride.len > 0: normalizePrimer(r1FrontOverride) else: fwd
    r1Back = if r1BackOverride.len > 0: normalizePrimer(r1BackOverride) else: revcompPrimer(rev)
    r2Front = if r2FrontOverride.len > 0: normalizePrimer(r2FrontOverride) else: rev
    r2Back = if r2BackOverride.len > 0: normalizePrimer(r2BackOverride) else: revcompPrimer(fwd)

  if r1Front.len > 0:
    result.r1.hasFront = true
    result.r1.front = toAdapterSpec(
      r1Front, minOverlap, maxErrorRate, indels, readWildcards, adapterWildcards
    )
  if r1Back.len > 0:
    result.r1.hasBack = true
    result.r1.back = toAdapterSpec(
      r1Back, minOverlap, maxErrorRate, indels, readWildcards, adapterWildcards
    )

  if r2Front.len > 0:
    result.r2.hasFront = true
    result.r2.front = toAdapterSpec(
      r2Front, minOverlap, maxErrorRate, indels, readWildcards, adapterWildcards
    )
  if r2Back.len > 0:
    result.r2.hasBack = true
    result.r2.back = toAdapterSpec(
      r2Back, minOverlap, maxErrorRate, indels, readWildcards, adapterWildcards
    )
