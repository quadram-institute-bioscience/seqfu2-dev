## Sequence length statistics types and utilities for seqfu stats.
## ================================================================

import readfx
import sequtils
import tables
import algorithm
import strutils


type
  FastxStats* = object
    filename*: string
    count*, sum*, min*, max*: int
    n25*, n50*, n75*, n90*: int
    l50*, l75*, l90*: int
    gc*, auN*, avg*: float

  StatsOptions* = object
    absolute*: bool
    basename*: bool
    precision*: int
    thousands*: bool
    header*: bool
    gc*: bool
    index*: bool
    delim*: string


proc countLenAndGc(seqPtr: cstring, gcCount: var int64, canonicalCount: var int64): int =
  ## Return sequence length from a null-terminated pointer.
  ## If GC was requested, compute GC and canonical base totals in the same pass.
  if seqPtr.isNil:
    return 0

  var i = 0
  while seqPtr[i] != '\0':
    if canonicalCount >= 0:
      case seqPtr[i].toUpperAscii()
      of 'G', 'C':
        inc(gcCount)
        inc(canonicalCount)
      of 'A', 'T', 'U':
        inc(canonicalCount)
      else:
        discard
    inc(i)
  i


proc setLxFromBinIfNeeded(lx: var int,
                          pct: int64,
                          totalBases: int64,
                          accumBefore: int64,
                          ctgLen: int64,
                          ctgCount: int64,
                          ctgIndexBefore: int) =
  ## Compute Lx from binned lengths without per-contig loops.
  if lx != 0 or ctgLen <= 0 or ctgCount <= 0:
    return
  let
    target = totalBases * pct
    beforeScaled = accumBefore * 100
    afterScaled = (accumBefore + ctgLen * ctgCount) * 100
  if beforeScaled >= target:
    lx = ctgIndexBefore
    return
  if afterScaled < target:
    return

  let
    deficit = target - beforeScaled
    step = ctgLen * 100
    needed = int((deficit + step - 1) div step)
  lx = ctgIndexBefore + needed


proc getFastxStats*(filename: string, opts: StatsOptions): FastxStats {.discardable.} =
  result.filename = filename
  # Sentinel for invalid/unusable stats: callers can skip and mark failure.
  result.count = -1

  var
    totalBases: int64 = 0
    nSeq = 0
    lengthCounts = initCountTable[int]()
    gcCount: int64 = 0
    canonicalCount: int64 = if opts.gc: 0 else: -1
    sumSquaredLengths: float = 0.0

  try:
    {.cast(gcsafe).}:
      for rec in readFQPtr(filename):
        let seqLen = countLenAndGc(cast[cstring](rec.sequence), gcCount, canonicalCount)
        lengthCounts.inc(seqLen)
        totalBases += seqLen.int64
        sumSquaredLengths += float(seqLen) * float(seqLen)
        inc(nSeq)
  except Exception as e:
    stderr.writeLine("Warning: ignoring file ", filename, ": ", e.msg)
    return

  if totalBases == 0:
    stderr.writeLine("Warning: file <", filename, "> is empty or malformed.")
    return

  result.sum = int(totalBases)
  result.count = nSeq
  result.avg = float(totalBases) / float(nSeq)
  result.auN = sumSquaredLengths / float(totalBases)
  if opts.gc and canonicalCount > 0:
    result.gc = float(gcCount) / float(canonicalCount)
  else:
    result.gc = 0.0

  var lengths = toSeq(lengthCounts.keys)
  sort(lengths, proc(a, b: int): int = cmp(b, a))

  result.max = lengths[0]
  result.min = lengths[^1]

  var
    cumulativeLength: int64 = 0
    contigCount: int = 0

  for ctgLen in lengths:
    let
      ctgCount = lengthCounts[ctgLen]
      ctgLen64 = ctgLen.int64
      binLen = ctgLen64 * ctgCount.int64
      cumulativeAfter = cumulativeLength + binLen

    if result.n25 == 0 and cumulativeAfter * 100 >= totalBases * 25:
      result.n25 = ctgLen
    if result.n50 == 0 and cumulativeAfter * 100 >= totalBases * 50:
      result.n50 = ctgLen
    if result.n75 == 0 and cumulativeAfter * 100 >= totalBases * 75:
      result.n75 = ctgLen
    if result.n90 == 0 and cumulativeAfter * 100 >= totalBases * 90:
      result.n90 = ctgLen

    setLxFromBinIfNeeded(result.l50, 50, totalBases, cumulativeLength, ctgLen64, ctgCount.int64, contigCount)
    setLxFromBinIfNeeded(result.l75, 75, totalBases, cumulativeLength, ctgLen64, ctgCount.int64, contigCount)
    setLxFromBinIfNeeded(result.l90, 90, totalBases, cumulativeLength, ctgLen64, ctgCount.int64, contigCount)

    cumulativeLength = cumulativeAfter
    contigCount += ctgCount
