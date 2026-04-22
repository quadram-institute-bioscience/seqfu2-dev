## Random subsampling utilities for seqfu subsample.
##
## Implements a two-pass-friendly selection strategy: collect read lengths in
## pass 1, then generate a full shuffled index order and mark reads until the
## requested target is reached.

import math
import options
import random
import strutils
import readfx


type
  SubSampler* = object
    targetBases*: Option[uint64]
    targetReads*: Option[uint64]
    fraction*: Option[float]
    seed*: uint64

  SubsampleResult* = object
    mask*: seq[bool]
    totalReads*: uint64
    totalBases*: uint64
    selectedReads*: uint64
    selectedBases*: uint64
    requestedReads*: Option[uint64]
    requestedBases*: Option[uint64]


proc parseMetricMultiplier(suffix: string): float =
  case suffix.toLowerAscii()
  of "", "b":
    1.0
  of "k", "kb":
    1_000.0
  of "m", "mb":
    1_000_000.0
  of "g", "gb":
    1_000_000_000.0
  of "t", "tb":
    1_000_000_000_000.0
  else:
    raise newException(ValueError, "unsupported suffix '" & suffix & "'")


proc parseMetricQuantity*(raw: string): uint64 =
  ## Parse integer or decimal values with SI suffixes such as 10k, 4.6mb, 1.2Gb.
  let cleaned = raw.strip()
  if cleaned.len == 0:
    raise newException(ValueError, "empty quantity")

  var splitAt = 0
  while splitAt < cleaned.len and ((cleaned[splitAt] >= '0' and cleaned[splitAt] <= '9') or cleaned[splitAt] == '.'):
    inc(splitAt)

  if splitAt == 0:
    raise newException(ValueError, "missing numeric value in '" & raw & "'")

  let
    numericPart = cleaned[0 ..< splitAt]
    suffixPart = cleaned[splitAt .. ^1].strip()
    numericValue = parseFloat(numericPart)

  if numericValue < 0.0:
    raise newException(ValueError, "value must be non-negative")

  let scaled = ceil(numericValue * parseMetricMultiplier(suffixPart))
  if scaled > float(high(uint64)):
    raise newException(ValueError, "value is too large")

  result = uint64(scaled)


proc coverageToBases*(coverage: float, genomeSize: uint64): uint64 =
  if coverage < 0.0:
    raise newException(ValueError, "coverage must be non-negative")
  uint64(ceil(coverage * float(genomeSize)))


proc collectReadLengths*(filename: string): seq[uint32] =
  ## Pass 1: collect read lengths only.
  for rec in readFQPtr(filename):
    result.add(uint32(rec.sequenceLen))


proc collectTotals*(lengths: openArray[uint32]): tuple[reads: uint64, bases: uint64] =
  result.reads = lengths.len.uint64
  for length in lengths:
    result.bases += length.uint64


proc resolveRequestedReads(sampler: SubSampler, totalReads: uint64): Option[uint64] =
  if sampler.targetReads.isSome():
    return some(sampler.targetReads.get())

  if sampler.fraction.isSome():
    let fraction = sampler.fraction.get()
    if fraction < 0.0 or fraction > 1.0:
      raise newException(ValueError, "fraction must be between 0 and 1")
    return some(uint64(floor(float(totalReads) * fraction)))

  none(uint64)


proc initShuffleOrder(size: int, seed: uint64): seq[int] =
  result = newSeq[int](size)
  for i in 0 ..< size:
    result[i] = i

  if size <= 1:
    return

  let boundedSeed =
    if seed > uint64(high(int)):
      seed mod uint64(high(int))
    else:
      seed

  var rng = initRand(int(boundedSeed))
  shuffle(rng, result)


proc buildSelection*(sampler: SubSampler, lengths: openArray[uint32]): SubsampleResult =
  let totals = collectTotals(lengths)
  result.totalReads = totals.reads
  result.totalBases = totals.bases
  result.mask = newSeq[bool](lengths.len)

  if lengths.len == 0:
    result.requestedReads = resolveRequestedReads(sampler, 0)
    if sampler.targetBases.isSome():
      result.requestedBases = some(sampler.targetBases.get())
    return

  let requestedReads = resolveRequestedReads(sampler, result.totalReads)
  let requestedBases =
    if sampler.targetBases.isSome():
      some(sampler.targetBases.get())
    else:
      none(uint64)

  result.requestedReads = requestedReads
  result.requestedBases = requestedBases

  let order = initShuffleOrder(lengths.len, sampler.seed)

  if requestedReads.isSome():
    let toKeep = min(requestedReads.get(), result.totalReads)
    for i in 0 ..< int(toKeep):
      let idx = order[i]
      result.mask[idx] = true
      inc(result.selectedReads)
      result.selectedBases += lengths[idx].uint64
    return

  if requestedBases.isSome():
    let targetBases = requestedBases.get()
    if targetBases == 0'u64:
      return

    for idx in order:
      result.mask[idx] = true
      inc(result.selectedReads)
      result.selectedBases += lengths[idx].uint64
      if result.selectedBases >= targetBases:
        break
    return

  raise newException(ValueError, "no subsampling mode selected")
