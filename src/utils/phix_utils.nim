## PhiX174 contamination detection utilities.
##
## Provides k-mer containment scoring against the PhiX174 bacteriophage
## genome, compiled into the binary at build time via ``staticRead``.
## Intended for filtering PhiX spike-in reads from FASTA/FASTQ datasets.

import strutils
import math


const
  KmerSize* = 8
  KmerMask = uint16((1 shl (KmerSize * 2)) - 1)
  PhixFasta = staticRead("../assets/phix174.fasta")


proc baseBitsPhix(c: char): int {.inline.} =
  case c
  of 'A', 'a': 0
  of 'C', 'c': 1
  of 'G', 'g': 2
  of 'T', 't', 'U', 'u': 3
  else: -1


proc reverseComplementStatic(s: string): string {.compileTime.} =
  result = newString(s.len)
  for i in 0 ..< s.len:
    let c = s[s.len - 1 - i]
    case c
    of 'A': result[i] = 'T'
    of 'T', 'U': result[i] = 'A'
    of 'C': result[i] = 'G'
    of 'G': result[i] = 'C'
    of 'a': result[i] = 't'
    of 't', 'u': result[i] = 'a'
    of 'c': result[i] = 'g'
    of 'g': result[i] = 'c'
    else: result[i] = c


proc compileTimePhixSequence(): string {.compileTime.} =
  for line in PhixFasta.splitLines():
    let l = line.strip()
    if l.len > 0 and l[0] != '>':
      result.add(l.toUpperAscii())


proc markKmers(s: string, index: var array[65536, bool]) {.compileTime.} =
  if s.len < KmerSize:
    return

  var
    k: uint16 = 0
    valid = 0
  for j in 0 ..< s.len:
    let b = baseBitsPhix(s[j])
    if b < 0:
      k = 0
      valid = 0
      continue
    k = ((k shl 2) and KmerMask) or uint16(b)
    if valid < (KmerSize - 1):
      inc(valid)
      continue
    index[k] = true


proc buildPhixKmers(): array[65536, bool] {.compileTime.} =
  let seq = compileTimePhixSequence()
  markKmers(seq, result)
  markKmers(reverseComplementStatic(seq), result)


const
  phixKmers* = buildPhixKmers()
    ## Compile-time array mapping every 16-bit 8-mer hash to ``true`` if that
    ## 8-mer occurs in the PhiX174 genome (forward or reverse complement).
  phixSeqLen* = compileTimePhixSequence().len
    ## Length of the PhiX174 reference sequence in bases.


proc phixKmerStats(query: string): tuple[found: int, total: int] {.inline.} =
  if query.len < KmerSize:
    return (0, 0)

  var
    k: uint16 = 0
    valid = 0

  for j in 0 ..< query.len:
    let b = baseBitsPhix(query[j])
    if b < 0:
      k = 0
      valid = 0
      continue
    k = ((k shl 2) and KmerMask) or uint16(b)
    if valid < (KmerSize - 1):
      inc(valid)
      continue
    inc(result.total)
    if phixKmers[k]:
      inc(result.found)


proc phixScore*(query: string): float =
  ## Returns the fraction of valid 8-mers in ``query`` found in the PhiX174 index.
  let stats = phixKmerStats(query)
  if stats.total == 0:
    return 0.0
  float(stats.found) / float(stats.total)


proc isPhixByScore*(query: string, minScore: float, minKmers: int = 8): bool =
  ## Returns ``true`` if read k-mer containment is >= ``minScore`` and read has
  ## at least ``minKmers`` valid 8-mers.
  let stats = phixKmerStats(query)
  if stats.total < minKmers:
    return false
  float(stats.found) / float(stats.total) >= minScore


proc isPhix*(query: string, minId: float = 0.97, minKmers: int = 8): bool =
  ## USEARCH-like identity threshold using an 8-mer containment approximation.
  isPhixByScore(query, pow(minId, float(KmerSize)), minKmers)
