## seqfu primers — Primer trimming for amplicon reads.
##
## Friendly CLI centered on --fwd-primer/--rev-primer, with internal reverse-
## complement derivation for R1/R2 linked-primer matching.

import readfx
import readfx/writer
import malebolgia
import lesster
import docopt
import strutils
from os import fileExists, getEnv
from osproc import countProcessors
import ../utils/utils_legacy
import ../utils/primer_utils


const
  fullHelpMarkdown = staticRead("man/primer.md")
  MinParallelChunk = 64


type
  PairFilterMode = enum
    pfAny,
    pfBoth,
    pfFirst,
    pfAuto


proc optString(args: auto, key: string): string =
  let v = $args[key]
  if v == "nil":
    return ""
  v


proc parsePairFilter(raw: string, mode: var PairFilterMode): bool =
  case raw.toLowerAscii()
  of "any":
    mode = pfAny
  of "both":
    mode = pfBoth
  of "first":
    mode = pfFirst
  of "auto":
    mode = pfAuto
  else:
    return false
  true


proc shouldDiscardPair(mode: PairFilterMode, r1Matched, r2Matched: bool): bool {.inline.} =
  case mode
  of pfAny:
    (not r1Matched) or (not r2Matched)
  of pfBoth:
    (not r1Matched) and (not r2Matched)
  of pfFirst:
    not r1Matched
  of pfAuto:
    (not r1Matched) or (not r2Matched)


proc ensureWriter(writer: var FastxWriter,
                  writerReady: var bool,
                  outputFile: string,
                  rec: FQRecord) =
  if writerReady:
    return
  let
    compress = outputFile.endsWith(".gz")
    fmt = if rec.quality.len > 0: fxfFastq else: fxfFasta
    compressionThreads = if compress: max(1, countProcessors() - 1) else: 1
  writer = fastxWriter(format = fmt, compression = compress,
                       destination = fileDestination(outputFile),
                       compressionThreads = compressionThreads)
  writerReady = true


proc ensureStdoutWriter(writer: var FastxWriter,
                        writerReady: var bool,
                        rec: FQRecord) =
  if writerReady:
    return
  let fmt = if rec.quality.len > 0: fxfFastq else: fxfFasta
  writer = fastxWriter(format = fmt, compression = false,
                       destination = stdoutDestination())
  writerReady = true


proc createEmptyOutput(outputFile: string) =
  if outputFile.endsWith(".gz"):
    let compressionThreads = max(1, countProcessors() - 1)
    var writer = fastxWriter(format = fxfFastq, compression = true,
                             destination = fileDestination(outputFile),
                             compressionThreads = compressionThreads)
    writer.close()
  else:
    var f = open(outputFile, fmWrite)
    f.close()


proc trimRecord(rec: var FQRecord, startPos, stopPos: int) =
  proc trimStringInPlace(s: var string, startPos, stopPos: int) =
    let
      n = s.len
      startClamped = max(0, min(startPos, n))
      stopClamped = max(startClamped, min(stopPos, n))

    if startClamped == 0 and stopClamped == n:
      return
    if stopClamped <= startClamped:
      s.setLen(0)
      return

    if startClamped > 0:
      s.delete(0 .. startClamped - 1)
    let keepLen = stopClamped - startClamped
    if s.len > keepLen:
      s.setLen(keepLen)

  trimStringInPlace(rec.sequence, startPos, stopPos)
  if rec.quality.len > 0:
    trimStringInPlace(rec.quality, startPos, stopPos)


proc trimRange(seqs: ptr UncheckedArray[string],
               starts: ptr UncheckedArray[int],
               stops: ptr UncheckedArray[int],
               matched: ptr UncheckedArray[bool],
               start, count: int,
               spec: ptr TrimSpec) {.gcsafe.} =
  var scratch: AlignScratch
  for i in start ..< start + count:
    let res = trimRead(seqs[i], spec[], scratch)
    starts[i] = res.start
    stops[i] = res.stop
    matched[i] = res.matched


proc classifyBatch(seqs: var seq[string],
                   starts, stops: var seq[int],
                   matched: var seq[bool],
                   n, threads: int,
                   spec: var TrimSpec) =
  if n <= 0:
    return

  if threads <= 1 or n < MinParallelChunk:
    var scratch: AlignScratch
    for i in 0 ..< n:
      let res = trimRead(seqs[i], spec, scratch)
      starts[i] = res.start
      stops[i] = res.stop
      matched[i] = res.matched
    return

  let
    seqPtr = cast[ptr UncheckedArray[string]](addr seqs[0])
    startPtr = cast[ptr UncheckedArray[int]](addr starts[0])
    stopPtr = cast[ptr UncheckedArray[int]](addr stops[0])
    matchPtr = cast[ptr UncheckedArray[bool]](addr matched[0])
    workers = max(1, min(threads, ThreadPoolSize))

  var start = 0
  while start < n:
    let stopAt = min(start + workers * MinParallelChunk, n)
    var m = createMaster()
    m.awaitAll:
      var i = start
      while i < stopAt:
        let c = min(MinParallelChunk, stopAt - i)
        m.spawn trimRange(seqPtr, startPtr, stopPtr, matchPtr, i, c, addr spec)
        i += c
    start = stopAt


proc flushSingleBatch(batch: var seq[FQRecord],
                      starts, stops: var seq[int],
                      matched: var seq[bool],
                      n: int,
                      minLen: int,
                      discardUntrimmed: bool,
                      outputFile: string,
                      writer: var FastxWriter,
                      writerReady: var bool,
                      stdoutWriter: var FastxWriter,
                      stdoutWriterReady: var bool,
                      untrimmedFile: string,
                      untrimmedWriter: var FastxWriter,
                      untrimmedWriterReady: var bool,
                      readsKept: var int,
                      readsDiscarded: var int,
                      readsMatched: var int) =
  let useWriter = outputFile.len > 0
  let hasUntrimmedWriter = untrimmedFile.len > 0

  for i in 0 ..< n:
    if matched[i]:
      inc(readsMatched)

    let trimmedLen = max(0, stops[i] - starts[i])
    let discardByLen = trimmedLen < minLen

    if (discardUntrimmed and not matched[i]) or discardByLen:
      inc(readsDiscarded)
      if hasUntrimmedWriter:
        ensureWriter(untrimmedWriter, untrimmedWriterReady, untrimmedFile, batch[i])
        untrimmedWriter.writeRecord(batch[i])
      continue

    var rec = batch[i]
    trimRecord(rec, starts[i], stops[i])
    if useWriter:
      ensureWriter(writer, writerReady, outputFile, rec)
      writer.writeRecord(rec)
    else:
      ensureStdoutWriter(stdoutWriter, stdoutWriterReady, rec)
      stdoutWriter.writeRecord(rec)
    inc(readsKept)


proc flushPairedBatch(batch1, batch2: var seq[FQRecord],
                      starts1, stops1: var seq[int],
                      starts2, stops2: var seq[int],
                      matched1, matched2: var seq[bool],
                      n: int,
                      minLen: int,
                      discardUntrimmed: bool,
                      pairMode: PairFilterMode,
                      out1, out2: string,
                      writer1, writer2: var FastxWriter,
                      writerReady1, writerReady2: var bool,
                      untrimmedOut1, untrimmedOut2: string,
                      untrimWriter1, untrimWriter2: var FastxWriter,
                      untrimWriterReady1, untrimWriterReady2: var bool,
                      pairsKept, pairsDiscarded, readsMatchedR1, readsMatchedR2: var int) =
  let
    hasUntrimmedR1 = untrimmedOut1.len > 0
    hasUntrimmedR2 = untrimmedOut2.len > 0

  for i in 0 ..< n:
    if matched1[i]:
      inc(readsMatchedR1)
    if matched2[i]:
      inc(readsMatchedR2)

    let
      r1Len = max(0, stops1[i] - starts1[i])
      r2Len = max(0, stops2[i] - starts2[i])
      discardByLen = (r1Len < minLen) or (r2Len < minLen)
      discardByMatch = discardUntrimmed and shouldDiscardPair(pairMode, matched1[i], matched2[i])
      discardPair = discardByMatch or discardByLen
    if discardPair:
      inc(pairsDiscarded)
      if hasUntrimmedR1:
        ensureWriter(untrimWriter1, untrimWriterReady1, untrimmedOut1, batch1[i])
        untrimWriter1.writeRecord(batch1[i])
      if hasUntrimmedR2:
        ensureWriter(untrimWriter2, untrimWriterReady2, untrimmedOut2, batch2[i])
        untrimWriter2.writeRecord(batch2[i])
      continue

    var r1 = batch1[i]
    var r2 = batch2[i]
    trimRecord(r1, starts1[i], stops1[i])
    trimRecord(r2, starts2[i], stops2[i])

    ensureWriter(writer1, writerReady1, out1, r1)
    ensureWriter(writer2, writerReady2, out2, r2)
    writer1.writeRecord(r1)
    writer2.writeRecord(r2)
    inc(pairsKept)


proc writeReport(reportFile: string,
                 mode: string,
                 total, kept, discarded, matchedR1, matchedR2: int) =
  if reportFile.len == 0:
    return

  let pctDiscarded = if total > 0: 100.0 * float(discarded) / float(total) else: 0.0
  try:
    var f = open(reportFile, fmWrite)
    defer:
      f.close()
    f.writeLine("mode\treads_in\treads_kept\treads_discarded\tpct_discarded\tmatched_r1\tmatched_r2")
    f.writeLine(mode & "\t" & $total & "\t" & $kept & "\t" & $discarded & "\t" &
                fmtFloat(pctDiscarded, 4) & "\t" & $matchedR1 & "\t" & $matchedR2)
  except Exception:
    stderr.writeLine("WARNING: unable to write report file: ", reportFile)


proc seqfuPrimers*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  primers [options] [<inputfile> ...]
  primers --full-help

Primer trimming for amplicons with a primer-first CLI:
provide forward/reverse primers and seqfu computes reverse complements internally.

Options:
  Input:
    -1, --read1 FILE                 Paired-end R1 input
    -2, --read2 FILE                 Paired-end R2 input

  Primers:
    -f, --fwd-primer SEQ             Forward primer sequence (IUPAC allowed)
    -r, --rev-primer SEQ             Reverse primer sequence (IUPAC allowed)
    --r1-front SEQ                   Override R1 5' primer (default: --fwd-primer)
    --r1-back SEQ                    Override R1 3' primer (default: rc(--rev-primer))
    --r2-front SEQ                   Override R2 5' primer (default: --rev-primer)
    --r2-back SEQ                    Override R2 3' primer (default: rc(--fwd-primer))

  Output:
    -o, --output FILE                Output file (single-end or paired R1)
    -O, --output2 FILE               Paired-end R2 output (required in paired mode)
    --untrimmed-output FILE          Write discarded/untrimmed reads (single-end or paired R1)
    --untrimmed-output2 FILE         Write discarded/untrimmed paired R2 reads
                                     (default: same as --untrimmed-output when paired)

  Matching:
    -e, --error-rate FLOAT           Maximum error rate [default: 0.1]
    -m, --min-overlap INT            Minimum overlap length [default: 3]
    -l, --min-len INT                Minimum post-trim read length [default: 15]
    --no-indels                      Disable indels (mismatches only)
    --match-read-wildcards           Interpret IUPAC wildcards in reads
    --no-match-adapter-wildcards     Disable IUPAC wildcards in primers

  Filtering:
    --keep-untrimmed                 Keep reads/pairs without primer matches
    --pair-filter MODE               any|both|first|auto [default: auto]

  Runtime:
    -T, --threads INT                Worker threads [default: $1]
    --batch-size INT                 Read batch size [default: 1024]
    --check-names                    Validate paired read names

  Diagnostics:
    --report FILE                    Write TSV summary report
    -v, --verbose                    Verbose output
    --full-help                      Open bundled extended help
    -h, --help                       Show this help
  """.multiReplace(("$1", $ThreadPoolSize)), version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu primers --full-help",
             markdownMode = true)
    return 0

  verbose = bool(args["--verbose"])

  let
    fwdPrimer = normalizePrimer(optString(args, "--fwd-primer"))
    revPrimer = normalizePrimer(optString(args, "--rev-primer"))
    read1 = optString(args, "--read1")
    read2 = optString(args, "--read2")
    out1 = optString(args, "--output")
    out2 = optString(args, "--output2")
    untrimOut1 = optString(args, "--untrimmed-output")
    untrimOut2Opt = optString(args, "--untrimmed-output2")
    pairFilterRaw = $args["--pair-filter"]
    reportFile = optString(args, "--report")
    checkNames = bool(args["--check-names"])
    discardUntrimmed = not bool(args["--keep-untrimmed"])
    indels = not bool(args["--no-indels"])
    readWildcards = bool(args["--match-read-wildcards"])
    adapterWildcards = not bool(args["--no-match-adapter-wildcards"])
    r1FrontOverride = optString(args, "--r1-front")
    r1BackOverride = optString(args, "--r1-back")
    r2FrontOverride = optString(args, "--r2-front")
    r2BackOverride = optString(args, "--r2-back")

  if fwdPrimer.len == 0 or revPrimer.len == 0:
    stderr.writeLine("ERROR: both --fwd-primer and --rev-primer are required.")
    return 1

  var
    errorRate = 0.1
    minOverlap = 3
    minLen = 15
    threads = 1
    batchSize = 1024
    pairMode = pfAuto

  try:
    errorRate = parseFloat($args["--error-rate"])
  except ValueError:
    stderr.writeLine("ERROR: --error-rate must be a float.")
    return 1
  if errorRate < 0.0:
    stderr.writeLine("ERROR: --error-rate must be >= 0.")
    return 1

  try:
    minOverlap = parseInt($args["--min-overlap"])
  except ValueError:
    stderr.writeLine("ERROR: --min-overlap must be an integer >= 1.")
    return 1
  if minOverlap < 1:
    stderr.writeLine("ERROR: --min-overlap must be >= 1.")
    return 1

  try:
    minLen = parseInt($args["--min-len"])
  except ValueError:
    stderr.writeLine("ERROR: --min-len must be an integer >= 1.")
    return 1
  if minLen < 1:
    stderr.writeLine("ERROR: --min-len must be >= 1.")
    return 1

  try:
    threads = parseInt($args["--threads"])
  except ValueError:
    stderr.writeLine("ERROR: --threads must be an integer >= 1.")
    return 1
  if threads < 1:
    stderr.writeLine("ERROR: --threads must be >= 1.")
    return 1

  try:
    batchSize = parseInt($args["--batch-size"])
  except ValueError:
    stderr.writeLine("ERROR: --batch-size must be an integer >= 1.")
    return 1
  if batchSize < 1:
    stderr.writeLine("ERROR: --batch-size must be >= 1.")
    return 1

  if not parsePairFilter(pairFilterRaw, pairMode):
    stderr.writeLine("ERROR: --pair-filter must be one of: any, both, first, auto.")
    return 1

  var positionalInputs: seq[string]
  for file in args["<inputfile>"]:
    positionalInputs.add(file)

  var
    paired = false
    pairedRead1 = ""
    pairedRead2 = ""

  if read1.len > 0 or read2.len > 0:
    if (read1.len == 0) xor (read2.len == 0):
      stderr.writeLine("ERROR: --read1 and --read2 must be provided together.")
      return 1
    if positionalInputs.len > 0:
      stderr.writeLine("ERROR: positional <inputfile> cannot be used with --read1/--read2.")
      return 1
    paired = true
    pairedRead1 = read1
    pairedRead2 = read2
  elif positionalInputs.len == 2 and (out2.len > 0 or untrimOut2Opt.len > 0):
    # Two positional inputs are interpreted as paired-end when paired outputs are requested.
    paired = true
    pairedRead1 = positionalInputs[0]
    pairedRead2 = positionalInputs[1]
    positionalInputs.setLen(0)

  let untrimOut2 = block:
    if untrimOut2Opt.len > 0: untrimOut2Opt
    elif paired and untrimOut1.len > 0: untrimOut1
    else: ""

  if paired:
    if out1.len == 0 or out2.len == 0:
      stderr.writeLine("ERROR: paired mode requires both --output and --output2.")
      return 1
    if out1 == out2:
      stderr.writeLine("ERROR: --output and --output2 must be different files.")
      return 1
    if pairedRead1 != "-" and not fileExists(pairedRead1):
      stderr.writeLine("ERROR: file not found: ", pairedRead1)
      return 1
    if pairedRead2 != "-" and not fileExists(pairedRead2):
      stderr.writeLine("ERROR: file not found: ", pairedRead2)
      return 1
  elif out2.len > 0:
    stderr.writeLine("ERROR: --output2 is only valid in paired mode.")
    return 1

  if not paired and positionalInputs.len == 0 and getEnv("SEQFU_QUIET") == "":
    stderr.writeLine("[seqfu primers] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")

  if verbose:
    stderr.writeLine("- fwd primer:\t", fwdPrimer)
    stderr.writeLine("- rev primer:\t", revPrimer)
    if paired:
      stderr.writeLine("- read1:\t", pairedRead1)
      stderr.writeLine("- read2:\t", pairedRead2)
      stderr.writeLine("- output1:\t", out1)
      stderr.writeLine("- output2:\t", out2)
    else:
      stderr.writeLine("- output:\t", if out1.len > 0: out1 else: "stdout")
    stderr.writeLine("- discard untrimmed:\t", discardUntrimmed)
    stderr.writeLine("- threads:\t", threads)
    stderr.writeLine("- error rate:\t", fmtFloat(errorRate, 4))
    stderr.writeLine("- min overlap:\t", minOverlap)
    stderr.writeLine("- min length:\t", minLen)

  if paired:
    var pairSpecs = makePairedSpecs(
      fwdPrimer,
      revPrimer,
      minOverlap,
      errorRate,
      indels,
      readWildcards,
      adapterWildcards,
      r1FrontOverride = r1FrontOverride,
      r1BackOverride = r1BackOverride,
      r2FrontOverride = r2FrontOverride,
      r2BackOverride = r2BackOverride,
    )

    if pairMode == pfAuto:
      let
        hasR1 = pairSpecs.r1.hasFront or pairSpecs.r1.hasBack
        hasR2 = pairSpecs.r2.hasFront or pairSpecs.r2.hasBack
      pairMode = if hasR1 and hasR2: pfAny else: pfBoth

    if verbose:
      let
        r1Front = if pairSpecs.r1.hasFront: pairSpecs.r1.front.sequence else: "-"
        r1Back = if pairSpecs.r1.hasBack: pairSpecs.r1.back.sequence else: "-"
        r2Front = if pairSpecs.r2.hasFront: pairSpecs.r2.front.sequence else: "-"
        r2Back = if pairSpecs.r2.hasBack: pairSpecs.r2.back.sequence else: "-"
      stderr.writeLine("- R1 front/back:\t", r1Front, " / ", r1Back)
      stderr.writeLine("- R2 front/back:\t", r2Front, " / ", r2Back)
      stderr.writeLine("- pair-filter:\t", $pairMode)

    var
      batch1 = newSeq[FQRecord](batchSize)
      batch2 = newSeq[FQRecord](batchSize)
      seqs1 = newSeq[string](batchSize)
      seqs2 = newSeq[string](batchSize)
      starts1 = newSeq[int](batchSize)
      stops1 = newSeq[int](batchSize)
      starts2 = newSeq[int](batchSize)
      stops2 = newSeq[int](batchSize)
      matched1 = newSeq[bool](batchSize)
      matched2 = newSeq[bool](batchSize)
      batchLen = 0
      writer1, writer2: FastxWriter
      writerReady1, writerReady2 = false
      untrimWriter1, untrimWriter2: FastxWriter
      untrimWriterReady1, untrimWriterReady2 = false
      pairsIn = 0
      pairsKept = 0
      pairsDiscarded = 0
      matchedReadsR1 = 0
      matchedReadsR2 = 0

    try:
      {.cast(gcsafe).}:
        for pair in readFQPair(pairedRead1, pairedRead2, checkNames = checkNames):
          batch1[batchLen] = pair.read1
          batch2[batchLen] = pair.read2
          seqs1[batchLen] = pair.read1.sequence
          seqs2[batchLen] = pair.read2.sequence
          inc(batchLen)
          inc(pairsIn)

          if batchLen == batchSize:
            classifyBatch(seqs1, starts1, stops1, matched1, batchLen, threads, pairSpecs.r1)
            classifyBatch(seqs2, starts2, stops2, matched2, batchLen, threads, pairSpecs.r2)
            flushPairedBatch(batch1, batch2,
                             starts1, stops1, starts2, stops2,
                             matched1, matched2,
                             batchLen,
                             minLen,
                             discardUntrimmed, pairMode,
                             out1, out2,
                             writer1, writer2, writerReady1, writerReady2,
                             untrimOut1, untrimOut2,
                             untrimWriter1, untrimWriter2,
                             untrimWriterReady1, untrimWriterReady2,
                             pairsKept, pairsDiscarded, matchedReadsR1, matchedReadsR2)
            batchLen = 0
    except Exception as e:
      stderr.writeLine("ERROR: unable to process paired input: ", e.msg)
      return 1

    if batchLen > 0:
      classifyBatch(seqs1, starts1, stops1, matched1, batchLen, threads, pairSpecs.r1)
      classifyBatch(seqs2, starts2, stops2, matched2, batchLen, threads, pairSpecs.r2)
      flushPairedBatch(batch1, batch2,
                       starts1, stops1, starts2, stops2,
                       matched1, matched2,
                       batchLen,
                       minLen,
                       discardUntrimmed, pairMode,
                       out1, out2,
                       writer1, writer2, writerReady1, writerReady2,
                       untrimOut1, untrimOut2,
                       untrimWriter1, untrimWriter2,
                       untrimWriterReady1, untrimWriterReady2,
                       pairsKept, pairsDiscarded, matchedReadsR1, matchedReadsR2)

    if writerReady1:
      writer1.close()
    else:
      createEmptyOutput(out1)
    if writerReady2:
      writer2.close()
    else:
      createEmptyOutput(out2)

    if untrimWriterReady1:
      untrimWriter1.close()
    elif untrimOut1.len > 0:
      createEmptyOutput(untrimOut1)
    if untrimWriterReady2:
      untrimWriter2.close()
    elif untrimOut2.len > 0 and untrimOut2 != untrimOut1:
      createEmptyOutput(untrimOut2)

    if verbose:
      stderr.writeLine("pairs in=", pairsIn,
                       " pairs kept=", pairsKept,
                       " pairs discarded=", pairsDiscarded)

    writeReport(reportFile, "paired", pairsIn, pairsKept, pairsDiscarded, matchedReadsR1, matchedReadsR2)
    return 0

  var singleSpec = makeSingleEndSpec(
    fwdPrimer,
    revPrimer,
    minOverlap,
    errorRate,
    indels,
    readWildcards,
    adapterWildcards,
    r1FrontOverride = r1FrontOverride,
    r1BackOverride = r1BackOverride,
  )

  if not (singleSpec.hasFront or singleSpec.hasBack):
    stderr.writeLine("ERROR: at least one single-end primer side must be configured.")
    return 1

  if verbose:
    let
      front = if singleSpec.hasFront: singleSpec.front.sequence else: "-"
      back = if singleSpec.hasBack: singleSpec.back.sequence else: "-"
    stderr.writeLine("- single-end front/back:\t", front, " / ", back)

  var files: seq[string]
  if positionalInputs.len == 0:
    files.add("-")
  else:
    for file in positionalInputs:
      if file != "-" and not fileExists(file):
        stderr.writeLine("WARNING: file not found, skipping: ", file)
      else:
        files.add(file)

  if files.len == 0:
    stderr.writeLine("ERROR: no readable input files.")
    return 1

  var
    batch = newSeq[FQRecord](batchSize)
    seqs = newSeq[string](batchSize)
    starts = newSeq[int](batchSize)
    stops = newSeq[int](batchSize)
    matched = newSeq[bool](batchSize)
    batchLen = 0
    writer: FastxWriter
    writerReady = false
    stdoutWriter: FastxWriter
    stdoutWriterReady = false
    untrimmedWriter: FastxWriter
    untrimmedWriterReady = false
    readsIn = 0
    readsKept = 0
    readsDiscarded = 0
    readsMatched = 0

  try:
    {.cast(gcsafe).}:
      for filename in files:
        for rec in readFQ(filename):
          batch[batchLen] = rec
          seqs[batchLen] = rec.sequence
          inc(batchLen)
          inc(readsIn)

          if batchLen == batchSize:
            classifyBatch(seqs, starts, stops, matched, batchLen, threads, singleSpec)
            flushSingleBatch(batch, starts, stops, matched, batchLen,
                             minLen,
                             discardUntrimmed,
                             out1,
                             writer, writerReady,
                             stdoutWriter, stdoutWriterReady,
                             untrimOut1,
                             untrimmedWriter, untrimmedWriterReady,
                             readsKept, readsDiscarded, readsMatched)
            batchLen = 0
  except Exception as e:
    stderr.writeLine("ERROR: unable to process single-end input: ", e.msg)
    return 1

  if batchLen > 0:
    classifyBatch(seqs, starts, stops, matched, batchLen, threads, singleSpec)
    flushSingleBatch(batch, starts, stops, matched, batchLen,
                     minLen,
                     discardUntrimmed,
                     out1,
                     writer, writerReady,
                     stdoutWriter, stdoutWriterReady,
                     untrimOut1,
                     untrimmedWriter, untrimmedWriterReady,
                     readsKept, readsDiscarded, readsMatched)

  if writerReady:
    writer.close()
  elif out1.len > 0:
    createEmptyOutput(out1)

  if stdoutWriterReady:
    stdoutWriter.close()

  if untrimmedWriterReady:
    untrimmedWriter.close()
  elif untrimOut1.len > 0:
    createEmptyOutput(untrimOut1)

  if verbose:
    stderr.writeLine("reads in=", readsIn,
                     " reads kept=", readsKept,
                     " reads discarded=", readsDiscarded)

  writeReport(reportFile, "single", readsIn, readsKept, readsDiscarded, readsMatched, 0)
  0
