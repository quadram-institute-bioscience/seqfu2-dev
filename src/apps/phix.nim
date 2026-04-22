## seqfu phix — Remove PhiX174 contamination from FASTA/FASTQ reads.
##
## Supports single-end input files (or stdin) and paired-end mode (R1/R2).
## Detection uses PhiX 8-mer containment against a compile-time reference.

import readfx
import readfx/writer
import malebolgia
import docopt
import strutils
import math
from os import fileExists, getEnv
import ../utils/utils_legacy
import ../utils/phix_utils


const
  BatchSize = 1024
  ChunkSize = 64


type
  PairMode = enum
    pmStrict,
    pmLenient


proc classifyPhixRange(seqs: ptr UncheckedArray[string],
                       flags: ptr UncheckedArray[bool],
                       start, count: int,
                       minScore: float,
                       minKmers: int) {.gcsafe.} =
  for i in start ..< start + count:
    flags[i] = isPhixByScore(seqs[i], minScore, minKmers)


proc classifyBatch(seqs: var seq[string],
                   flags: var seq[bool],
                   n, threads: int,
                   minScore: float,
                   minKmers: int) =
  if n <= 0:
    return
  if threads == 1 or n < ChunkSize:
    for i in 0 ..< n:
      flags[i] = isPhixByScore(seqs[i], minScore, minKmers)
    return

  let
    seqPtr = cast[ptr UncheckedArray[string]](addr seqs[0])
    flagPtr = cast[ptr UncheckedArray[bool]](addr flags[0])
    chunk = max(1, min(threads, ThreadPoolSize))

  var start = 0
  while start < n:
    let stopAt = min(start + chunk * ChunkSize, n)
    var m = createMaster()
    m.awaitAll:
      var i = start
      while i < stopAt:
        let c = min(ChunkSize, stopAt - i)
        m.spawn classifyPhixRange(seqPtr, flagPtr, i, c, minScore, minKmers)
        i += c
    start = stopAt


proc ensureWriter(writer: var FastxWriter,
                  writerReady: var bool,
                  outputFile: string,
                  rec: FQRecord) =
  if writerReady:
    return
  let
    compress = outputFile.endsWith(".gz")
    fmt = if rec.quality.len > 0: fxfFastq else: fxfFasta
  writer = fastxWriter(format = fmt, compression = compress,
                       destination = fileDestination(outputFile))
  writerReady = true


proc ensureEmptyFile(path: string) =
  ## Create/truncate an empty file when all reads were filtered out.
  var f = open(path, fmWrite)
  f.close()


proc flushSingleBatch(batch: var seq[FQRecord],
                      flags: var seq[bool],
                      n: int,
                      outputFile: string,
                      useWriter: bool,
                      writer: var FastxWriter,
                      writerReady: var bool,
                      removed: var int,
                      verboseLog: bool) =
  for i in 0 ..< n:
    if verboseLog:
      stderr.writeLine(batch[i].name, "\t", fmtFloat(phixScore(batch[i].sequence), 4), "\t",
                       (if flags[i]: "phix" else: "keep"))
    if flags[i]:
      inc(removed)
    elif useWriter:
      ensureWriter(writer, writerReady, outputFile, batch[i])
      writer.writeRecord(batch[i])
    else:
      print_seq(batch[i], nil)


proc flushPairedBatch(batch1, batch2: var seq[FQRecord],
                      flags1, flags2: var seq[bool],
                      n: int,
                      pairMode: PairMode,
                      out1, out2: string,
                      writer1, writer2: var FastxWriter,
                      writerReady1, writerReady2: var bool,
                      removedPairs: var int,
                      verboseLog: bool) =
  for i in 0 ..< n:
    let removePair = if pairMode == pmStrict: flags1[i] or flags2[i]
                     else: flags1[i] and flags2[i]
    if verboseLog:
      stderr.writeLine(batch1[i].name, "\t",
                       fmtFloat(phixScore(batch1[i].sequence), 4), "/",
                       fmtFloat(phixScore(batch2[i].sequence), 4), "\t",
                       (if removePair: "phix" else: "keep"))
    if removePair:
      inc(removedPairs)
    else:
      ensureWriter(writer1, writerReady1, out1, batch1[i])
      ensureWriter(writer2, writerReady2, out2, batch2[i])
      writer1.writeRecord(batch1[i])
      writer2.writeRecord(batch2[i])


proc parsePairMode(raw: string, mode: var PairMode): bool =
  case raw.toLowerAscii()
  of "strict":
    mode = pmStrict
  of "lenient":
    mode = pmLenient
  else:
    return false
  true


proc seqfuPhix*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  phix [options] [<inputfile> ...]
  phix [options] -1 <read1> -2 <read2>

Remove reads matching PhiX174 k-mers.
Single-end mode uses <inputfile> (or stdin if omitted).
Paired-end mode uses --read1/--read2 and filters pairs together.

Options:
  Input:
    -1, --read1 FILE          Paired-end R1 input
    -2, --read2 FILE          Paired-end R2 input

  Output:
    -o, --output FILE         Output file (single-end or paired R1)
                              single-end defaults to stdout if omitted
    -O, --output2 FILE        Paired-end R2 output (required in paired mode)
    --report FILE             Write TSV summary (reads_in, reads_removed, pct_removed)

  Filtering:
    --min-id FLOAT            Identity threshold [default: 0.97]
    --min-kmers INT           Minimum valid 8-mers per read [default: 8]
    --paired-mode MODE        strict|lenient [default: strict]
                              strict: remove pair if either read is PhiX
                              lenient: remove pair only if both reads are PhiX

  Runtime:
    -T, --threads INT         Processing threads [default: $1]
    --check-names             Validate paired read names

  Diagnostics:
    -v, --verbose             Verbose output
    -h, --help                Show this help

  """.multiReplace(("$1", $ThreadPoolSize)), version = version(), argv = argv)

  verbose = bool(args["--verbose"])

  let
    read1 = if $args["--read1"] == "nil": "" else: $args["--read1"]
    read2 = if $args["--read2"] == "nil": "" else: $args["--read2"]
    out1 = if $args["--output"] == "nil": "" else: $args["--output"]
    out2 = if $args["--output2"] == "nil": "" else: $args["--output2"]
    reportFile = if $args["--report"] == "nil": "" else: $args["--report"]
    checkNames = bool(args["--check-names"])
    paired = read1.len > 0 or read2.len > 0

  if (read1.len == 0) xor (read2.len == 0):
    stderr.writeLine("ERROR: --read1 and --read2 must be provided together.")
    return 1
  if paired and args["<inputfile>"].len() > 0:
    stderr.writeLine("ERROR: positional <inputfile> cannot be used with --read1/--read2.")
    return 1
  if (not paired) and out2.len > 0:
    stderr.writeLine("ERROR: --output2 is only valid in paired-end mode.")
    return 1
  if paired and (out1.len == 0 or out2.len == 0):
    stderr.writeLine("ERROR: paired-end mode requires both --output and --output2.")
    return 1
  if paired and out1 == out2:
    stderr.writeLine("ERROR: --output and --output2 must be different files.")
    return 1

  var
    minId = 0.97
    minKmers = 8
    threads = 1
    pairMode = pmStrict

  try:
    minId = parseFloat($args["--min-id"])
  except ValueError:
    stderr.writeLine("ERROR: --min-id must be a float in [0,1].")
    return 1
  if minId < 0.0 or minId > 1.0:
    stderr.writeLine("ERROR: --min-id must be in [0,1].")
    return 1

  try:
    minKmers = parseInt($args["--min-kmers"])
  except ValueError:
    stderr.writeLine("ERROR: --min-kmers must be an integer >= 1.")
    return 1
  if minKmers < 1:
    stderr.writeLine("ERROR: --min-kmers must be >= 1.")
    return 1

  try:
    threads = parseInt($args["--threads"])
  except ValueError:
    stderr.writeLine("ERROR: --threads must be an integer >= 1.")
    return 1
  if threads < 1:
    stderr.writeLine("ERROR: --threads must be >= 1.")
    return 1

  if not parsePairMode($args["--paired-mode"], pairMode):
    stderr.writeLine("ERROR: --paired-mode must be 'strict' or 'lenient'.")
    return 1

  let minScore = pow(minId, float(KmerSize))

  var
    readsIn = 0
    readsRemoved = 0
    hadInputErrors = false

  if paired:
    if read1 != "-" and not fileExists(read1):
      stderr.writeLine("ERROR: file not found: ", read1)
      return 1
    if read2 != "-" and not fileExists(read2):
      stderr.writeLine("ERROR: file not found: ", read2)
      return 1

    var
      batch1 = newSeq[FQRecord](BatchSize)
      batch2 = newSeq[FQRecord](BatchSize)
      seqs1 = newSeq[string](BatchSize)
      seqs2 = newSeq[string](BatchSize)
      flags1 = newSeq[bool](BatchSize)
      flags2 = newSeq[bool](BatchSize)
      batchLen = 0
      writer1: FastxWriter
      writer2: FastxWriter
      writerReady1 = false
      writerReady2 = false

    try:
      {.cast(gcsafe).}:
        for pair in readFQPair(read1, read2, checkNames = checkNames):
          batch1[batchLen] = pair.read1
          batch2[batchLen] = pair.read2
          seqs1[batchLen] = pair.read1.sequence
          seqs2[batchLen] = pair.read2.sequence
          inc(batchLen)
          inc(readsIn)

          if batchLen == BatchSize:
            classifyBatch(seqs1, flags1, batchLen, threads, minScore, minKmers)
            classifyBatch(seqs2, flags2, batchLen, threads, minScore, minKmers)
            flushPairedBatch(batch1, batch2, flags1, flags2, batchLen,
                             pairMode, out1, out2, writer1, writer2,
                             writerReady1, writerReady2, readsRemoved, verbose)
            batchLen = 0
    except Exception as e:
      stderr.writeLine("ERROR: unable to process paired input: ", e.msg)
      return 1

    if batchLen > 0:
      classifyBatch(seqs1, flags1, batchLen, threads, minScore, minKmers)
      classifyBatch(seqs2, flags2, batchLen, threads, minScore, minKmers)
      flushPairedBatch(batch1, batch2, flags1, flags2, batchLen,
                       pairMode, out1, out2, writer1, writer2,
                       writerReady1, writerReady2, readsRemoved, verbose)

    if writerReady1:
      writer1.close()
    else:
      ensureEmptyFile(out1)
    if writerReady2:
      writer2.close()
    else:
      ensureEmptyFile(out2)
  else:
    var files: seq[string]
    if args["<inputfile>"].len() == 0:
      if getEnv("SEQFU_QUIET") == "":
        stderr.writeLine("[seqfu phix] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
      files.add("-")
    else:
      for file in args["<inputfile>"]:
        files.add(file)

    var
      batch = newSeq[FQRecord](BatchSize)
      seqs = newSeq[string](BatchSize)
      flags = newSeq[bool](BatchSize)
      writer: FastxWriter
      writerReady = false
      useWriter = out1.len > 0

    for filename in files:
      if filename != "-" and not fileExists(filename):
        stderr.writeLine("WARNING: File not found, skipping: ", filename)
        hadInputErrors = true
        continue

      var batchLen = 0
      try:
        {.cast(gcsafe).}:
          for rec in readFQ(filename):
            batch[batchLen] = rec
            seqs[batchLen] = rec.sequence
            inc(batchLen)
            inc(readsIn)

            if batchLen == BatchSize:
              classifyBatch(seqs, flags, batchLen, threads, minScore, minKmers)
              flushSingleBatch(batch, flags, batchLen, out1, useWriter, writer,
                               writerReady, readsRemoved, verbose)
              batchLen = 0
      except Exception as e:
        stderr.writeLine("WARNING: ", filename, ": ", e.msg)
        hadInputErrors = true
        continue

      if batchLen > 0:
        classifyBatch(seqs, flags, batchLen, threads, minScore, minKmers)
        flushSingleBatch(batch, flags, batchLen, out1, useWriter, writer,
                         writerReady, readsRemoved, verbose)

    if writerReady:
      writer.close()
    elif useWriter:
      ensureEmptyFile(out1)

  let pctRemoved = if readsIn > 0: (100.0 * float(readsRemoved) / float(readsIn)) else: 0.0
  if verbose:
    stderr.writeLine("reads_in=", readsIn,
                     " reads_removed=", readsRemoved,
                     " pct_removed=", fmtFloat(pctRemoved, 2), "%")

  if reportFile.len > 0:
    try:
      var report = open(reportFile, fmWrite)
      defer:
        report.close()
      report.writeLine("reads_in\treads_removed\tpct_removed")
      report.writeLine($readsIn & "\t" & $readsRemoved & "\t" & fmtFloat(pctRemoved, 4))
    except Exception:
      stderr.writeLine("WARNING: unable to write report file: ", reportFile)
      hadInputErrors = true

  if hadInputErrors:
    return 1
  0
