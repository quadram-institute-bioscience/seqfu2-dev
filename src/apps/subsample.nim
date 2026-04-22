## seqfu subsample -- Randomly subsample FASTA/FASTQ reads in two passes.
##
## Pass 1 stores read lengths only, then a shuffled index order is used to
## select reads for pass 2 streaming output. Supports targets by reads, bases,
## fraction, or coverage (with genome size).

import docopt
import lesster
import options
import readfx
import readfx/writer
import strutils
import times
from os import dirExists, fileExists, getEnv, getTempDir, removeFile, `/`
from osproc import countProcessors
import ../utils/subsample
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/subsample.md")
const directWriteBufferSize = 4 * 1024 * 1024


type
  InputSource = object
    sourcePath: string
    displayName: string
    basenameLabel: string


proc copyPtrField(fieldPtr: ptr char, fieldLen: int): string =
  if fieldPtr.isNil or fieldLen <= 0:
    return ""

  result = newString(fieldLen)
  copyMem(addr result[0], fieldPtr, fieldLen)


proc appendPtrField(buffer: var string, fieldPtr: ptr char, fieldLen: int) =
  if fieldPtr.isNil or fieldLen <= 0:
    return

  let oldLen = buffer.len
  buffer.setLen(oldLen + fieldLen)
  copyMem(addr buffer[oldLen], fieldPtr, fieldLen)


proc appendRecordPtr(buffer: var string, rec: FQRecordPtr) =
  let hasQuality = rec.qualityLen > 0
  if hasQuality:
    buffer.add('@')
  else:
    buffer.add('>')

  appendPtrField(buffer, rec.name, rec.nameLen)
  if rec.commentLen > 0:
    buffer.add(' ')
    appendPtrField(buffer, rec.comment, rec.commentLen)

  buffer.add('\n')
  appendPtrField(buffer, rec.sequence, rec.sequenceLen)
  if hasQuality:
    buffer.add("\n+\n")
    appendPtrField(buffer, rec.quality, rec.qualityLen)
  buffer.add('\n')


proc flushDirectBuffer(buffer: var string, outFile: File) =
  if buffer.len == 0:
    return
  outFile.write(buffer)
  buffer.setLen(0)


proc toOwnedRecord(rec: FQRecordPtr): FQRecord =
  result.name = copyPtrField(rec.name, rec.nameLen)
  result.comment = copyPtrField(rec.comment, rec.commentLen)
  result.sequence = copyPtrField(rec.sequence, rec.sequenceLen)
  result.quality = copyPtrField(rec.quality, rec.qualityLen)


proc materializeStdin(): string =
  result = getTempDir() / ("seqfu_subsample_stdin_" & $int(epochTime() * 1_000_000.0) & ".fastx")

  var handle = open(result, fmWrite)
  try:
    while not stdin.endOfFile():
      handle.writeLine(stdin.readLine())
  finally:
    handle.close()


proc seqfuSubsample*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  subsample [options] [<inputfile> ...]
  subsample --full-help

Randomly subsample reads using a two-pass strategy: pass 1 stores read lengths
only, pass 2 streams records and emits the selected ones.

If no files are provided, reads from standard input.
Exactly one of --bases, --reads, --fraction, or --coverage must be provided.

Options:
  Selection mode:
    -B, --bases BASES          Target total bases (supports k, m, g, kb, mb, gb)
    -n, --reads READS          Target number of reads
    -f, --fraction FRAC        Target fraction of reads to keep (0..1)
    -c, --coverage COV         Target coverage
    -g, --genome-size SIZE     Genome size for --coverage (supports metric suffixes)
    --seed INT                 Random seed for reproducible selection [default: 1]

  Output and naming:
    -o, --output FILE          Write output to FILE (.gz extension for gzip compression)
    --fasta                    Force FASTA output
    --fastq                    Force FASTQ output
    -q, --fastq-qual INT       FASTQ default quality [default: 33]
    -p, --prefix STRING        Rename sequences with prefix + incremental number
    --sep STRING               Sequence name fields separator [default: _]
    -b, --basename             Prepend basename to sequence name
    -s, --strip-comments       Remove comments

  Diagnostics:
    --quiet                    Don't print warnings
    -v, --verbose              Verbose output
    --full-help                Open the bundled extended help in an interactive viewer
    -h, --help                 Show this help

  """, version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu subsample --full-help",
             markdownMode = true)
    return 0

  verbose = bool(args["--verbose"])
  stripComments = bool(args["--strip-comments"])
  forceFasta = bool(args["--fasta"])
  forceFastq = bool(args["--fastq"])
  defaultQual = parseInt($args["--fastq-qual"])

  if forceFasta and forceFastq:
    stderr.writeLine("Error: --fasta and --fastq are mutually exclusive.")
    return 1

  let
    quiet = bool(args["--quiet"])
    outputFile = if args["--output"]: $args["--output"] else: ""
    useWriter = outputFile.len > 0
    compress = useWriter and outputFile.endsWith(".gz")
    printBasename = bool(args["--basename"])
    separator = $args["--sep"]
    prefix = if args["--prefix"]: $args["--prefix"] else: ""

  var
    sampler: SubSampler
    inputs: seq[InputSource]
    tempFiles: seq[string]
    stdinCount = 0

  let selectedModes =
    (if bool(args["--bases"]): 1 else: 0) +
    (if bool(args["--reads"]): 1 else: 0) +
    (if bool(args["--fraction"]): 1 else: 0) +
    (if bool(args["--coverage"]): 1 else: 0)

  if args["--genome-size"] and not args["--coverage"]:
    stderr.writeLine("Error: --genome-size is only valid with --coverage.")
    return 1
  if selectedModes != 1:
    stderr.writeLine("Error: choose exactly one of --bases, --reads, --fraction, or --coverage.")
    return 1
  if args["--coverage"] and not args["--genome-size"]:
    stderr.writeLine("Error: --coverage requires --genome-size.")
    return 1

  try:
    if args["--bases"]:
      sampler.targetBases = some(parseMetricQuantity($args["--bases"]))
    elif args["--reads"]:
      let requestedReads = parseInt($args["--reads"])
      if requestedReads < 0:
        raise newException(ValueError, "--reads must be >= 0")
      sampler.targetReads = some(requestedReads.uint64)
    elif args["--fraction"]:
      let fraction = parseFloat($args["--fraction"])
      if fraction < 0.0 or fraction > 1.0:
        raise newException(ValueError, "--fraction must be between 0 and 1")
      sampler.fraction = some(fraction)
    elif args["--coverage"]:
      let coverage = parseFloat($args["--coverage"])
      let genomeSize = parseMetricQuantity($args["--genome-size"])
      sampler.targetBases = some(coverageToBases(coverage, genomeSize))
    else:
      raise newException(ValueError, "one selection mode is required")

    let seed = parseInt($args["--seed"])
    if seed < 0:
      raise newException(ValueError, "--seed must be >= 0")
    sampler.seed = seed.uint64
  except ValueError as e:
    stderr.writeLine("Error: ", e.msg)
    return 1

  if args["<inputfile>"].len() == 0:
    if getEnv("SEQFU_QUIET") == "":
      stderr.writeLine("[seqfu subsample] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
    let tempPath = materializeStdin()
    tempFiles.add(tempPath)
    inputs.add(InputSource(sourcePath: tempPath, displayName: "-", basenameLabel: "stdin"))
  else:
    for item in args["<inputfile>"]:
      let filename = $item
      if filename == "-":
        inc(stdinCount)
        if stdinCount > 1:
          stderr.writeLine("Error: standard input can only be used once.")
          return 1
        if getEnv("SEQFU_QUIET") == "":
          stderr.writeLine("[seqfu subsample] Reading STDIN into a temporary file for pass 2.")
        let tempPath = materializeStdin()
        tempFiles.add(tempPath)
        inputs.add(InputSource(sourcePath: tempPath, displayName: "-", basenameLabel: "stdin"))
      elif not fileExists(filename):
        if dirExists(filename):
          stderr.writeLine("WARNING: Directories are not supported. Skipping ", filename)
        else:
          stderr.writeLine("WARNING: File not found, skipping: ", filename)
      else:
        inputs.add(InputSource(sourcePath: filename,
                               displayName: filename,
                               basenameLabel: getBasename(filename)))

  let
    hasHeaderTransforms = prefix.len > 0 or printBasename or stripComments
    canUseDirectFastPath = not hasHeaderTransforms and
                           not forceFasta and not forceFastq and
                           not compress
    compressionThreads = if compress: max(1, countProcessors() - 1) else: 1

  var
    writer: FastxWriter
    writerReady = false
    directBuffer = newStringOfCap(directWriteBufferSize)
    directOutput: File
    directOutputReady = false

  try:
    if canUseDirectFastPath and useWriter:
      if not open(directOutput, outputFile, fmWrite):
        stderr.writeLine("ERROR: cannot open output file: ", outputFile)
        return 1
      directOutputReady = true

    for input in inputs:
      echoVerbose(input.displayName, verbose)

      let selection = buildSelection(sampler, collectReadLengths(input.sourcePath))

      if not quiet:
        if selection.requestedReads.isSome() and selection.requestedReads.get() > selection.totalReads:
          stderr.writeLine("WARNING: Requested ", selection.requestedReads.get(),
                           " reads but only ", selection.totalReads,
                           " are available in ", input.displayName, ".")
        if selection.requestedBases.isSome() and selection.selectedBases < selection.requestedBases.get():
          stderr.writeLine("WARNING: Requested ", selection.requestedBases.get(),
                           " bases but only ", selection.totalBases,
                           " are available in ", input.displayName, ".")
      if verbose:
        stderr.writeLine("Selected ", selection.selectedReads, "/", selection.totalReads,
                         " reads and ", selection.selectedBases, "/", selection.totalBases,
                         " bases from ", input.displayName, ".")

      var
        recordIndex = 0
        emitted = 0

      for record in readFQPtr(input.sourcePath):
        if recordIndex < selection.mask.len and selection.mask[recordIndex]:
          inc(emitted)

          if canUseDirectFastPath:
            appendRecordPtr(directBuffer, record)
            if directBuffer.len >= directWriteBufferSize:
              flushDirectBuffer(directBuffer,
                                if directOutputReady: directOutput else: stdout)
          else:
            var outRecord = toOwnedRecord(record)

            if prefix.len > 0:
              outRecord.name = prefix & separator & $emitted
            if printBasename:
              outRecord.name = input.basenameLabel & separator & outRecord.name
            if stripComments:
              outRecord.comment = ""

            if useWriter:
              if not writerReady:
                let fmt = if forceFasta: fxfFasta
                          elif forceFastq: fxfFastq
                          elif record.qualityLen > 0: fxfFastq
                          else: fxfFasta
                writer = fastxWriter(format = fmt, compression = compress,
                                     destination = fileDestination(outputFile),
                                     compressionThreads = compressionThreads)
                writerReady = true
              if writer.format == fxfFastq and outRecord.quality.len == 0:
                outRecord.quality = repeat(qualToChar(defaultQual), record.sequenceLen)
              writer.writeRecord(outRecord)
            else:
              print_seq(outRecord, nil)
        inc(recordIndex)
  finally:
    if canUseDirectFastPath:
      flushDirectBuffer(directBuffer,
                        if directOutputReady: directOutput else: stdout)
    if directOutputReady:
      directOutput.close()
    if writerReady:
      writer.close()
    for tempPath in tempFiles:
      if fileExists(tempPath):
        removeFile(tempPath)

  return 0
