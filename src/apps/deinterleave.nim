## seqfu deinterleave — Split an interleaved FASTQ into R1 and R2 files.
##
## Reads alternating records (R1, R2, R1, R2...) from a single interleaved
## file and writes them to two separate output files.
## Supports gzip output (detected by extension), name checking, and renaming.

import readfx
import readfx/writer
import lesster
import strutils
from os import fileExists, getEnv
from osproc import countProcessors
import docopt
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/deinterleave.md")
const directWriteBufferSize = 4 * 1024 * 1024


proc optString(args: auto, key: string): string =
  let v = $args[key]
  if v == "nil":
    return ""
  v


proc pairBaseName(name: string): string =
  ## Strip /1 or /2 suffix for paired-name comparison.
  if name.len > 2 and name[^2] == '/' and (name[^1] == '1' or name[^1] == '2'):
    return name[0 ..< name.len - 2]
  name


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


proc seqfuDeinterleave*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  deinterleave [options] -o <basename> [<interleaved>]
  deinterleave --full-help

Split an interleaved FASTQ file into separate R1 and R2 output files.
Records must alternate: R1, R2, R1, R2, ...
If <interleaved> is omitted, reads from stdin.

Options:
  Output:
    -o, --output BASENAME     Output basename (required)
    --r1-ext EXT              R1 filename suffix  [default: _R1.fastq]
    --r2-ext EXT              R2 filename suffix  [default: _R2.fastq]

  Validation:
    -c, --check               Check that consecutive pairs share the same name

  Read naming:
    -p, --prefix STRING       Rename records with prefix + incremental pair number
    --sep STRING              Separator used with --prefix [default: _]
    -s, --strip-comments      Remove comments from output headers

  Diagnostics:
    -v, --verbose             Verbose output
    --full-help               Open bundled extended help in an interactive viewer
    -h, --help                Show this help

  """, version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu deinterleave --full-help",
             markdownMode = true)
    return 0

  verbose = bool(args["--verbose"])
  stripComments = bool(args["--strip-comments"])

  var inputFile = optString(args, "<interleaved>")
  if inputFile.len == 0:
    inputFile = "-"

  let
    outputBase = optString(args, "--output")
    r1Ext      = $args["--r1-ext"]
    r2Ext      = $args["--r2-ext"]
    checkNames = bool(args["--check"])
    prefix     = optString(args, "--prefix")
    sep        = $args["--sep"]

  if outputBase.len == 0:
    stderr.writeLine("ERROR: --output BASENAME is required.")
    return 1

  if inputFile != "-" and not fileExists(inputFile):
    stderr.writeLine("ERROR: file not found: ", inputFile)
    return 1

  let
    outR1 = outputBase & r1Ext
    outR2 = outputBase & r2Ext

  if outR1 == outR2:
    stderr.writeLine("ERROR: R1 and R2 output paths are identical: ", outR1)
    return 1

  if inputFile == "-" and getEnv("SEQFU_QUIET") == "":
    stderr.writeLine("[seqfu deinterleave] Reading from STDIN.")

  if verbose:
    stderr.writeLine("- input:\t", inputFile)
    stderr.writeLine("- R1 output:\t", outR1)
    stderr.writeLine("- R2 output:\t", outR2)
    stderr.writeLine("- check names:\t", checkNames)

  var
    writer1, writer2: FastxWriter
    writer1Ready, writer2Ready = false
    outputHandled = false
    pairs = 0
    rec1: FQRecord
    isR1 = true
    hasPrefix = prefix.len > 0
    stripOnly = stripComments and not hasPrefix
    outputIsGzip = outR1.endsWith(".gz") or outR2.endsWith(".gz")
    canUsePtrFastPath = not hasPrefix and not stripOnly and not outputIsGzip
    mismatchMsg = ""
    runtimeFailure = false
    ptrOddWarning = false

  try:
    {.cast(gcsafe).}:
      if canUsePtrFastPath:
        var
          outFile1, outFile2: File
          directBuffer1 = newStringOfCap(directWriteBufferSize)
          directBuffer2 = newStringOfCap(directWriteBufferSize)
        if not open(outFile1, outR1, fmWrite):
          stderr.writeLine("ERROR: cannot open output file: ", outR1)
          return 1
        if not open(outFile2, outR2, fmWrite):
          outFile1.close()
          stderr.writeLine("ERROR: cannot open output file: ", outR2)
          return 1
        outputHandled = true
        try:
          for pair in readFQInterleavedPairPtr(inputFile, checkNames = checkNames):
            inc(pairs)
            appendRecordPtr(directBuffer1, pair.read1)
            appendRecordPtr(directBuffer2, pair.read2)
            if directBuffer1.len >= directWriteBufferSize:
              flushDirectBuffer(directBuffer1, outFile1)
            if directBuffer2.len >= directWriteBufferSize:
              flushDirectBuffer(directBuffer2, outFile2)
          flushDirectBuffer(directBuffer1, outFile1)
          flushDirectBuffer(directBuffer2, outFile2)
        finally:
          outFile1.close()
          outFile2.close()
      elif hasPrefix:
        for rec in readFQ(inputFile):
          if isR1:
            rec1 = rec
          else:
            inc(pairs)
            var r1 = rec1
            var r2 = rec
            if checkNames and pairBaseName(r1.name) != pairBaseName(r2.name):
              mismatchMsg = "ERROR: pair " & $pairs & " name mismatch: " &
                            r1.name & " vs " & r2.name
              break
            let newName = prefix & sep & $pairs
            r1.name = newName
            r2.name = newName
            r1.comment = ""
            r2.comment = ""
            ensureWriter(writer1, writer1Ready, outR1, r1)
            ensureWriter(writer2, writer2Ready, outR2, r2)
            writer1.writeRecord(r1)
            writer2.writeRecord(r2)
          isR1 = not isR1
      elif stripOnly:
        for rec in readFQ(inputFile):
          if isR1:
            rec1 = rec
          else:
            inc(pairs)
            var r1 = rec1
            var r2 = rec
            if checkNames and pairBaseName(r1.name) != pairBaseName(r2.name):
              mismatchMsg = "ERROR: pair " & $pairs & " name mismatch: " &
                            r1.name & " vs " & r2.name
              break
            r1.comment = ""
            r2.comment = ""
            ensureWriter(writer1, writer1Ready, outR1, r1)
            ensureWriter(writer2, writer2Ready, outR2, r2)
            writer1.writeRecord(r1)
            writer2.writeRecord(r2)
          isR1 = not isR1
      elif checkNames:
        for rec in readFQ(inputFile):
          if isR1:
            rec1 = rec
          else:
            inc(pairs)
            if pairBaseName(rec1.name) != pairBaseName(rec.name):
              mismatchMsg = "ERROR: pair " & $pairs & " name mismatch: " &
                            rec1.name & " vs " & rec.name
              break
            ensureWriter(writer1, writer1Ready, outR1, rec1)
            ensureWriter(writer2, writer2Ready, outR2, rec)
            writer1.writeRecord(rec1)
            writer2.writeRecord(rec)
          isR1 = not isR1
      else:
        for rec in readFQ(inputFile):
          if isR1:
            rec1 = rec
          else:
            inc(pairs)
            ensureWriter(writer1, writer1Ready, outR1, rec1)
            ensureWriter(writer2, writer2Ready, outR2, rec)
            writer1.writeRecord(rec1)
            writer2.writeRecord(rec)
          isR1 = not isR1
  except ValueError as e:
    if canUsePtrFastPath and e.msg.startsWith("Sequence name mismatch at record "):
      mismatchMsg = "ERROR: " & e.msg
    else:
      stderr.writeLine("ERROR: failed while deinterleaving: ", e.msg)
      runtimeFailure = true
  except IOError as e:
    if canUsePtrFastPath and
       e.msg.contains("ended prematurely after") and
       e.msg.contains("complete pairs"):
      ptrOddWarning = true
    else:
      stderr.writeLine("ERROR: failed while deinterleaving: ", e.msg)
      runtimeFailure = true
  except Exception as e:
    stderr.writeLine("ERROR: failed while deinterleaving: ", e.msg)
    runtimeFailure = true

  if mismatchMsg.len == 0 and (not isR1 or ptrOddWarning):
    # isR1 is false means the last record processed was an R1 with no R2 partner
    stderr.writeLine("WARNING: odd number of records — last R1 record was discarded.")

  if writer1Ready:
    writer1.close()
  elif not outputHandled:
    createEmptyOutput(outR1)

  if writer2Ready:
    writer2.close()
  elif not outputHandled:
    createEmptyOutput(outR2)

  if mismatchMsg.len > 0:
    stderr.writeLine(mismatchMsg)
    return 1
  if runtimeFailure:
    return 1

  if verbose:
    stderr.writeLine("Deinterleaved ", pairs, " pairs.")
  0
