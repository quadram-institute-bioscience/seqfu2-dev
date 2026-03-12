## seqfu interleave — Interleave paired FASTQ files.
##
## Streams paired records as R1,R2,R1,R2... using readfx.
## Supports output to stdout or a file (including .gz by extension).

import readfx
import readfx/writer
import lesster
import strutils
from os import fileExists, getEnv
from osproc import countProcessors
import docopt
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/interleave.md")
const directWriteBufferSize = 4 * 1024 * 1024


proc optString(args: auto, key: string): string =
  let v = $args[key]
  if v == "nil":
    return ""
  v


proc replaceOnce(input, needle, replacement: string): string =
  let p = input.find(needle)
  if p < 0:
    return ""
  result = input[0 ..< p] & replacement & input[p + needle.len .. ^1]


proc inferRead2(read1, forTag, revTag: string): string =
  if forTag != "auto" or revTag != "auto":
    return replaceOnce(read1, forTag, revTag)

  # Fast, regex-free patterns for common Illumina naming schemes.
  for pat in [("_R1.", "_R2."),
              ("_R1_", "_R2_"),
              ("_R1-", "_R2-"),
              ("_1.", "_2."),
              ("_1_", "_2_"),
              ("_1-", "_2-")]:
    let guess = replaceOnce(read1, pat[0], pat[1])
    if guess.len > 0:
      if fileExists(guess):
        return guess
      if result.len == 0:
        result = guess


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
  let
    fmt = if rec.quality.len > 0: fxfFastq else: fxfFasta
  writer = fastxWriter(format = fmt, compression = false,
                       destination = stdoutDestination())
  writerReady = true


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
  if outFile == nil:
    stdout.write(buffer)
  else:
    outFile.write(buffer)
  buffer.setLen(0)


proc seqfuInterleave*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  interleave [options] -1 <flag-r1> [-2 <flag-r2>]
  interleave [options] <arg-r1> [<arg-r2>]
  interleave --full-help

Interleave paired FASTQ files (R1 and R2).
If R2 is not provided, it is inferred from R1 using default or custom tags.

Options:
  Input:
    -1, --read1 FILE          Forward reads (R1)
    -2, --read2 FILE          Reverse reads (R2)
    -f, --for-tag TAG         Tag used to identify R1 in filename [default: auto]
    -r, --rev-tag TAG         Tag used to identify R2 in filename [default: auto]

  Output:
    -o, --output FILE         Write to FILE instead of stdout
                              If FILE ends with .gz, output is gzip-compressed

  Validation:
    -c, --check               Check paired names (in addition to pair length)

  Read naming:
    -p, --prefix STRING       Rename records with prefix + incremental number
    --sep STRING              Separator used with --prefix [default: _]
    -s, --strip-comments      Remove comments from output headers

  Diagnostics:
    -v, --verbose             Verbose output
    --full-help               Open bundled extended help in an interactive viewer
    -h, --help                Show this help

  """, version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu interleave --full-help",
             markdownMode = true)
    return 0

  verbose = bool(args["--verbose"])
  stripComments = bool(args["--strip-comments"])

  let
    posR1 = optString(args, "<arg-r1>")
    posR2 = optString(args, "<arg-r2>")
    flagR1 = optString(args, "--read1")
    flagR2 = optString(args, "--read2")

  var
    read1 = if flagR1.len > 0: flagR1 else: posR1
    read2 = if flagR2.len > 0: flagR2 else: posR2

  if read1.len == 0:
    stderr.writeLine("ERROR: missing R1 input. Provide -1/--read1 or positional <arg-r1>.")
    return 1

  if read2.len == 0:
    read2 = inferRead2(read1, $args["--for-tag"], $args["--rev-tag"])
    if read2.len == 0:
      stderr.writeLine("ERROR: unable to infer R2 from ", read1, ". Provide --read2 explicitly.")
      return 1

  if read1 == read2:
    stderr.writeLine("ERROR: read1 and read2 are identical.")
    return 1
  if read1 != "-" and not fileExists(read1):
    stderr.writeLine("ERROR: file not found: ", read1)
    return 1
  if read2 != "-" and not fileExists(read2):
    stderr.writeLine("ERROR: file not found: ", read2)
    return 1

  let
    outputFile = optString(args, "--output")
    useWriter = outputFile.len > 0
    outputIsGzip = useWriter and outputFile.endsWith(".gz")
    inputIsGzip = read1.endsWith(".gz") or read2.endsWith(".gz")
    checkNames = bool(args["--check"])
    prefix = optString(args, "--prefix")
    sep = $args["--sep"]
    hasPrefix = prefix.len > 0
    stripOnly = stripComments and not hasPrefix
    canUsePtrFastPath = not hasPrefix and not stripOnly and
                        not outputIsGzip and not inputIsGzip

  if read1 == "-" and getEnv("SEQFU_QUIET") == "":
    stderr.writeLine("[seqfu interleave] Reading R1 from STDIN.")

  if verbose:
    stderr.writeLine("- read1:\t", read1)
    stderr.writeLine("- read2:\t", read2)
    if useWriter:
      stderr.writeLine("- output:\t", outputFile)
    stderr.writeLine("- check names:\t", checkNames)

  var
    writer: FastxWriter
    writerReady = false
    outputHandled = false
    pairs = 0

  try:
    {.cast(gcsafe).}:
      if canUsePtrFastPath:
        var outFile: File
        var directBuffer = newStringOfCap(directWriteBufferSize)
        if useWriter:
          if not open(outFile, outputFile, fmWrite):
            stderr.writeLine("ERROR: cannot open output file: ", outputFile)
            return 1
          outputHandled = true
        try:
          for pair in readFQPairPtr(read1, read2, checkNames = checkNames):
            inc(pairs)
            appendRecordPtr(directBuffer, pair.read1)
            appendRecordPtr(directBuffer, pair.read2)
            if directBuffer.len >= directWriteBufferSize:
              flushDirectBuffer(directBuffer, outFile)
          flushDirectBuffer(directBuffer, outFile)
        finally:
          if outFile != nil:
            outFile.close()
      elif useWriter:
        if hasPrefix:
          for pair in readFQPair(read1, read2, checkNames = checkNames):
            inc(pairs)
            let newName = prefix & sep & $pairs
            var r1 = pair.read1
            var r2 = pair.read2
            r1.name = newName
            r2.name = newName
            r1.comment = ""
            r2.comment = ""
            ensureWriter(writer, writerReady, outputFile, r1)
            writer.writeRecord(r1)
            writer.writeRecord(r2)
        elif stripOnly:
          for pair in readFQPair(read1, read2, checkNames = checkNames):
            inc(pairs)
            var r1 = pair.read1
            var r2 = pair.read2
            r1.comment = ""
            r2.comment = ""
            ensureWriter(writer, writerReady, outputFile, r1)
            writer.writeRecord(r1)
            writer.writeRecord(r2)
        else:
          for pair in readFQPair(read1, read2, checkNames = checkNames):
            inc(pairs)
            ensureWriter(writer, writerReady, outputFile, pair.read1)
            writer.writeRecord(pair.read1)
            writer.writeRecord(pair.read2)
      else:
        if hasPrefix:
          for pair in readFQPair(read1, read2, checkNames = checkNames):
            inc(pairs)
            let newName = prefix & sep & $pairs
            var r1 = pair.read1
            var r2 = pair.read2
            r1.name = newName
            r2.name = newName
            r1.comment = ""
            r2.comment = ""
            ensureStdoutWriter(writer, writerReady, r1)
            writer.writeRecord(r1)
            writer.writeRecord(r2)
        elif stripOnly:
          for pair in readFQPair(read1, read2, checkNames = checkNames):
            inc(pairs)
            var r1 = pair.read1
            var r2 = pair.read2
            r1.comment = ""
            r2.comment = ""
            ensureStdoutWriter(writer, writerReady, r1)
            writer.writeRecord(r1)
            writer.writeRecord(r2)
        else:
          for pair in readFQPair(read1, read2, checkNames = checkNames):
            inc(pairs)
            ensureStdoutWriter(writer, writerReady, pair.read1)
            writer.writeRecord(pair.read1)
            writer.writeRecord(pair.read2)
  except Exception as e:
    stderr.writeLine("ERROR: failed while interleaving: ", e.msg)
    return 1

  if writerReady:
    writer.close()
  elif useWriter and not outputHandled:
    # Ensure explicit output target exists even when input is empty.
    var outFile = open(outputFile, fmWrite)
    outFile.close()

  if verbose:
    stderr.writeLine("Interleaved ", pairs, " pairs.")
  0
