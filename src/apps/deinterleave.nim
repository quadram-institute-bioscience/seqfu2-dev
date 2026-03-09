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
import docopt
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/deinterleave.md")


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
  writer = fastxWriter(format = fmt, compression = compress,
                       destination = fileDestination(outputFile))
  writerReady = true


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
    pairs = 0
    rec1: FQRecord
    isR1 = true

  try:
    {.cast(gcsafe).}:
      for rec in readFQ(inputFile):
        if isR1:
          rec1 = rec
        else:
          inc(pairs)
          var r1 = rec1
          var r2 = rec

          if checkNames:
            if pairBaseName(r1.name) != pairBaseName(r2.name):
              stderr.writeLine("ERROR: pair ", pairs, " name mismatch: ",
                               r1.name, " vs ", r2.name)
              return 1

          if prefix.len > 0:
            let newName = prefix & sep & $pairs
            r1.name = newName
            r2.name = newName
            r1.comment = ""
            r2.comment = ""
          elif stripComments:
            r1.comment = ""
            r2.comment = ""

          ensureWriter(writer1, writer1Ready, outR1, r1)
          ensureWriter(writer2, writer2Ready, outR2, r2)
          writer1.writeRecord(r1)
          writer2.writeRecord(r2)

        isR1 = not isR1
  except Exception as e:
    stderr.writeLine("ERROR: failed while deinterleaving: ", e.msg)
    return 1

  if not isR1:
    # isR1 is false means the last record processed was an R1 with no R2 partner
    stderr.writeLine("WARNING: odd number of records — last R1 record was discarded.")

  if writer1Ready:
    writer1.close()
  else:
    var f = open(outR1, fmWrite)
    f.close()

  if writer2Ready:
    writer2.close()
  else:
    var f = open(outR2, fmWrite)
    f.close()

  if verbose:
    stderr.writeLine("Deinterleaved ", pairs, " pairs.")
  0
