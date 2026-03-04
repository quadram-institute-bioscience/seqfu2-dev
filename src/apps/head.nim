## seqfu head — Print the first sequences from FASTA/FASTQ files.
##
## Selects sequences from the beginning of each input file, with optional
## subsampling via --skip. Supports renaming, format conversion, and
## streaming from stdin.

import readfx
import readfx/writer
import lesster
import strutils
from os import fileExists, dirExists, getEnv
import docopt
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/head.md")


proc seqfuHead*(argv: var seq[string]): int =
    let args = docopt("""
Usage: head [options] [<inputfile> ...]

Select a number of sequences from the beginning of a file, optionally
subsampling by printing one every SKIP sequences (for example, to print
100 reads selecting one every 10, use: -n 100 -k 10).

If no files are provided, reads from standard input.

Options:
  Selection and behavior:
    -n, --num NUM          Print the first NUM sequences [default: 10]
    -k, --skip SKIP        Select one sequence every SKIP records (0 disables subsampling) [default: 0]
    --print-last           Print the name of the last sequence to STDERR (Last:NAME)
    --fatal                Exit with error if fewer than NUM sequences are found
    --quiet                Don't print warnings

  Output and naming:
    -o, --output FILE      Write output to FILE (.gz extension for gzip compression)
    --fasta                Force FASTA output
    --fastq                Force FASTQ output
    -q, --fastq-qual INT   FASTQ default quality [default: 33]
    -p, --prefix STRING    Rename sequences with prefix + incremental number
    --sep STRING           Sequence name fields separator [default: _]
    -b, --basename         Prepend basename to sequence name
    -s, --strip-comments   Remove comments

  -v, --verbose          Verbose output
  --full-help            Open the bundled extended help in an interactive viewer
  -h, --help             Show this help

  """, version=version(), argv=argv)

    if bool(args["--full-help"]):
      viewText(fullHelpMarkdown.splitLines(),
               title = "seqfu head --full-help",
               markdownMode = true)
      return 0

    # --- Set global output flags ---
    verbose       = args["--verbose"]
    stripComments = args["--strip-comments"]
    forceFasta    = bool(args["--fasta"])
    forceFastq    = bool(args["--fastq"])
    defaultQual   = parseInt($args["--fastq-qual"])

    # --- Parse arguments ---
    var
      num, skip    : int
      prefix       : string
      files        : seq[string]
      printBasename: bool

    let
      separator    = $args["--sep"]

    let
      printLast    = bool(args["--print-last"])
      fatalWarning = bool(args["--fatal"])
      outputFile   = if args["--output"]: $args["--output"] else: ""
      useWriter    = outputFile.len > 0
      compress     = useWriter and outputFile.endsWith(".gz")

    try:
      num  = parseInt($args["--num"])
      skip = parseInt($args["--skip"])
      printBasename = args["--basename"]
    except:
      stderr.writeLine("Error: invalid value for --num or --skip (expected integer).")
      quit(1)

    if args["--prefix"]:
      prefix = $args["--prefix"]

    # --- Collect input files ---
    if args["<inputfile>"].len() == 0:
      if getEnv("SEQFU_QUIET") == "":
        stderr.writeLine("[seqfu head] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
      files.add("-")
    else:
      for file in args["<inputfile>"]:
        files.add(file)

    # --- Output writer (initialised lazily on first record) ---
    var writer: FastxWriter
    var writerReady = false

    # --- Process each file ---
    for filename in files:
      if filename != "-" and not fileExists(filename):
        if dirExists(filename):
          stderr.writeLine("WARNING: Directories are not supported. Skipping ", filename)
        else:
          stderr.writeLine("WARNING: File not found, skipping: ", filename)
        continue

      echoVerbose(filename, verbose)

      var
        c = 0
        printed = 0
        outRecord: FQRecord
        lastPrintedName: string

      for record in readFQ(filename):
        c += 1

        # Subsampling: skip sequences that don't fall on a multiple of skip
        if skip > 0 and c mod skip != 0:
          continue

        if printed == num:
          if verbose:
            stderr.writeLine("Stopping after ", printed, " sequences.")
          break

        printed += 1
        outRecord = record
        if len(prefix) > 0:
          outRecord.name = prefix & separator & $printed
        if printBasename:
          outRecord.name = getBasename(filename) & separator & outRecord.name
        lastPrintedName = outRecord.name
        if useWriter:
          if not writerReady:
            let fmt = if forceFasta: fxfFasta
                      elif forceFastq: fxfFastq
                      elif outRecord.quality.len > 0: fxfFastq
                      else: fxfFasta
            writer = fastxWriter(format = fmt, compression = compress,
                                 destination = fileDestination(outputFile))
            writerReady = true
          if stripComments:
            outRecord.comment = ""
          if writer.format == fxfFastq and outRecord.quality.len == 0:
            outRecord.quality = repeat(qualToChar(defaultQual), outRecord.sequence.len)
          writer.writeRecord(outRecord)
        else:
          print_seq(outRecord, nil)

      # --print-last: report the last printed sequence name (after the loop)
      if printed == num and printLast:
        stderr.writeLine("Last:", lastPrintedName)

      if printed < num:
        if not args["--quiet"]:
          stderr.writeLine("WARNING: Printed fewer sequences (", printed, "/", num, ") than requested for ", filename, ". Try reducing --skip.")
        if fatalWarning:
          stderr.writeLine("Exiting with error.")
          quit(1)

    if writerReady:
      writer.close()

    return 0
