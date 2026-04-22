## seqfu rc — Reverse or reverse-complement sequences and FASTX records.
##
## Accepts FASTA/FASTQ files, stdin, or literal nucleotide strings passed on
## the command line. FASTQ quality strings are reversed together with the
## sequence to preserve base-to-quality alignment.

import readfx
import lesster
import strutils
from os import fileExists, dirExists, getEnv
import docopt
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/rc.md")


proc printLiteralSequence(seqValue: string,
                          seqIndex: int,
                          totalArgs: int,
                          seqDefaultName: string,
                          onlyReverse: bool) =
  let transformed = if onlyReverse: reverse(seqValue)
                    else: utils_legacy.revcompl(seqValue)
  if totalArgs == 1:
    echo transformed
  else:
    echo ">", seqDefaultName, "_", seqIndex, "\n", transformed


proc seqfuRc*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  rc [options] [<strings-or-files> ...]
  rc --full-help

Reverse-complement FASTA/FASTQ records or literal nucleotide strings.
If no inputs are provided, reads FASTA/FASTQ from standard input.

Options:
  Input and naming:
    -s, --seq-name NAME      Sequence name prefix for literal strings [default: dna]

  Transformation:
    -r, --only-rev           Reverse only; do not complement

  Output:
    --strip-comments         Remove FASTA/FASTQ comments from output headers

  Diagnostics:
    -v, --verbose            Verbose output
    --full-help              Open bundled extended help in an interactive viewer
    -h, --help               Show this help

  """, version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu rc --full-help",
             markdownMode = true)
    return 0

  verbose = bool(args["--verbose"])
  stripComments = bool(args["--strip-comments"])

  let
    seqDefaultName = $args["--seq-name"]
    onlyReverse = bool(args["--only-rev"])

  var inputs: seq[string]
  if args["<strings-or-files>"].len() == 0:
    if getEnv("SEQFU_QUIET") == "":
      stderr.writeLine("[seqfu rc] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
    inputs.add("-")
  else:
    for item in args["<strings-or-files>"]:
      inputs.add(item)

  var literalCount = 0
  for inputValue in inputs:
    if inputValue != "-" and dirExists(inputValue):
      stderr.writeLine("ERROR: directories are not supported: ", inputValue)
      return 1

    if inputValue != "-" and not fileExists(inputValue):
      inc(literalCount)
      printLiteralSequence(inputValue, literalCount, inputs.len, seqDefaultName, onlyReverse)
      continue

    echoVerbose(inputValue, verbose)
    for record in readFQ(inputValue):
      var outRecord = record
      if onlyReverse:
        outRecord.sequence = reverse(record.sequence)
        if record.quality.len > 0:
          outRecord.quality = reverse(record.quality)
      else:
        outRecord = utils_legacy.revcompl(record)
      print_seq(outRecord, nil)

  return 0
