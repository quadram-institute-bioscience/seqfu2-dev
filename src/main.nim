import strutils
import tables
import colorize
import ./utils/utils_legacy
import ./apps/head
import ./apps/tail
import ./apps/interleave
import ./apps/deinterleave
import ./apps/bases
import ./apps/stats
import ./apps/counts
import ./apps/phix
import ./apps/primer
import ./apps/derep
import ./apps/rc
import ./apps/tabcheck
import ./apps/subsample

var progs = {
  "head":  seqfuHead,
  "tail":  seqfuTail,
  "interleave": seqfuInterleave,
  "deinterleave": seqfuDeinterleave,
  "phix":  seqfuPhix,
  "primers": seqfuPrimers,
  "bases": seqfuBases,
  "stats": seqfuStats,
  "counts": seqfuCounts,
  "count": seqfuCounts,
  "derep": seqfuDerep,
  "rc": seqfuRc,
  "tabcheck": seqfuTabcheck,
  "subsample": seqfuSubsample,
}.toTable

let helpGroups = @[
  ("General Operations", @[
    ("head",  "print first sequences"),
    ("tail",  "print last sequences"),
    ("rc", "reverse-complement strings or FASTA/FASTQ"),
    ("interleave", "interleave paired FASTQ"),
    ("deinterleave", "split interleaved FASTQ into R1/R2"),
  ]),
  ("Filtering and Trimming", @[
    ("primers", "remove amplicon primers"),
    ("phix",  "remove PhiX contamination"),
    ("subsample", "randomly subsample reads"),
  ]),
  ("Analysis and Reporting", @[
    ("counts", "count records (paired-end aware)"),
    ("derep", "collapse identical sequences (dereplication)"),
    ("bases", "print base composition"),
    ("stats", "print file statistics"),
    ("tabcheck", "validate TSV/CSV tables and profile columns"),
  ]),
]

proc main(args: var seq[string]): int =
  if len(args) == 1 and (args[0] == "--version" or args[0] == "version" or args[0] == "-v"):
    echo(version())
    0
  elif len(args) == 1 and (args[0] == "--cite" or args[0] == "cite" or args[0] == "--citation" or args[0] == "citation"):
    echo "SeqFu ".fgYellow, version()
    echo "--------------------------------------------------------------------------------------------".fgBlue
    echo "Telatin A, Fariselli P, Birolo G."
    echo "SeqFu: A Suite of Utilities for the Robust and Reproducible Manipulation of Sequence Files."
    echo "Bioengineering 2021, 8, 59. doi.org/10.3390/bioengineering8050059"
    echo ""
    echo "Repository:    https://github.com/telatin/seqfu2"
    echo "Documentation: https://telatin.github.io/seqfu2"
    echo "--------------------------------------------------------------------------------------------".fgBlue

    0
  elif len(args) < 1 or not progs.contains(args[0]):
    echo format("SeqFu $# - FASTX Tools\n", version())
    echo """
      ___           ___       ___ 
     / __| ___ __ _| __|  _  |_  )
     \__ \/ -_) _` | _| || |  / / 
     |___/\___\__, |_| \_,_| /___|
                 |_|              
    
""".fgCyan
    for group in helpGroups:
      echo group[0]
      for tool in group[1]:
        echo "  ", format("· $1: $2", tool[0] & repeat(" ", max(1, 20 - len(tool[0]))), tool[1])
      echo ""
    echo "\nType 'seqfu version' or 'seqfu cite' to print the version and paper, respectively.\nAdd --help after each command to print its usage."
    if len(args) > 0 and args[0] != "--help":
      echo "Unknown subprogram: ", args[0]
      1
    else:
      0
  else:
    var
      programName = args[0]
      pargs = args[1 .. ^1]
    progs[programName](pargs)

when isMainModule:
  try:
    main_helper(main)
  except IOError:
    stderr.writeLine("Quitting...")
    quit(0)
