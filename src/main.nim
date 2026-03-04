import strutils
import tables
import colorize
import ./utils/utils_legacy
import ./apps/head
import ./apps/tail
import ./apps/bases

var progs = {
  "head":  seqfuHead,
  "tail":  seqfuTail,
  "bases": seqfuBases,
}.toTable

proc main(args: var seq[string]): int =
  var
    helps = {
      "head":  "print first sequences",
      "tail":  "print last sequences",
      "bases": "print base composition",
    }.toTable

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
    for k, v in helps:
      echo "  ", format("· $1: $2", k & repeat(" ", 20 - len(k)), v)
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
