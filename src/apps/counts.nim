## seqfu counts — Count FASTA/FASTQ records with paired-end awareness.
##
## Counts records per file and can merge R1/R2 pairs into a single row.
## Supports sorting, interactive table output, and threaded processing.

import readfx
import malebolgia
import tableview
import lesster
import tables
import strutils
import algorithm
import std/atomics
from os import fileExists, absolutePath, extractFilename, getEnv
import docopt
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/counts.md")

type
  CountStats = object
    filename: string
    sample: string
    strand: string
    reads: int
    errorMsg: string
    completionOrder: int

  CountPair = object
    key: string
    forward: CountStats
    reverse: CountStats
    hasForward: bool
    hasReverse: bool

  CountJob = object
    sourceFilename: string
    displayFilename: string
    sample: string
    strand: string
    inputOrder: int
    completionOrder: int
    completionCounter: ptr Atomic[int]
    result: CountStats

  SortMode = enum
    sortInput,
    sortName,
    sortCounts,
    sortNone

  UnpairedRow = object
    stats: CountStats
    key: string

  PairSortRow = object
    key: string
    primaryName: string
    primaryCount: int
    completionOrder: int

proc newCountStats(): CountStats =
  CountStats(
    filename: "",
    sample: "",
    strand: "unknown",
    reads: 0,
    errorMsg: "",
    completionOrder: -1,
  )

proc newCountPair(key = ""): CountPair =
  CountPair(
    key: key,
    forward: newCountStats(),
    reverse: newCountStats(),
    hasForward: false,
    hasReverse: false,
  )

proc findPatternPos(filename, pattern: string): int =
  if pattern.len == 0:
    return -1
  let pos = filename.find(pattern)
  if pos > 0:
    return pos
  -1

proc getPairInfo(filename, forTag, revTag: string): tuple[sample: string, strand: string] =
  var
    forPatterns = if forTag == "auto": @["_R1_", "_R1.", "_1."] else: @[forTag]
    revPatterns = if revTag == "auto": @["_R2_", "_R2.", "_2."] else: @[revTag]
    forwardPos = -1
    reversePos = -1

  for pat in forPatterns:
    let pos = findPatternPos(filename, pat)
    if pos > 0:
      forwardPos = pos
      break

  for pat in revPatterns:
    let pos = findPatternPos(filename, pat)
    if pos > 0:
      reversePos = pos
      break

  if (forwardPos > 0 and reversePos > 0) or (forwardPos < 0 and reversePos < 0):
    return ("", "unknown")
  if forwardPos > 0:
    return (filename[0 ..< forwardPos], "for")
  (filename[0 ..< reversePos], "rev")

proc processCountJob(job: ptr CountJob) {.gcsafe.} =
  try:
    var c = 0
    {.cast(gcsafe).}:
      for _ in readFQPtr(job[].sourceFilename):
        inc(c)
    job[].result = CountStats(
      filename: job[].displayFilename,
      sample: job[].sample,
      strand: job[].strand,
      reads: c,
      errorMsg: "",
      completionOrder: -1,
    )
  except Exception as e:
    job[].result = CountStats(
      filename: job[].displayFilename,
      sample: job[].sample,
      strand: job[].strand,
      reads: -1,
      errorMsg: e.msg,
      completionOrder: -1,
    )

  if job[].completionCounter != nil:
    job[].completionOrder = fetchAdd(job[].completionCounter[], 1, moRelaxed)
  else:
    job[].completionOrder = job[].inputOrder
  job[].result.completionOrder = job[].completionOrder

proc parseSortMode(raw: string, mode: var SortMode): bool =
  case raw.toLowerAscii()
  of "input":
    mode = sortInput
  of "name", "filename":
    mode = sortName
  of "counts", "count":
    mode = sortCounts
  of "none":
    mode = sortNone
  else:
    return false
  true

proc renderPath(filename: string, basename: bool): string =
  if basename and filename != "-":
    return extractFilename(filename)
  filename

proc pairPrimaryName(p: CountPair, basename: bool): string =
  if p.hasForward and p.forward.filename.len > 0:
    result = p.forward.filename
  elif p.hasReverse and p.reverse.filename.len > 0:
    result = p.reverse.filename
  else:
    result = p.key
  result = renderPath(result, basename)

proc pairPrimaryCount(p: CountPair): int =
  if p.hasForward:
    return p.forward.reads
  if p.hasReverse:
    return p.reverse.reads
  -1

proc toCountTableData(rows: seq[seq[string]]): TableData =
  let headers = @["File", "Reads", "Type"]
  var widths = @[headers[0].len, headers[1].len, headers[2].len]
  for row in rows:
    for i in 0 ..< min(row.len, widths.len):
      if row[i].len > widths[i]:
        widths[i] = row[i].len
  TableData(
    headers: headers,
    rows: rows,
    columnWidths: widths,
    columnTypes: @[ctString, ctInt, ctString],
    hiddenColumns: @[false, false, false],
  )

proc emitPairedRow(
  key: string,
  p: CountPair,
  basename: bool,
  interactiveTable: bool,
  tableRows: var seq[seq[string]]
): int =
  var
    printForward = renderPath(p.forward.filename, basename)
    printReverse = renderPath(p.reverse.filename, basename)

  let
    forwardFailed = p.hasForward and p.forward.reads < 0
    reverseFailed = p.hasReverse and p.reverse.reads < 0

  if forwardFailed or reverseFailed:
    if forwardFailed:
      let msg = if p.forward.errorMsg.len > 0: p.forward.errorMsg else: "unknown error"
      stderr.writeLine("ERROR: Unable to count reads in ", printForward, ": ", msg)
    if reverseFailed:
      let msg = if p.reverse.errorMsg.len > 0: p.reverse.errorMsg else: "unknown error"
      stderr.writeLine("ERROR: Unable to count reads in ", printReverse, ": ", msg)
    result = 1
    if p.hasForward:
      let label = if forwardFailed: "<Error:R1 read failure>" else: "<Error:R1>"
      if interactiveTable:
        tableRows.add(@[printForward, $p.forward.reads, label])
      else:
        echo printForward, "\t", p.forward.reads, "\t", label
    if p.hasReverse:
      let label = if reverseFailed: "<Error:R2 read failure>" else: "<Error:R2>"
      if interactiveTable:
        tableRows.add(@[printReverse, $p.reverse.reads, label])
      else:
        echo printReverse, "\t", p.reverse.reads, "\t", label
  elif p.hasForward and p.hasReverse:
    if p.forward.reads == p.reverse.reads:
      if interactiveTable:
        tableRows.add(@[printForward, $p.forward.reads, "Paired"])
      else:
        echo printForward, "\t", p.forward.reads, "\tPaired"
    else:
      stderr.writeLine("ERROR: Counts in R1 and R2 files do not match for sample ", key, ".")
      stderr.writeLine("  R1: ", printForward, " -> ", p.forward.reads)
      stderr.writeLine("  R2: ", printReverse, " -> ", p.reverse.reads)
      result = 1
      if interactiveTable:
        tableRows.add(@[printForward, $p.forward.reads, "<Error:R1>"])
        tableRows.add(@[printReverse, $p.reverse.reads, "<Error:R2>"])
      else:
        echo printForward, "\t", p.forward.reads, "\t<Error:R1>"
        echo printReverse, "\t", p.reverse.reads, "\t<Error:R2>"
  elif p.hasForward and not p.hasReverse:
    if interactiveTable:
      tableRows.add(@[printForward, $p.forward.reads, "SE"])
    else:
      echo printForward, "\t", p.forward.reads, "\tSE"
  elif p.hasReverse and not p.hasForward:
    stderr.writeLine("ERROR: Reverse file without matching forward file for sample ", key, ".")
    stderr.writeLine("  R2: ", printReverse, " -> ", p.reverse.reads)
    result = 1
    if interactiveTable:
      tableRows.add(@[printReverse, $p.reverse.reads, "<Error:R2 without R1>"])
    else:
      echo printReverse, "\t", p.reverse.reads, "\t<Error:R2 without R1>"
  else:
    stderr.writeLine("ERROR: No readable records found for sample ", key, ".")
    result = 1

proc seqfuCounts*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  counts [options] [<inputfile> ...]
  counts --full-help

Count FASTA/FASTQ records, pairing R1/R2 files when possible.
If no files are provided, reads from standard input.

Options:
  Path labeling:
    -a, --abs-path          Print absolute paths (alias: --abspath)
    --abspath               Alias for --abs-path
    -b, --basename          Print only basenames

  Pair detection:
    -u, --unpaired          Print one row per file (do not merge pairs)
    --unpair                Alias for --unpaired
    -f, --for-tag TAG       Forward tag used to detect R1 [default: auto]
    -r, --rev-tag TAG       Reverse tag used to detect R2 [default: auto]

  Sorting:
    -s, --sort-by MODE      Sort mode: input, name, counts, none [default: input]
    --sort MODE             Alias for --sort-by
    -R, --reverse-sort      Reverse sort order
    --reverse               Alias for --reverse-sort

  Output mode:
    -V, --tab-viewer        Open interactive table view (TUI)
    --interactive-table     Alias for --tab-viewer

  Runtime:
    -T, --threads INT       Worker threads [default: $1]

  Diagnostics:
    -v, --verbose           Verbose output
    --full-help             Open bundled extended help in an interactive viewer
    -h, --help              Show this help

  """.multiReplace(("$1", $ThreadPoolSize)), version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu counts --full-help",
             markdownMode = true)
    return 0

  verbose = bool(args["--verbose"])

  let
    printAbs = bool(args["--abs-path"]) or bool(args["--abspath"])
    printBasename = bool(args["--basename"])
    unpaired = bool(args["--unpaired"]) or bool(args["--unpair"])
    interactiveTable = bool(args["--tab-viewer"]) or bool(args["--interactive-table"])
    reverseSort = bool(args["--reverse-sort"]) or bool(args["--reverse"])
    forTag = $args["--for-tag"]
    revTag = $args["--rev-tag"]

  if printAbs and printBasename:
    stderr.writeLine("ERROR: --abs-path/--abspath and --basename are mutually exclusive.")
    return 1

  var
    threads = 1
    sortMode = sortInput
    files: seq[string]
    hadInputErrors = false

  let sortRaw = block:
    let explicitSort = $args["--sort"]
    if explicitSort != "nil": explicitSort
    else: $args["--sort-by"]
  if not parseSortMode(sortRaw, sortMode):
    stderr.writeLine("ERROR: --sort-by/--sort must be one of: input, name, counts, none.")
    return 1

  try:
    threads = parseInt($args["--threads"])
  except ValueError:
    stderr.writeLine("ERROR: --threads must be an integer >= 1.")
    return 1
  if threads < 1:
    stderr.writeLine("ERROR: --threads must be >= 1.")
    return 1

  if args["<inputfile>"].len() == 0:
    if getEnv("SEQFU_QUIET") == "":
      stderr.writeLine("[seqfu counts] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
    files.add("-")
  else:
    for file in args["<inputfile>"]:
      if file == "-" or fileExists(file):
        files.add(file)
      else:
        stderr.writeLine("WARNING: File not found, skipping: ", file)
        hadInputErrors = true

  if files.len == 0:
    stderr.writeLine("ERROR: no valid FASTA/FASTQ input could be processed.")
    return 1

  var
    jobs = newSeqOfCap[CountJob](files.len)
    hasStdin = false
    completionCounter: Atomic[int]
    completionCounterPtr: ptr Atomic[int] = nil

  let needCompletionOrder = sortMode == sortNone
  let canParallel = threads > 1 and files.len > 1 and ("-" notin files)
  if canParallel and needCompletionOrder:
    completionCounter.store(0, moRelaxed)
    completionCounterPtr = addr completionCounter

  for idx, file in files:
    if file == "-":
      hasStdin = true
    let
      displayName = if printAbs and file != "-": absolutePath(file) else: file
      pairInfo = getPairInfo(file, forTag, revTag)
    if verbose:
      stderr.writeLine("Processing: ", file, " as ", pairInfo.strand)
    jobs.add(CountJob(
      sourceFilename: file,
      displayFilename: displayName,
      sample: pairInfo.sample,
      strand: pairInfo.strand,
      inputOrder: idx,
      completionOrder: idx,
      completionCounter: completionCounterPtr,
      result: newCountStats(),
    ))

  if canParallel:
    let chunk = min(threads, ThreadPoolSize)
    var m = createMaster()
    if chunk >= ThreadPoolSize:
      m.awaitAll:
        for i in 0 ..< jobs.len:
          m.spawn processCountJob(addr jobs[i])
    else:
      var start = 0
      while start < jobs.len:
        let stopAt = min(start + chunk, jobs.len)
        m.awaitAll:
          for i in start ..< stopAt:
            m.spawn processCountJob(addr jobs[i])
        start = stopAt
  else:
    if threads > 1 and hasStdin and verbose:
      stderr.writeLine("INFO: Disabling parallel count because input includes STDIN ('-').")
    for i in 0 ..< jobs.len:
      processCountJob(addr jobs[i])

  let legacyLabels = {"for": "Paired", "rev": "Paired:R2", "unknown": "SE"}.toTable
  var
    pairs = initTable[string, CountPair](max(32, jobs.len * 2))
    orderedKeys = newSeqOfCap[string](jobs.len)
    completionByKey = initTable[string, int](max(32, jobs.len * 2))
    unpairedRows = newSeqOfCap[UnpairedRow](jobs.len)

  for i in 0 ..< jobs.len:
    let stats = jobs[i].result
    if verbose:
      stderr.writeLine("Got counts for ", stats.filename, ": ", stats.reads)

    if unpaired:
      let key = renderPath(stats.filename, printBasename)
      unpairedRows.add(UnpairedRow(stats: stats, key: key))
      continue

    let key = if stats.sample.len > 0: stats.sample else: stats.filename
    if key.len == 0:
      continue

    let isNew = key notin pairs
    discard pairs.mgetOrPut(key, newCountPair(key))
    if isNew:
      orderedKeys.add(key)
      if needCompletionOrder:
        completionByKey[key] = stats.completionOrder
    elif needCompletionOrder and stats.completionOrder < completionByKey[key]:
      completionByKey[key] = stats.completionOrder

    if stats.strand == "rev":
      pairs[key].reverse = stats
      pairs[key].hasReverse = true
    else:
      pairs[key].forward = stats
      pairs[key].hasForward = true

  if unpaired:
    case sortMode
    of sortName:
      sort(unpairedRows, proc(a, b: UnpairedRow): int =
        if a.key < b.key: -1
        elif a.key > b.key: 1
        elif a.stats.reads > b.stats.reads: -1
        elif a.stats.reads < b.stats.reads: 1
        else: 0
      )
    of sortCounts:
      sort(unpairedRows, proc(a, b: UnpairedRow): int =
        if a.stats.reads > b.stats.reads: -1
        elif a.stats.reads < b.stats.reads: 1
        else:
          if a.key < b.key: -1
          elif a.key > b.key: 1
          else: 0
      )
    of sortNone:
      sort(unpairedRows, proc(a, b: UnpairedRow): int =
        if a.stats.completionOrder < b.stats.completionOrder: -1
        elif a.stats.completionOrder > b.stats.completionOrder: 1
        else: 0
      )
    of sortInput:
      discard

    if reverseSort:
      reverse(unpairedRows)

    var
      rows = newSeqOfCap[seq[string]](unpairedRows.len)
      errors = 0

    for row in unpairedRows:
      if row.stats.reads < 0:
        let msg = if row.stats.errorMsg.len > 0: row.stats.errorMsg else: "unknown error"
        stderr.writeLine("ERROR: Unable to count reads in ", row.key, ": ", msg)
        if interactiveTable:
          rows.add(@[row.key, $row.stats.reads, "<Error>"])
        else:
          echo row.key, "\t", row.stats.reads, "\t<Error>"
        inc(errors)
      else:
        let label = legacyLabels.getOrDefault(row.stats.strand, "SE")
        if interactiveTable:
          rows.add(@[row.key, $row.stats.reads, label])
        else:
          echo row.key, "\t", row.stats.reads, "\t", label

    if interactiveTable:
      {.cast(gcsafe).}:
        viewTable(toCountTableData(rows), filename = "seqfu counts", hasHeader = true)

    if errors > 0 or hadInputErrors:
      return 1
    return 0

  var
    rows = newSeqOfCap[seq[string]](orderedKeys.len * 2)
    errors = 0

  if sortMode == sortInput:
    if reverseSort:
      for i in countdown(orderedKeys.high, 0):
        errors += emitPairedRow(orderedKeys[i], pairs[orderedKeys[i]], printBasename, interactiveTable, rows)
    else:
      for key in orderedKeys:
        errors += emitPairedRow(key, pairs[key], printBasename, interactiveTable, rows)
  else:
    var pairsToPrint = newSeqOfCap[PairSortRow](orderedKeys.len)
    for key in orderedKeys:
      let p = pairs[key]
      pairsToPrint.add(PairSortRow(
        key: key,
        primaryName: pairPrimaryName(p, printBasename),
        primaryCount: pairPrimaryCount(p),
        completionOrder: completionByKey.getOrDefault(key, 0),
      ))

    case sortMode
    of sortName:
      sort(pairsToPrint, proc(a, b: PairSortRow): int =
        if a.primaryName < b.primaryName: -1
        elif a.primaryName > b.primaryName: 1
        elif a.primaryCount > b.primaryCount: -1
        elif a.primaryCount < b.primaryCount: 1
        else: 0
      )
    of sortCounts:
      sort(pairsToPrint, proc(a, b: PairSortRow): int =
        if a.primaryCount > b.primaryCount: -1
        elif a.primaryCount < b.primaryCount: 1
        else:
          if a.primaryName < b.primaryName: -1
          elif a.primaryName > b.primaryName: 1
          else: 0
      )
    of sortNone:
      sort(pairsToPrint, proc(a, b: PairSortRow): int =
        if a.completionOrder < b.completionOrder: -1
        elif a.completionOrder > b.completionOrder: 1
        else: 0
      )
    of sortInput:
      discard

    if reverseSort:
      reverse(pairsToPrint)

    for row in pairsToPrint:
      errors += emitPairedRow(row.key, pairs[row.key], printBasename, interactiveTable, rows)

  if interactiveTable:
    {.cast(gcsafe).}:
      viewTable(toCountTableData(rows), filename = "seqfu counts", hasHeader = true)

  if errors > 0 or hadInputErrors:
    return 1
  0
