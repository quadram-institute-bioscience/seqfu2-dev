## seqfu stats — Report FASTA/FASTQ length statistics.
##
## Computes #seqs, total bp, Avg, Nx, auN, Min/Max, and optional GC/Lx.
## Uses readfx pointer parsing for efficient streaming and optional parallelism.

import tables
import strutils
import sequtils
import terminaltables
import malebolgia
import json
import tableview
import algorithm
import lesster
import docopt
from os import fileExists, absolutePath, getEnv
import ../utils/utils_legacy
import ../utils/stats_utils

const fullHelpMarkdown = staticRead("man/stats.md")


type
  StatsSortKey = enum
    skNone,
    skFilename,
    skCount,
    skSum,
    skAvg,
    skMin,
    skMax,
    skN50,
    skN75,
    skN90,
    skAuN

  StatsJob = object
    filename: string
    stats: FastxStats


proc statsHeader(opts: StatsOptions): seq[string] =
  result = @["File", "#Seq", "Total bp", "Avg", "N50", "N75", "N90", "auN", "Min", "Max"]
  if opts.gc:
    result.add("%GC")
  if opts.index:
    result.add(@["L50", "L75", "L90"])


proc formatStatInt(value: int, opts: StatsOptions): string =
  if opts.thousands and opts.delim != ",":
    result = fmtIntSep(value)
  else:
    result = $value


proc toSequence(s: FastxStats, opts: StatsOptions): seq[string] =
  var
    fmt = if opts.thousands and opts.delim != ",": "t" else: ""
  result.add(s.filename)
  result.add(formatStatInt(s.count, opts))
  result.add(formatStatInt(s.sum, opts))
  result.add(fmtFloat(float(s.avg), opts.precision, fmt))
  result.add(formatStatInt(s.n50, opts))
  result.add(formatStatInt(s.n75, opts))
  result.add(formatStatInt(s.n90, opts))
  result.add(fmtFloat(float(s.auN), opts.precision, fmt))
  result.add(formatStatInt(s.min, opts))
  result.add(formatStatInt(s.max, opts))
  if opts.gc:
    result.add(fmtFloat(float(s.gc), opts.precision, fmt))
  if opts.index:
    result.add(formatStatInt(s.l50, opts))
    result.add(formatStatInt(s.l75, opts))
    result.add(formatStatInt(s.l90, opts))


proc displayNice(statsList: seq[FastxStats], opts: StatsOptions) =
  let outputTable = newUnicodeTable()
  outputTable.separateRows = false
  if opts.header:
    outputTable.setHeaders(statsHeader(opts))
  for stats in statsList:
    outputTable.addRow(stats.toSequence(opts))
  outputTable.printTable()


proc displayDelimited(statsList: seq[FastxStats], opts: StatsOptions): string =
  if opts.header:
    result &= statsHeader(opts).join(opts.delim) & "\n"
  for stat in statsList:
    if stat.count > 0:
      result &= stat.toSequence(opts).join(opts.delim) & "\n"


proc escapeMarkdownCell(value: string): string =
  result = value.replace("|", "\\|")
  result = result.replace("\n", " ")
  result = result.replace("\r", " ")


proc displayMarkdown(statsList: seq[FastxStats], opts: StatsOptions): string =
  let headers = statsHeader(opts)
  result &= "| " & headers.mapIt(escapeMarkdownCell(it)).join(" | ") & " |\n"
  var alignMarkers = newSeq[string](headers.len)
  for i in 0 ..< headers.len:
    alignMarkers[i] = if i == 0: "---" else: "---:"
  result &= "| " & alignMarkers.join(" | ") & " |\n"
  for stat in statsList:
    if stat.count > 0:
      let row = stat.toSequence(opts).mapIt(escapeMarkdownCell(it))
      result &= "| " & row.join(" | ") & " |\n"


proc toStatsTableData(statsList: seq[FastxStats], opts: StatsOptions): TableData =
  var
    viewOpts = opts
    headers = statsHeader(opts)
    rows = newSeqOfCap[seq[string]](statsList.len)
    widths = newSeq[int](headers.len)
    columnTypes: seq[ColumnType] = @[
      ctString, ctInt, ctInt, ctFloat, ctInt, ctInt, ctInt, ctFloat, ctInt, ctInt
    ]

  # Thousands separators make numeric parsing ambiguous for TUI sort/filter.
  viewOpts.thousands = false
  if opts.gc:
    columnTypes.add(ctFloat)
  if opts.index:
    columnTypes.add(@[ctInt, ctInt, ctInt])

  for i in 0 ..< headers.len:
    widths[i] = headers[i].len

  for stat in statsList:
    let row = stat.toSequence(viewOpts)
    rows.add(row)
    for i in 0 ..< min(row.len, widths.len):
      if row[i].len > widths[i]:
        widths[i] = row[i].len

  result = TableData(
    headers: headers,
    rows: rows,
    columnWidths: widths,
    columnTypes: columnTypes,
    hiddenColumns: newSeq[bool](headers.len),
  )


proc parseStatsSortKey(raw: string, outKey: var StatsSortKey): bool =
  case raw.toLowerAscii()
  of "none":
    outKey = skNone
  of "filename":
    outKey = skFilename
  of "count", "counts":
    outKey = skCount
  of "sum", "tot":
    outKey = skSum
  of "avg", "average", "mean":
    outKey = skAvg
  of "min", "minimum":
    outKey = skMin
  of "max", "maximum":
    outKey = skMax
  of "n50":
    outKey = skN50
  of "n75":
    outKey = skN75
  of "n90":
    outKey = skN90
  of "aun":
    outKey = skAuN
  else:
    return false
  true


proc compareStatsByKey(a, b: FastxStats, key: StatsSortKey): int =
  ## Strict comparator: returns 0 for equal values.
  case key
  of skNone:
    0
  of skFilename:
    cmp(a.filename, b.filename)
  of skCount:
    cmp(a.count, b.count)
  of skSum:
    cmp(a.sum, b.sum)
  of skAvg:
    cmp(a.avg, b.avg)
  of skMin:
    cmp(a.min, b.min)
  of skMax:
    cmp(a.max, b.max)
  of skN50:
    cmp(a.n50, b.n50)
  of skN75:
    cmp(a.n75, b.n75)
  of skN90:
    cmp(a.n90, b.n90)
  of skAuN:
    cmp(a.auN, b.auN)


proc processStatsJob(job: ptr StatsJob, workerOpts: ptr StatsOptions) {.gcsafe.} =
  job[].stats = getFastxStats(job[].filename, workerOpts[])


proc toJsonNode(s: FastxStats): JsonNode =
  ## Keep numeric fields as JSON numbers (not quoted strings).
  result = newJObject()
  result["Filename"] = %s.filename
  result["Total"] = %s.sum
  result["Count"] = %s.count
  result["Min"] = %s.min
  result["Max"] = %s.max
  result["N25"] = %s.n25
  result["N50"] = %s.n50
  result["N75"] = %s.n75
  result["N90"] = %s.n90
  result["Avg"] = %s.avg
  result["AuN"] = %s.auN
  result["gc"] = %s.gc
  result["L50"] = %s.l50
  result["L75"] = %s.l75
  result["L90"] = %s.l90


proc seqfuStats*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  stats [options] [<inputfile> ...]
  stats --full-help

Compute FASTA/FASTQ sequence-length statistics.
If no files are provided, reads from standard input.

Options:
  Path labeling:
    -a, --abs-path          Print absolute paths (alias: --abspath)
    --abspath               Alias for --abs-path
    -b, --basename          Print only basenames

  Output mode:
    -n, --nice              Print aligned terminal table
    -j, --json              Print JSON
    --markdown              Print Markdown table
    -V, --tab-viewer        Open interactive table view (TUI)
    --interactive-table     Alias for --tab-viewer

  Output content:
    --gc                    Add GC ratio (%GC, excluding Ns)
    --index                 Add contig index columns (L50, L75, L90)
    --precision INT         Decimal places [default: 2]
    --noheader              Do not print header (TSV/CSV output)

  Delimited output:
    --csv                   Use comma separator instead of tab
    -t, --thousands         Add thousands separators (TSV/nice output)
    --multiqc FILE          Save MultiQC report to FILE

  Sorting:
    -s, --sort-by KEY       Sort key: none, filename, count(s), sum/tot, avg, min, max, n50, n75, n90, aun [default: none]
                            defaults: filename ascending, numeric fields descending
    -r, --reverse           Reverse sort order

  Runtime:
    -T, --threads INT       Worker threads [default: $1]

  Diagnostics:
    -v, --verbose           Verbose output
    --full-help             Open bundled extended help in an interactive viewer
    -h, --help              Show this help

  """.multiReplace(("$1", $ThreadPoolSize)), version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu stats --full-help",
             markdownMode = true)
    return 0

  verbose = bool(args["--verbose"])

  let
    reverse = bool(args["--reverse"])
    printBasename = bool(args["--basename"])
    printAbs = bool(args["--abs-path"]) or bool(args["--abspath"])
    nice = bool(args["--nice"])
    printJson = bool(args["--json"])
    printMarkdown = bool(args["--markdown"])
    interactiveTable = bool(args["--tab-viewer"]) or bool(args["--interactive-table"])
    printHeader = not bool(args["--noheader"])
    writeMultiQC = $args["--multiqc"] != "nil"
    multiQCheader = """# plot_type: 'table'
# section_name: 'SeqFu stats'
# description: 'Statistics on sequence lengths of a set of FASTA/FASTQ files, generated with <a href="https://telatin.github.io/seqfu2">SeqFu """ & version() & """</a>'
# pconfig:
#     namespace: 'Cust Data'
# headers:
#     col1:
#         title: '#Seqs'
#         description: 'Number of sequences'
#         format: '{:,.0f}'
#     col2:
#         title: 'Total bp'
#         description: 'Total size of the dataset'
#     col3:
#         title: 'Avg'
#         description: 'Average sequence length'
#     col4:
#         title: 'N50'
#         description: '50% of the sequences are longer than this size'
#     col5:
#         title: 'N75'
#         description: '75% of the sequences are longer than this size'
#     col6:
#         title: 'N90'
#         description: '90% of the sequences are longer than this size'
#     col7:
#         title: 'Min'
#         description: 'Length of the shortest sequence'
#     col8:
#         title: 'Max'
#         description: 'Length of the longest sequence'
#     col9:
#         title: 'auN'
#         description: 'Area under the Nx curve'
#     col10:
#         title: 'GC'
#         description: 'Relative GC content (excluding Ns)'
Sample	col1	col2	col3	col4	col5	col6	col7	col8	col9	col10
"""

  if printAbs and printBasename:
    stderr.writeLine("ERROR: --abs-path/--abspath and --basename are mutually exclusive")
    return 1
  if nice and printJson:
    stderr.writeLine("ERROR: --nice and --json are mutually exclusive")
    return 1
  if nice and printMarkdown:
    stderr.writeLine("ERROR: --nice and --markdown are mutually exclusive")
    return 1
  if interactiveTable and printJson:
    stderr.writeLine("ERROR: --tab-viewer/--interactive-table and --json are mutually exclusive")
    return 1
  if interactiveTable and printMarkdown:
    stderr.writeLine("ERROR: --tab-viewer/--interactive-table and --markdown are mutually exclusive")
    return 1
  if interactiveTable and nice:
    stderr.writeLine("ERROR: --tab-viewer/--interactive-table and --nice are mutually exclusive")
    return 1
  if printJson and printMarkdown:
    stderr.writeLine("ERROR: --json and --markdown are mutually exclusive")
    return 1
  if printMarkdown and not printHeader:
    stderr.writeLine("ERROR: --markdown and --noheader are mutually exclusive")
    return 1

  var
    precision = 2
    threads = 1
    files: seq[string]
    sep = "\t"
    multiQCreport = multiQCheader
    statsList: seq[FastxStats]
    hadInputErrors = false

  try:
    precision = parseInt($args["--precision"])
  except ValueError:
    stderr.writeLine("ERROR: --precision must be an integer.")
    return 1
  try:
    threads = parseInt($args["--threads"])
  except ValueError:
    stderr.writeLine("ERROR: --threads must be an integer >= 1.")
    return 1
  if threads < 1:
    stderr.writeLine("ERROR: --threads must be >= 1.")
    return 1

  if args["--csv"]:
    sep = ","

  let opt = StatsOptions(
    absolute: printAbs,
    basename: printBasename,
    precision: precision,
    thousands: bool(args["--thousands"]),
    header: printHeader,
    gc: bool(args["--gc"]),
    index: bool(args["--index"]),
    delim: sep,
  )

  var workerOpt = opt
  # MultiQC always exports a GC column, so force GC computation if needed.
  workerOpt.gc = opt.gc or writeMultiQC

  if args["<inputfile>"].len() == 0:
    if getEnv("SEQFU_QUIET") == "":
      stderr.writeLine("[seqfu stats] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
    files.add("-")
  else:
    for file in args["<inputfile>"]:
      files.add(file)

  var
    jobs = newSeqOfCap[StatsJob](files.len)
    hasStdin = false
  for filename in files:
    if filename != "-" and not fileExists(filename):
      stderr.writeLine("Error: file <", filename, "> not found or not a file. Skipping.")
      hadInputErrors = true
      continue
    if filename == "-":
      hasStdin = true
    jobs.add(StatsJob(filename: filename))

  let canParallel = threads > 1 and jobs.len > 1 and (not hasStdin)
  if canParallel:
    let chunk = min(threads, ThreadPoolSize)
    var m = createMaster()
    if chunk >= ThreadPoolSize:
      m.awaitAll:
        for i in 0 ..< jobs.len:
          m.spawn processStatsJob(addr jobs[i], addr workerOpt)
    else:
      var start = 0
      while start < jobs.len:
        let stopAt = min(start + chunk, jobs.len)
        m.awaitAll:
          for i in start ..< stopAt:
            m.spawn processStatsJob(addr jobs[i], addr workerOpt)
        start = stopAt
  else:
    if threads > 1 and hasStdin and verbose:
      stderr.writeLine("INFO: Disabling parallel stats because input includes STDIN ('-').")
    for i in 0 ..< jobs.len:
      processStatsJob(addr jobs[i], addr workerOpt)

  for i in 0 ..< jobs.len:
    var stats = jobs[i].stats

    if stats.count < 0:
      hadInputErrors = true
      continue

    if printBasename:
      stats.filename = getBasename(stats.filename)
    elif printAbs and stats.filename != "-":
      stats.filename = absolutePath(stats.filename)

    statsList.add(stats)

    if writeMultiQC:
      var optqc = opt
      optqc.thousands = false
      optqc.precision = 7
      optqc.gc = true
      optqc.index = false
      multiQCreport &= stats.toSequence(optqc).join("\t") & "\n"

  let sortKeyRaw = $args["--sort-by"]
  var sortKey = skNone
  if not parseStatsSortKey(sortKeyRaw, sortKey):
    stderr.writeLine("ERROR: Invalid sort key: ", sortKeyRaw)
    stderr.writeLine("       Valid values: none, filename, count(s), sum/tot, avg, min, max, n50, n75, n90, aun.")
    return 1

  if sortKey == skNone:
    if reverse:
      statsList.reverse()
  else:
    # Keep compatibility: filename ascending, numeric values descending.
    let descendingByDefault = sortKey != skFilename
    sort(statsList, proc(a, b: FastxStats): int =
      var c = compareStatsByKey(a, b, sortKey)
      if c == 0:
        c = cmp(a.filename, b.filename)
      if descendingByDefault:
        c = -c
      if reverse:
        c = -c
      c
    )

  if statsList.len == 0 and hadInputErrors:
    stderr.writeLine("ERROR: no valid FASTA/FASTQ input could be processed.")
    return 1

  if printJson:
    var jsonList = newJArray()
    for i in statsList:
      jsonList.add(i.toJsonNode())
    echo $jsonList
  elif printMarkdown:
    print displayMarkdown(statsList, opt)
  elif interactiveTable:
    {.cast(gcsafe).}:
      viewTable(toStatsTableData(statsList, opt), filename = "seqfu stats", hasHeader = opt.header)
  elif nice:
    displayNice(statsList, opt)
  else:
    print displayDelimited(statsList, opt)

  if writeMultiQC:
    try:
      var f = open($args["--multiqc"], fmWrite)
      defer:
        f.close()
      f.write(multiQCreport)
    except Exception:
      stderr.writeLine("Unable to write MultiQC report to ", $args["--multiqc"], ": printing to STDOUT instead.")
      echo multiQCreport

  if hadInputErrors:
    return 1
  0
