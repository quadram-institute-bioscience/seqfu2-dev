## seqfu bases — Print base composition of FASTA/FASTQ files.
##
## Counts A/C/G/T/N/other per file via a single pass over the raw sequence
## bytes (readFQPtr, no string copy). Reports counts or percentages and
## optional %GC and uppercase ratio. Multiple files are processed in parallel
## via malebolgia when --threads > 1.

import readfx
import malebolgia
import lesster
import terminaltables
import tableview
import strutils
from os import fileExists, dirExists, getEnv, absolutePath, extractFilename
import docopt
import ../utils/utils_legacy
import ../utils/bases_utils

const fullHelpMarkdown = staticRead("man/bases.md")


type
  BasesJob = object
    filename:     string   ## path passed to readFQPtr
    niceFilename: string   ## display name (abspath/basename/as-is)
    inputOrder:   int      ## position in the original file list
    counts:       BaseCounts
    errorMsg:     string


proc processBasesJob(job: ptr BasesJob) {.gcsafe.} =
  try:
    {.cast(gcsafe).}:
      for rec in readFQPtr(job[].filename):
        job[].counts += countBases(cast[cstring](rec.sequence))
  except Exception as e:
    job[].errorMsg = e.msg


proc tabViewerHeaders(opts: BaseCompOpts): seq[string] =
  result = @[
    "File",
    "Bases",
    "Tot_A", "Tot_C", "Tot_G", "Tot_T", "Tot_N", "Tot_Other",
    "Perc_A", "Perc_C", "Perc_G", "Perc_T", "Perc_N", "Perc_Other",
    "Perc_GC",
  ]
  if opts.uppercase:
    result.add("Perc_Uppercase")


proc toBasesTableData(results: seq[FileComposition], opts: BaseCompOpts): TableData =
  var
    viewOpts = opts
    headers = tabViewerHeaders(opts)
    rows = newSeqOfCap[seq[string]](results.len)
    widths = newSeq[int](headers.len)
    columnTypes: seq[ColumnType] = @[
      ctString, # File
      ctInt,    # Bases
      ctInt, ctInt, ctInt, ctInt, ctInt, ctInt, # Tot_*
      ctFloat, ctFloat, ctFloat, ctFloat, ctFloat, ctFloat, # Perc_*
      ctFloat, # Perc_GC
    ]

  if opts.uppercase:
    columnTypes.add(ctFloat)

  # Thousands separators make numeric parsing ambiguous for TUI sort/filter.
  viewOpts.thousands = false

  for i in 0 ..< headers.len:
    widths[i] = headers[i].len

  for comp in results:
    let row = comp.toTabViewerRow(viewOpts)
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


proc seqfuBases*(argv: var seq[string]): int =
    let args = docopt("""
Usage: bases [options] [<inputfile> ...]

Print the base composition and %GC of each input file.

If no files are provided, reads from standard input.

Options:
  Path labeling:
    -a, --abspath          Print absolute path of each file
    -b, --basename         Print filename only (no directory)

  Output mode:
    -n, --nice             Print aligned terminal table
    -V, --tab-viewer       Open interactive table view (TUI)
    -H, --header           Print header line (TSV mode)

  Output values:
    -c, --raw-counts       Print raw counts instead of percentages
    -u, --uppercase        Add an uppercase-ratio column
    -d, --digits INT       Decimal places for percentages [default: 2]
    -t, --thousands        Add thousands separator to counts

  Runtime:
    -T, --threads INT      Processing threads [default: $1]

  Diagnostics:
    -v, --verbose          Verbose output
    --full-help            Open the bundled extended help in an interactive viewer
    -h, --help             Show this help

  """.multiReplace(("$1", $ThreadPoolSize)), version=version(), argv=argv)

    if bool(args["--full-help"]):
      viewText(fullHelpMarkdown.splitLines(),
               title = "seqfu bases --full-help",
               markdownMode = true)
      return 0

    verbose = bool(args["--verbose"])

    let
      basename = bool(args["--basename"])
      abspath  = bool(args["--abspath"])
      interactiveTable = bool(args["--tab-viewer"])

    if abspath and basename:
      stderr.writeLine("Error: --abspath and --basename are mutually exclusive.")
      quit(1)
    if interactiveTable and bool(args["--nice"]):
      stderr.writeLine("Error: --tab-viewer and --nice are mutually exclusive.")
      return 1

    var threads = 1
    try:
      threads = parseInt($args["--threads"])
    except ValueError:
      stderr.writeLine("ERROR: --threads must be an integer >= 1.")
      return 1
    if threads < 1:
      stderr.writeLine("ERROR: --threads must be >= 1.")
      return 1

    let opts = BaseCompOpts(
      rawCounts: bool(args["--raw-counts"]),
      thousands: bool(args["--thousands"]),
      basename:  basename,
      abspath:   abspath,
      nice:      bool(args["--nice"]),
      uppercase: bool(args["--uppercase"]),
      digits:    parseInt($args["--digits"]),
    )

    # --- Collect input files ---
    var files: seq[string]
    if args["<inputfile>"].len() == 0:
      if getEnv("SEQFU_QUIET") == "":
        stderr.writeLine("[seqfu bases] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
      files.add("-")
    else:
      for file in args["<inputfile>"]:
        if file != "-" and (not fileExists(file) or dirExists(file)):
          stderr.writeLine("Skipping ", file, ": not found or not a file")
        else:
          files.add(file)

    # --- Build jobs in input order ---
    var jobs = newSeqOfCap[BasesJob](files.len)
    for idx, filename in files:
      echoVerbose(filename, verbose)
      let nice = if abspath:   absolutePath(filename)
                 elif basename: extractFilename(filename)
                 else:          filename
      jobs.add(BasesJob(filename: filename, niceFilename: nice, inputOrder: idx))

    # --- Dispatch (parallel when possible, sequential for stdin / single file) ---
    let canParallel = threads > 1 and files.len > 1 and ("-" notin files)
    if canParallel:
      let chunk = min(threads, ThreadPoolSize)
      var m = createMaster()
      if chunk >= ThreadPoolSize:
        m.awaitAll:
          for i in 0 ..< jobs.len:
            m.spawn processBasesJob(addr jobs[i])
      else:
        var start = 0
        while start < jobs.len:
          let stopAt = min(start + chunk, jobs.len)
          m.awaitAll:
            for i in start ..< stopAt:
              m.spawn processBasesJob(addr jobs[i])
          start = stopAt
    else:
      if threads > 1 and verbose:
        stderr.writeLine("INFO: Parallel processing disabled (stdin or single file).")
      for i in 0 ..< jobs.len:
        processBasesJob(addr jobs[i])

    # --- Collect results; restore input order via inputOrder ---
    var results = newSeq[FileComposition](jobs.len)
    var hasErrors = false
    for job in jobs:
      if job.errorMsg.len > 0:
        stderr.writeLine("ERROR: ", job.niceFilename, ": ", job.errorMsg)
        hasErrors = true
      results[job.inputOrder] = FileComposition(name: job.niceFilename,
                                                counts: job.counts)

    # --- Build header (matches toRow columns) ---
    let headerFields = block:
      var h = @["File", "Bases", "A", "C", "G", "T", "N", "Other", "%GC"]
      if opts.uppercase: h.add("Uppercase")
      h

    # --- Output ---
    if opts.nice:
      let t = newUnicodeTable()
      t.separateRows = false
      t.setHeaders(headerFields)
      for comp in results:
        t.addRow(comp.toRow(opts))
      t.printTable()
    elif interactiveTable:
      {.cast(gcsafe).}:
        viewTable(toBasesTableData(results, opts), filename = "seqfu bases", hasHeader = true)
    else:
      if bool(args["--header"]):
        echo headerFields.join("\t")
      for comp in results:
        echo comp.toRow(opts).join("\t")

    return if hasErrors: 1 else: 0
