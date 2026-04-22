## seqfu tabcheck — Validate TSV/CSV-style tables and profile columns.
##
## Checks separator consistency, column counts, optional header rules, and
## can profile columns for quick metadata/QC review. Supports gzip-compressed
## input, JSON output, and interactive table viewing.

import parsecsv
import streams
import zip/gzipfiles
import tableview
import lesster
import terminaltables
import tables
import strutils
import json
import times
from os import fileExists, dirExists, absolutePath, extractFilename, getEnv, getTempDir, removeFile, `/`
import docopt
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/tabcheck.md")

type
  HeaderMode = enum
    hmAuto,
    hmPresent,
    hmAbsent

  SummaryStatus = enum
    ssPass,
    ssWarn,
    ssError

  ValueKind = enum
    vkInt,
    vkFloat,
    vkBool,
    vkDate,
    vkString

  TableCheckOptions = object
    separatorSpec: string
    commentChar: char
    headerMode: HeaderMode
    skipEmptyRows: bool
    minCols: int
    expectCols: int
    checkUniqueHeader: bool
    allowRagged: bool
    inspect: bool
    topValues: int
    maxProfileRows: int
    printHeaderLine: bool
    nice: bool
    viewInputTable: bool
    viewReportTable: bool
    printJson: bool
    basename: bool
    abspath: bool
    verbose: bool

  SummaryRow = object
    filename: string
    status: SummaryStatus
    separatorName: string
    headerPresent: bool
    columns: int
    rows: int
    firstBadLine: int
    reason: string
    expectedColumns: int
    observedColumns: int
    errorMsg: string

  ColumnProfileAccumulator = object
    name: string
    nonEmpty: int
    empty: int
    minLen: int
    maxLen: int
    kindCounts: array[ValueKind, int]
    counts: CountTable[string]

  ProfileRow = object
    filename: string
    colId: int
    colName: string
    inferredType: string
    nonEmpty: int
    empty: int
    uniqueCount: int
    topValues: string
    minLen: int
    maxLen: int

  CandidateRow = object
    lineNumber: int
    row: seq[string]


proc statusString(status: SummaryStatus): string =
  case status
  of ssPass: "pass"
  of ssWarn: "warn"
  of ssError: "error"


proc separatorName(sep: char): string =
  case sep
  of '\t': "tab"
  of ',': "comma"
  of ';': "semicolon"
  of '|': "pipe"
  of ' ': "space"
  else: $sep


proc valueKindName(kind: ValueKind): string =
  case kind
  of vkInt: "int"
  of vkFloat: "float"
  of vkBool: "bool"
  of vkDate: "date"
  of vkString: "string"


proc renderPath(filename: string, basename, abspath: bool): string =
  if filename == "-":
    return filename
  if basename:
    return extractFilename(filename)
  if abspath:
    return absolutePath(filename)
  filename


proc isCommentRow(row: openArray[string], commentChar: char): bool =
  if commentChar == '\0' or row.len == 0:
    return false
  let firstField = row[0].strip(leading = true, trailing = false)
  if firstField.len == 0:
    return false
  firstField[0] == commentChar


proc isEmptyRow(row: openArray[string]): bool =
  if row.len == 0:
    return true
  for field in row:
    if field.strip().len > 0:
      return false
  true


proc cloneRow(row: seq[string]): seq[string] =
  result = newSeq[string](row.len)
  for i in 0 ..< row.len:
    result[i] = row[i]


proc openInputStream(filename: string): tuple[stream: Stream, shouldClose: bool] =
  if filename == "-":
    return (newFileStream(stdin), false)
  if filename.endsWith(".gz"):
    return (newGzFileStream(filename), true)
  (newFileStream(filename, fmRead), true)


proc parseHeaderMode(raw: string, mode: var HeaderMode): bool =
  case raw.toLowerAscii()
  of "auto":
    mode = hmAuto
  of "present":
    mode = hmPresent
  of "absent":
    mode = hmAbsent
  else:
    return false
  true


proc parseSeparator(raw: string, sep: var char): bool =
  case raw.toLowerAscii()
  of "tab":
    sep = '\t'
  of "comma":
    sep = ','
  of "semicolon":
    sep = ';'
  of "pipe":
    sep = '|'
  of "space":
    sep = ' '
  else:
    if raw.len != 1:
      return false
    sep = raw[0]
  true


proc candidateSeparators(raw: string, seps: var seq[char]): bool =
  if raw.toLowerAscii() == "auto":
    seps = @['\t', ',', ';', '|']
    return true

  var sep: char
  if not parseSeparator(raw, sep):
    return false
  seps = @[sep]
  true


proc classifyValue(value: string): ValueKind =
  let s = value.strip()
  if s.len == 0:
    return vkString

  let lower = s.toLowerAscii()
  if lower in ["true", "false", "yes", "no", "y", "n", "t", "f"]:
    return vkBool

  try:
    discard parseInt(s)
    return vkInt
  except ValueError:
    discard

  try:
    discard parseFloat(s)
    return vkFloat
  except ValueError:
    discard

  for fmt in ["yyyy-MM-dd", "yyyy/MM/dd", "dd/MM/yyyy", "MM/dd/yyyy"]:
    try:
      discard parse(s, fmt)
      return vkDate
    except TimeParseError:
      discard

  vkString


proc countDistinctKinds(counts: array[ValueKind, int]): int =
  for kind in ValueKind:
    if counts[kind] > 0:
      inc(result)


proc inferColumnType(acc: ColumnProfileAccumulator): string =
  if acc.nonEmpty == 0:
    return "empty"

  let distinctKinds = countDistinctKinds(acc.kindCounts)
  if distinctKinds == 1:
    for kind in ValueKind:
      if acc.kindCounts[kind] > 0:
        return valueKindName(kind)

  if acc.kindCounts[vkFloat] > 0 and acc.kindCounts[vkString] == 0 and
     acc.kindCounts[vkBool] == 0 and acc.kindCounts[vkDate] == 0:
    return "float"
  if acc.kindCounts[vkInt] > 0 and acc.kindCounts[vkFloat] > 0 and
     acc.kindCounts[vkString] == 0 and acc.kindCounts[vkBool] == 0 and
     acc.kindCounts[vkDate] == 0:
    return "float"

  "mixed"


proc normalizedHeaderName(raw: string, idx: int): string =
  let stripped = raw.strip()
  if stripped.len == 0:
    return "col" & $(idx + 1)
  stripped


proc headerDuplicates(headerRow: openArray[string]): int =
  var seen = initCountTable[string]()
  for idx, value in headerRow:
    let name = normalizedHeaderName(value, idx).toLowerAscii()
    seen.inc(name)
  for key, count in seen:
    if count > 1:
      inc(result, count - 1)


proc looksLikeCommonHeader(value: string): bool =
  let v = value.strip().toLowerAscii()
  v in ["sample", "sampleid", "sample_id", "id", "name", "group", "batch",
        "condition", "treatment", "subject", "count", "value", "gene", "feature"]


proc rowAllUniqueAndNonEmpty(row: openArray[string]): bool =
  if row.len == 0:
    return false
  var seen = initCountTable[string]()
  for field in row:
    let s = field.strip().toLowerAscii()
    if s.len == 0:
      return false
    seen.inc(s)
    if seen[s] > 1:
      return false
  true


proc guessHeader(firstRow, secondRow: openArray[string]): bool =
  if firstRow.len == 0 or secondRow.len == 0 or firstRow.len != secondRow.len:
    return false

  var score = 0
  if rowAllUniqueAndNonEmpty(firstRow):
    inc(score)

  for i in 0 ..< firstRow.len:
    let
      first = firstRow[i].strip()
      second = secondRow[i].strip()
      firstKind = classifyValue(first)
      secondKind = classifyValue(second)

    if looksLikeCommonHeader(first):
      inc(score)
    if first.len > 0 and second.len > 0:
      if firstKind == vkString and secondKind in {vkInt, vkFloat, vkBool, vkDate}:
        inc(score, 2)
      elif firstKind == vkString and secondKind == vkString and first.toLowerAscii() != second.toLowerAscii():
        inc(score)

  score >= 2


proc initProfileAccumulators(names: seq[string]): seq[ColumnProfileAccumulator] =
  result = newSeq[ColumnProfileAccumulator](names.len)
  for i in 0 ..< names.len:
    result[i].name = names[i]
    result[i].minLen = high(int)
    result[i].maxLen = 0
    result[i].counts = initCountTable[string]()


proc absorbRow(accs: var seq[ColumnProfileAccumulator], row: seq[string], expectedCols: int) =
  for i in 0 ..< expectedCols:
    let value = if i < row.len: row[i] else: ""
    let stripped = value.strip()
    if stripped.len == 0:
      inc(accs[i].empty)
      continue

    inc(accs[i].nonEmpty)
    accs[i].counts.inc(stripped)
    let kind = classifyValue(stripped)
    inc(accs[i].kindCounts[kind])
    accs[i].minLen = min(accs[i].minLen, stripped.len)
    accs[i].maxLen = max(accs[i].maxLen, stripped.len)


proc topValuesSummary(acc: ColumnProfileAccumulator, topN: int): string =
  if topN <= 0 or acc.nonEmpty == 0 or acc.counts.len == 0:
    return ""

  var counts = acc.counts
  counts.sort()
  var shown = 0
  for value, count in counts:
    if shown == topN:
      break
    let pct = (float(count) * 100.0) / float(acc.nonEmpty)
    if result.len > 0:
      result.add(" | ")
    result.add(value & " (" & fmtFloat(pct, 1) & "%)")
    inc(shown)


proc toProfileRows(filename: string,
                   accs: seq[ColumnProfileAccumulator],
                   topN: int): seq[ProfileRow] =
  result = newSeqOfCap[ProfileRow](accs.len)
  for i, acc in accs:
    result.add(ProfileRow(
      filename: filename,
      colId: i + 1,
      colName: acc.name,
      inferredType: inferColumnType(acc),
      nonEmpty: acc.nonEmpty,
      empty: acc.empty,
      uniqueCount: acc.counts.len,
      topValues: topValuesSummary(acc, topN),
      minLen: if acc.nonEmpty > 0: acc.minLen else: 0,
      maxLen: if acc.nonEmpty > 0: acc.maxLen else: 0,
    ))


proc summaryHeaders(): seq[string] =
  @["File", "Status", "Separator", "Header", "Columns", "Rows", "FirstBadLine", "Reason"]


proc profileHeaders(): seq[string] =
  @["File", "ColID", "ColName", "Type", "NonEmpty", "Empty", "Unique", "TopValues", "MinLen", "MaxLen"]


proc summaryRowToSeq(row: SummaryRow): seq[string] =
  @[
    row.filename,
    statusString(row.status),
    row.separatorName,
    if row.headerPresent: "yes" else: "no",
    $row.columns,
    $row.rows,
    $row.firstBadLine,
    row.reason,
  ]


proc profileRowToSeq(row: ProfileRow): seq[string] =
  @[
    row.filename,
    $row.colId,
    row.colName,
    row.inferredType,
    $row.nonEmpty,
    $row.empty,
    $row.uniqueCount,
    row.topValues,
    $row.minLen,
    $row.maxLen,
  ]


proc toSummaryTableData(rows: seq[SummaryRow]): TableData =
  let headers = summaryHeaders()
  var
    dataRows = newSeqOfCap[seq[string]](rows.len)
    widths = newSeq[int](headers.len)
    columnTypes: seq[ColumnType] = @[ctString, ctString, ctString, ctString, ctInt, ctInt, ctInt, ctString]
  for i in 0 ..< headers.len:
    widths[i] = headers[i].len
  for row in rows:
    let data = summaryRowToSeq(row)
    dataRows.add(data)
    for i in 0 ..< min(data.len, widths.len):
      widths[i] = max(widths[i], data[i].len)
  TableData(headers: headers, rows: dataRows, columnWidths: widths,
            columnTypes: columnTypes, hiddenColumns: newSeq[bool](headers.len))


proc toProfileTableData(rows: seq[ProfileRow]): TableData =
  let headers = profileHeaders()
  var
    dataRows = newSeqOfCap[seq[string]](rows.len)
    widths = newSeq[int](headers.len)
    columnTypes: seq[ColumnType] = @[ctString, ctInt, ctString, ctString, ctInt, ctInt, ctInt, ctString, ctInt, ctInt]
  for i in 0 ..< headers.len:
    widths[i] = headers[i].len
  for row in rows:
    let data = profileRowToSeq(row)
    dataRows.add(data)
    for i in 0 ..< min(data.len, widths.len):
      widths[i] = max(widths[i], data[i].len)
  TableData(headers: headers, rows: dataRows, columnWidths: widths,
            columnTypes: columnTypes, hiddenColumns: newSeq[bool](headers.len))


proc summaryToJson(rows: seq[SummaryRow]): JsonNode =
  result = newJArray()
  for row in rows:
    var node = newJObject()
    node["File"] = %row.filename
    node["Status"] = %statusString(row.status)
    node["Separator"] = %row.separatorName
    node["Header"] = %(if row.headerPresent: "yes" else: "no")
    node["Columns"] = %row.columns
    node["Rows"] = %row.rows
    node["FirstBadLine"] = %row.firstBadLine
    node["Reason"] = %row.reason
    if row.expectedColumns > 0:
      node["ExpectedColumns"] = %row.expectedColumns
    if row.observedColumns > 0:
      node["ObservedColumns"] = %row.observedColumns
    if row.errorMsg.len > 0:
      node["Error"] = %row.errorMsg
    result.add(node)


proc profilesToJson(rows: seq[ProfileRow]): JsonNode =
  result = newJArray()
  for row in rows:
    var node = newJObject()
    node["File"] = %row.filename
    node["ColID"] = %row.colId
    node["ColName"] = %row.colName
    node["Type"] = %row.inferredType
    node["NonEmpty"] = %row.nonEmpty
    node["Empty"] = %row.empty
    node["Unique"] = %row.uniqueCount
    node["TopValues"] = %row.topValues
    node["MinLen"] = %row.minLen
    node["MaxLen"] = %row.maxLen
    result.add(node)


proc printNiceSummary(rows: seq[SummaryRow]) =
  let table = newUnicodeTable()
  table.separateRows = false
  table.setHeaders(summaryHeaders())
  for row in rows:
    table.addRow(summaryRowToSeq(row))
  table.printTable()


proc printNiceProfiles(rows: seq[ProfileRow]) =
  let table = newUnicodeTable()
  table.separateRows = false
  table.setHeaders(profileHeaders())
  for row in rows:
    table.addRow(profileRowToSeq(row))
  table.printTable()


proc printSummaryTsv(rows: seq[SummaryRow], withHeader: bool) =
  if withHeader:
    echo summaryHeaders().join("\t")
  for row in rows:
    echo summaryRowToSeq(row).join("\t")


proc printProfileTsv(rows: seq[ProfileRow], withHeader: bool) =
  if withHeader:
    echo profileHeaders().join("\t")
  for row in rows:
    echo profileRowToSeq(row).join("\t")


proc chooseSeparator(filename: string,
                     opts: TableCheckOptions,
                     candidates: seq[char]): tuple[sep: char, name: string] =
  if candidates.len == 1:
    return (candidates[0], separatorName(candidates[0]))

  var
    bestSep = candidates[0]
    bestCols = -1
    bestRows = -1
    bestScore = low(int)

  for sep in candidates:
    var
      parser: CsvParser
      stream: Stream
      shouldClose = false
      rows = 0
      cols = 0
      mismatch = false
      lineNo = 0
    try:
      (stream, shouldClose) = openInputStream(filename)
      if stream.isNil:
        continue
      parser.open(stream, filename, separator = sep)
      while parser.readRow():
        inc(lineNo)
        if isCommentRow(parser.row, opts.commentChar):
          continue
        if opts.skipEmptyRows and isEmptyRow(parser.row):
          continue
        inc(rows)
        if rows == 1:
          cols = parser.row.len
        elif parser.row.len != cols:
          mismatch = true
          break
        if rows >= 128:
          break
      let score =
        if rows == 0: 0
        elif mismatch: 1_000 + cols * 100 + rows
        elif cols <= 1: rows
        else: 10_000 + rows * 10 + cols
      if opts.verbose:
        stderr.writeLine("Auto sample <", separatorName(sep), ">: rows=", rows,
                         " cols=", cols, " mismatch=", mismatch, " score=", score)
      if score > bestScore or (score == bestScore and cols > bestCols) or
         (score == bestScore and cols == bestCols and rows > bestRows):
        bestScore = score
        bestCols = cols
        bestRows = rows
        bestSep = sep
    except Exception as e:
      if opts.verbose:
        stderr.writeLine("Auto sample <", separatorName(sep), "> failed: ", e.msg)
    finally:
      if shouldClose:
        parser.close()

  if opts.verbose:
    stderr.writeLine("Auto selected separator for ", filename, ": <", separatorName(bestSep), ">")
  (bestSep, separatorName(bestSep))


proc collectInputRows(filename: string,
                      opts: TableCheckOptions,
                      sep: char): tuple[rows: seq[seq[string]], hasHeader: bool] =
  var
    parser: CsvParser
    stream: Stream
    shouldClose = false
    rows: seq[seq[string]]

  try:
    (stream, shouldClose) = openInputStream(filename)
    if stream.isNil:
      raise newException(IOError, "unable to open input stream")

    parser.open(stream, filename, separator = sep)
    while parser.readRow():
      if isCommentRow(parser.row, opts.commentChar):
        continue
      if opts.skipEmptyRows and isEmptyRow(parser.row):
        continue
      rows.add(cloneRow(parser.row))

    var headerPresent = false
    case opts.headerMode
    of hmPresent:
      headerPresent = true
    of hmAbsent:
      headerPresent = false
    of hmAuto:
      if rows.len >= 2:
        headerPresent = guessHeader(rows[0], rows[1])

    result = (rows, headerPresent)
  finally:
    if shouldClose:
      parser.close()


proc escapeDelimitedField(value: string, sep: char): string =
  if value.find(sep) >= 0 or value.find('"') >= 0 or value.find('\n') >= 0 or value.find('\r') >= 0:
    result = "\""
    for c in value:
      if c == '"':
        result.add("\"\"")
      else:
        result.add(c)
    result.add('"')
  else:
    result = value


proc writeTempViewFile(rows: seq[seq[string]], sep: char): string =
  let suffix = if sep == ',': ".csv" else: ".tsv"
  result = getTempDir() / ("seqfu_tabcheck_view_" & $int(epochTime() * 1_000_000.0) & suffix)
  var lines: seq[string]
  for row in rows:
    var escaped = newSeq[string](row.len)
    for i in 0 ..< row.len:
      escaped[i] = escapeDelimitedField(row[i], sep)
    lines.add(escaped.join($sep))
  writeFile(result, lines.join("\n") & "\n")


proc analyzeFile(filename: string,
                 displayName: string,
                 opts: TableCheckOptions,
                 sep: char,
                 sepName: string,
                 profileRows: var seq[ProfileRow]): SummaryRow =
  result = SummaryRow(
    filename: displayName,
    status: ssError,
    separatorName: sepName,
    headerPresent: false,
    columns: 0,
    rows: 0,
    firstBadLine: 0,
    reason: "unknown",
    expectedColumns: 0,
    observedColumns: 0,
    errorMsg: "",
  )

  var
    parser: CsvParser
    stream: Stream
    shouldClose = false
    lineNo = 0
    buffered: seq[CandidateRow] = @[]

  try:
    (stream, shouldClose) = openInputStream(filename)
    if stream.isNil:
      result.reason = "file-open-error"
      result.errorMsg = "unable to open input stream"
      return

    parser.open(stream, filename, separator = sep)

    while parser.readRow():
      inc(lineNo)
      if isCommentRow(parser.row, opts.commentChar):
        continue
      if opts.skipEmptyRows and isEmptyRow(parser.row):
        continue
      buffered.add(CandidateRow(lineNumber: lineNo, row: cloneRow(parser.row)))
      if buffered.len == 2:
        break

    if buffered.len == 0:
      result.reason = "no-data-rows"
      return

    var headerPresent = false
    case opts.headerMode
    of hmPresent:
      headerPresent = true
    of hmAbsent:
      headerPresent = false
    of hmAuto:
      if buffered.len >= 2:
        headerPresent = guessHeader(buffered[0].row, buffered[1].row)

    result.headerPresent = headerPresent

    let headerLine = if headerPresent: buffered[0].lineNumber else: 0
    let expectedCols =
      if headerPresent: buffered[0].row.len
      else: buffered[0].row.len
    result.columns = expectedCols
    result.expectedColumns = expectedCols

    if opts.expectCols > 0 and expectedCols != opts.expectCols:
      result.reason = "unexpected-column-count"
      result.firstBadLine = if headerPresent: headerLine else: buffered[0].lineNumber
      result.observedColumns = expectedCols
      return

    if expectedCols < opts.minCols:
      result.reason = "too-few-columns"
      result.firstBadLine = if headerPresent: headerLine else: buffered[0].lineNumber
      result.observedColumns = expectedCols
      return

    if headerPresent and opts.checkUniqueHeader:
      let dupCount = headerDuplicates(buffered[0].row)
      if dupCount > 0:
        result.reason = "duplicate-header"
        result.firstBadLine = headerLine
        return

    var
      profileNames: seq[string]
      profileAccs: seq[ColumnProfileAccumulator]
      profiledRows = 0

    if opts.inspect:
      if headerPresent:
        profileNames = newSeq[string](expectedCols)
        for i in 0 ..< expectedCols:
          profileNames[i] = normalizedHeaderName(buffered[0].row[i], i)
      else:
        profileNames = newSeq[string](expectedCols)
        for i in 0 ..< expectedCols:
          profileNames[i] = "col" & $(i + 1)
      profileAccs = initProfileAccumulators(profileNames)

    let startIdx = if headerPresent: 1 else: 0
    var raggedRows = 0

    for i in startIdx ..< buffered.len:
      let rowInfo = buffered[i]
      if rowInfo.row.len != expectedCols:
        result.firstBadLine = rowInfo.lineNumber
        result.observedColumns = rowInfo.row.len
        if not opts.allowRagged:
          result.reason = "ragged-rows"
          return
        inc(raggedRows)
      inc(result.rows)
      if opts.inspect and (opts.maxProfileRows == 0 or profiledRows < opts.maxProfileRows):
        absorbRow(profileAccs, rowInfo.row, expectedCols)
        inc(profiledRows)

    while parser.readRow():
      inc(lineNo)
      if isCommentRow(parser.row, opts.commentChar):
        continue
      if opts.skipEmptyRows and isEmptyRow(parser.row):
        continue
      if parser.row.len != expectedCols:
        if result.firstBadLine == 0:
          result.firstBadLine = lineNo
          result.observedColumns = parser.row.len
        if not opts.allowRagged:
          result.reason = "ragged-rows"
          return
        inc(raggedRows)
      inc(result.rows)
      if opts.inspect and (opts.maxProfileRows == 0 or profiledRows < opts.maxProfileRows):
        absorbRow(profileAccs, parser.row, expectedCols)
        inc(profiledRows)

    if result.rows == 0:
      result.reason = "no-data-rows"
      return

    if opts.inspect:
      profileRows.add(toProfileRows(displayName, profileAccs, opts.topValues))

    if raggedRows > 0:
      result.status = ssWarn
      result.reason = "ragged-rows"
    else:
      result.status = ssPass
      result.reason = "ok"
  except Exception as e:
    result.status = ssError
    result.reason = "parse-error"
    result.errorMsg = e.msg
  finally:
    if shouldClose:
      parser.close()


proc seqfuTabcheck*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  tabcheck [options] [<inputfile> ...]
  tabcheck --inspect [options] [<inputfile> ...]
  tabcheck --full-help

Validate TSV/CSV-like tables and optionally profile column content.
If no files are provided, reads from standard input.

Options:
  Input parsing:
    -s, --separator SEP         Field separator: auto, tab, comma, semicolon, pipe, space, or a single character [default: auto]
    --comment CHAR              Ignore lines starting with CHAR after leading whitespace [default: #]
    --header MODE               Header handling: auto, present, absent [default: auto]
    --skip-empty-rows           Ignore completely empty rows
    --keep-empty-rows           Treat empty rows as data rows

  Validation rules:
    --min-cols INT              Minimum allowed number of columns [default: 2]
    --expect-cols INT           Require exactly INT columns
    --check-unique-header       Fail if header names are duplicated
    --allow-ragged              Allow inconsistent row widths (report warning instead of error)

  Profiling and inspection:
    -i, --inspect               Report per-column profile for valid files
    --profile                   Alias for --inspect
    --top-values INT            Number of most frequent values to report per column [default: 3]
    --max-profile-rows INT      Limit rows used for column profiling (0 = all rows) [default: 0]

  Output mode:
    -H, --header-line           Print output header (TSV mode)
    -n, --nice                  Print aligned terminal table
    -V, --tab-view              Open the parsed input table in an interactive viewer (single input only)
    --tab-viewer                Alias for --tab-view
    --interactive-table         Alias for --tab-view
    --view-report               Open the generated summary/profile table in an interactive viewer
    -j, --json                  Print JSON instead of TSV
    -b, --basename              Print basenames only
    -a, --abspath               Print absolute paths

  Diagnostics:
    -v, --verbose               Verbose output
    --full-help                 Open bundled extended help in an interactive viewer
    -h, --help                  Show this help

  """, version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu tabcheck --full-help",
             markdownMode = true)
    return 0

  var headerMode = hmAuto
  let headerRaw = $args["--header"]
  if not parseHeaderMode(headerRaw, headerMode):
    stderr.writeLine("ERROR: invalid --header mode: ", headerRaw)
    stderr.writeLine("       Valid values: auto, present, absent.")
    return 1

  var separators: seq[char]
  let separatorRaw = $args["--separator"]
  if not candidateSeparators(separatorRaw, separators):
    stderr.writeLine("ERROR: invalid separator specification: ", separatorRaw)
    stderr.writeLine("       Use auto, tab, comma, semicolon, pipe, space, or a single character.")
    return 1

  let
    inspect = bool(args["--inspect"]) or bool(args["--profile"])
    nice = bool(args["--nice"])
    viewInputTable = bool(args["--tab-view"]) or bool(args["--tab-viewer"]) or bool(args["--interactive-table"])
    viewReportTable = bool(args["--view-report"])
    printJson = bool(args["--json"])
    basename = bool(args["--basename"])
    abspath = bool(args["--abspath"])
    keepEmptyRows = bool(args["--keep-empty-rows"])
    skipEmptyRowsFlag = bool(args["--skip-empty-rows"])
    verboseFlag = bool(args["--verbose"])

  if basename and abspath:
    stderr.writeLine("ERROR: --basename and --abspath are mutually exclusive.")
    return 1
  if viewInputTable and viewReportTable:
    stderr.writeLine("ERROR: --tab-view/--tab-viewer/--interactive-table and --view-report are mutually exclusive.")
    return 1
  if nice and (viewInputTable or viewReportTable):
    stderr.writeLine("ERROR: --nice and interactive table options are mutually exclusive.")
    return 1
  if nice and printJson:
    stderr.writeLine("ERROR: --nice and --json are mutually exclusive.")
    return 1
  if (viewInputTable or viewReportTable) and printJson:
    stderr.writeLine("ERROR: interactive table options and --json are mutually exclusive.")
    return 1
  if keepEmptyRows and skipEmptyRowsFlag:
    stderr.writeLine("ERROR: --skip-empty-rows and --keep-empty-rows are mutually exclusive.")
    return 1

  var
    minCols = 2
    expectCols = 0
    topValues = 3
    maxProfileRows = 0
  try:
    minCols = parseInt($args["--min-cols"])
    topValues = parseInt($args["--top-values"])
    maxProfileRows = parseInt($args["--max-profile-rows"])
    if $args["--expect-cols"] != "nil":
      expectCols = parseInt($args["--expect-cols"])
  except ValueError:
    stderr.writeLine("ERROR: numeric options must be integers.")
    return 1

  if minCols < 1:
    stderr.writeLine("ERROR: --min-cols must be >= 1.")
    return 1
  if expectCols < 0:
    stderr.writeLine("ERROR: --expect-cols must be >= 0.")
    return 1
  if topValues < 0:
    stderr.writeLine("ERROR: --top-values must be >= 0.")
    return 1
  if maxProfileRows < 0:
    stderr.writeLine("ERROR: --max-profile-rows must be >= 0.")
    return 1

  var commentChar = '#'
  let commentRaw = $args["--comment"]
  if commentRaw.len != 1:
    stderr.writeLine("ERROR: --comment expects a single character.")
    return 1
  commentChar = commentRaw[0]

  let opts = TableCheckOptions(
    separatorSpec: separatorRaw,
    commentChar: commentChar,
    headerMode: headerMode,
    skipEmptyRows: not keepEmptyRows,
    minCols: minCols,
    expectCols: expectCols,
    checkUniqueHeader: bool(args["--check-unique-header"]),
    allowRagged: bool(args["--allow-ragged"]),
    inspect: inspect,
    topValues: topValues,
    maxProfileRows: maxProfileRows,
    printHeaderLine: bool(args["--header-line"]),
    nice: nice,
    viewInputTable: viewInputTable,
    viewReportTable: viewReportTable,
    printJson: printJson,
    basename: basename,
    abspath: abspath,
    verbose: verboseFlag,
  )

  var inputFiles: seq[string]
  if args["<inputfile>"].len() == 0:
    if getEnv("SEQFU_QUIET") == "":
      stderr.writeLine("[seqfu tabcheck] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
    inputFiles.add("-")
  else:
    for filename in args["<inputfile>"]:
      inputFiles.add(filename)

  if viewInputTable and inputFiles.len != 1:
    stderr.writeLine("ERROR: --tab-view/--tab-viewer/--interactive-table requires exactly one input file.")
    return 1

  var
    summaries: seq[SummaryRow]
    profiles: seq[ProfileRow]
    hadErrors = false

  for filename in inputFiles:
    let displayName = renderPath(filename, basename, abspath)
    if filename != "-" and (not fileExists(filename) or dirExists(filename)):
      summaries.add(SummaryRow(
        filename: displayName,
        status: ssError,
        separatorName: if separators.len > 0: separatorName(separators[0]) else: "",
        headerPresent: false,
        columns: 0,
        rows: 0,
        firstBadLine: 0,
        reason: if dirExists(filename): "not-a-file" else: "file-not-found",
        expectedColumns: 0,
        observedColumns: 0,
        errorMsg: "",
      ))
      hadErrors = true
      continue

    let chosen = chooseSeparator(filename, opts, separators)
    let summary = analyzeFile(filename, displayName, opts, chosen.sep, chosen.name, profiles)
    summaries.add(summary)
    if summary.status == ssError:
      hadErrors = true
      if summary.errorMsg.len > 0 and verboseFlag:
        stderr.writeLine("ERROR: ", displayName, ": ", summary.errorMsg)

  if viewInputTable:
    if summaries.len == 0:
      stderr.writeLine("ERROR: no input table available to view.")
      return 1
    if summaries[0].status == ssError:
      return 1
    let chosen = chooseSeparator(inputFiles[0], opts, separators)
    try:
      let inputTable = collectInputRows(inputFiles[0], opts, chosen.sep)
      let tempViewFile = writeTempViewFile(inputTable.rows, chosen.sep)
      defer:
        try:
          if fileExists(tempViewFile):
            removeFile(tempViewFile)
        except OSError:
          discard
      {.cast(gcsafe).}:
        viewTabularFile(tempViewFile,
                        delimiter = chosen.sep,
                        skipLines = 0,
                        skipPrefix = "",
                        hasHeader = inputTable.hasHeader,
                        maxColWidth = 20)
    except Exception as e:
      stderr.writeLine("ERROR: unable to open input table view: ", e.msg)
      return 1
  elif printJson:
    if inspect:
      echo $profilesToJson(profiles)
    else:
      echo $summaryToJson(summaries)
  elif viewReportTable:
    {.cast(gcsafe).}:
      if inspect:
        viewTable(toProfileTableData(profiles), filename = "seqfu tabcheck", hasHeader = true)
      else:
        viewTable(toSummaryTableData(summaries), filename = "seqfu tabcheck", hasHeader = true)
  elif nice:
    if inspect:
      printNiceProfiles(profiles)
    else:
      printNiceSummary(summaries)
  else:
    if inspect:
      printProfileTsv(profiles, opts.printHeaderLine)
    else:
      printSummaryTsv(summaries, opts.printHeaderLine)

  if verboseFlag:
    var
      passCount = 0
      warnCount = 0
      errorCount = 0
    for row in summaries:
      case row.status
      of ssPass: inc(passCount)
      of ssWarn: inc(warnCount)
      of ssError: inc(errorCount)
    stderr.writeLine("tabcheck: ", passCount, " pass, ", warnCount, " warn, ", errorCount, " error.")

  return if hadErrors: 1 else: 0
