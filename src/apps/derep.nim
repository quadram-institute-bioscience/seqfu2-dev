## seqfu derep — Dereplicate FASTA/FASTQ sequences by exact identity.
##
## Collapses identical sequences (case-insensitive) and emits one
## representative sequence per cluster with size annotations.
## Supports size parsing from `size=INT` annotations, optional MD5 naming,
## JSON metadata export, and sequence-length filtering.

import readfx
import lesster
import checksums/md5
import tables
import strutils
import json
from os import fileExists, getEnv
import docopt
import ../utils/utils_legacy

const fullHelpMarkdown = staticRead("man/derep.md")

type
  JsonClusterSources = TableRef[string, seq[string]]
  JsonMetadata = TableRef[string, JsonClusterSources]


proc copyPtrField(fieldPtr: ptr char, fieldLen: int): string =
  if fieldPtr.isNil or fieldLen <= 0:
    return ""
  result = newString(fieldLen)
  copyMem(addr result[0], fieldPtr, fieldLen)


proc upperSequence(seqPtr: ptr char, seqLen: int): string =
  if seqPtr.isNil or seqLen <= 0:
    return ""
  result = newString(seqLen)
  let chars = cast[ptr UncheckedArray[char]](seqPtr)
  for i in 0 ..< seqLen:
    var c = chars[i]
    if c >= 'a' and c <= 'z':
      c = chr(ord(c) - 32)
    result[i] = c


proc parseSizeField(fieldPtr: ptr char, fieldLen: int): int =
  if fieldPtr.isNil or fieldLen < 6:
    return 0
  let chars = cast[ptr UncheckedArray[char]](fieldPtr)
  var i = 0
  while i <= fieldLen - 5:
    if chars[i] == 's' and chars[i + 1] == 'i' and chars[i + 2] == 'z' and
       chars[i + 3] == 'e' and chars[i + 4] == '=':
      var
        j = i + 5
        value = 0
        digits = 0
      while j < fieldLen and chars[j] >= '0' and chars[j] <= '9':
        if value <= (high(int) - 9) div 10:
          value = value * 10 + (ord(chars[j]) - ord('0'))
        inc(j)
        inc(digits)
      if digits > 0:
        return value
    inc(i)
  0


proc stripSizeAnnotations(name: string): string =
  if name.len == 0:
    return name

  result = newStringOfCap(name.len)
  var i = 0
  while i < name.len:
    var
      tokenFound = false
      j = i

    if name[i] == ';' and i + 5 < name.len and name[i + 1 .. i + 5] == "size=":
      tokenFound = true
      j = i + 6
    elif i + 4 < name.len and name[i .. i + 4] == "size=":
      tokenFound = true
      j = i + 5

    if tokenFound:
      var hasDigits = false
      while j < name.len and name[j] >= '0' and name[j] <= '9':
        hasDigits = true
        inc(j)
      if hasDigits:
        if j < name.len and name[j] == ';':
          inc(j)
        i = j
        continue

    result.add(name[i])
    inc(i)


proc addJsonName(metadata: var JsonMetadata,
                 seqHash, filename, seqName: string) =
  if seqHash notin metadata:
    metadata[seqHash] = newTable[string, seq[string]]()
  if filename in metadata[seqHash]:
    metadata[seqHash][filename].add(seqName)
  else:
    metadata[seqHash][filename] = @[seqName]


proc seqfuDerep*(argv: var seq[string]): int =
  let args = docopt("""
Usage:
  derep [options] [<inputfile> ...]
  derep --full-help

Collapse identical sequences (case-insensitive) into representatives.
If no files are provided, reads from standard input.

Options:
  Input and filtering:
    -l, --min-length INT         Discard sequences shorter than INT [default: 0]
    -x, --max-length INT         Discard sequences longer than INT (0 disables) [default: 0]

  Abundance handling:
    -i, --ignore-size            Ignore size=INT annotations in names/comments
    -m, --min-size INT           Emit clusters with size >= INT [default: 0]

  Representative naming:
    -k, --keep-name              Keep first sequence name (size annotations stripped)
    -p, --prefix PREFIX          Prefix for generated names [default: seq]
    -s, --separator SEP          Separator for generated names [default: .]
    -5, --md5                    Use MD5(sequence) as representative name (overrides prefix/keep-name)
    --add-len                    Add ;len=INT to representative headers

  Output formatting:
    -c, --size-as-comment        Put size=INT in FASTA comment instead of name
    -w, --line-width INT         FASTA line width (0 = no wrapping) [default: 0]

  Metadata:
    -j, --json FILE              Write per-cluster source names to FILE (JSON)

  Diagnostics:
    -v, --verbose                Verbose output
    --full-help                  Open bundled extended help in an interactive viewer
    -h, --help                   Show this help

  """, version = version(), argv = argv)

  if bool(args["--full-help"]):
    viewText(fullHelpMarkdown.splitLines(),
             title = "seqfu derep --full-help",
             markdownMode = true)
    return 0

  verbose = bool(args["--verbose"])

  var
    minLength = 0
    maxLength = 0
    minSize = 0
    lineWidth = 0
  try:
    minLength = parseInt($args["--min-length"])
    maxLength = parseInt($args["--max-length"])
    minSize = parseInt($args["--min-size"])
    lineWidth = parseInt($args["--line-width"])
  except ValueError:
    stderr.writeLine("ERROR: --min-length, --max-length, --min-size, and --line-width must be integers.")
    return 1

  if minLength < 0 or maxLength < 0 or minSize < 0 or lineWidth < 0:
    stderr.writeLine("ERROR: numeric options must be >= 0.")
    return 1
  if maxLength > 0 and minLength > 0 and maxLength < minLength:
    stderr.writeLine("ERROR: --max-length cannot be smaller than --min-length.")
    return 1

  let
    keepName = bool(args["--keep-name"]) or bool(args["--md5"])
    ignoreSize = bool(args["--ignore-size"])
    useMd5 = bool(args["--md5"])
    addLength = bool(args["--add-len"])
    sizeAsComment = bool(args["--size-as-comment"]) or useMd5
    prefix = $args["--prefix"]
    separator = $args["--separator"]
    useJson = $args["--json"] != "nil"
    jsonFile = if useJson: $args["--json"] else: ""
    sizeSeparator = if sizeAsComment: " " else: ";"

  var files: seq[string]
  if args["<inputfile>"].len() == 0:
    if getEnv("SEQFU_QUIET") == "":
      stderr.writeLine("[seqfu derep] Waiting for STDIN... [Ctrl-C to quit, type with --help for info].")
    files.add("-")
  else:
    for file in args["<inputfile>"]:
      files.add(file)

  var
    seqFreqs = initCountTable[string]()
    seqNames = initTable[string, string]()
    metadata: JsonMetadata = newTable[string, JsonClusterSources]()
    totalInputRecords = 0

  for filename in files:
    if filename != "-" and not fileExists(filename):
      stderr.writeLine("ERROR: file not found: ", filename)
      return 1

    echoVerbose("Reading " & filename, verbose)

    var parsed = 0
    try:
      {.cast(gcsafe).}:
        for rec in readFQPtr(filename):
          inc(parsed)
          let seqLen = rec.sequenceLen

          if minLength > 0 and seqLen < minLength:
            continue
          if maxLength > 0 and seqLen > maxLength:
            continue

          let repSeq = upperSequence(rec.sequence, seqLen)
          let firstSeen = seqFreqs[repSeq] == 0

          var seqHash = ""
          if firstSeen:
            if keepName:
              seqNames[repSeq] = stripSizeAnnotations(copyPtrField(rec.name, rec.nameLen))
            if useMd5:
              seqHash = getMD5(repSeq)
              seqNames[repSeq] = seqHash

          if useJson:
            if seqHash.len == 0:
              seqHash = getMD5(repSeq)
            addJsonName(metadata, seqHash, filename, copyPtrField(rec.name, rec.nameLen))

          var increment = 1
          if not ignoreSize:
            increment = parseSizeField(rec.name, rec.nameLen)
            if increment == 0:
              increment = parseSizeField(rec.comment, rec.commentLen)
            if increment == 0:
              increment = 1
          seqFreqs.inc(repSeq, increment)
    except Exception as e:
      stderr.writeLine("ERROR: failed while parsing ", filename, ": ", e.msg)
      return 1

    totalInputRecords += parsed
    echoVerbose("  Parsed " & $parsed & " sequences", verbose)

  seqFreqs.sort()

  var
    emitted = 0
    skipped = 0

  for repSeq, clusterSize in seqFreqs:
    if clusterSize < minSize:
      skipped = seqFreqs.len - emitted
      break

    inc(emitted)
    var repName: string
    if keepName:
      if repSeq in seqNames:
        repName = seqNames[repSeq]
      else:
        repName = getMD5(repSeq)
    else:
      repName = prefix & separator & $emitted

    repName.add(sizeSeparator & "size=" & $clusterSize)
    if addLength:
      repName.add(";len=" & $repSeq.len)

    echo ">", repName, "\n", format_dna(repSeq, lineWidth)

  if skipped > 0:
    stderr.writeLine("Skipped ", skipped, " clusters having less than ", minSize, " sequences.")

  echoVerbose($emitted & " representative sequences out of " &
              $totalInputRecords & " initial sequences.", verbose)

  if useJson:
    try:
      writeFile(jsonFile, pretty(%*metadata))
    except Exception as e:
      stderr.writeLine("ERROR: unable to write JSON metadata to ", jsonFile, ": ", e.msg)
      stderr.writeLine(pretty(%*metadata))
      return 1

  return 0
