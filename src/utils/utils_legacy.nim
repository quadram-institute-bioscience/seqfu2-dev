import readfx
import strformat, math
import strutils
import os
import sugar
when not defined(windows):
  import posix


const NimblePkgVersion {.strdefine.} = "<NimblePkgVersion>"

proc version*(): string =
  if len(NimblePkgVersion) == 0:
    return "0.0.0"
  else:
    return NimblePkgVersion


type
  nucleoCount* = tuple
    at: int
    gc: int
    n: int
    tot: int


template print*(s: varargs[string, `$`]) =
  for x in s:
    stdout.write x


proc fmtFloat*(value      : float,
               decimals   : int,
               format     : string = "",
               thousandSep: string = ",",
               decimalSep : string = "."): string =
    if value != value:
        return "NaN"
    elif value == Inf:
        return "Inf"
    elif value == NegInf:
        return "-Inf"

    let
        forceSign  = format.find('s') >= 0
        thousands  = format.find('t') >= 0
        removeZero = format.find('z') >= 0

    var valueStr = ""

    if decimals >= 0:
        valueStr.formatValue(round(value, decimals), "." & $decimals & "f")
    else:
        valueStr = $value

    if valueStr[0] == '-':
        valueStr = valueStr[1 .. ^1]

    let
        period  = valueStr.find('.')
        negZero = 1.0 / value == NegInf
        sign    = if value < 0.0 or negZero: "-" elif forceSign: "+" else: ""

    var
        integer    = ""
        integerTmp = valueStr[0 .. period - 1]
        decimal    = decimalSep & valueStr[period + 1 .. ^1]

    if thousands:
        while true:
            if integerTmp.len > 3:
                integer = thousandSep & integerTmp[^3 .. ^1] & integer
                integerTmp = integerTmp[0 .. ^4]
            else:
                integer = integerTmp
                break
    else:
        integer = integerTmp

    while removeZero:
        if decimal[^1] == '0':
            decimal = decimal[0 .. ^2]
        else:
            break

    if decimal == decimalSep:
        decimal = ""

    return sign & integer & decimal


proc fmtIntSep*(value: int, thousandSep: string = ","): string =
    let digits = $value
    var
        start = 0
        integer = digits

    if digits.len == 0:
        return digits

    if digits[0] == '-':
        start = 1
        integer = digits[1 .. ^1]

    if integer.len <= 3:
        return digits

    var chunks: seq[string] = @[]
    var i = integer.len
    while i > 3:
        chunks.insert(integer[i - 3 ..< i], 0)
        i -= 3
    chunks.insert(integer[0 ..< i], 0)

    result = chunks.join(thousandSep)
    if start == 1:
        result = "-" & result


# Common variables for switches
var
   verbose*:        bool    # verbose mode
   debug*:          bool    # debug mode
   check*:          bool    # enable basic checks
   stripComments*:  bool    # strip comments in output sequence
   stripName*:      bool    # strip name in output sequence
   forceFasta*:     bool
   forceFastq*:     bool
   defaultQual*     = 33
   lineWidth*       = 0


debug = if getEnv("seqfu_debug", "0") != "0": true
          else: false


proc echoVerbose*(msg: string, print: bool) =
  if print:
    stderr.writeLine(" * ", msg)


proc reverse*(str: string): string =
  result = ""
  for index in countdown(str.high, 0):
    result.add(str[index])


proc translateIUPAC*(c: char): char =
  const
    inputBase = "ATUGCYRSWKMBDHVN"
    rcBase    = "TAACGRYSWMKVHDBN"
  let
    base = toUpperAscii(c)
  let o = inputBase.find(base)
  if o >= 0:
    return rcBase[o]
  else:
    return base


proc revcompl*(s: string): string =
  result = ""
  let rev = reverse(s)
  for c in rev:
      result &= c.translateIUPAC


proc revcompl*(s: FQRecord): FQRecord =
  result.name     = s.name
  result.comment  = s.comment
  result.quality  = reverse(s.quality)
  result.sequence = revcompl(s.sequence)


proc charToQual*(c: char, offset = 33): int =
  ## returns Illumina quality score for a given character
  c.ord - offset


proc qualToChar*(q: int): char =
  ## returns character for a given Illumina quality score
  (q+33).char


proc getBasename*(filename: string): string =
  let fileParse = splitFile(filename)
  if fileParse[2] == ".gz":
    let gunzippedParse = splitFile(fileParse[1])
    return gunzippedParse[1]
  else:
    return fileParse[1]


proc format_dna*(seq: string, format_width: int): string =
  if format_width == 0:
    return seq
  for i in countup(0, seq.len - 1, format_width):
    if (seq.len - i <= format_width):
      result &= seq[i..seq.len - 1]
    else:
      result &= seq[i..i + format_width - 1] & "\n"


proc count_gc*(s: string): int =
  let upper_seq = toUpperAscii(s)
  for c in upper_seq:
    if c == 'G' or c == 'C':
      result += 1


proc count_all*(s: string): nucleoCount =
  let upper_seq = toUpperAscii(s)
  for c in upper_seq:
    if c == 'A' or c == 'T' or c == 'U':
      result.at += 1
    elif c == 'G' or c == 'C':
      result.gc += 1
    elif c == 'N':
      result.n += 1
    result.tot = result.at + result.gc


proc get_gc*(s: string): float =
  var
    gc_count = 0
    at_count = 0
    upper_seq = toUpperAscii(s)
  for c in upper_seq:
    if c == 'G' or c == 'C':
      gc_count += 1
    elif c == 'A' or c == 'T' or c == 'U':
      at_count += 1
  return float(gc_count) / float(gc_count + at_count)


proc print_seq*(record: FQRecord, outputFile: File, rename = "") =
  var
    name = record.name
    seqstring: string

  if len(rename) > 0:
    name = rename
  if not stripComments and len(record.comment) > 0:
    name.add(" " & record.comment)

  if len(record.quality) > 0 and (len(record.sequence) != len(record.quality)):
    stderr.writeLine("Sequence <", record.name, ">: quality and sequence length mismatch.")
    return

  if len(record.quality) > 0 and forceFasta == false:
    seqString = "@" & name & "\n" & record.sequence & "\n+\n" & record.quality
  elif forceFastq == true:
    seqString = "@" & name & "\n" & record.sequence & "\n+\n" & repeat(qualToChar(defaultQual), len(record.sequence))
  else:
    seqString = ">" & name & "\n" & record.sequence

  if outputFile == nil:
    echo seqString
  else:
    outputFile.writeLine(seqstring)


proc main_helper*(main_func: var seq[string] -> int) =
  var args: seq[string] = commandLineParams()
  when defined(windows):
    try:
      let exitStatus = main_func(args)
      quit(exitStatus)
    except IOError:
      quit(0)
    except Exception:
      stderr.writeLine(getCurrentExceptionMsg())
      quit(2)
  else:
    signal(SIG_PIPE, cast[typeof(SIG_IGN)](proc(signal: cint) =
      if debug:
        stderr.write("SeqFu-debug: handled sigpipe\n")
      quit(0)
    ))

    type EKeyboardInterrupt = object of CatchableError
    proc handler() {.noconv.} =
      try:
        if getEnv("SEQFU_QUIET") == "" or debug:
          stderr.writeLine("[Quitting on Ctrl-C]")
        quit(1)
      except Exception as e:
        if debug:
          stderr.writeLine("SeqFu-debug: aborted quit: ", e.msg)
        quit(1)

    setControlCHook(handler)

    try:
      let exitStatus = main_func(args)
      if debug:
        stderr.writeLine("SeqFu-debug: Exiting ", exitStatus)
      quit(exitStatus)
    except EKeyboardInterrupt:
      if debug:
        stderr.writeLine("SeqFu-debug: Keyboard Ctrl-C")
      quit(1)
    except IOError:
      if debug:
        stderr.writeLine("SeqFu-debug: IOError")
      quit(1)
    except Exception:
      stderr.writeLine(getCurrentExceptionMsg())
      quit(2)
