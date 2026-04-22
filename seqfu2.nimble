# Package
version       = "2.0.0"
author        = "Andrea Telatin"
description   = "SeqFu command-line tools"
license       = "MIT"

# Dependencies
requires "nim >= 2.0", "regex >= 0.23", "checksums", "docopt#v0.7.1", "terminaltables", 
        "readfx#head",
        "iterutils", "argparse",  "zip", "datamancer >= 0.3",
        "illwill#v0.2.0", "colorize",
        "taskpools >= 0.1.0", "malebolgia >= 1.3.2",
        "tableview >= 0.5.0", "lesster >= 0.3.0"

srcDir = "src"
binDir = "bin" 
namedBin = {
    "main":   "seqfu",
}.toTable()

task test, "Build seqfu and run integration tests":
  exec "nimble build -y"
  exec "bash tests/run.sh"
