# seqfu primers

`seqfu primers` trims amplicon primers using a primer-first interface:
you provide forward and reverse primers once, and SeqFu derives reverse
complements internally.

## Quick start

Paired-end:

```bash
seqfu primers \
  -f CCTACGGGNGGCWGCAG \
  -r GACTACHVGGGTATCTAATCC \
  -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz \
  -o trimmed_R1.fastq.gz -O trimmed_R2.fastq.gz
```

Single-end:

```bash
seqfu primers \
  -f CCTACGGGNGGCWGCAG \
  -r GACTACHVGGGTATCTAATCC \
  input.fastq.gz > trimmed.fastq
```

## How primer mapping works

Given `--fwd-primer` and `--rev-primer`:

- R1 front uses forward primer
- R1 back uses reverse-complement(reverse primer)
- R2 front uses reverse primer
- R2 back uses reverse-complement(forward primer)

You can override any side with:

- `--r1-front`, `--r1-back`
- `--r2-front`, `--r2-back`

## Filtering defaults

- By default, untrimmed reads/pairs are discarded.
- By default, trimmed reads shorter than 15 bp are discarded (`--min-len 15`).
- Use `--keep-untrimmed` to keep reads without primer matches.
- In paired mode, `--pair-filter auto` defaults to `any` when both mates are configured.

## Performance tips

- Increase `--threads` to use parallel batch processing.
- Use gzip output (`.gz`) for compressed results.
- Increase `--batch-size` on fast storage for better throughput.
