# Grayling 0.1.0

## Algorithm

Grayling is an original CPU-only assembler with two small paths selected from the manifest read technology.

For Illumina reads it builds a canonical 31-mer de Bruijn graph. Reads are streamed directly from FASTQ or FASTQ.GZ, bases below Q15 split k-mers, two bit filters suppress most singleton error k-mers, and surviving canonical 31-mers are counted in an open-addressed table. Unitigs are emitted by walking maximal non-branching graph paths; tips and most low-frequency sequencing errors fall below the 500 bp output threshold.

For HiFi and ONT reads in this first version, Grayling emits a greedy one-pass tiling of long reads. Each read is sketched with sparse canonical 17-mers; a read is written only when fewer than about half of its sketch elements have already appeared in accepted reads. This preserves long, read-supported sequence while reducing the duplication penalty from simply returning every read. No GPU code is used.

## Workflow

Inputs are the benchmark manifest, one or more FASTQ or FASTQ.GZ files listed relative to that manifest, an output FASTA path and a thread count accepted by `run.sh`.

`run.sh` locates the submission directory, compiles `assembler.cpp` through `build.sh` if the `build/grayling` binary is absent, and then runs:

```sh
build/grayling <manifest.tsv> <out.fa> <threads>
```

The executable parses the manifest, opens `.gz` inputs through `gzip -dc`, streams reads through either `ShortAssembler` or `LongSelector`, and writes FASTA contigs of at least 500 bp to the requested output path.

Actual source files:

- `assembler.cpp`: FASTQ streaming, manifest parsing, k-mer encoding, the Illumina de Bruijn graph, and the long-read sketch filter.
- `build.sh`: C++17 build command.
- `run.sh`: benchmark entry point.
- `tool.json`: software name and CPU DNA execution profiles for Illumina, HiFi and ONT reads.

## References

The implementation follows the standard de Bruijn graph and unitigging idea for short-read assembly and minimizer-style sparse k-mer sketches for long-read redundancy filtering. No existing assembler or assembly-evaluation source code was used.

## Development results

Commands run on the supplied development data:

```sh
chmod +x assemble/run.sh assemble/build.sh
assemble/build.sh
/usr/bin/time -v assemble/run.sh ../dev/mini/manifest.tsv mini.grayling.fa 8
awk 'BEGIN{l=0;n=0;s=0} /^>/{if(n>0){print l}; n++; l=0; next} {l+=length($0)} END{if(n>0) print l}' mini.grayling.fa | sort -nr | awk '{a[NR]=$1; s+=$1} END{half=s/2; c=0; for(i=1;i<=NR;i++){c+=a[i]; if(!n50 && c>=half)n50=a[i]} print "contigs",NR,"bases",s,"n50",n50,"max",a[1]}'
```

The final mini run reported `solid_kmers 26301022` and `contigs 8426` on stderr. `/usr/bin/time -v` measured 1:51.61 wall-clock seconds, 112.62 user CPU seconds, 3.59 system CPU seconds and 3,612,544 KiB maximum resident set size. The FASTA length check measured 8,426 contigs, 25,427,727 assembled bases, N50 60,000 bp and maximum contig 60,000 bp.

Official reference-based quality was not measured because the official assessment stack is not installed in the sandbox.

## Limits

Grayling uses only one CPU thread in this version even though it accepts the benchmark thread-count argument.

Illumina assembly uses one fixed `k=31`, no paired-end distance model, no multi-k iteration, no bubble popping beyond the Q15 k-mer split and singleton filter, and no coverage normalization. The in-memory k-mer table is capped to avoid exhausting the 16 GiB development limit; on extremely large or noisy samples it may stop counting new 31-mers once the table is full and will then assemble the prefix that was counted.

The HiFi and ONT mode does not compute overlaps or consensus. It returns a nonredundant subset of raw reads, so base errors and read-length contiguity directly limit those profiles.
