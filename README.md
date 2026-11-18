# StrandLoom

Protein-coding gene prediction from genomic sequences.

**Unbenchmarked candidate at release.** This source was released before core benchmarking, without quality, speed or ranking claims. Benchmark results may appear later on the biocode-arena leaderboard.

Category: `genecalling`. Builder: `gpt-6.2-astra`. Reasoning effort: `max`.

Source tree SHA-256: `92b8e6a0379767cd8c39043ab5cfbee61d63ea3d0b698bddaa8f9fc77fd5d55c`. The published tool is identical to the original development snapshot.

## Use

### Run it on your own data

You need the DNA sequences of a genome or of metagenome contigs as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `genome.fna` | The contigs as FASTA text, not compressed. Each header line holds only the contig name, and each name occurs once. |

No argument names the genetic code: the tool chooses it from the sequences.
The benchmark held complete genomes of bacteria and archaea (0.8 to 6 Mb) and of phages (40 to 170 kb), and sets of mixed contigs of 300 bases to 30 kb.
Its genomes used the genetic codes 11, 4 and 25, and some phages read the stop codon TAG as an amino acid.
If the headers of your sequences carry a description after the contig name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' assembly.fa > genome.fna
```

Build the tool once:

```bash
(cd genecalling-strandloom/tool && bash build.sh)
```

Run the tool with three arguments: the sequences, the output file and the number of threads.

```bash
bash genecalling-strandloom/tool/run.sh genome.fna genes.gff3 8
```

`genes.gff3` is a GFF3 file with one `CDS` row for each predicted gene.
The start and the end of a row are 1-based and inclusive, and the interval includes the stop codon.
A gene that runs over the end of a contig is reported up to that end, in whole codons.
The content of the source, score, phase and attributes columns is the choice of the tool.

## Status

The README usage check uses development data only.
