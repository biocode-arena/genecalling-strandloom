# StrandLoom 0.1.0

StrandLoom predicts CDS coordinates from genomic FASTA on the CPU. On the five supplied development items, the official scorer gave a mean stop-end F1 of **0.98747** and a mean start accuracy of **0.95683**. These items were used during development. The benchmark performs the independent comparison.

## Build and run

From the working directory, these commands build the C++17 source and call the first development genome. The output uses 1-based inclusive coordinates, includes the stop codon, and preserves the first word of each FASTA header.

```sh
mkdir -p checks
genecaller/build.sh
genecaller/run.sh ../dev/mini/i01/genome.fna checks/example.gff3 8
```

The two FASTA/GFF3 paths are relative to the invoking directory. The build writes its executable beside the source. The entry point also builds on first use if necessary. Inference uses the C++ standard library, POSIX threads and the input sequence. The thread argument limits parallel work across composition groups, contigs, reading frames and code-inference windows. All stages run on the CPU.

## Calling model

**Candidate intervals.** A backward scan in all six reading frames pairs each candidate start with its first in-frame stop under the inferred local code. ATG, GTG and TTG receive most of the start probability. CTG, ATT, ATC and ATA have small priors. Each frame can start or end at a contig boundary, trimmed to whole codons. The minimum lengths are 60 nt for complete candidates, 90 nt for candidates truncated at the 5′ end with a visible stop, and 45 nt for candidates open at the 3′ end. Runs of 24 or more ambiguous bases split a contig. Predictions retain their original coordinates. A 3′-truncated call is emitted only at a physical contig end.

**Initialization and coding score.** Long ORFs, initiator identity and a weak codon prior seed the first interval chain. The length bonus decreases where stops are rare. The prior contains 20 amino-acid preference coefficients fitted on the three supplied cellular development items. For each amino acid, its coefficient is the geometric mean across these items of its annotated frequency divided by the square root of its frequency under independent bases at that item's GC content. Counts exclude the initial and terminal codons and use the supplied code-4 interpretation for the development item with abundant internal TGA. At prediction time, the input GC sets the amino-acid prior and the synonymous GC odds. The development command below reproduces all 20 coefficients.

Each training round estimates the conditional probability of a codon given the preceding codon. Its three base probabilities use up to three, four and five preceding bases respectively. Sparse contexts borrow counts from shorter contexts. The 4,096 codon-pair counts receive 3,500 pseudocounts from the composition prior. The score compares the fit with genomic and intergenic sequence, with a local triplet correction over 3 kb. The model estimates between-gene variation in synonymous third-position GC. A second coding distribution admits atypical genes by tempering the coding log odds with a power of 0.24 and normalizing over sense codons. The caller refits coding, starts and spacing up to three times, stopping early when all selected coordinates stabilize.

**Start sites and overlaps.** Self-predicted initiators are contrasted with alternative in-frame starts nearby. An expectation-maximization fit aligns a six-base upstream motif with a 3–16 nt spacer and estimates the probability that a site is absent. A separate term scores flanking triplets from −39 to +14. When the data support a difference, closely coupled and free starts get separate profiles. Additional upstream four-base motifs must discriminate starts in the other half of the training calls. An interval dynamic program scores spacing and strand orientation and allows overlaps up to 125 nt. In small, strongly co-oriented gene sets a second pass considers more extensive overlaps and nested genes. It estimates the chance of an open shifted frame given the amino-acid classes in the primary CDS and the input's codon-pair frequencies. Initiation support and proximity to other genes also enter this score.

**Mixed contigs.** Each contig contributes a profile of 136 reverse-complement tetranucleotide classes. Weighted principal-component splits followed by likelihood reassignment partition the input when both children have at least 165 kb of evidence and improve the fit sufficiently. The caller fits up to 24 groups. Few contigs or little evidence give one pooled model. After decoding, in-frame codon usage can refine the group assignment of contigs up to 30 kb. Changed assignments are decoded again. Very short contigs borrow the group's coding and initiation statistics.

**Genetic code.** A standard-code pilot measures frame-specific coding support in 99 nt on each side of TAG and TGA, masking those two codons in the evidence. TAA and several ordinary sense codons supply input-specific controls. Excess pairs of nearby same-frame genes split by the candidate codon provide a second test. A two-state dynamic program in 2 kb windows allows regional reassignment, and short fragments can borrow their group's code. Codes 4 and 25 have the same termination rules for CDS coordinates. StrandLoom estimates how often a reassigned codon occurs in coding sequence and reports the boundaries.

Self-training and upstream-site discovery draw on work by Besemer and colleagues. Leaderless initiation and atypical genes motivate the alternate initiation and composition models. Proteomic evidence of TAG reassignment in phages motivates the local code test. The implementation and fitted parameters were developed here. [Besemer et al., 2001](https://doi.org/10.1093/nar/29.12.2607), [Lomsadze et al., 2018](https://doi.org/10.1101/gr.230615.117), [Peters et al., 2022](https://doi.org/10.1038/s41467-022-32979-6).

## Development results

A stop match requires the exact contig, strand and 3′ coordinate. Start accuracy uses matched complete genes. The mean weights each item equally. Wall times include process startup, FASTA input, training, decoding and GFF3 output after the build. Times are medians of 11 runs on the native items and five on the scale fixtures. Peak resident memory is the maximum of three separate GNU time measurements. The development environment exposed eight CPU cores and used g++ 15.3.0.

| Item | Matched / reference stops | Precision | Recall | Stop F1 | Start accuracy | 8-thread ms | Peak MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| i01, 669 kb cellular genome | 713 / 724 | 0.98345 | 0.98481 | 0.98413 | 0.95091 | 36.2 | 9.2 |
| i02, 656 kb cellular genome | 576 / 577 | 1.00000 | 0.99827 | 0.99913 | 0.94271 | 40.5 | 10.1 |
| i03, code-4 bacterium | 502 / 504 | 0.98625 | 0.99603 | 0.99112 | 0.94821 | 37.5 | 9.2 |
| i04, 40 kb phage | 52 / 56 | 1.00000 | 0.92857 | 0.96296 | 0.94231 | 12.0 | 7.2 |
| i05, 5 kb phage | 8 / 8 | 1.00000 | 1.00000 | 1.00000 | 1.00000 | 9.3 | 7.3 |
| **Mean** | | **0.99394** | **0.98154** | **0.98747** | **0.95683** | | |

Mean wrong-end, shadow and orphan rates were 0.00079, 0.00106 and 0.00421 respectively. All four missed stops on i04 were in CDSs that overlap a prediction by at least 123 nt. Three were fully nested. The small phage has only eight scored genes, so one additional match changes its score substantially.

For mixed-input checks, the three cellular development items were cut into fragments, randomly reverse-complemented and shuffled. Ground-truth coordinates were clipped independently for scoring. Each seed gives approximately 1.90 Mb per size class. For 1–16 kb fragments the two seeds gave F1 of 0.98745 and 0.98712, with start accuracy of 0.95199 and 0.94054. For 300–1,500 bp fragments F1 was 0.97794 and 0.98059, with start accuracy of 0.89941 and 0.91085. In 51 separate calls on mostly 37,123 bp cellular windows, mean F1 was 0.98533. The code test selected TGA as sense in all 16 code-4 windows and retained the standard code in all 35 others.

| Scale fixture made from development DNA | Bases | 1-thread ms | 8-thread ms | 1-thread peak MiB | 8-thread peak MiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| One sequence, eight copies of i01 in tandem | 5,351,688 | 597.2 | 226.0 | 34.8 | 40.3 |
| Six copies of the long-fragment mix | 11,428,572 | 1,217.0 | 282.0 | 30.7 | 36.5 |
| Six copies of the short-fragment mix | 11,428,572 | 1,329.0 | 421.0 | 38.6 | 48.9 |

The repeated sequences exercise input size and threading. They add no independent accuracy evidence. One and eight threads produced byte-identical GFF3 on all three fixtures, the five native items, both seed-412 mixes and a FASTA boundary check. A source-only copy also built and ran from a different working directory with spaces in its paths.

## Measured tradeoffs and limits

- The initial length-based caller with fixed standard code had mean F1 of 0.82140 and code-4 F1 of 0.43261. The first self-trained caller with code inference reached 0.95115 and 0.98519 respectively.
- In early development runs, composition grouping raised F1 on the long seed-412 mix from 0.80466 to 0.98691 and on the short mix from 0.85036 to 0.96447. The overlap pass recovered one additional stop on each phage. Calibrating its threshold for small gene sets recovered the final stop on i05.
- A fourth training pass gave the same five stop F1 scores as three passes in a development trial. A trial downstream stop-context feature reduced short-fragment F1 from 0.97752 to 0.97537. The released model uses three passes and the codon termination score.
- Development GC ranged from 24.6% to 48.4%. High-GC organisms, natural TAG-reassigned phages, code-25 organisms and experimentally verified starts lack direct development measurements. Detecting local code switches and resolving overlapping short CDSs remain sources of uncertainty. Relative accuracy and speed against the reference tools await the hidden benchmark.

## Reproducing the measurements

These commands were run from `work/`. The standalone Python driver uses the supplied scorer for evaluation and the supplied development DNA for every fixture. The window report also records the inferred sense codon from a separate diagnostic run. All generated data and measurements go under `checks/`. The prediction executable only receives a FASTA path, an output path and a thread count.

```sh
mkdir -p checks/final_reports
genecaller/build.sh
python genecaller/dev_eval.py prior ../dev/mini ../score.py checks/final-prior > checks/final_reports/prior.txt
python genecaller/dev_eval.py mini ../dev/mini ../score.py checks/final-mini --threads 8 --repeats 11 > checks/final_reports/mini.jsonl
python genecaller/dev_eval.py fragments ../dev/mini ../score.py checks/final-412 --seed 412 --threads 8 --repeats 7 > checks/final_reports/frag412.jsonl
python genecaller/dev_eval.py fragments ../dev/mini ../score.py checks/final-733 --seed 733 --threads 8 --repeats 7 > checks/final_reports/frag733.jsonl
python genecaller/dev_eval.py windows ../dev/mini ../score.py checks/final-windows --threads 8 --repeats 1 > checks/final_reports/windows.jsonl
python genecaller/dev_eval.py scale ../dev/mini ../score.py checks/final-scale --seed 412 --threads 8 --repeats 5 > checks/final_reports/scale.jsonl
```

The verification command builds in a temporary source-only copy and checks thread-count reproducibility, coordinate validity, terminal codons, ambiguous bases and FASTA boundaries. AddressSanitizer and UndefinedBehaviorSanitizer were also run on three of the fixtures.

```sh
python genecaller/dev_eval.py verify ../dev/mini ../score.py checks/final-verify --seed 412 --threads 8 > checks/final_reports/verify.txt
g++ -std=c++17 -O1 -g -pthread -fno-omit-frame-pointer -fsanitize=address,undefined -D_GLIBCXX_ASSERTIONS genecaller/caller.cpp -o checks/strandloom_san
checks/strandloom_san "checks/final-verify/edge input.fna" checks/sanitized.gff3 8
checks/strandloom_san ../dev/mini/i05/genome.fna checks/sanitized-i05.gff3 8
checks/strandloom_san checks/final-verify/fragments/short/genome.fna checks/sanitized-short.gff3 8
```
