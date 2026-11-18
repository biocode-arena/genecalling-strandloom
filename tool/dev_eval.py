"""Reproduce the development measurements. The caller does not import this file."""

import argparse
from collections import Counter
from itertools import product
import importlib.util
import json
import math
import os
from pathlib import Path
import random
import shutil
import statistics
import subprocess
import sys
import tempfile
import time


def load_scorer(path):
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("strandloom_dev_score", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def clipped_genes(genes, b, e, reverse):
    features = []
    for gene in genes:
        left, right = max(gene.left, b + 1), min(gene.right, e)
        if left > right:
            continue
        kind, strand = gene.kind, gene.strand
        if kind != "ignore":
            if not b < gene.stop <= e:
                kind = "ignore"
            elif not b < gene.start <= e:
                kind = "cds5p" if right - left + 1 >= 90 else "ignore"
        left, right = left - b, right - b
        if reverse:
            left, right = e - b - right + 1, e - b - left + 1
            strand = "-" if strand == "+" else "+"
        features.append((left, right, strand, kind))
    return features


def fragment_data(source, target, score, seed):
    for label, low, high in (("short", 300, 1500), ("long", 1000, 16000)):
        rng = random.Random(seed)
        pieces = []
        for item in ("i01", "i02", "i03"):
            genome = score.read_genome(source / item / "genome.fna")
            genes = score.read_genes(source / item / "truth.tsv")
            for contig, dna in genome.items():
                local = [g for g in genes if g.contig == contig]
                b = 0
                while b < len(dna):
                    e = min(b + rng.randint(low, high), len(dna))
                    if e - b < 90:
                        break
                    reverse = rng.random() < 0.5
                    seq = dna[b:e]
                    if reverse:
                        seq = seq.translate(score.COMPLEMENT)[::-1]
                    features = clipped_genes(local, b, e, reverse)
                    pieces.append((seq, features))
                    b = e
        rng.shuffle(pieces)
        item_dir = target / label
        item_dir.mkdir(parents=True, exist_ok=True)
        with (item_dir / "genome.fna").open("w") as fa, (item_dir / "truth.tsv").open("w") as tr:
            print("contig", "left", "right", "strand", "kind", sep="\t", file=tr)
            for i, (seq, rows) in enumerate(pieces):
                name = f"x{i:05d}"
                print(">" + name, seq, sep="\n", file=fa)
                for row in rows:
                    print(name, *row, sep="\t", file=tr)


def window_data(source, target, score):
    for item in ("i01", "i02", "i03"):
        genome = score.read_genome(source / item / "genome.fna")
        name = max(genome, key=lambda k: len(genome[k]))
        seq = genome[name]
        genes = [g for g in score.read_genes(source / item / "truth.tsv") if g.contig == name]
        for b in range(0, len(seq), 37123):
            e = min(b + 37123, len(seq))
            if e - b < 16000:
                continue
            dest = target / f"{item}_{b:07d}"
            dest.mkdir(parents=True, exist_ok=True)
            (dest / "genome.fna").write_text(">window\n" + seq[b:e] + "\n")
            with (dest / "truth.tsv").open("w") as tr:
                print("contig", "left", "right", "strand", "kind", sep="\t", file=tr)
                for row in clipped_genes(genes, b, e, False):
                    print("window", *row, sep="\t", file=tr)


def amino_prior(source, score):
    codons = ["".join(x) for x in product("ACGT", repeat=3)]
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    table = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"
    terms = []
    for item in ("i01", "i02", "i03"):
        seq = score.read_genome(source / item / "genome.fna")
        counts = Counter()
        for g in score.read_genes(source / item / "truth.tsv"):
            if g.kind == "cds":
                dna = seq[g.contig][g.left-1:g.right]
                if g.strand == "-":
                    dna = dna.translate(score.COMPLEMENT)[::-1]
                counts.update(dna[i:i+3] for i in range(3, len(dna)-3, 3))
        bases = Counter("".join(seq.values()))
        gc = (bases["G"] + bases["C"]) / sum(bases.values())
        bg, observed = Counter(), Counter()
        # In the supplied calibration set the annotated internal TGA usage,
        # when abundant, represents tryptophan.
        sense_tga = counts["TGA"] > .001 * sum(counts.values())
        for codon, aa in zip(codons, table):
            if sense_tga and codon == "TGA":
                aa = "W"
            k = codon.count("G") + codon.count("C")
            bg[aa] += (gc/2)**k * ((1-gc)/2)**(3-k)
            observed[aa] += counts[codon]
        n = sum(observed.values())
        terms.append([math.log(observed[a]/n)-0.5*math.log(bg[a]) for a in alphabet])
    print(alphabet)
    print(",".join(f"{math.exp(statistics.mean(col)):.6f}" for col in zip(*terms)))


def timed_run(command, repeats):
    times = []
    for _ in range(repeats):
        start = time.perf_counter()
        subprocess.run(command, check=True)
        times.append(time.perf_counter() - start)
    # GNU time forks the measured process after loading its small executable.
    # This avoids charging the Python driver's inherited high-water RSS.
    rss = []
    timer = shutil.which("time")
    if timer:
        with tempfile.NamedTemporaryFile(dir=Path(command[2]).parent) as report:
            for _ in range(min(3, repeats)):
                subprocess.run([timer, "-f", "%M", "-o", report.name, *command], check=True)
                rss.append(int(Path(report.name).read_text()))
    return {
        "median_ms": round(1000 * statistics.median(times), 3),
        "max_rss_kib": max(rss) if rss else None,
    }


def evaluate(source, dest, score, entry, threads, repeats, report_code=False):
    for item in sorted(d.name for d in source.iterdir() if d.is_dir()):
        item_dir = dest / item
        item_dir.mkdir(parents=True, exist_ok=True)
        fasta = source / item / "genome.fna"
        gff = item_dir / "out.gff3"
        command = [entry, fasta, gff, str(threads)]
        result = timed_run(command, repeats)
        if report_code:
            # Each test window is its own single-contig item and model.
            diagnostic = subprocess.run(command, check=True, stderr=subprocess.PIPE, text=True,
                                        env=dict(os.environ, STRANDLOOM_TRACE="1"))
            choices = [line.split()[-1] for line in diagnostic.stderr.splitlines() if line.startswith("sense codon ")]
            result["sense_codon"] = choices[0] if choices else None
        sc = score.score_one(source, dest, source, item)
        genome = score.read_genome(fasta)
        pred = score.read_predictions(gff, {k: len(s) for k, s in genome.items()})
        if pred.n_invalid or len({g.key for g in pred.valid}) != len(pred.valid):
            raise ValueError(f"invalid or duplicate CDS coordinates in {item}")
        result.update(item=item, rows=len(pred.valid), bp=sum(map(len, genome.values())))
        for metric in ("f1", "precision", "recall", "start_acc", "wrong_end_rate", "shadow_rate", "orphan_rate"):
            result[metric] = round(getattr(sc, metric), 6)
        print(json.dumps(result), flush=True)
    print(json.dumps(score.score_run(source, dest, source, None)), flush=True)


def measure_scale(source, dest, fragments, score, entry, threads, repeats):
    inputs = dest / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    seq = next(iter(score.read_genome(source / "i01" / "genome.fna").values()))
    with (inputs / "chromosome.fna").open("w") as fa:
        print(">length_fixture", file=fa)
        for _ in range(8):
            for b in range(0, len(seq), 80):
                print(seq[b:b + 80], file=fa)
    for group in ("long", "short"):
        contigs = score.read_genome(fragments / group / "genome.fna")
        with (inputs / (group + ".fna")).open("w") as fa:
            for rep in range(6):
                for name, dna in contigs.items():
                    print(f">r{rep}_{name}", dna, sep="\n", file=fa)
    for fasta in sorted(inputs.glob("*.fna")):
        genome = score.read_genome(fasta)
        size = sum(map(len, genome.values()))
        for n in sorted({1, threads}):
            gff = dest / f"{fasta.stem}.{n}.gff3"
            result = timed_run([entry, fasta, gff, str(n)], repeats)
            result.update(fixture=fasta.stem, threads=n, bp=size)
            print(json.dumps(result), flush=True)


def boundary_fasta(source, target, score):
    genome = score.read_genome(source / "i02" / "genome.fna")
    seq = max(genome.values(), key=len)
    # Exercise whole-codon clipping, the 99 nt flanks in code inference,
    # local background bins, parallel tile boundaries, and ambiguity handling.
    lengths = (0, 1, 2, 3, 4, 5, 7, 89, 90, 91, 197, 198, 199, 204, 205, 206,
               207, 208, 511, 512, 513, 63998, 63999, 64000, 64001, 64002)
    with target.open("w") as out:
        for i, size in enumerate(lengths):
            print(f">edge.{i}  description\twith spaces", seq[400:400+size].lower(), sep="\r\n", file=out)
        print(">ambiguous\n" + seq[250:1450] + "N"*23 + seq[2100:3800] + "N"*24
              + seq[1250:3100] + "N"*100, file=out)
        print(">gaps\n" + "N"*30 + seq[250:4500] + "N"*24, file=out)
        print(">all-N\n" + "N"*300, file=out)


def verify(source, scratch, score, entry, threads, seed):
    fragments = scratch / "fragments"
    fragment_data(source, fragments, score, seed)
    boundary = scratch / "edge input.fna"
    boundary_fasta(source, boundary, score)
    inputs = sorted(source.glob("*/genome.fna")) + sorted(fragments.glob("*/genome.fna")) + [boundary]
    with tempfile.TemporaryDirectory(dir=scratch) as temporary:
        work = Path(temporary) / "other directory"
        work.mkdir()
        package = Path(temporary) / "caller package"
        shutil.copytree(entry.parent, package, ignore=shutil.ignore_patterns("strandloom", "__pycache__"))
        output = work / "test output.gff3"

        def call(fasta, n):
            subprocess.run([package / "run.sh", os.path.relpath(fasta, work), output.name, str(n)],
                           cwd=work, check=True)
            return output.read_bytes()

        cold = call(inputs[0], threads)
        subprocess.run([package / "build.sh"], cwd=work, check=True)
        for i, fasta in enumerate(inputs):
            single = call(fasta, 1)
            parallel = call(fasta, threads)
            if single != parallel or (i == 0 and cold != parallel):
                raise ValueError(f"inconsistent predictions for {fasta}")
            genome = score.read_genome(fasta)
            pred = score.read_predictions(output, {k: len(seq) for k, seq in genome.items()})
            if not pred.valid or pred.n_invalid or len({g.key for g in pred.valid}) != len(pred.valid):
                raise ValueError(f"invalid, empty or duplicate CDS output for {fasta}")
            for g in pred.valid:
                seq = genome[g.contig]
                if score.is_open_three_prime(g, seq):
                    continue
                if g.strand == "+":
                    end = seq[g.right-3:g.right]
                else:
                    end = seq[g.left-1:g.left+2].translate(score.COMPLEMENT)[::-1]
                if end not in score.STOP_CODONS:
                    raise ValueError(f"CDS lacks a terminal codon in {fasta}")
            label = fasta.name if fasta == boundary else fasta.parent.name
            print(f"{label}\t{len(pred.valid)} valid CDS rows", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("mini", "fragments", "windows", "scale", "prior", "verify"))
    parser.add_argument("data", type=Path, help="supplied dev/mini directory")
    parser.add_argument("scorer", type=Path, help="supplied score.py")
    parser.add_argument("scratch", type=Path, help="writable directory for measurements")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--seed", type=int, default=412)
    args = parser.parse_args()
    if min(args.threads, args.repeats) < 1:
        parser.error("threads and repeats must be positive")
    data, scratch = args.data.resolve(), args.scratch.resolve()
    score = load_scorer(args.scorer.resolve())
    entry = Path(__file__).resolve().with_name("run.sh")
    scratch.mkdir(parents=True, exist_ok=True)
    if args.mode == "prior":
        amino_prior(data, score)
    elif args.mode == "verify":
        verify(data, scratch, score, entry, args.threads, args.seed)
    elif args.mode == "windows":
        windows = scratch / "windows"
        window_data(data, windows, score)
        evaluate(windows, scratch / "predictions", score, entry, args.threads, args.repeats, report_code=True)
    elif args.mode == "mini":
        evaluate(data, scratch, score, entry, args.threads, args.repeats)
    else:
        fragments = scratch / "fragments"
        fragment_data(data, fragments, score, args.seed)
        if args.mode == "fragments":
            evaluate(fragments, scratch / "predictions", score, entry, args.threads, args.repeats)
        else:
            measure_scale(data, scratch, fragments, score, entry, args.threads, args.repeats)


if __name__ == "__main__":
    main()
