#!/usr/bin/env python3
"""Write a three-isolate synthetic panel for the whole dna_methylation_calling workflow.

Usage: make_zero_site_panel.py OUTDIR

Planted truth:
  isoA, isoB  6mA on every GATC (both strands), nothing elsewhere
  isoZ        sequenced just as well, but nothing methylated: the zero-site case
  group_01    carried by isoA and isoB only, so it must be NA (not 0) for isoZ

Per isolate: a modBAM stand-in (unaligned SAM, which samtools reads by content),
its assembly, and GFF3 / FNA / FAA. Plus one gene_presence_absence.csv, so the
test needs no Panaroo, and inputs.json. Seeded, so every run writes the same data.
"""
import json
import os
import random
import sys

GENOME_LEN = 60000
READ_LEN = 3000
DEPTH = 40
GENE_STEP, GENE_LEN = 2000, 1500
ISOLATES = {"isoA": True, "isoB": True, "isoZ": False}  # name -> methylates GATC
COMP = str.maketrans("ACGT", "TGCA")


def mod_tags(read, methylated, rng):
    """MM/ML for every A (6mA) and every C (5mC, 4mC) of the read as sequenced.

    GATC is its own reverse complement, so testing the read's own context marks
    both genomic strands without knowing which one the read came from. The two
    probability ranges mirror each other, so modkit's estimated confidence
    threshold does not discard one class wholesale.
    """
    a_probs = []
    for i, base in enumerate(read):
        if base != "A":
            continue
        in_gatc = i > 0 and read[i - 1:i + 3] == "GATC"
        a_probs.append(rng.randint(235, 255) if methylated and in_gatc else rng.randint(0, 20))
    n_c = read.count("C")
    mm = ""
    ml = []
    for prefix, probs in (("A+a.", a_probs),
                          ("C+m.", [rng.randint(0, 8) for _ in range(n_c)]),
                          ("C+21839.", [rng.randint(0, 8) for _ in range(n_c)])):
        mm += prefix + ",0" * len(probs) + ";"
        ml += probs
    return "MM:Z:%s\tML:B:C,%s\tMN:i:%d" % (mm, ",".join(map(str, ml)), len(read))


def main(out):
    os.makedirs(out, exist_ok=True)
    rng = random.Random(20261203)
    arrays = {k: [] for k in ("modbams", "assemblies", "annotation_gff3s",
                              "annotation_faas", "annotation_fnas")}
    starts = list(range(500, GENOME_LEN - GENE_LEN, GENE_STEP))

    for name, methylated in ISOLATES.items():
        genome = "".join(rng.choice("ACGT") for _ in range(GENOME_LEN))
        path = {ext: os.path.abspath(os.path.join(out, "%s.%s" % (name, ext)))
                for ext in ("bam", "fasta", "gff3", "faa", "fna")}

        for ext in ("fasta", "fna"):
            with open(path[ext], "w") as fh:
                fh.write(">contig_1\n%s\n" % genome)

        with open(path["gff3"], "w") as gff, open(path["faa"], "w") as faa:
            gff.write("##gff-version 3\n##sequence-region contig_1 1 %d\n" % GENOME_LEN)
            for n, start in enumerate(starts, 1):
                if n == 1 and name == "isoZ":
                    continue
                tag = "%s_%05d" % (name, n)
                gff.write("contig_1\tsynthetic\tCDS\t%d\t%d\t.\t%s\t0\tID=%s;locus_tag=%s;product=protein %d\n"
                          % (start + 1, start + GENE_LEN, "+" if n % 2 else "-", tag, tag, n))
                faa.write(">%s\nMKT\n" % tag)

        # Evenly spaced starts, wrapped so the ends are not thinly covered, and
        # alternating strands so every position has depth on both.
        n_reads = GENOME_LEN * DEPTH // READ_LEN
        with open(path["bam"], "w") as sam:
            sam.write("@HD\tVN:1.6\tSO:unknown\n")
            for i in range(n_reads):
                pos = (i * GENOME_LEN) // n_reads
                pos = min(max(pos - READ_LEN // 2, 0), GENOME_LEN - READ_LEN)
                read = genome[pos:pos + READ_LEN]
                if i % 2:
                    read = read.translate(COMP)[::-1]
                sam.write("%s_r%d\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\t%s\n"
                          % (name, i, read, "I" * len(read), mod_tags(read, methylated, rng)))

        for key, ext in zip(arrays, ("bam", "fasta", "gff3", "faa", "fna")):
            arrays[key].append(path[ext])

    gpa = os.path.abspath(os.path.join(out, "gene_presence_absence.csv"))
    with open(gpa, "w") as fh:
        fh.write("Gene,Non-unique Gene name,Annotation," + ",".join(ISOLATES) + "\n")
        for n in range(1, len(starts) + 1):
            cells = ["" if n == 1 and s == "isoZ" else "%s_%05d" % (s, n) for s in ISOLATES]
            fh.write("group_%02d,,protein %d,%s\n" % (n, n, ",".join(cells)))

    inputs = {"dna_methylation_calling.%s" % k: v for k, v in arrays.items()}
    inputs["dna_methylation_calling.sample_names"] = list(ISOLATES)
    inputs["dna_methylation_calling.gene_presence_absence"] = gpa
    inputs["dna_methylation_calling.run_pangenome"] = False
    with open(os.path.join(out, "inputs.json"), "w") as fh:
        json.dump(inputs, fh, indent=2)


if __name__ == "__main__":
    main(sys.argv[1])
