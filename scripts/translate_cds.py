#!/usr/bin/env python3
"""Translate TransDecoder CDS features into a protein FASTA (subset rebuild of
MAD.fasta.transdecoder.pep). 2026-12-20.

usage: translate_cds.py <cds.tsv> <transcripts.fasta> > out.pep
cds.tsv columns: transcript, start (1-based), end, strand, phase, orf_id
TransDecoder ORFs on assembled transcripts are single-exon, so one CDS row per ORF.
Standard genetic code; stop codons are written as '*', as TransDecoder does.
"""
import sys

BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k]
         for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def translate(nt):
    nt = nt.upper()
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def main(cds_tsv, tx_fasta):
    tx = read_fasta(tx_fasta)
    seen, missing = set(), 0
    with open(cds_tsv) as fh:
        for line in fh:
            t, start, end, strand, phase, orf = line.rstrip("\n").split("\t")
            if orf in seen:
                sys.exit(f"ORF {orf} has more than one CDS row; multi-exon CDS not handled")
            seen.add(orf)
            if t not in tx:
                missing += 1
                continue
            nt = tx[t][int(start) - 1:int(end)]
            if strand == "-":
                nt = nt.translate(COMP)[::-1]
            nt = nt[int(phase) if phase.isdigit() else 0:]
            pep = translate(nt)
            sys.stdout.write(f">{orf}\n")
            for i in range(0, len(pep), 60):
                sys.stdout.write(pep[i:i + 60] + "\n")
    sys.stderr.write(f"translated {len(seen) - missing} ORFs; parent transcript missing for {missing}\n")


if __name__ == "__main__":
    main(*sys.argv[1:3])
