from pathlib import Path

ROOT = Path(__file__).resolve().parent

def fasta(name):
    return "".join(
        line.strip()
        for line in (ROOT/name).read_text().splitlines()
        if not line.startswith(">")
    ).upper()

def reverse_complement(seq):
    return seq.translate(
        str.maketrans("ACGT","TGCA")
    )[::-1]

plus = fasta("HBB_GRCh38_plus.fasta")
minus = fasta("HBB_GRCh38_minus.fasta")
rna = fasta("NM_000518.5.fasta")
protein = fasta("NP_000509.1.fasta")

assert len(plus)==1608
assert reverse_complement(plus)==minus

# One-based inclusive coordinates.
# Exons in transcriptional order.
exons = [
    (5226930,5227071),
    (5226577,5226799),
    (5225464,5225726)
]

segments = []

for start,end in exons:
    segment = plus[start-5225464:end-5225464+1]
    segments.append(reverse_complement(segment))

transcript = "".join(segments)
assert transcript==rna

cds = transcript[50:494]
assert len(cds)==444
assert cds.startswith("ATG")
assert cds.endswith("TAA")

codons = [
    a+b+c
    for a in "TCAG"
    for b in "TCAG"
    for c in "TCAG"
]

amino_acids = (
    "FFLLSSSSYY**CC*W"
    "LLLLPPPPHHQQRRRR"
    "IIIMTTTTNNKKSSRR"
    "VVVVAAAADDEEGGGG"
)

code = dict(zip(codons,amino_acids))

translated = "".join(
    code[cds[i:i+3]]
    for i in range(0,len(cds),3)
)

assert translated[-1]=="*"
assert translated[:-1]==protein

print("Genomic interval:",len(plus),"bp")
print("Exon lengths:",[len(x) for x in segments])
print("Transcript:",len(transcript),"nt")
print("Coding sequence:",len(cds),"nt")
print("First six residues:",translated[:6])
print("Codons including stop:",len(translated))
print("Encoded protein:",len(protein),"aa")
print("PASS: exact reference agreement")
