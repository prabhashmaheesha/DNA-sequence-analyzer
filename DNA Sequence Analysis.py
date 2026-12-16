from Bio import SeqIO
from Bio.SeqUtils import gc_fraction, molecular_weight
import matplotlib.pyplot as plt

# 1. Read the DNA file
record = SeqIO.read("insulin.fasta", "fasta")
dna_seq = record.seq

print("Gene ID:", record.id)
print("Total DNA Length:", len(dna_seq), "bases")

# 2. Calculate GC Content (%) and Molecular Weight
gc_percent = round(gc_fraction(dna_seq) * 100, 2)
mw = round(molecular_weight(dna_seq, seq_type="DNA"), 2)
print("GC Content:", gc_percent, "%")
print("Molecular Weight:", mw, "Da")

# 3. Find Start Codon (ATG) and Translate DNA to Protein
start_pos = dna_seq.find("ATG")
coding_dna = dna_seq[start_pos:]
# Trim extra letters so length divides by 3
trim_len = len(coding_dna) - (len(coding_dna) % 3)
protein = coding_dna[:trim_len].translate(to_stop=True)

print("Protein Sequence:", protein)
print("Protein Length:", len(protein), "amino acids")

# 4. Count a specific DNA pattern (Motif)
ecoRI_site = "GAATTC"
print("EcoRI motif count:", dna_seq.count(ecoRI_site))

# 5. Create and save a simple base-count bar chart
bases = ["A", "T", "G", "C"]
counts = [dna_seq.count(b) for b in bases]

plt.bar(bases, counts, color=["green", "red", "blue", "orange"])
plt.title("Nucleotide Base Counts - Human Insulin")
plt.xlabel("DNA Base")
plt.ylabel("Count")
plt.savefig("dna_chart.png")
print("Chart saved as dna_chart.png!")