"""Convert coding DNA to mRNA and translate it into protein."""

AMINO_ACID_CODONS = {
    "Phe (F)": "UUU UUC",
    "Leu (L)": "UUA UUG CUU CUC CUA CUG",
    "Ile (I)": "AUU AUC AUA",
    "Met (M)": "AUG",
    "Val (V)": "GUU GUC GUA GUG",
    "Ser (S)": "UCU UCC UCA UCG AGU AGC",
    "Pro (P)": "CCU CCC CCA CCG",
    "Thr (T)": "ACU ACC ACA ACG",
    "Ala (A)": "GCU GCC GCA GCG",
    "Tyr (Y)": "UAU UAC",
    "His (H)": "CAU CAC",
    "Gln (Q)": "CAA CAG",
    "Asn (N)": "AAU AAC",
    "Lys (K)": "AAA AAG",
    "Asp (D)": "GAU GAC",
    "Glu (E)": "GAA GAG",
    "Cys (C)": "UGU UGC",
    "Trp (W)": "UGG",
    "Arg (R)": "CGU CGC CGA CGG AGA AGG",
    "Gly (G)": "GGU GGC GGA GGG",
    "STOP": "UAA UAG UGA",
}

# Standard genetic code: codon -> amino acid (64 entries)
CODON_TABLE = {
    codon: amino_acid
    for amino_acid, codons in AMINO_ACID_CODONS.items()
    for codon in codons.split()
}


def validate(dna):
    """Raise ValueError if the coding DNA is not usable."""
    if not dna:
        raise ValueError("the sequence is empty")
    invalid = sorted(set(dna) - set("ATGC"))
    if invalid:
        raise ValueError(f"invalid characters: {', '.join(invalid)}")
    if len(dna) % 3 != 0:
        raise ValueError(f"length {len(dna)} is not divisible by three")


def transcribe(dna):
    """Coding DNA -> mRNA (T becomes U)."""
    return dna.replace("T", "U")


def translate(mrna):
    """Return (codon, amino acid) pairs, ending at the first stop codon."""
    pairs = []
    for i in range(0, len(mrna), 3):
        codon = mrna[i:i + 3]
        pairs.append((codon, CODON_TABLE[codon]))
        if CODON_TABLE[codon] == "STOP":
            break
    return pairs


def show(sequence):
    dna = "".join(sequence.split()).upper()
    print(f"\nCoding DNA : {dna}")
    try:
        validate(dna)
    except ValueError as error:
        print(f"Error: {error}")
        return

    mrna = transcribe(dna)
    pairs = translate(mrna)
    print(f"mRNA       : {mrna}")
    for codon, amino_acid in pairs:
        print(f"  {codon} -> {amino_acid}")

    # One-letter code is the character inside the brackets
    protein = "".join(aa[-2] for _, aa in pairs if aa != "STOP")
    print(f"Protein    : {protein or '(none)'}")


def main():
    for sample in ["ATGGCCATTGTATAA", "atgaaatgggggtag", "ATGTTTTGAGGC", "ATGGC"]:
        show(sample)

    user_sequence = input("\nEnter your own coding DNA (or press Enter to quit): ")
    if user_sequence.strip():
        show(user_sequence)


if __name__ == "__main__":
    main()
