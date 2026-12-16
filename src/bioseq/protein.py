"""Basic protein composition and average unmodified peptide mass."""
from collections import Counter

# Average free amino acid masses (Da); subtract water per peptide bond.
MASS=dict(zip("ACDEFGHIKLMNPQRSTVWY",(89.09,121.16,133.10,147.13,165.19,75.07,155.16,131.17,146.19,131.17,149.21,132.12,115.13,146.15,174.20,105.09,119.12,117.15,204.23,181.19)))

def analyze_protein(sequence: str) -> dict:
    seq=''.join(sequence.split()).upper()
    if not seq or set(seq)-MASS.keys():
        raise ValueError("Provide a nonempty sequence of standard amino acids")
    counts=Counter(seq)
    return {"length":len(seq),"composition":dict(sorted(counts.items())),
            "average_mass_da":round(sum(MASS[a]*n for a,n in counts.items())-18.01528*(len(seq)-1),3)}
