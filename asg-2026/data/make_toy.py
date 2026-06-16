"""
Générateur de "Toy Dataset" pour valider l'assemblage (clause de recette).

À partir d'une séquence de référence connue, on simule un séquençage :
  - fragmentation en reads courts qui se chevauchent (couverture paramétrable) ;
  - introduction d'un taux d'erreur (substitutions ponctuelles) ;
  - écriture au format FASTQ avec des scores de qualité Phred réalistes.

Usage :
    python data/make_toy.py [--out fichier.fastq] [--reads N] [--erreur 0.01]

Le défaut produit ~10 000 reads avec 1 % d'erreur (conforme au cahier).
"""

from __future__ import annotations

import argparse
import random

# Référence connue : 400 pb, NON répétitive (tous les k-mers distincts pour
# k >= 15) afin que le graphe de de Bruijn soit linéaire et reconstructible à
# 100 % — condition de la clause de recette.
REFERENCE = (
    "AGACTTTCAAAGATATGCTGGGTAGAGGTCGAGGTTATTATTTGTTACCAATTCTCATTGTGTTTCGG"
    "AACTTGCGTTTTAGGTATGTCTTAGTGACTCTAAATACCAAGGCAGTCCTCGATCCGTTCCTAATAAG"
    "GAATGGTGATTCCCTGTCATACCAATCTACCCCCTGTTATGCGCGTTTGTCGTTAGACCAATGTCAGC"
    "GCAGCGGCAGATCAAGCAGGAGGCGGAATGTAAACAGAAGGTATGCTTAGGTGGATAGGGAGTGAGCA"
    "ACAAACGGATCGTTTCTCCCATGCCAAGTTGGCACAGGGAACTACCTGCGGCGGTTTGCCTCTAGTAC"
    "AGGGCAACGATTCAACTGGGACCGGGGCTCATTGCACGCCAAAGAGGCCCCAGTAATGGA"
)

BASES = "ACGT"


def muter(base: str, rng: random.Random) -> str:
    """Renvoie une base différente choisie au hasard (substitution)."""
    return rng.choice([b for b in BASES if b != base])


def qualite_pour(erreur: bool, rng: random.Random) -> str:
    """
    Score Phred+33. Une base correcte reçoit une bonne qualité (Q30-40),
    une base mutée une qualité plus faible (Q15-25) pour rester réaliste.
    """
    q = rng.randint(15, 25) if erreur else rng.randint(30, 40)
    return chr(q + 33)


def generer(
    reference: str,
    nb_reads: int,
    longueur_read: int,
    taux_erreur: float,
    graine: int,
) -> list[str]:
    """Produit les lignes d'un fichier FASTQ (4 lignes par read)."""
    rng = random.Random(graine)
    lignes: list[str] = []
    pos_max = len(reference) - longueur_read
    if pos_max < 0:
        raise ValueError("longueur_read plus grande que la référence")

    for i in range(nb_reads):
        debut = rng.randint(0, pos_max)
        fragment = reference[debut : debut + longueur_read]

        seq_chars: list[str] = []
        qual_chars: list[str] = []
        for base in fragment:
            est_erreur = rng.random() < taux_erreur
            seq_chars.append(muter(base, rng) if est_erreur else base)
            qual_chars.append(qualite_pour(est_erreur, rng))

        lignes.append(f"@read_{i}_pos{debut}")
        lignes.append("".join(seq_chars))
        lignes.append("+")
        lignes.append("".join(qual_chars))

    return lignes


def main() -> None:
    parser = argparse.ArgumentParser(description="Génère un Toy Dataset FASTQ.")
    parser.add_argument("--out", default="data/toy_dataset.fastq")
    parser.add_argument("--reads", type=int, default=10_000)
    parser.add_argument("--longueur", type=int, default=60)
    parser.add_argument("--erreur", type=float, default=0.01)
    parser.add_argument("--graine", type=int, default=42)
    args = parser.parse_args()

    lignes = generer(
        REFERENCE, args.reads, args.longueur, args.erreur, args.graine
    )
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(lignes) + "\n")

    print(f"{args.reads} reads écrits dans {args.out}")
    print(f"Référence ({len(REFERENCE)} pb) — taux d'erreur {args.erreur:.1%}")


if __name__ == "__main__":
    main()
