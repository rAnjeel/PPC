"""
Lot 1 — Module d'ingestion et de qualité.

Prise en charge des fichiers FASTQ (séquences brutes + scores de qualité) et
conversion *sélective* en FASTA : on ne conserve que les reads dont la qualité
moyenne dépasse un seuil, afin de limiter le taux d'erreur en amont du pipeline.

Rappel du format FASTQ (4 lignes par read) :
    @identifiant
    SEQUENCE (A/C/G/T/N)
    +
    SCORES (un caractère ASCII par base)

Encodage des qualités : Phred+33 (standard Illumina/Sanger moderne).
    Q = ord(caractère) - 33
    Q est lié à la probabilité d'erreur p :  Q = -10 * log10(p)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Iterator, List, TextIO


PHRED_OFFSET = 33  # Phred+33


@dataclass
class Read:
    """Un read de séquençage : identifiant, séquence et qualités décodées."""

    identifiant: str
    sequence: str
    qualites: List[int]  # scores Phred (entiers), un par base

    @property
    def longueur(self) -> int:
        return len(self.sequence)

    @property
    def qualite_moyenne(self) -> float:
        if not self.qualites:
            return 0.0
        return sum(self.qualites) / len(self.qualites)

    def proba_erreur_moyenne(self) -> float:
        """Probabilité d'erreur moyenne estimée à partir des scores Phred."""
        if not self.qualites:
            return 0.0
        return sum(phred_vers_proba(q) for q in self.qualites) / len(self.qualites)


def phred_vers_proba(q: int) -> float:
    """Convertit un score Phred en probabilité d'erreur :  p = 10^(-Q/10)."""
    return 10.0 ** (-q / 10.0)


def decoder_qualites(ligne_qualite: str) -> List[int]:
    """Décode une ligne de qualité ASCII (Phred+33) en liste d'entiers."""
    return [ord(c) - PHRED_OFFSET for c in ligne_qualite.strip()]


def parser_fastq(flux: TextIO) -> Iterator[Read]:
    """
    Parse un flux FASTQ et produit les `Read` un par un (générateur paresseux,
    adapté aux fichiers de plusieurs millions de reads — empreinte mémoire O(1)).

    Lève ValueError si le format est incohérent (longueur seq != longueur qual).
    """
    while True:
        ligne_id = flux.readline()
        if not ligne_id:
            return  # fin de fichier
        ligne_id = ligne_id.rstrip("\n")
        if ligne_id == "":
            continue  # on tolère les lignes vides entre records

        if not ligne_id.startswith("@"):
            raise ValueError(f"Ligne d'identifiant FASTQ invalide : {ligne_id!r}")

        sequence = flux.readline().rstrip("\n")
        separateur = flux.readline().rstrip("\n")
        ligne_qual = flux.readline().rstrip("\n")

        if not separateur.startswith("+"):
            raise ValueError(f"Séparateur '+' attendu, obtenu : {separateur!r}")
        if len(sequence) != len(ligne_qual):
            raise ValueError(
                f"Incohérence pour {ligne_id} : "
                f"len(seq)={len(sequence)} != len(qual)={len(ligne_qual)}"
            )

        yield Read(
            identifiant=ligne_id[1:],
            sequence=sequence.upper(),
            qualites=decoder_qualites(ligne_qual),
        )


def charger_fastq(chemin: str) -> List[Read]:
    """Charge tout un fichier FASTQ en mémoire (pratique pour les Toy Datasets)."""
    with open(chemin, "r", encoding="utf-8") as f:
        return list(parser_fastq(f))


def filtrer_par_qualite(reads: Iterable[Read], seuil_qualite: float) -> List[Read]:
    """
    Conversion *sélective* : ne garde que les reads dont la qualité Phred moyenne
    est >= seuil_qualite. C'est l'étape qui réduit le taux d'erreur avant
    l'analyse en k-mers.
    """
    return [r for r in reads if r.qualite_moyenne >= seuil_qualite]


def reads_vers_fasta(reads: Iterable[Read]) -> str:
    """Sérialise une liste de reads au format FASTA (texte)."""
    morceaux = []
    for r in reads:
        morceaux.append(f">{r.identifiant}\n{r.sequence}\n")
    return "".join(morceaux)


def ecrire_fasta(reads: Iterable[Read], chemin: str) -> None:
    with open(chemin, "w", encoding="utf-8") as f:
        f.write(reads_vers_fasta(reads))


def statistiques_qualite(reads: List[Read]) -> dict:
    """Quelques statistiques globales utiles pour le rapport / l'affichage."""
    if not reads:
        return {
            "nb_reads": 0,
            "longueur_moyenne": 0.0,
            "qualite_moyenne": 0.0,
            "proba_erreur_moyenne": 0.0,
        }
    n = len(reads)
    return {
        "nb_reads": n,
        "longueur_moyenne": sum(r.longueur for r in reads) / n,
        "qualite_moyenne": sum(r.qualite_moyenne for r in reads) / n,
        "proba_erreur_moyenne": sum(r.proba_erreur_moyenne() for r in reads) / n,
    }
