"""
Lot 1 — Analyse de granularité : découpage en k-mers.

Un k-mer est une sous-chaîne de longueur k extraite d'un read. En faisant
glisser une fenêtre de taille k sur un read de longueur L, on obtient L-k+1
k-mers.

Le *spectre de k-mers* (comptage de chaque k-mer distinct) est la brique de base
de l'assemblage. Son histogramme de fréquence ("frequency of frequencies")
permet d'identifier le taux d'erreur :

    - Les k-mers issus d'erreurs de séquençage apparaissent très peu (pic à
      gauche, faible multiplicité) -> à filtrer.
    - Les k-mers réels ("solides") forment une cloche centrée sur la couverture
      moyenne du génome.

Le seuil qui sépare les deux populations est le `seuil_solidite`.
"""

from __future__ import annotations

from collections import Counter
from typing import Dict, Iterable, Iterator, List, Tuple

BASES = ("A", "C", "G", "T")


def decouper_en_kmers(sequence: str, k: int) -> Iterator[str]:
    """Génère les k-mers d'une séquence par fenêtre glissante."""
    if k <= 0:
        raise ValueError("k doit être strictement positif")
    for i in range(len(sequence) - k + 1):
        yield sequence[i : i + k]


def kmer_valide(kmer: str) -> bool:
    """Un k-mer est valide s'il ne contient que A/C/G/T (on rejette les 'N')."""
    return all(b in BASES for b in kmer)


def compter_kmers(
    sequences: Iterable[str], k: int, ignorer_invalides: bool = True
) -> Counter:
    """
    Construit le spectre de k-mers : Counter{kmer -> nombre d'occurrences}.

    C'est la structure "dictionnaire standard" servant de point de comparaison
    mémoire face au Filtre de Bloom (cf. Lot 3 / analyse de scalabilité).
    """
    spectre: Counter = Counter()
    for seq in sequences:
        for kmer in decouper_en_kmers(seq, k):
            if ignorer_invalides and not kmer_valide(kmer):
                continue
            spectre[kmer] += 1
    return spectre


def histogramme_frequences(spectre: Counter) -> Dict[int, int]:
    """
    "Frequency of frequencies" : pour chaque multiplicité m, combien de k-mers
    distincts apparaissent exactement m fois.

    Renvoie {multiplicité -> nombre de k-mers distincts}, trié par multiplicité.
    """
    hist: Counter = Counter()
    for occurrences in spectre.values():
        hist[occurrences] += 1
    return dict(sorted(hist.items()))


def kmers_solides(spectre: Counter, seuil_solidite: int) -> List[str]:
    """
    Renvoie les k-mers "solides" : ceux dont la multiplicité >= seuil_solidite.
    Ce sont ceux que l'on insérera dans le Filtre de Bloom (Lot 3).
    """
    return [kmer for kmer, n in spectre.items() if n >= seuil_solidite]


def suggerer_seuil_solidite(spectre: Counter) -> int:
    """
    Propose un seuil = la "vallée" de l'histogramme séparant le pic d'erreurs
    (faibles multiplicités) du pic de couverture réelle.

    Méthode robuste à la forte couverture :
      1. on estime le pic de couverture comme la multiplicité de plus grand
         effectif PARMI celles >= multiplicité moyenne (le pic d'erreurs, collé
         aux faibles multiplicités, est ainsi écarté) ;
      2. la vallée = multiplicité de plus faible effectif dans [1, pic].
    À défaut (données trop petites), on renvoie 2.
    """
    hist = histogramme_frequences(spectre)
    multiplicites = sorted(hist.keys())
    if len(multiplicites) < 3 or max(multiplicites) < 5:
        return 2

    # Multiplicité moyenne (par k-mer distinct) : tirée vers le haut par les
    # vrais k-mers très couverts -> sépare erreurs et couverture réelle.
    total_instances = sum(m * c for m, c in hist.items())
    total_distincts = sum(hist.values())
    moyenne = total_instances / total_distincts

    # 1. Pic de couverture = mode dans la zone des multiplicités >= moyenne.
    zone_haute = [m for m in multiplicites if m >= moyenne]
    if not zone_haute:
        return 2
    pic = max(zone_haute, key=lambda m: hist[m])

    # 2. Vallée = minimum d'effectif sur [1, pic].
    avant_pic = [m for m in multiplicites if m <= pic]
    vallee = min(avant_pic, key=lambda m: hist[m])
    return max(2, vallee)


def statistiques_spectre(spectre: Counter) -> dict:
    total = sum(spectre.values())
    distincts = len(spectre)
    uniques = sum(1 for n in spectre.values() if n == 1)
    return {
        "kmers_total": total,
        "kmers_distincts": distincts,
        "kmers_uniques": uniques,  # bons candidats "erreurs"
        "ratio_uniques": (uniques / distincts) if distincts else 0.0,
    }


def reverse_complement(kmer: str) -> str:
    """Complément inverse d'un k-mer (utile pour la canonisation, optionnel)."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    return "".join(comp[b] for b in reversed(kmer))


def kmer_canonique(kmer: str) -> str:
    """
    Forme canonique = min lexicographique entre le k-mer et son complément
    inverse. Permet de traiter les deux brins de l'ADN comme un seul.
    """
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc
