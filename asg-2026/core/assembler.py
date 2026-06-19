"""
Lot 3 — Moteur d'assemblage "Memory-Efficient" (approche Minia 2).

Principe : reconstruire des contigs SANS jamais matérialiser le graphe de de
Bruijn en mémoire. Le graphe est purement *conceptuel* :

    - Les nœuds sont les k-mers solides (insérés dans le Filtre de Bloom).
    - Une arête relie le k-mer u au k-mer v si v = u[1:] + base  (chevauchement
      de k-1 caractères, extension en 3').

Traversée "on-the-fly" :
    1. On part d'un k-mer de départ (seed).
    2. Pour avancer en 3', on génère les 4 extensions possibles
       (u[1:]+A, u[1:]+C, u[1:]+G, u[1:]+T).
    3. Chaque candidate est soumise au Filtre de Bloom (test d'appartenance).
       - 0 extension valide -> impasse, on arrête (fin de contig).
       - 1 extension valide -> on progresse, on ajoute la base au contig.
       - >= 2 extensions valides -> BIFURCATION (carrefour du graphe implicite) :
         on s'arrête et on marque l'embranchement.

Plusieurs contigs peuvent donc sortir d'un même jeu de k-mers. On répète la
traversée depuis les seeds non encore visités jusqu'à épuisement.

Note sur les faux positifs : comme le filtre peut valider une extension jamais
réellement observée, des "chemins fantômes" peuvent apparaître. On peut réduire
ce risque en ne partant que de seeds réellement solides et en limitant la
longueur des contigs (cf. analyse critique du rapport).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Set

from .bloom import FiltreDeBloom, comparer_a_dictionnaire
from .kmers import BASES, compter_kmers, kmers_solides


@dataclass
class Contig:
    sequence: str
    kmer_depart: str
    raison_arret: str  # "impasse" | "bifurcation" | "longueur_max" | "boucle"

    @property
    def longueur(self) -> int:
        return len(self.sequence)


@dataclass
class ResultatAssemblage:
    contigs: List[Contig] = field(default_factory=list)
    nb_kmers_solides: int = 0
    filtre_resume: dict = field(default_factory=dict)
    comparaison_memoire: dict = field(default_factory=dict)

    @property
    def contig_le_plus_long(self) -> Optional[Contig]:
        return max(self.contigs, key=lambda c: c.longueur, default=None)


def _successeurs(kmer: str) -> List[tuple[str, str]]:
    """4 k-mers successeurs possibles en 3' : (base ajoutée à droite, k-mer suivant)."""
    prefixe = kmer[1:]
    return [(b, prefixe + b) for b in BASES]


def _predecesseurs(kmer: str) -> List[tuple[str, str]]:
    """4 k-mers prédécesseurs possibles en 5' : (base ajoutée à gauche, k-mer précédent)."""
    suffixe = kmer[:-1]
    return [(b, b + suffixe) for b in BASES]


def _etendre_avant(
    seed: str, filtre: FiltreDeBloom, visites: Set[str], longueur_max: int
) -> tuple[str, str]:
    """Étend vers la droite (3'). Renvoie (bases ajoutées, raison d'arrêt)."""
    ajout: List[str] = []
    courant = seed
    while len(ajout) < longueur_max:
        valides = [(b, nxt) for b, nxt in _successeurs(courant) if nxt in filtre]
        if len(valides) == 0:
            return "".join(ajout), "impasse"
        if len(valides) >= 2:
            return "".join(ajout), "bifurcation"
        base, suivant = valides[0]
        if suivant in visites:
            return "".join(ajout), "boucle"
        visites.add(suivant)
        ajout.append(base)
        courant = suivant
    return "".join(ajout), "longueur_max"


def _etendre_arriere(
    seed: str, filtre: FiltreDeBloom, visites: Set[str], longueur_max: int
) -> tuple[str, str]:
    """Étend vers la gauche (5'). Renvoie (préfixe ajouté, raison d'arrêt)."""
    ajout: List[str] = []  # accumulé dans l'ordre 5'->seed (on inverse à la fin)
    courant = seed
    while len(ajout) < longueur_max:
        valides = [(b, prev) for b, prev in _predecesseurs(courant) if prev in filtre]
        if len(valides) == 0:
            return "".join(reversed(ajout)), "impasse"
        if len(valides) >= 2:
            return "".join(reversed(ajout)), "bifurcation"
        base, precedent = valides[0]
        if precedent in visites:
            return "".join(reversed(ajout)), "boucle"
        visites.add(precedent)
        ajout.append(base)
        courant = precedent
    return "".join(reversed(ajout)), "longueur_max"


def assembler(
    sequences: Iterable[str],
    k: int,
    seuil_solidite: int = 2,
    p_faux_positifs: float = 0.01,
    longueur_max: int = 100_000,
    longueur_contig_min: int = 0,
    m_bits: Optional[int] = None,
    k_hachages: Optional[int] = None,
) -> ResultatAssemblage:
    """
    Pipeline complet du Lot 3 :
      1. comptage des k-mers + sélection des "solides" ;
      2. insertion des solides dans un Filtre de Bloom dimensionné ;
      3. traversée on-the-fly depuis chaque seed non visité -> contigs.

    `longueur_contig_min` permet d'écarter les contigs trop courts (souvent des
    artéfacts de faux positifs ou de bruit).

    `m_bits`/`k_hachages` permettent de forcer manuellement les paramètres du
    Filtre de Bloom (au lieu du dimensionnement optimal déduit de
    `p_faux_positifs`) — utile pour l'analyse critique de l'impact de ces
    paramètres sur la qualité de l'assemblage (cahier des charges, Lot 3).
    """
    sequences = list(sequences)
    spectre = compter_kmers(sequences, k)
    solides = kmers_solides(spectre, seuil_solidite)

    if m_bits is not None and k_hachages is not None:
        filtre = FiltreDeBloom(m_bits=m_bits, k_hachages=k_hachages)
    else:
        filtre = FiltreDeBloom.depuis_capacite(len(solides), p_faux_positifs)
    filtre.inserer_plusieurs(solides)

    # Ensemble des seeds candidats. On ordonne pour un résultat déterministe.
    seeds = sorted(solides)
    visites: Set[str] = set()
    contigs: List[Contig] = []

    for seed in seeds:
        if seed in visites:
            continue
        visites.add(seed)
        # Traversée bidirectionnelle : on étend le seed en 5' ET en 3' (façon Minia).
        prefixe, raison_g = _etendre_arriere(seed, filtre, visites, longueur_max)
        suffixe, raison_d = _etendre_avant(seed, filtre, visites, longueur_max)
        sequence = prefixe + seed + suffixe
        if len(sequence) >= max(k, longueur_contig_min):
            contigs.append(
                Contig(
                    sequence=sequence,
                    kmer_depart=seed,
                    raison_arret=f"5':{raison_g} | 3':{raison_d}",
                )
            )

    contigs.sort(key=lambda c: c.longueur, reverse=True)
    return ResultatAssemblage(
        contigs=contigs,
        nb_kmers_solides=len(solides),
        filtre_resume=filtre.resume(),
        comparaison_memoire=comparer_a_dictionnaire(solides, filtre),
    )


def identite(reference: str, sequence: str) -> float:
    """
    Pourcentage d'identité entre une référence connue et une séquence assemblée,
    basé sur la Plus Longue Sous-Séquence Commune (cf. Lot 2). Sert à la clause
    de recette ("identité > 98 %").
    """
    from .alignment import aligner_lcs

    if not reference or not sequence:
        return 0.0
    res = aligner_lcs(reference, sequence)
    return 100.0 * res.longueur_lcs / max(len(reference), len(sequence))
