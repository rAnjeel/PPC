"""
Distance de Levenshtein et énumération des mots à distance <= k d'un mot M.

La distance de Levenshtein entre deux mots = nombre minimal d'opérations
(insertion, suppression, substitution d'un caractère) pour passer de l'un à
l'autre.

--------------------------------------------------------------------------
IDÉE DE L'ÉNUMÉRATION
--------------------------------------------------------------------------
On ne peut pas "tester tous les mots possibles" (il y en a une infinité).
On part donc de M et on applique les opérations élémentaires, par vagues :

    vague 0 : { M }                       (distance 0)
    vague 1 : tous les mots obtenus en 1 opération sur M      (distance 1)
    vague 2 : tous les mots obtenus en 1 opération sur la vague 1  (distance 2)
    ...

C'est un parcours en largeur (BFS). Propriété clé : le numéro de la vague où
un mot apparaît POUR LA PREMIÈRE FOIS est exactement sa distance de Levenshtein
avec M (car chaque opération change la distance d'au plus 1). On s'arrête à la
vague k : l'union des vagues 0..k = tous les mots à distance <= k.
"""

from __future__ import annotations

from typing import Dict, Iterable, List, Set, Tuple

# Alphabet malgache (sujet).
ALPHABET_MALGACHE = "abdefghijklmnoprstvyz"


# --------------------------------------------------------------------------- #
# 1. Distance de Levenshtein (programmation dynamique) — sert à la vérification
# --------------------------------------------------------------------------- #
def distance(a: str, b: str) -> int:
    """Distance de Levenshtein classique entre deux mots, en O(len(a)*len(b))."""
    n, m = len(a), len(b)
    # ligne précédente du tableau de programmation dynamique
    precedente = list(range(m + 1))
    for i in range(1, n + 1):
        courante = [i] + [0] * m
        for j in range(1, m + 1):
            cout_subst = 0 if a[i - 1] == b[j - 1] else 1
            courante[j] = min(
                precedente[j] + 1,        # suppression
                courante[j - 1] + 1,      # insertion
                precedente[j - 1] + cout_subst,  # substitution (ou rien)
            )
        precedente = courante
    return precedente[m]


# --------------------------------------------------------------------------- #
# 2. Voisins d'un mot : tous les mots à distance EXACTEMENT 1
# --------------------------------------------------------------------------- #
def voisins(mot: str, alphabet: str) -> Set[str]:
    """Renvoie tous les mots obtenus par UNE opération élémentaire sur `mot`."""
    resultat: Set[str] = set()

    # Suppression d'un caractère
    for i in range(len(mot)):
        resultat.add(mot[:i] + mot[i + 1 :])

    # Substitution d'un caractère
    for i in range(len(mot)):
        for c in alphabet:
            if c != mot[i]:
                resultat.add(mot[:i] + c + mot[i + 1 :])

    # Insertion d'un caractère (avant chaque position et à la fin)
    for i in range(len(mot) + 1):
        for c in alphabet:
            resultat.add(mot[:i] + c + mot[i:])

    return resultat


# --------------------------------------------------------------------------- #
# 3. Énumération de tous les mots à distance <= k de M
# --------------------------------------------------------------------------- #
def enumerer(m: str, k: int, alphabet: str = ALPHABET_MALGACHE) -> Dict[str, int]:
    """
    Renvoie un dictionnaire { mot -> distance } pour tous les mots dont la
    distance de Levenshtein avec `m` est <= k.

    Paramètres :
        m        : mot de référence
        k        : seuil de distance (>= 0)
        alphabet : lettres autorisées pour insertions/substitutions
    """
    if k < 0:
        raise ValueError("k doit être >= 0")

    distances: Dict[str, int] = {m: 0}
    frontiere: Set[str] = {m}  # mots découverts à la vague précédente

    for d in range(1, k + 1):
        nouvelle_frontiere: Set[str] = set()
        for mot in frontiere:
            for v in voisins(mot, alphabet):
                if v not in distances:        # première découverte = distance d
                    distances[v] = d
                    nouvelle_frontiere.add(v)
        frontiere = nouvelle_frontiere

    return distances


def enumerer_liste(
    m: str, k: int, alphabet: str = ALPHABET_MALGACHE
) -> List[Tuple[str, int]]:
    """Même chose, mais sous forme de liste triée (par distance, puis alphabet)."""
    distances = enumerer(m, k, alphabet)
    return sorted(distances.items(), key=lambda x: (x[1], x[0]))
