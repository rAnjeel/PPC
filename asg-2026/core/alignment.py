"""
Lot 2 — Module d'alignement par programmation dynamique.

On implémente la recherche de la **Plus Longue Sous-Séquence Commune** (PLSC /
LCS, *Longest Common Subsequence*) entre deux reads par programmation dynamique.

Une sous-séquence (≠ sous-chaîne) autorise des "trous" : les caractères communs
doivent apparaître dans le même ordre mais pas forcément contigus. C'est une
mesure de similarité robuste aux insertions/délétions, donc adaptée aux reads
comportant ~1 % d'erreurs.

Récurrence (matrice (n+1) x (m+1)) :
    dp[i][j] = dp[i-1][j-1] + 1                      si A[i-1] == B[j-1]
    dp[i][j] = max(dp[i-1][j], dp[i][j-1])           sinon

Complexité : temps O(n·m), espace O(n·m) (ici on garde la matrice pour le
backtracking et l'affichage lisible exigé par le cahier des charges).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Tuple


@dataclass
class ResultatAlignement:
    """Résultat complet d'un alignement LCS entre deux reads A et B."""

    longueur_lcs: int
    sous_sequence: str
    # Positions (0-based) des caractères de la LCS dans A et dans B.
    positions_a: List[int]
    positions_b: List[int]
    len_a: int
    len_b: int

    @property
    def score_identite(self) -> float:
        """
        Score de similarité normalisé : longueur LCS rapportée à la longueur du
        plus court des deux reads. ∈ [0, 1]. Sert de "score d'alignement".
        """
        denom = min(self.len_a, self.len_b)
        return (self.longueur_lcs / denom) if denom else 0.0

    @property
    def position_chevauchement(self) -> Tuple[int, int]:
        """
        Position (début) du chevauchement : indice du 1er caractère commun dans
        A et dans B. Permet de savoir où les deux reads commencent à se recouvrir.
        """
        if not self.positions_a:
            return (-1, -1)
        return (self.positions_a[0], self.positions_b[0])


def _construire_matrice(a: str, b: str) -> List[List[int]]:
    """Matrice de programmation dynamique de la LCS."""
    n, m = len(a), len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if a[i - 1] == b[j - 1]:
                dp[i][j] = dp[i - 1][j - 1] + 1
            else:
                dp[i][j] = dp[i - 1][j] if dp[i - 1][j] >= dp[i][j - 1] else dp[i][j - 1]
    return dp


def _backtrack(dp: List[List[int]], a: str, b: str):
    """Remonte la matrice pour reconstruire la LCS et ses positions."""
    i, j = len(a), len(b)
    sous_seq: List[str] = []
    pos_a: List[int] = []
    pos_b: List[int] = []
    while i > 0 and j > 0:
        if a[i - 1] == b[j - 1]:
            sous_seq.append(a[i - 1])
            pos_a.append(i - 1)
            pos_b.append(j - 1)
            i -= 1
            j -= 1
        elif dp[i - 1][j] >= dp[i][j - 1]:
            i -= 1
        else:
            j -= 1
    sous_seq.reverse()
    pos_a.reverse()
    pos_b.reverse()
    return "".join(sous_seq), pos_a, pos_b


def aligner_lcs(a: str, b: str) -> ResultatAlignement:
    """
    Calcule la PLSC entre deux reads par programmation dynamique.
    Renvoie un ResultatAlignement (score + positions du chevauchement).
    """
    a = a.upper()
    b = b.upper()
    dp = _construire_matrice(a, b)
    sous_seq, pos_a, pos_b = _backtrack(dp, a, b)
    return ResultatAlignement(
        longueur_lcs=dp[len(a)][len(b)],
        sous_sequence=sous_seq,
        positions_a=pos_a,
        positions_b=pos_b,
        len_a=len(a),
        len_b=len(b),
    )


def rendu_lisible(a: str, b: str, res: ResultatAlignement) -> str:
    """
    Produit un alignement texte lisible sur 3 lignes :

        A : A C G T - A C G
            | |   |   | |
        B : A C - T G A C -

    Les '|' marquent les bases appartenant à la LCS, les '-' les "gaps".
    """
    a = a.upper()
    b = b.upper()
    set_a = set(res.positions_a)
    set_b = set(res.positions_b)

    ligne_a: List[str] = []
    ligne_mid: List[str] = []
    ligne_b: List[str] = []

    ia = ib = 0
    # On parcourt en suivant les paires de la LCS pour insérer les gaps.
    paires = list(zip(res.positions_a, res.positions_b))
    paires.append((len(a), len(b)))  # sentinelle de fin

    for (pa, pb) in paires:
        # Préfixes non alignés avant la prochaine base commune.
        while ia < pa and ib < pb:
            ligne_a.append(a[ia]); ligne_b.append(b[ib]); ligne_mid.append(" ")
            ia += 1; ib += 1
        while ia < pa:
            ligne_a.append(a[ia]); ligne_b.append("-"); ligne_mid.append(" ")
            ia += 1
        while ib < pb:
            ligne_a.append("-"); ligne_b.append(b[ib]); ligne_mid.append(" ")
            ib += 1
        # La base commune elle-même.
        if pa < len(a) and pb < len(b):
            ligne_a.append(a[pa]); ligne_b.append(b[pb]); ligne_mid.append("|")
            ia = pa + 1; ib = pb + 1

    return (
        "A : " + "".join(ligne_a) + "\n"
        "    " + "".join(ligne_mid) + "\n"
        "B : " + "".join(ligne_b)
    )
