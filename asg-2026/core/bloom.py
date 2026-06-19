"""
Lot 3 — Structure Oracle : le Filtre de Bloom.

Un Filtre de Bloom est une structure probabiliste de test d'appartenance à
**coût mémoire constant**. Il répond à la question « x appartient-il à
l'ensemble ? » avec deux propriétés :

    - Pas de faux négatifs : si l'élément a été inséré, le test est TOUJOURS positif.
    - Faux positifs possibles : le test peut répondre "oui" pour un élément
      jamais inséré (collision de bits). C'est le cœur de l'analyse critique
      (chemins fantômes dans l'assemblage).

Fonctionnement :
    - un tableau de m bits, initialement à 0 ;
    - k fonctions de hachage indépendantes h_1..h_k -> [0, m).
    - INSERTION(x) : mettre à 1 les bits h_1(x)..h_k(x).
    - TEST(x)      : renvoyer VRAI ssi TOUS les bits h_1(x)..h_k(x) valent 1.

Paramétrage optimal (n éléments, taux de faux positifs cible p) :
    m = -(n · ln p) / (ln 2)^2          (nombre de bits)
    k =  (m / n) · ln 2                  (nombre de fonctions de hachage)
    p_réel ≈ (1 - e^(-k·n/m))^k

Les k hachages sont obtenus par *double hashing* (Kirsch–Mitzenmacher) à partir
de deux hachages de base, ce qui évite toute dépendance externe (mmh3, etc.) :
    g_i(x) = (h1(x) + i · h2(x)) mod m
"""

from __future__ import annotations

import hashlib
import math
import sys
from typing import Iterable


class FiltreDeBloom:
    def __init__(self, m_bits: int, k_hachages: int):
        if m_bits <= 0 or k_hachages <= 0:
            raise ValueError("m_bits et k_hachages doivent être > 0")
        self.m = m_bits
        self.k = k_hachages
        # Tableau de bits compact : un bytearray de ceil(m/8) octets.
        self._bits = bytearray((m_bits + 7) // 8)
        self._nb_inseres = 0

    # ----- paramétrage --------------------------------------------------- #

    @classmethod
    def depuis_capacite(cls, n_attendu: int, p_cible: float = 0.01) -> "FiltreDeBloom":
        """Construit un filtre dimensionné pour n_attendu éléments et un taux
        de faux positifs cible p_cible."""
        n_attendu = max(1, n_attendu)
        m = math.ceil(-(n_attendu * math.log(p_cible)) / (math.log(2) ** 2))
        k = max(1, round((m / n_attendu) * math.log(2)))
        return cls(m_bits=m, k_hachages=k)

    # ----- hachage ------------------------------------------------------- #

    def _deux_hachages(self, element: str) -> tuple[int, int]:
        """Deux hachages 64 bits indépendants dérivés d'un seul SHA-256."""
        digest = hashlib.sha256(element.encode("utf-8")).digest()
        h1 = int.from_bytes(digest[0:8], "little")
        h2 = int.from_bytes(digest[8:16], "little")
        # h2 doit être impair pour bien couvrir l'espace en double hashing.
        return h1, (h2 | 1)

    def _positions(self, element: str) -> Iterable[int]:
        h1, h2 = self._deux_hachages(element)
        for i in range(self.k):
            yield (h1 + i * h2) % self.m

    # ----- opérations ---------------------------------------------------- #

    def _lire_bit(self, pos: int) -> bool:
        return bool(self._bits[pos >> 3] & (1 << (pos & 7)))

    def _ecrire_bit(self, pos: int) -> None:
        self._bits[pos >> 3] |= 1 << (pos & 7)

    def inserer(self, element: str) -> None:
        for pos in self._positions(element):
            self._ecrire_bit(pos)
        self._nb_inseres += 1

    def __contains__(self, element: str) -> bool:
        return all(self._lire_bit(pos) for pos in self._positions(element))

    def inserer_plusieurs(self, elements: Iterable[str]) -> None:
        for e in elements:
            self.inserer(e)

    # ----- métriques (pour le rapport / l'analyse critique) -------------- #

    @property
    def taille_memoire_octets(self) -> int:
        """Empreinte mémoire réelle du tableau de bits."""
        return len(self._bits)

    @property
    def nb_inseres(self) -> int:
        return self._nb_inseres

    def bits_a_un(self) -> int:
        return sum(bin(octet).count("1") for octet in self._bits)

    def taux_remplissage(self) -> float:
        return self.bits_a_un() / self.m

    def taux_faux_positifs_estime(self) -> float:
        """
        Estimation a posteriori : p ≈ (fraction de bits à 1)^k.
        (Équivalent à (1 - e^(-k·n/m))^k pour n = nb_inseres.)
        """
        return self.taux_remplissage() ** self.k

    def resume(self) -> dict:
        return {
            "m_bits": self.m,
            "k_hachages": self.k,
            "elements_inseres": self._nb_inseres,
            "memoire_octets": self.taille_memoire_octets,
            "memoire_ko": round(self.taille_memoire_octets / 1024, 2),
            "taux_remplissage": round(self.taux_remplissage(), 4),
            "faux_positifs_estimes": round(self.taux_faux_positifs_estime(), 6),
        }


def comparer_a_dictionnaire(elements: Iterable[str], filtre: FiltreDeBloom) -> dict:
    """
    Analyse de scalabilité (cahier des charges, §3) : mesure la mémoire réelle
    (`sys.getsizeof`) qu'occuperait un `set` Python standard contenant les mêmes
    éléments, et la compare à l'empreinte du Filtre de Bloom équivalent.

    Un `set`/`dict` Python doit stocker, en plus de sa table de hachage, chaque
    chaîne k-mer comme objet séparé : la mémoire croît en O(n·(k + surcoût
    objet str)). Le Filtre de Bloom, lui, occupe toujours exactement m bits
    quel que soit le nombre ou la longueur des k-mers insérés (O(m)).
    """
    ensemble = set(elements)
    memoire_set = sys.getsizeof(ensemble) + sum(sys.getsizeof(e) for e in ensemble)
    memoire_bloom = filtre.taille_memoire_octets
    return {
        "n_elements": len(ensemble),
        "memoire_set_octets": memoire_set,
        "memoire_set_ko": round(memoire_set / 1024, 2),
        "memoire_bloom_octets": memoire_bloom,
        "memoire_bloom_ko": round(memoire_bloom / 1024, 2),
        "facteur_gain": round(memoire_set / memoire_bloom, 1) if memoire_bloom else 0.0,
    }
