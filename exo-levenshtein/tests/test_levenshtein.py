"""Tests unitaires (lancer : pytest)."""

import sys
from itertools import product
from pathlib import Path

RACINE = Path(__file__).resolve().parents[1]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

from core import levenshtein  # noqa: E402


# --- La distance elle-même (exemples du sujet) -----------------------------
def test_distance_exemples_sujet():
    assert levenshtein.distance("chat", "chats") == 1   # insertion de 's'
    assert levenshtein.distance("chat", "chien") == 3   # a->i, t->e, +n
    assert levenshtein.distance("vato", "vato") == 0
    assert levenshtein.distance("", "abc") == 3


# --- Voisins : tous à distance exactement 1 --------------------------------
def test_voisins_sont_a_distance_1():
    mot = "vato"
    for v in levenshtein.voisins(mot, levenshtein.ALPHABET_MALGACHE):
        assert levenshtein.distance(mot, v) == 1


# --- Énumération : distance enregistrée == vraie distance ------------------
def test_distances_enregistrees_correctes():
    res = levenshtein.enumerer("vato", 2)
    for mot, d in res.items():
        assert levenshtein.distance("vato", mot) == d
        assert d <= 2


def test_inclut_le_mot_lui_meme():
    res = levenshtein.enumerer("vato", 0)
    assert res == {"vato": 0}


# --- Validation par force brute sur petit alphabet -------------------------
def test_force_brute_petit_alphabet():
    """
    Sur l'alphabet {a, b} et M = 'ab', k = 1, on compare l'énumération à une
    génération exhaustive de tous les mots courts, filtrés par la vraie distance.
    """
    alphabet = "ab"
    m, k = "ab", 1

    attendu = set()
    # Les mots à distance <= 1 de 'ab' (longueur 2) ont une longueur 1, 2 ou 3.
    for longueur in range(0, 4):
        for tuple_lettres in product(alphabet, repeat=longueur):
            candidat = "".join(tuple_lettres)
            if levenshtein.distance(m, candidat) <= k:
                attendu.add(candidat)

    obtenu = set(levenshtein.enumerer(m, k, alphabet).keys())
    assert obtenu == attendu
