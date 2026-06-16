"""Tests des deux exercices (lancer : pytest)."""

import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[1]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

from core import ac3, regin  # noqa: E402


# --- AC3 : exemple imposé X<Y, Y=Z -----------------------------------------
def test_ac3_exemple_sujet():
    etapes, dom, ok = ac3.ac3(
        ["X", "Y", "Z"],
        {"X": [1, 2], "Y": [1, 2], "Z": [1, 2]},
        [("X", "<", "Y"), ("Y", "=", "Z")],
    )
    assert ok is True
    assert dom == {"X": [1], "Y": [2], "Z": [2]}
    assert etapes[0]["type"] == "init"
    assert etapes[-1]["type"] == "final"


def test_ac3_detecte_echec():
    # X < Y avec D(X)={2}, D(Y)={1} : impossible -> domaine vide.
    _, _, ok = ac3.ac3(["X", "Y"], {"X": [2], "Y": [1]}, [("X", "<", "Y")])
    assert ok is False


# --- Régin : exemple imposé ------------------------------------------------
def test_regin_couplage_complet():
    variables = ["x1", "x2", "x3", "x4"]
    dom = {"x1": [1, 2], "x2": [1, 2], "x3": [2, 3], "x4": [2, 3, 4, 5]}
    r = regin.filtrer(variables, dom)
    assert r["complet"] is True
    # Le couplage est une bijection variable -> valeur distincte.
    valeurs = list(r["couplage"].values())
    assert len(valeurs) == len(set(valeurs)) == 4


def test_regin_supprime_valeur_2():
    """Exigence du sujet : la valeur 2 est retirée de x3 et x4."""
    variables = ["x1", "x2", "x3", "x4"]
    dom = {"x1": [1, 2], "x2": [1, 2], "x3": [2, 3], "x4": [2, 3, 4, 5]}
    r = regin.filtrer(variables, dom)
    assert 2 not in r["domaines_apres"]["x3"]
    assert 2 not in r["domaines_apres"]["x4"]
    # x1 et x2 gardent {1,2} (ils saturent ces valeurs, dans la même SCC).
    assert set(r["domaines_apres"]["x1"]) == {1, 2}
    assert set(r["domaines_apres"]["x2"]) == {1, 2}


def test_regin_filtrage_complet():
    """Filtrage complet (GAC) : x4=3 n'est dans aucune solution -> retiré aussi."""
    variables = ["x1", "x2", "x3", "x4"]
    dom = {"x1": [1, 2], "x2": [1, 2], "x3": [2, 3], "x4": [2, 3, 4, 5]}
    r = regin.filtrer(variables, dom)
    assert set(r["domaines_apres"]["x3"]) == {3}
    assert set(r["domaines_apres"]["x4"]) == {4, 5}


# --- Tarjan : petit graphe avec un cycle connu -----------------------------
def test_tarjan_cycle():
    # a -> b -> c -> a  (un seul SCC) ; d isolé.
    adj = {"a": ["b"], "b": ["c"], "c": ["a"], "d": []}
    scc = regin.tarjan_scc(adj)
    assert scc["a"] == scc["b"] == scc["c"]
    assert scc["d"] != scc["a"]
