"""
Exercice 1 — Algorithme AC3 (arc-consistance) avec capture des étapes.

AC3 rend un CSP "arc-consistant" : pour chaque contrainte binaire entre deux
variables Xi et Xj, toute valeur du domaine de Xi doit avoir au moins un
"support" (une valeur compatible) dans le domaine de Xj. Sinon on la retire.

Principe :
    Q = tous les arcs orientés (Xi, Xj)
    tant que Q non vide :
        (Xi, Xj) = Q.defiler()
        si Revise(Xi, Xj) a retiré des valeurs :
            si D(Xi) est vide -> ÉCHEC
            réinsérer dans Q tous les arcs (Xk, Xi) des voisins Xk (sauf Xj)

Ce module ne dessine rien : il renvoie une LISTE D'ÉTAPES (snapshots) que
l'interface affichera une par une (boutons Suivant / Précédent).
"""

from __future__ import annotations

import copy
from collections import defaultdict
from typing import Callable, Dict, List, Tuple

# Opérateurs de contrainte binaire disponibles.
OPERATEURS: Dict[str, Callable[[int, int], bool]] = {
    "<": lambda a, b: a < b,
    ">": lambda a, b: a > b,
    "=": lambda a, b: a == b,
    "!=": lambda a, b: a != b,
}


def construire_arcs(contraintes: List[Tuple[str, str, str]]):
    """
    À partir de contraintes de haut niveau comme ("X", "<", "Y"), construit :
      - arcs : dict { (Xi, Xj) -> prédicat(val_i, val_j) } pour les 2 sens ;
      - voisins : dict { variable -> ensemble des variables liées }.
    """
    arcs: Dict[Tuple[str, str], Callable[[int, int], bool]] = {}
    voisins: Dict[str, set] = defaultdict(set)

    for a, op, b in contraintes:
        f = OPERATEURS[op]
        # Sens direct (a, b) : prédicat sur (val_a, val_b).
        arcs[(a, b)] = (lambda f: lambda va, vb: f(va, vb))(f)
        # Sens inverse (b, a) : même relation, arguments inversés.
        arcs[(b, a)] = (lambda f: lambda vb, va: f(va, vb))(f)
        voisins[a].add(b)
        voisins[b].add(a)

    return arcs, voisins


def revise(domaines, arcs, xi: str, xj: str) -> List[int]:
    """
    Retire de D(Xi) les valeurs sans support dans D(Xj).
    Renvoie la liste des valeurs supprimées (vide si rien n'a changé).
    """
    predicat = arcs[(xi, xj)]
    a_retirer = []
    for vi in domaines[xi]:
        if not any(predicat(vi, vj) for vj in domaines[xj]):
            a_retirer.append(vi)
    for v in a_retirer:
        domaines[xi].remove(v)
    return a_retirer


def _snapshot(type_, domaines, queue, arc=None, supprimees=None,
              reinseres=None, message="") -> dict:
    """Fige l'état courant pour l'affichage."""
    return {
        "type": type_,
        "arc": arc,
        "queue": list(queue),
        "domaines": copy.deepcopy(domaines),
        "supprimees": supprimees or {},   # { variable -> [valeurs barrées] }
        "reinseres": reinseres or [],      # arcs réinsérés dans Q
        "message": message,
    }


def ac3(variables, domaines_init, contraintes):
    """
    Exécute AC3 et renvoie (etapes, domaines_finaux, succes).

    `etapes` est la liste des snapshots à faire défiler dans l'interface.
    """
    domaines = {v: list(domaines_init[v]) for v in variables}
    arcs, voisins = construire_arcs(contraintes)

    # File initiale : tous les arcs orientés, dans un ordre stable.
    queue: List[Tuple[str, str]] = list(arcs.keys())

    etapes: List[dict] = [
        _snapshot("init", domaines, queue,
                  message="État initial : domaines au maximum, file remplie de tous les arcs.")
    ]

    succes = True
    while queue:
        xi, xj = queue.pop(0)
        etapes.append(
            _snapshot("extract", domaines, queue, arc=(xi, xj),
                      message=f"On extrait l'arc ({xi}, {xj}). Appel de Revise({xi}, {xj}).")
        )

        supprimees = revise(domaines, arcs, xi, xj)

        if not supprimees:
            etapes.append(
                _snapshot("revise", domaines, queue, arc=(xi, xj),
                          message=f"Revise({xi}, {xj}) : aucune valeur supprimée. On continue.")
            )
            continue

        # Des valeurs ont été retirées de D(Xi).
        if len(domaines[xi]) == 0:
            etapes.append(
                _snapshot("fail", domaines, queue, arc=(xi, xj),
                          supprimees={xi: supprimees},
                          message=f"ÉCHEC : le domaine de {xi} est devenu vide. Le CSP n'a pas de solution.")
            )
            succes = False
            break

        # Propagation : réinsérer les arcs (Xk, Xi) des voisins, sauf Xj.
        # On réinsère sans vérifier la présence dans Q (AC3 standard) : un
        # doublon est sans incidence sur la correction, et c'est précisément
        # ce mécanisme de réinsertion que l'exercice demande de visualiser.
        reinseres = []
        for xk in sorted(voisins[xi]):
            if xk != xj:
                queue.append((xk, xi))
                reinseres.append((xk, xi))

        etapes.append(
            _snapshot("remove", domaines, queue, arc=(xi, xj),
                      supprimees={xi: supprimees}, reinseres=reinseres,
                      message=(f"Revise({xi}, {xj}) retire {supprimees} de D({xi}). "
                               + (f"On réinsère {reinseres} dans la file." if reinseres
                                  else "Aucun arc à réinsérer.")))
        )

    if succes:
        etapes.append(
            _snapshot("final", domaines, queue,
                      message="État final : le CSP est ARC-CONSISTANT (file vide).")
        )

    return etapes, domaines, succes
