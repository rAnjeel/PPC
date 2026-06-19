"""
Exercice 2 — Filtrage global de AllDifferent (algorithme de Régin).

Idée : la contrainte "toutes les variables différentes" se modélise par un
GRAPHE BIPARTI variables ↔ valeurs. Une affectation valide = un COUPLAGE qui
couvre toutes les variables. Régin retire d'un domaine toute valeur qui ne peut
appartenir à AUCUN couplage maximum.

Étapes (théorème de Berge / Régin) :
  1. Graphe biparti variables–valeurs.
  2. Couplage maximum M (par chemins augmentants). S'il ne couvre pas toutes
     les variables -> insatisfaisable.
  3. Graphe de résidu orienté :
        - arête du couplage      : variable -> valeur
        - arête hors couplage    : valeur   -> variable
  4. Une arête hors couplage est CONSERVÉE si et seulement si :
        - ses deux extrémités sont dans la même Composante Fortement Connexe (SCC), ou
        - elle est atteignable depuis une valeur libre (non couplée).
     Toutes les autres arêtes hors couplage sont SUPPRIMÉES (la valeur est
     retirée du domaine de la variable).

Ce module renvoie une liste d'ÉTAPES pour la visualisation.

Note sur l'exemple imposé (x1,x2∈{1,2}, x3∈{2,3}, x4∈{2,3,4,5}) : le sujet
n'évoque explicitement que le retrait de la valeur 2 chez x3 et x4
(D(x4) attendu = {3,4,5} dans le schéma). Mais le filtrage GAC complet de
Régin retire aussi 3 de D(x4) : si x4=3, alors x3 (privé de 2, saturé par
x1/x2) n'a plus aucune valeur possible. Le résultat correct est donc
D(x4) = {4, 5} — c'est ce que cette implémentation calcule (cf. tests).
"""

from __future__ import annotations

import copy
from typing import Dict, List, Set, Tuple


# --------------------------------------------------------------------------- #
# 2. Couplage maximum (algorithme de Kuhn / chemins augmentants)
# --------------------------------------------------------------------------- #
def couplage_maximum(variables, domaines) -> Dict[str, int]:
    """Renvoie un couplage { variable -> valeur } de taille maximale."""
    apparie_valeur: Dict[int, str] = {}  # valeur -> variable

    def tenter(var, visite: Set[int]) -> bool:
        for val in domaines[var]:
            if val in visite:
                continue
            visite.add(val)
            # valeur libre, ou on peut réaffecter sa variable ailleurs
            if val not in apparie_valeur or tenter(apparie_valeur[val], visite):
                apparie_valeur[val] = var
                return True
        return False

    for var in variables:
        tenter(var, set())

    return {var: val for val, var in apparie_valeur.items()}


# --------------------------------------------------------------------------- #
# 3. Graphe de résidu orienté
# --------------------------------------------------------------------------- #
def graphe_residu(variables, domaines, couplage):
    """
    Construit le graphe orienté.
      - arête du couplage   : (variable, valeur)
      - arête hors couplage : (valeur, variable)
    Les nœuds variables sont des str ("x1"), les nœuds valeurs des str ("v2")
    pour éviter toute collision.
    """
    adj: Dict[str, List[str]] = {}

    def n_var(v):
        return f"x:{v}"

    def n_val(v):
        return f"v:{v}"

    noeuds = [n_var(v) for v in variables] + [
        n_val(val) for val in sorted({d for var in variables for d in domaines[var]})
    ]
    for n in noeuds:
        adj.setdefault(n, [])

    for var in variables:
        for val in domaines[var]:
            if couplage.get(var) == val:
                adj[n_var(var)].append(n_val(val))   # couplage : var -> val
            else:
                adj[n_val(val)].append(n_var(var))   # hors couplage : val -> var
    return adj


# --------------------------------------------------------------------------- #
# Tarjan — composantes fortement connexes (SCC)
# --------------------------------------------------------------------------- #
def tarjan_scc(adj: Dict[str, List[str]]) -> Dict[str, int]:
    """Renvoie { nœud -> identifiant de SCC }. Implémentation itérative."""
    index_compteur = [0]
    index: Dict[str, int] = {}
    lowlink: Dict[str, int] = {}
    sur_pile: Dict[str, bool] = {}
    pile: List[str] = []
    scc_de: Dict[str, int] = {}
    scc_id = [0]

    for depart in adj:
        if depart in index:
            continue
        # Pile explicite : (nœud, position dans sa liste de voisins)
        travail: List[Tuple[str, int]] = [(depart, 0)]
        while travail:
            noeud, i = travail[-1]
            if i == 0:
                index[noeud] = lowlink[noeud] = index_compteur[0]
                index_compteur[0] += 1
                pile.append(noeud)
                sur_pile[noeud] = True

            recursion = False
            voisins = adj[noeud]
            while i < len(voisins):
                w = voisins[i]
                if w not in index:
                    travail[-1] = (noeud, i + 1)
                    travail.append((w, 0))
                    recursion = True
                    break
                elif sur_pile.get(w):
                    lowlink[noeud] = min(lowlink[noeud], index[w])
                i += 1
            if recursion:
                continue

            if lowlink[noeud] == index[noeud]:
                while True:
                    w = pile.pop()
                    sur_pile[w] = False
                    scc_de[w] = scc_id[0]
                    if w == noeud:
                        break
                scc_id[0] += 1

            travail.pop()
            if travail:
                parent, _ = travail[-1]
                lowlink[parent] = min(lowlink[parent], lowlink[noeud])

    return scc_de


# --------------------------------------------------------------------------- #
# 4. Filtrage
# --------------------------------------------------------------------------- #
def _atteignables_depuis_valeurs_libres(adj, variables, domaines, couplage) -> Set[str]:
    """Ensemble des nœuds atteignables (parcours orienté) depuis les valeurs libres."""
    valeurs_couplees = set(couplage.values())
    toutes_valeurs = {d for var in variables for d in domaines[var]}
    libres = [f"v:{val}" for val in toutes_valeurs if val not in valeurs_couplees]

    vus: Set[str] = set()
    pile = list(libres)
    while pile:
        n = pile.pop()
        if n in vus:
            continue
        vus.add(n)
        for w in adj.get(n, []):
            if w not in vus:
                pile.append(w)
    return vus


def filtrer(variables, domaines):
    """
    Applique le filtrage de Régin et renvoie un dictionnaire d'étapes/résultats
    prêt pour l'affichage :
        {
          "couplage", "complet", "adj", "scc", "atteignables",
          "arcs": [ {var, val, dans_couplage, conserve, raison} ],
          "domaines_avant", "domaines_apres",
        }
    """
    domaines = {v: list(domaines[v]) for v in variables}
    couplage = couplage_maximum(variables, domaines)
    complet = len(couplage) == len(variables)

    adj = graphe_residu(variables, domaines, couplage)
    scc = tarjan_scc(adj)
    atteignables = _atteignables_depuis_valeurs_libres(adj, variables, domaines, couplage)

    arcs = []
    domaines_apres = {v: [] for v in variables}
    for var in variables:
        for val in domaines[var]:
            n_var, n_val = f"x:{var}", f"v:{val}"
            dans_couplage = couplage.get(var) == val
            if dans_couplage:
                conserve, raison = True, "couplage"
            elif scc.get(n_var) == scc.get(n_val):
                conserve, raison = True, "même SCC"
            elif n_var in atteignables and n_val in atteignables:
                conserve, raison = True, "chemin depuis valeur libre"
            else:
                conserve, raison = False, "ni couplage, ni SCC, ni chemin"
            arcs.append({"var": var, "val": val, "dans_couplage": dans_couplage,
                         "conserve": conserve, "raison": raison})
            if conserve:
                domaines_apres[var].append(val)

    return {
        "couplage": couplage,
        "complet": complet,
        "adj": adj,
        "scc": scc,
        "atteignables": atteignables,
        "arcs": arcs,
        "domaines_avant": domaines,
        "domaines_apres": domaines_apres,
    }
