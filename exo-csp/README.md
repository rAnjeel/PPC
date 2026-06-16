# Visualisation CSP — AC3 & Régin (AllDifferent)

Deux outils de visualisation **pas à pas** de la propagation de contraintes.
Python + Streamlit + Matplotlib. Indépendant.

## Installation

```powershell
cd exo-csp
pip install -r requirements.txt
```
(`matplotlib` est la seule nouveauté par rapport aux projets précédents.)

## Lancement

```powershell
python -m streamlit run app/Home.py
```
Puis, dans le menu de gauche : **Exercice 1 — AC3** ou **Exercice 2 — Régin**.
Boutons **◀ Précédent / Suivant ▶** pour avancer étape par étape.

## Tests

```powershell
python -m pytest
```

---

## Exercice 1 — AC3 (arc-consistance)

Rend le CSP arc-consistant : toute valeur d'un domaine doit avoir un support
dans le domaine voisin, sinon elle est retirée ; les arcs voisins sont alors
réinsérés dans la file.

**Exemple imposé** : X, Y, Z ∈ {1,2}, contraintes `X < Y` et `Y = Z`.
**Résultat** : `D(X)={1}`, `D(Y)={2}`, `D(Z)={2}` — arc-consistant.

La visualisation montre : le graphe, l'arc en cours (flèche orange), les valeurs
barrées (✗ rouge), la file Q et les arcs réinsérés (♻️).

## Exercice 2 — Régin (filtrage de AllDifferent)

1. Graphe biparti variables–valeurs.
2. Couplage maximum (chemins augmentants).
3. Graphe de résidu orienté + composantes fortement connexes (**Tarjan**).
4. Suppression des arêtes hors couplage qui ne sont ni dans une SCC, ni sur un
   chemin issu d'une valeur libre.

**Exemple imposé** : x1,x2 ∈ {1,2}, x3 ∈ {2,3}, x4 ∈ {2,3,4,5}.

### ⚠️ Note importante (à connaître pour la soutenance)
Le sujet/illustration annonce le retrait de la **valeur 2** de x3 et x4
(`D(x4)={3,4,5}`). C'est le **premier** retrait, dû au "Hall set" {x1,x2} qui
sature {1,2}.

Le filtrage **complet** de Régin (ce que fait ce programme) va plus loin et est
**GAC-complet** : il retire AUSSI la valeur **3** de x4, car aucune affectation
"tous différents" valide n'utilise `x4 = 3` (les valeurs 1, 2, 3 sont saturées
par {x1, x2, x3}). Le programme produit donc :

| variable | avant | après |
|---|---|---|
| x1 | {1,2} | {1,2} |
| x2 | {1,2} | {1,2} |
| x3 | {2,3} | **{3}** |
| x4 | {2,3,4,5} | **{4,5}** |

C'est le résultat mathématiquement correct. L'exigence du sujet (« montrer
pourquoi l'arc (x3, 2) est supprimé ») est bien satisfaite ; le retrait
supplémentaire de la valeur 3 est une conséquence correcte de l'algorithme.

## Fichiers

- `core/ac3.py` — algorithme AC3 + capture des étapes
- `core/regin.py` — couplage, graphe de résidu, Tarjan (SCC), filtrage
- `core/dessin.py` — rendu matplotlib des graphes
- `app/` — interface Streamlit (accueil + 2 pages)
- `tests/test_csp.py` — tests unitaires
