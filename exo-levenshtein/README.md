# Exercice 1 — Énumération de mots à distance de Levenshtein

Énumère tous les mots (formés avec l'alphabet malgache) dont la distance de
Levenshtein avec un mot de référence **M** est inférieure ou égale à un seuil **k**.

Alphabet : `a b d e f g h i j k l m n o p r s t v y z`

## Méthode

Plutôt que de tester tous les mots possibles (infinité), on part de M et on
applique les opérations élémentaires (insertion, suppression, substitution) par
vagues successives — un **parcours en largeur (BFS)** :

- vague 0 = `{M}` (distance 0)
- vague *d* = tous les mots obtenus en une opération sur la vague *d−1* (distance *d*)

On s'arrête à la vague *k*. Le numéro de la vague où un mot apparaît pour la
première fois **est** sa distance de Levenshtein avec M.

## Installation

```powershell
cd exo-levenshtein
pip install -r requirements.txt
```

## Utilisation

**Interface graphique :**
```powershell
python -m streamlit run app.py
```
Saisis M (ex. `vato`), choisis k (ex. `2`), clique **Énumérer** → tableau des mots.

**Ligne de commande :**
```powershell
python cli.py vato 2            # liste les mots
python cli.py vato 2 --compte   # affiche seulement le nombre
```

**Tests :**
```powershell
python -m pytest
```

## Fichiers

- `core/levenshtein.py` — distance, voisins, énumération (cœur, testable)
- `app.py` — interface Streamlit simple
- `cli.py` — version ligne de commande
- `tests/test_levenshtein.py` — tests unitaires (dont validation par force brute)

## Complexité

Le nombre de voisins d'un mot de longueur *n* sur un alphabet de taille *|A|* est
en O(n·|A|). L'ensemble des mots à distance ≤ k grandit donc rapidement avec k
(d'où l'avertissement à partir de k = 3).
