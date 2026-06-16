# ASG-2026 — Prototype de pipeline d'assemblage *De Novo*

Reconstruction d'une séquence consensus (*contig*) à partir de reads courts,
sans alignement global, via un **graphe de de Bruijn implicite** exploré à la
volée à l'aide d'un **Filtre de Bloom** (approche *Minia 2*).

Projet indépendant — Python + Streamlit.

## Installation

```bash
cd asg-2026
python -m venv .venv
.venv\Scripts\activate        # Windows (PowerShell : .venv\Scripts\Activate.ps1)
pip install -r requirements.txt
```

## Démarrage

```bash
# 1. Générer le Toy Dataset (10 000 reads, 1 % d'erreur)
python data/make_toy.py

# 2. Lancer l'application web
streamlit run app/Home.py

# 3. (optionnel) Lancer les tests
pytest
```

## Organisation (couverture du cahier des charges)

| Lot | Fichiers `core/` | Page Streamlit | Contenu |
|-----|------------------|----------------|---------|
| **1 — Ingestion & Qualité** | `io_fastq.py`, `kmers.py` | `1_Ingestion_&_Qualité` | Parsing FASTQ, scores Phred, conversion FASTA sélective, découpage k-mers paramétrable, **histogramme de fréquence**. |
| **2 — Alignement** | `alignment.py` | `2_Alignement` | **Programmation dynamique** (Plus Longue Sous-Séquence Commune), score d'identité, position du chevauchement, alignement lisible. |
| **3 — Assemblage** | `bloom.py`, `assembler.py` | `3_Assemblage` | **Filtre de Bloom** (m bits, k hachages), traversée *on-the-fly* (4 extensions A/C/G/T en 3'), détection de bifurcations, multi-contigs, analyse mémoire & faux positifs. |

La logique métier est **entièrement** dans `core/` (aucune dépendance à
Streamlit), ce qui la rend testable isolément (`tests/test_core.py`).

## Points pour le rapport technique

- **Choix du Filtre de Bloom** (scalabilité) : empreinte O(m) bits indépendante
  de la longueur des k-mers, contre O(n·(k+surcoût)) pour un dictionnaire. Le
  gain est affiché en direct dans la page Assemblage.
- **Impact de k** : trop petit ⇒ k-mers répétés ⇒ graphe enchevêtré (bifurcations) ;
  trop grand ⇒ couverture insuffisante ⇒ graphe fragmenté.
- **Faux positifs** : analysés dans la page Assemblage (chemins fantômes) ;
  paramètres `m` et `k` et seuil de solidité comme leviers.
- **Complexité** : alignement O(n²) en temps/espace ; assemblage en O(L)
  extensions, chaque test du filtre en O(k) — indépendant de la taille du graphe.
- **Recette** : identité du contig le plus long vs référence connue > 98 %.
```
