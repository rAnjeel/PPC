"""
Page d'accueil de la suite ASG-2026.

Lancement :
    streamlit run app/Home.py
"""

import sys
from pathlib import Path

# Rend le package `core` importable quel que soit le dossier de lancement.
RACINE = Path(__file__).resolve().parents[1]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import streamlit as st  # noqa: E402

st.set_page_config(page_title="ASG-2026 — Assemblage De Novo", page_icon="🧬", layout="wide")

st.title("🧬 ASG-2026 — Pipeline d'assemblage *De Novo*")
st.caption("Prototype : reconstruction de contigs à partir de reads courts.")

st.markdown(
    """
Cette suite logicielle reconstruit une **séquence consensus (contig)** à partir
de millions de fragments courts (*reads*), sans recourir à un alignement global
coûteux. Elle s'appuie sur la **théorie des graphes** et une **structure de
données probabiliste** (Filtre de Bloom).

Utilisez le menu de gauche pour parcourir les trois lots :

| Lot | Page | Objet |
|-----|------|-------|
| **1** | *Ingestion & Qualité* | Lecture FASTQ, scores de qualité, conversion FASTA sélective, **histogramme des k-mers** pour estimer le taux d'erreur. |
| **2** | *Alignement* | Alignement de deux reads par **programmation dynamique** (Plus Longue Sous-Séquence Commune), score et position du chevauchement. |
| **3** | *Assemblage* | Moteur **« memory-efficient »** : graphe de de Bruijn *implicite* exploré à la volée via un **Filtre de Bloom**. |
"""
)

st.divider()

col1, col2 = st.columns(2)
with col1:
    st.subheader("Démarrage rapide")
    st.markdown(
        """
1. Générez le *Toy Dataset* :
   ```bash
   python data/make_toy.py
   ```
2. Ouvrez **Ingestion & Qualité**, chargez `data/toy_dataset.fastq`.
3. Réglez `k`, observez l'histogramme, déduisez le seuil de solidité.
4. Lancez l'**Assemblage** et vérifiez l'identité avec la référence (> 98 %).
"""
    )
with col2:
    st.subheader("Architecture")
    st.markdown(
        """
- `core/io_fastq.py` — ingestion & qualité
- `core/kmers.py` — k-mers & histogramme
- `core/alignment.py` — programmation dynamique (LCS)
- `core/bloom.py` — Filtre de Bloom
- `core/assembler.py` — traversée *on-the-fly*

L'interface (`app/`) ne contient aucune logique métier : tout est dans `core/`,
ce qui rend les algorithmes testables indépendamment (`tests/`).
"""
    )

st.info(
    "Clause de recette : à partir de 10 000 reads, le contig le plus long doit "
    "reconstruire la séquence cible avec une identité > 98 %.",
    icon="✅",
)
