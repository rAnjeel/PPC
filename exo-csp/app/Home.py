"""Accueil. Lancement :  python -m streamlit run app/Home.py"""

import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[1]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import streamlit as st  # noqa: E402

st.set_page_config(page_title="Visualisation CSP", page_icon="🔗")
st.title("🔗 Visualisation de la propagation de contraintes")

st.markdown(
    """
Deux outils de visualisation **pas à pas** (boutons Suivant / Précédent) :

- **Exercice 1 — AC3** : rend un CSP arc-consistant. On voit la file d'arcs,
  l'arc traité, les valeurs supprimées d'un domaine et les arcs réinsérés.

- **Exercice 2 — Régin (AllDifferent)** : filtrage global via graphe biparti,
  couplage maximum, graphe de résidu orienté et composantes fortement connexes
  (SCC, Tarjan).

Choisis une page dans le menu de gauche. Les exemples imposés par le sujet sont
déjà préremplis.
"""
)
