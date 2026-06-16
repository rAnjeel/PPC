"""Lot 2 — Page simple : aligner deux reads et afficher le résultat."""

import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[2]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from core import alignment  # noqa: E402

st.set_page_config(page_title="Lot 2 — Alignement", page_icon="🧩")
st.title("🧩 Étape 2 — Comparer deux reads")

reads = st.session_state.get("reads")
if not reads:
    st.warning("Chargez d'abord les données à l'étape 1.")
    st.stop()

# Deux menus déroulants pour choisir les reads ------------------------------
options = {f"{i} — {r.identifiant}": r.sequence for i, r in enumerate(reads[:200])}
cles = list(options.keys())

read_a = options[st.selectbox("Read A", cles, index=0)]
read_b = options[st.selectbox("Read B", cles, index=min(1, len(cles) - 1))]

if st.button("Aligner", type="primary"):
    res = alignment.aligner_lcs(read_a, read_b)
    pa, pb = res.position_chevauchement

    # Résultats dans un petit tableau
    st.subheader("Résultat")
    tableau = pd.DataFrame(
        {
            "mesure": ["Lettres communes (LCS)", "Score d'identité", "Début du chevauchement (A, B)"],
            "valeur": [res.longueur_lcs, f"{res.score_identite:.0%}", f"({pa}, {pb})"],
        }
    )
    st.dataframe(tableau, hide_index=True, use_container_width=True)

    st.subheader("Alignement")
    st.code(alignment.rendu_lisible(read_a, read_b, res), language="text")
    st.caption("Les « | » marquent les lettres communes aux deux reads ; les « - » sont des trous.")
