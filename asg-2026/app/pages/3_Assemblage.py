"""Lot 3 — Page simple : reconstruire le génome (assemblage) et valider."""

import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[2]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from core import assembler  # noqa: E402
from data.make_toy import REFERENCE  # noqa: E402

st.set_page_config(page_title="Lot 3 — Assemblage", page_icon="🧬")
st.title("🧬 Étape 3 — Reconstruire le génome")

reads = st.session_state.get("reads")
if not reads:
    st.warning("Chargez d'abord les données à l'étape 1.")
    st.stop()

sequences = [r.sequence for r in reads]

# Réglages via menus déroulants ---------------------------------------------
k = st.selectbox("Taille des k-mers (k)", [15, 21, 25],
                 index=[15, 21, 25].index(st.session_state.get("k_courant", 21)))
seuil = st.selectbox("Seuil de solidité", [3, 5, 11, 20, 40],
                     index=2)
p = st.selectbox(
    "Qualité du filtre de Bloom",
    ["Strict (p = 0.0001) — recommandé", "Lâche (p = 0.01) — pour voir les erreurs"],
)
p_valeur = 0.0001 if p.startswith("Strict") else 0.01

# Bouton ---------------------------------------------------------------------
if st.button("Assembler", type="primary"):
    st.session_state["res_asm"] = assembler.assembler(
        sequences, k=k, seuil_solidite=seuil,
        p_faux_positifs=p_valeur, longueur_contig_min=50,
    )

res = st.session_state.get("res_asm")
if not res:
    st.stop()

# Résultats ------------------------------------------------------------------
st.subheader("Contigs reconstruits")
if not res.contigs:
    st.error("Aucun contig. Essayez un autre seuil de solidité.")
    st.stop()

df = pd.DataFrame(
    [{"contig n°": i, "longueur (pb)": c.longueur} for i, c in enumerate(res.contigs)]
)
st.dataframe(df, hide_index=True, use_container_width=True)

plus_long = res.contig_le_plus_long
ident = assembler.identite(REFERENCE, plus_long.sequence)

st.subheader("Validation")
st.metric("Identité du plus long contig avec le génome de référence", f"{ident:.1f} %")
if ident >= 98:
    st.success("Réussi : le génome est reconstruit (identité > 98 %).")
else:
    st.warning("Reconstruction partielle. Mettez le filtre sur « Strict » et le seuil sur 11.")

with st.expander("Voir la séquence reconstruite"):
    st.code(plus_long.sequence, language="text")
