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

reads = st.session_state.get("reads_filtres") or st.session_state.get("reads")
if not reads:
    st.warning("Chargez d'abord les données à l'étape 1.")
    st.stop()

sequences = [r.sequence for r in reads]

# Réglages de base ------------------------------------------------------------
k = st.number_input(
    "Taille des k-mers (k)", min_value=4, max_value=60,
    value=int(st.session_state.get("k_courant", 21)), step=1,
)
seuil = st.number_input("Seuil de solidité", min_value=1, max_value=200, value=11, step=1)

# Réglages avancés du Filtre de Bloom -----------------------------------------
st.subheader("Filtre de Bloom")
mode_avance = st.checkbox(
    "Régler manuellement m (bits) et k (hachages) — pour l'analyse critique "
    "de l'impact de ces paramètres sur la qualité de l'assemblage",
)
m_bits_manuel = k_hachages_manuel = None
if mode_avance:
    col_m, col_k = st.columns(2)
    with col_m:
        m_bits_manuel = st.number_input("m — nombre de bits", min_value=8, value=2048, step=8)
    with col_k:
        k_hachages_manuel = st.number_input("k — fonctions de hachage", min_value=1, max_value=20, value=3)
    st.caption(
        "m trop petit ou k mal choisi -> taux de remplissage élevé -> faux "
        "positifs -> 'chemins fantômes' dans les contigs reconstruits."
    )
    p_valeur = 0.01  # ignoré si m/k manuels, conservé pour cohérence d'appel
else:
    p = st.selectbox(
        "Qualité du filtre (dimensionnement automatique)",
        ["Strict (p = 0.0001) — recommandé", "Lâche (p = 0.01) — pour voir les erreurs"],
    )
    p_valeur = 0.0001 if p.startswith("Strict") else 0.01

# Bouton ---------------------------------------------------------------------
# En mode avancé (m/k forcés), on n'écarte pas les contigs courts : c'est
# justement la fragmentation par faux positifs que l'on veut observer.
longueur_min = 0 if mode_avance else 50

if st.button("Assembler", type="primary"):
    st.session_state["res_asm"] = assembler.assembler(
        sequences, k=k, seuil_solidite=seuil,
        p_faux_positifs=p_valeur, longueur_contig_min=longueur_min,
        m_bits=m_bits_manuel, k_hachages=k_hachages_manuel,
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

# Analyse critique du Filtre de Bloom -----------------------------------------
st.subheader("Analyse critique : Filtre de Bloom & faux positifs")

resume = res.filtre_resume
col1, col2, col3, col4 = st.columns(4)
col1.metric("m (bits)", f"{resume['m_bits']:,}")
col2.metric("k (hachages)", resume["k_hachages"])
col3.metric("Taux de remplissage", f"{resume['taux_remplissage']:.1%}")
col4.metric("Faux positifs estimés", f"{resume['faux_positifs_estimes']:.2%}")

st.caption(
    "Un taux de remplissage élevé (proche de 1) signifie que le filtre est "
    "sous-dimensionné pour le nombre de k-mers insérés : le taux de faux "
    "positifs explose, ce qui crée des « chemins fantômes » — des extensions "
    "validées par le filtre mais jamais réellement observées dans les reads — "
    "et fragmente ou allonge artificiellement les contigs. À l'inverse, un m "
    "trop grand gaspille de la mémoire sans gain de qualité."
)

cmp = res.comparaison_memoire
st.markdown("**Scalabilité : Filtre de Bloom vs dictionnaire (`set`) Python standard**")
col5, col6, col7 = st.columns(3)
col5.metric("Mémoire — set Python", f"{cmp['memoire_set_ko']:,.1f} Ko")
col6.metric("Mémoire — Filtre de Bloom", f"{cmp['memoire_bloom_ko']:,.1f} Ko")
col7.metric("Facteur de gain", f"×{cmp['facteur_gain']:,.0f}")
st.caption(
    f"Pour {cmp['n_elements']:,} k-mers solides, un `set` Python doit stocker "
    "chaque chaîne comme objet séparé (table de hachage + en-têtes d'objets), "
    "alors que le Filtre de Bloom occupe toujours exactement m bits, "
    "indépendamment de la longueur ou du nombre de k-mers. C'est ce qui justifie "
    "son choix dans une optique « memory-efficient » (Lot 3)."
)
