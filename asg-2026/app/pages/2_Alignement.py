"""Lot 2 — Page simple : aligner deux reads et afficher le résultat."""

import io
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[2]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from core import alignment, io_fastq  # noqa: E402


def _lire_sequence_uploadee(fichier) -> str:
    """Extrait la séquence d'un fichier téléversé (1er read, FASTQ ou FASTA)."""
    contenu = fichier.getvalue().decode("utf-8").strip()
    if contenu.startswith("@"):
        reads = list(io_fastq.parser_fastq(io.StringIO(contenu)))
        return reads[0].sequence if reads else ""
    if contenu.startswith(">"):
        lignes = contenu.splitlines()[1:]
        return "".join(lignes).strip().upper()
    return contenu.replace("\n", "").strip().upper()


st.set_page_config(page_title="Lot 2 — Alignement", page_icon="🧩")
st.title("🧩 Étape 2 — Comparer deux reads")

mode = st.radio(
    "Source des deux reads",
    ["Choisir parmi les reads chargés (étape 1)", "Téléverser / saisir directement deux reads"],
    horizontal=True,
)

read_a = read_b = None

if mode.startswith("Choisir"):
    reads = st.session_state.get("reads_filtres") or st.session_state.get("reads")
    if not reads:
        st.warning("Chargez d'abord les données à l'étape 1.")
        st.stop()

    options = {f"{i} — {r.identifiant}": r.sequence for i, r in enumerate(reads[:200])}
    cles = list(options.keys())

    read_a = options[st.selectbox("Read A", cles, index=0)]
    read_b = options[st.selectbox("Read B", cles, index=min(1, len(cles) - 1))]
else:
    st.caption(
        "Téléversez un fichier FASTQ/FASTA d'un seul read, ou collez directement "
        "une séquence (A/C/G/T) — pas besoin d'avoir chargé de jeu de données."
    )
    col_a, col_b = st.columns(2)
    with col_a:
        st.markdown("**Read A**")
        fichier_a = st.file_uploader("Fichier (FASTQ/FASTA)", type=["fastq", "fq", "fasta", "fa", "txt"], key="upload_a")
        texte_a = st.text_area("...ou séquence collée", key="texte_a", height=100)
        read_a = _lire_sequence_uploadee(fichier_a) if fichier_a else (texte_a.strip().upper() or None)
    with col_b:
        st.markdown("**Read B**")
        fichier_b = st.file_uploader("Fichier (FASTQ/FASTA)", type=["fastq", "fq", "fasta", "fa", "txt"], key="upload_b")
        texte_b = st.text_area("...ou séquence collée", key="texte_b", height=100)
        read_b = _lire_sequence_uploadee(fichier_b) if fichier_b else (texte_b.strip().upper() or None)

    if not read_a or not read_b:
        st.warning("Fournissez les deux reads (fichier ou texte) pour continuer.")
        st.stop()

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
