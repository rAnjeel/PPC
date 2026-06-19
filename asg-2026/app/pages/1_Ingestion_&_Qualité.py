"""Lot 1 — Page simple : charger un FASTQ, voir les reads et l'histogramme des k-mers."""

import io
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[2]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from core import io_fastq, kmers  # noqa: E402

st.set_page_config(page_title="Lot 1 — Ingestion & Qualité", page_icon="📥")
st.title("📥 Étape 1 — Charger les données")

# 1) Source des données ------------------------------------------------------
source = st.selectbox(
    "Données à utiliser",
    ["Toy Dataset (fichier de test)", "Téléverser mon fichier FASTQ"],
)

reads = None
if source.startswith("Toy"):
    chemin = RACINE / "data" / "toy_dataset.fastq"
    if chemin.exists():
        reads = io_fastq.charger_fastq(str(chemin))
    else:
        st.warning("Lancez d'abord :  python data/make_toy.py")
else:
    fichier = st.file_uploader("Fichier FASTQ", type=["fastq", "fq", "txt"])
    if fichier is not None:
        reads = list(io_fastq.parser_fastq(io.StringIO(fichier.getvalue().decode("utf-8"))))

if not reads:
    st.stop()

st.success(f"{len(reads)} reads chargés.")
st.session_state["reads"] = reads

# 2) Aperçu des reads (tableau) ----------------------------------------------
st.subheader("Aperçu des reads")
apercu = pd.DataFrame(
    [
        {"id": r.identifiant, "séquence": r.sequence, "qualité moyenne": round(r.qualite_moyenne, 1)}
        for r in reads[:15]
    ]
)
st.dataframe(apercu, hide_index=True, use_container_width=True)
st.caption(f"(15 premiers reads sur {len(reads)})")

# 2bis) Conversion sélective en FASTA ----------------------------------------
st.subheader("Conversion sélective en FASTA")
st.caption(
    "On ne garde, pour la suite du pipeline (k-mers, alignement, assemblage), "
    "que les reads dont la qualité Phred moyenne dépasse ce seuil — c'est la "
    "conversion *sélective* exigée par le cahier des charges."
)
seuil_qualite = st.slider("Seuil de qualité Phred moyenne minimal", 0, 40, 20)

reads_filtres = io_fastq.filtrer_par_qualite(reads, seuil_qualite)
st.session_state["reads_filtres"] = reads_filtres

nb_rejetes = len(reads) - len(reads_filtres)
st.write(
    f"**{len(reads_filtres)} reads conservés** sur {len(reads)} "
    f"({nb_rejetes} rejetés, qualité < {seuil_qualite})."
)

if reads_filtres:
    fasta_texte = io_fastq.reads_vers_fasta(reads_filtres)
    st.download_button(
        "Télécharger les reads filtrés (FASTA)",
        data=fasta_texte,
        file_name="reads_filtres.fasta",
        mime="text/plain",
    )
else:
    st.warning("Aucun read ne passe ce seuil de qualité — baissez le curseur.")

# 3) k-mers + histogramme ----------------------------------------------------
st.subheader("Découpage en k-mers")
st.caption("Le découpage s'effectue sur les reads filtrés ci-dessus.")
k = st.number_input("Taille des k-mers (k)", min_value=4, max_value=60, value=21, step=1)

sequences_pour_kmers = [r.sequence for r in reads_filtres] if reads_filtres else [r.sequence for r in reads]
spectre = kmers.compter_kmers(sequences_pour_kmers, k)
seuil = kmers.suggerer_seuil_solidite(spectre)
st.session_state["k_courant"] = k
st.session_state["seuil_solidite_suggere"] = seuil

st.write(f"**Seuil de solidité conseillé : {seuil}** (à reporter à l'étape 3).")

hist = kmers.histogramme_frequences(spectre)
df_hist = pd.DataFrame(
    {"apparitions": list(hist.keys()), "nb de k-mers": list(hist.values())}
)
df_hist = df_hist[df_hist["apparitions"] <= 40]  # on zoome sur la zone utile
st.bar_chart(df_hist, x="apparitions", y="nb de k-mers")
st.caption(
    "À gauche = k-mers rares (erreurs de lecture). Le creux donne le seuil "
    "qui sépare les erreurs des vrais k-mers."
)
