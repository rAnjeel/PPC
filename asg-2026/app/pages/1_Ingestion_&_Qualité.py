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
st.session_state["reads_filtres"] = reads  # pas de filtre compliqué : on garde tout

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

# 3) k-mers + histogramme ----------------------------------------------------
st.subheader("Découpage en k-mers")
k = st.selectbox("Taille des k-mers (k)", [15, 21, 25], index=1)

spectre = kmers.compter_kmers([r.sequence for r in reads], k)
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
