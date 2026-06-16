"""
Interface simple : énumérer les mots à distance de Levenshtein <= k d'un mot M.

Lancement :
    python -m streamlit run app.py
"""

import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parent
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from core import levenshtein  # noqa: E402

st.set_page_config(page_title="Mots à distance de Levenshtein", page_icon="🔤")
st.title("🔤 Mots à distance de Levenshtein")
st.write(
    "Donne un mot **M** et un seuil **k** : l'appli liste tous les mots "
    "(formés avec l'alphabet malgache) dont la distance de Levenshtein avec M "
    "est inférieure ou égale à k."
)

# --- Saisies ---------------------------------------------------------------
mot = st.text_input("Mot de référence M", value="vato").strip().lower()
k = st.selectbox("Seuil k", [0, 1, 2, 3], index=2)
alphabet = st.text_input("Alphabet utilisé", value=levenshtein.ALPHABET_MALGACHE).strip()

# Avertissement de volume pour k élevé.
if k >= 3:
    st.info("k = 3 peut produire beaucoup de mots et prendre quelques secondes.")

# --- Calcul ----------------------------------------------------------------
if st.button("Énumérer", type="primary") and mot:
    resultat = levenshtein.enumerer_liste(mot, k, alphabet)

    st.success(f"{len(resultat)} mots trouvés à distance ≤ {k} de « {mot} ».")

    df = pd.DataFrame(resultat, columns=["mot", "distance"])
    st.dataframe(df, hide_index=True, use_container_width=True, height=420)

    # Téléchargement de la liste complète.
    st.download_button(
        "⬇️ Télécharger la liste (CSV)",
        data=df.to_csv(index=False).encode("utf-8"),
        file_name=f"mots_{mot}_k{k}.csv",
        mime="text/csv",
    )
