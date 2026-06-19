"""Exercice 2 — Visualisation pas à pas du filtrage de Régin (AllDifferent)."""

import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[2]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from core import dessin, regin  # noqa: E402

st.set_page_config(page_title="Exercice 2 — Régin", page_icon="🎯", layout="wide")
st.title("🎯 Exercice 2 — Filtrage AllDifferent (Régin)")

# Données imposées (modifiables) --------------------------------------------
st.sidebar.header("Domaines des variables")
defauts = {"x1": "1,2", "x2": "1,2", "x3": "2,3", "x4": "2,3,4,5"}
variables = ["x1", "x2", "x3", "x4"]
domaines = {}
for v in variables:
    txt = st.sidebar.text_input(f"D({v})", defauts[v])
    domaines[v] = [int(x) for x in txt.replace(" ", "").split(",") if x != ""]

resultat = regin.filtrer(variables, domaines)

# Navigation entre les 4 vues ------------------------------------------------
VUES = ["1. Graphe biparti", "2. Couplage maximum", "3. Graphe de résidu (SCC)", "4. Filtrage final"]
if "regin_i" not in st.session_state:
    st.session_state["regin_i"] = 0
i = st.session_state["regin_i"]

c1, c2, c3 = st.columns([1, 2, 1])
if c1.button("◀ Précédent", disabled=(i == 0), use_container_width=True):
    st.session_state["regin_i"] = i - 1
    st.rerun()
c2.markdown(f"<center><b>{VUES[i]}</b></center>", unsafe_allow_html=True)
if c3.button("Suivant ▶", disabled=(i == len(VUES) - 1), use_container_width=True):
    st.session_state["regin_i"] = i + 1
    st.rerun()

gauche, droite = st.columns([3, 2])

# --- Vue courante ----------------------------------------------------------
with gauche:
    if i == 0:
        st.pyplot(dessin.fig_regin_biparti(variables, domaines))
        st.caption("Variables à gauche, valeurs à droite. Une arête = valeur possible.")
    elif i == 1:
        st.pyplot(dessin.fig_regin_biparti(variables, domaines, resultat["couplage"]))
        if resultat["complet"]:
            st.success("Couplage complet trouvé : toutes les variables sont appariées.")
        else:
            st.error("Pas de couplage complet → la contrainte est insatisfaisable.")
    elif i == 2:
        st.pyplot(dessin.fig_regin_residu(variables, domaines, resultat))
        st.caption("Arêtes orientées (couplage : variable→valeur ; hors couplage : valeur→variable). "
                   "Même couleur = même composante fortement connexe (SCC).")
    else:
        st.pyplot(dessin.fig_regin_final(variables, domaines, resultat))
        st.caption("Rouge pointillé = arête supprimée. Vert = couplage. Gris = conservée.")

with droite:
    if i == 1:
        st.subheader("Couplage")
        st.table(pd.DataFrame(
            [{"variable": v, "valeur": resultat["couplage"].get(v)} for v in variables]
        ))
    elif i in (2, 3):
        st.subheader("Décision par arête")
        st.dataframe(pd.DataFrame(
            [{"arête": f"({a['var']}, {a['val']})",
              "conservée ?": "✅" if a["conserve"] else "❌",
              "raison": a["raison"]}
             for a in resultat["arcs"]]
        ), hide_index=True, use_container_width=True)

# --- Tableau comparatif (livrable) -----------------------------------------
st.divider()
st.subheader("Tableau comparatif — domaines avant / après (livrable)")
st.table(pd.DataFrame(
    [{"variable": v,
      "avant": "{" + ", ".join(map(str, resultat["domaines_avant"][v])) + "}",
      "après": "{" + ", ".join(map(str, resultat["domaines_apres"][v])) + "}"}
     for v in variables]
))

st.caption(
    "Avec l'exemple imposé, le filtrage GAC complet retire aussi la valeur 3 de "
    "D(x4), en plus de la valeur 2 : si x4=3, x3 (privé de 2 par x1/x2) n'a plus "
    "aucune valeur possible. D(x4) = {4, 5} est donc le résultat correct, même si "
    "le schéma du sujet ne montre que le retrait de la valeur 2."
)
