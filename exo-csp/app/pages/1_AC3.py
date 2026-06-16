"""Exercice 1 — Visualisation pas à pas de AC3."""

import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[2]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from core import ac3, dessin  # noqa: E402

st.set_page_config(page_title="Exercice 1 — AC3", page_icon="🔗", layout="wide")
st.title("🔗 Exercice 1 — Arc-consistance (AC3)")

# Données imposées par le sujet (modifiables) -------------------------------
st.sidebar.header("Données du problème")
variables = ["X", "Y", "Z"]
dom_x = st.sidebar.text_input("D(X)", "1,2")
dom_y = st.sidebar.text_input("D(Y)", "1,2")
dom_z = st.sidebar.text_input("D(Z)", "1,2")
st.sidebar.caption("Contraintes : X < Y et Y = Z")


def parse(txt):
    return [int(v) for v in txt.replace(" ", "").split(",") if v != ""]


domaines = {"X": parse(dom_x), "Y": parse(dom_y), "Z": parse(dom_z)}
contraintes = [("X", "<", "Y"), ("Y", "=", "Z")]
positions = {"X": (0.5, 1.0), "Y": (1.0, 0.0), "Z": (0.0, 0.0)}

# (Re)calcul des étapes si les données changent -----------------------------
cle = str(domaines)
if st.session_state.get("ac3_cle") != cle:
    etapes, _, _ = ac3.ac3(variables, domaines, contraintes)
    st.session_state["ac3_etapes"] = etapes
    st.session_state["ac3_i"] = 0
    st.session_state["ac3_cle"] = cle

etapes = st.session_state["ac3_etapes"]
i = st.session_state["ac3_i"]

# Navigation ----------------------------------------------------------------
c1, c2, c3 = st.columns([1, 2, 1])
if c1.button("◀ Précédent", disabled=(i == 0), use_container_width=True):
    st.session_state["ac3_i"] = max(0, i - 1)
    st.rerun()
c2.markdown(f"<center>Étape <b>{i + 1}</b> / {len(etapes)}</center>", unsafe_allow_html=True)
if c3.button("Suivant ▶", disabled=(i == len(etapes) - 1), use_container_width=True):
    st.session_state["ac3_i"] = min(len(etapes) - 1, i + 1)
    st.rerun()

etape = etapes[i]

# Message de l'étape --------------------------------------------------------
if etape["type"] == "fail":
    st.error(etape["message"])
elif etape["type"] == "final":
    st.success(etape["message"])
else:
    st.info(etape["message"])

# Graphe + file -------------------------------------------------------------
gauche, droite = st.columns([3, 2])
with gauche:
    st.pyplot(dessin.fig_ac3(etape, positions, contraintes, variables))

with droite:
    st.subheader("File des arcs (Q)")
    if etape["queue"]:
        df = pd.DataFrame(
            [{"arc": f"({a}, {b})",
              "réinséré ?": "♻️" if (a, b) in etape.get("reinseres", []) else ""}
             for a, b in etape["queue"]]
        )
        st.dataframe(df, hide_index=True, use_container_width=True)
    else:
        st.write("_(file vide)_")

    st.subheader("Domaines")
    st.table(pd.DataFrame(
        [{"variable": v, "domaine": "{" + ", ".join(map(str, etape["domaines"][v])) + "}"}
         for v in variables]
    ))
