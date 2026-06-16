"""
Génère les graphiques exportés pour chaque étape clé (livrable du sujet).

Usage :
    python export_images.py

Crée :
    exports/ac3_etape_XX.png        (une image par étape d'AC3)
    exports/regin_1_biparti.png
    exports/regin_2_couplage.png
    exports/regin_3_residu_scc.png
    exports/regin_4_filtrage.png
"""

from pathlib import Path

from core import ac3, dessin, regin

SORTIE = Path(__file__).resolve().parent / "exports"
SORTIE.mkdir(exist_ok=True)


def export_ac3():
    variables = ["X", "Y", "Z"]
    domaines = {"X": [1, 2], "Y": [1, 2], "Z": [1, 2]}
    contraintes = [("X", "<", "Y"), ("Y", "=", "Z")]
    positions = {"X": (0.5, 1.0), "Y": (1.0, 0.0), "Z": (0.0, 0.0)}

    etapes, _, _ = ac3.ac3(variables, domaines, contraintes)
    for i, etape in enumerate(etapes):
        fig = dessin.fig_ac3(etape, positions, contraintes, variables)
        chemin = SORTIE / f"ac3_etape_{i:02d}_{etape['type']}.png"
        fig.savefig(chemin, dpi=130, bbox_inches="tight")
        print("écrit :", chemin.name)
    return len(etapes)


def export_regin():
    variables = ["x1", "x2", "x3", "x4"]
    domaines = {"x1": [1, 2], "x2": [1, 2], "x3": [2, 3], "x4": [2, 3, 4, 5]}
    resultat = regin.filtrer(variables, domaines)

    figures = {
        "regin_1_biparti.png": dessin.fig_regin_biparti(variables, domaines),
        "regin_2_couplage.png": dessin.fig_regin_biparti(variables, domaines, resultat["couplage"]),
        "regin_3_residu_scc.png": dessin.fig_regin_residu(variables, domaines, resultat),
        "regin_4_filtrage.png": dessin.fig_regin_final(variables, domaines, resultat),
    }
    for nom, fig in figures.items():
        fig.savefig(SORTIE / nom, dpi=130, bbox_inches="tight")
        print("écrit :", nom)


if __name__ == "__main__":
    n = export_ac3()
    export_regin()
    print(f"\nTerminé : {n} images AC3 + 4 images Régin dans {SORTIE}")
