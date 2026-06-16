"""
Fonctions de dessin (matplotlib) pour les visualisations AC3 et Régin.
Ne dépend pas de Streamlit : renvoie des figures matplotlib.
"""

from __future__ import annotations

from typing import Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch  # noqa: E402

# Palette pour colorer les composantes fortement connexes (SCC).
COULEURS_SCC = ["#bfdbfe", "#bbf7d0", "#fde68a", "#fbcfe8", "#ddd6fe",
                "#fed7aa", "#a7f3d0", "#fecaca"]


# =========================================================================== #
# AC3
# =========================================================================== #
def fig_ac3(etape: dict, positions: Dict[str, tuple], contraintes, variables):
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    ax.set_xlim(-0.4, 1.4)
    ax.set_ylim(-0.5, 1.3)
    ax.axis("off")

    # Arêtes de contrainte (gris clair) entre variables liées.
    for a, op, b in contraintes:
        xa, ya = positions[a]
        xb, yb = positions[b]
        ax.plot([xa, xb], [ya, yb], color="#cbd5e1", lw=2, zorder=1)
        ax.text((xa + xb) / 2, (ya + yb) / 2 + 0.06, f"{a}{op}{b}",
                fontsize=9, color="#64748b", ha="center")

    # Arc en cours de traitement : flèche orange (rouge si échec).
    arc = etape.get("arc")
    if arc:
        xi, xj = arc
        couleur = "#dc2626" if etape["type"] == "fail" else "#f59e0b"
        p1, p2 = positions[xi], positions[xj]
        fleche = FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=20,
                                 color=couleur, lw=3, shrinkA=22, shrinkB=22, zorder=2)
        ax.add_patch(fleche)

    # Nœuds + domaines.
    supprimees = etape.get("supprimees", {})
    for v in variables:
        x, y = positions[v]
        ax.add_patch(Circle((x, y), 0.13, facecolor="#e0f2fe",
                            edgecolor="#0369a1", lw=2, zorder=3))
        ax.text(x, y + 0.005, v, fontsize=14, fontweight="bold",
                ha="center", va="center", zorder=4)
        # Domaine sous le nœud.
        dom = etape["domaines"][v]
        ax.text(x, y - 0.22, "{" + ", ".join(map(str, dom)) + "}",
                fontsize=11, ha="center", color="#0f172a")
        # Valeurs barrées à cette étape (en rouge).
        if v in supprimees:
            ax.text(x, y - 0.36, "✗ " + ", ".join(map(str, supprimees[v])),
                    fontsize=10, ha="center", color="#dc2626", fontweight="bold")

    fig.tight_layout()
    return fig


# =========================================================================== #
# Régin — graphe biparti (étapes 1 et 2)
# =========================================================================== #
def _positions_biparti(variables, valeurs):
    pos = {}
    for i, v in enumerate(variables):
        pos[f"x:{v}"] = (0.0, -i)
    for j, val in enumerate(valeurs):
        pos[f"v:{val}"] = (2.0, -j)
    return pos


def _valeurs_triees(variables, domaines):
    return sorted({d for var in variables for d in domaines[var]})


def fig_regin_biparti(variables, domaines, couplage=None):
    """Graphe biparti ; si `couplage` fourni, surligne les arêtes du couplage."""
    valeurs = _valeurs_triees(variables, domaines)
    pos = _positions_biparti(variables, valeurs)
    fig, ax = plt.subplots(figsize=(5.0, max(3.0, 0.8 * max(len(variables), len(valeurs)))))
    ax.axis("off")

    for var in variables:
        for val in domaines[var]:
            x1, y1 = pos[f"x:{var}"]
            x2, y2 = pos[f"v:{val}"]
            dans = couplage is not None and couplage.get(var) == val
            ax.plot([x1, x2], [y1, y2],
                    color="#16a34a" if dans else "#cbd5e1",
                    lw=3.2 if dans else 1.2, zorder=1)

    _dessiner_noeuds_biparti(ax, variables, valeurs, pos)
    fig.tight_layout()
    return fig


def fig_regin_residu(variables, domaines, resultat):
    """Graphe de résidu orienté, nœuds coloriés par SCC."""
    valeurs = _valeurs_triees(variables, domaines)
    pos = _positions_biparti(variables, valeurs)
    scc = resultat["scc"]
    fig, ax = plt.subplots(figsize=(5.4, max(3.0, 0.8 * max(len(variables), len(valeurs)))))
    ax.axis("off")

    for source, cibles in resultat["adj"].items():
        for cible in cibles:
            p1, p2 = pos[source], pos[cible]
            ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=14,
                                         color="#94a3b8", lw=1.6,
                                         shrinkA=16, shrinkB=16, zorder=1))

    _dessiner_noeuds_biparti(ax, variables, valeurs, pos, scc=scc)
    fig.tight_layout()
    return fig


def fig_regin_final(variables, domaines, resultat):
    """Graphe biparti final : arêtes supprimées en rouge pointillé."""
    valeurs = _valeurs_triees(variables, domaines)
    pos = _positions_biparti(variables, valeurs)
    fig, ax = plt.subplots(figsize=(5.0, max(3.0, 0.8 * max(len(variables), len(valeurs)))))
    ax.axis("off")

    statut = {(a["var"], a["val"]): a for a in resultat["arcs"]}
    for var in variables:
        for val in domaines[var]:
            x1, y1 = pos[f"x:{var}"]
            x2, y2 = pos[f"v:{val}"]
            a = statut[(var, val)]
            if not a["conserve"]:
                ax.plot([x1, x2], [y1, y2], color="#dc2626", lw=2, ls="--", zorder=1)
            elif a["dans_couplage"]:
                ax.plot([x1, x2], [y1, y2], color="#16a34a", lw=3, zorder=1)
            else:
                ax.plot([x1, x2], [y1, y2], color="#cbd5e1", lw=1.4, zorder=1)

    _dessiner_noeuds_biparti(ax, variables, valeurs, pos)
    fig.tight_layout()
    return fig


def _dessiner_noeuds_biparti(ax, variables, valeurs, pos, scc=None):
    for var in variables:
        x, y = pos[f"x:{var}"]
        coul = "#e0f2fe"
        if scc is not None:
            coul = COULEURS_SCC[scc.get(f"x:{var}", 0) % len(COULEURS_SCC)]
        ax.add_patch(Circle((x, y), 0.22, facecolor=coul, edgecolor="#0369a1",
                            lw=2, zorder=3))
        ax.text(x, y, var, fontsize=11, fontweight="bold", ha="center", va="center", zorder=4)
    for val in valeurs:
        x, y = pos[f"v:{val}"]
        coul = "#fef9c3"
        if scc is not None:
            coul = COULEURS_SCC[scc.get(f"v:{val}", 0) % len(COULEURS_SCC)]
        ax.add_patch(Circle((x, y), 0.22, facecolor=coul, edgecolor="#a16207",
                            lw=2, zorder=3))
        ax.text(x, y, str(val), fontsize=11, fontweight="bold", ha="center", va="center", zorder=4)

    lim_y = -max(len(variables), len(valeurs))
    ax.set_xlim(-0.6, 2.6)
    ax.set_ylim(lim_y - 0.4, 0.6)
    ax.text(0.0, 0.45, "Variables", fontsize=10, ha="center", color="#0369a1", fontweight="bold")
    ax.text(2.0, 0.45, "Valeurs", fontsize=10, ha="center", color="#a16207", fontweight="bold")
