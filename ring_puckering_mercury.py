# -*- coding: utf-8 -*-
"""
Analyse de Puckering (Cremer-Pople) pour Mercury (CCDC)
- Détecte les cycles de 5 et 6 atomes
- Calcule Q, Phi (5 atomes) et Q, Theta, Phi (6 atomes)
- Génère un graphique par cycle et un rapport HTML unique
"""
import io
import html
import base64
import traceback
import numpy as np
import matplotlib
matplotlib.use('Agg')  # mode non interactif
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from ccdc.utilities import ApplicationInterface

R_MAX = 0.45
LABEL_RADIUS = 1.15

ENVELOPES = ["¹E", "E₂", "³E", "E₄", "⁵E", "E₁", "²E", "E₃", "⁴E", "E₅"]   # phi = 36*k
TWISTS = ["¹T₂", "³T₂", "³T₄", "⁵T₄", "⁵T₁", "²T₁", "²T₃", "⁴T₃", "⁴T₅", "¹T₅"]  # phi = 36*k + 18


# ------------------------------------------------------------------ GÉOMÉTRIE
def ordered_ring_atoms(ring):
    """Renvoie les atomes du cycle dans l'ordre de connectivité (indispensable
    pour Cremer-Pople : l'ordre séquentiel autour du cycle doit être respecté)."""
    atoms = list(ring.atoms)
    by_index = {a.index: a for a in atoms}
    start = min(atoms, key=lambda a: a.index)
    order = [start]
    seen = {start.index}
    while len(order) < len(atoms):
        nxt = [n for n in order[-1].neighbours
               if n.index in by_index and n.index not in seen]
        if not nxt:
            raise ValueError("Cycle non séquentiel (atomes non connectés en boucle).")
        nxt.sort(key=lambda a: a.index)
        order.append(by_index[nxt[0].index])
        seen.add(nxt[0].index)
    return order


def atom_xyz(atom):
    c = atom.coordinates  # déjà en coordonnées CARTÉSIENNES (Å) dans l'API CCDC
    if c is None:
        raise ValueError(f"L'atome {atom.label} n'a pas de coordonnées 3D.")
    return [c.x, c.y, c.z]


def cremer_pople(coords):
    """Paramètres de Cremer-Pople (1975) pour N = 5 ou 6.
    coords : tableau (N, 3) en Å, atomes dans l'ordre séquentiel du cycle."""
    coords = np.asarray(coords, dtype=float)
    N = len(coords)
    j = np.arange(N)
    r = coords - coords.mean(axis=0)

    # Plan moyen de Cremer-Pople
    ang = 2 * np.pi * j / N
    R1 = np.sum(r * np.sin(ang)[:, None], axis=0)
    R2 = np.sum(r * np.cos(ang)[:, None], axis=0)
    n = np.cross(R1, R2)
    n /= np.linalg.norm(n)
    z = r @ n  # déplacements hors du plan moyen

    # Amplitude / phase du mode m = 2
    arg = 2 * np.pi * 2 * j / N
    q2c = np.sqrt(2.0 / N) * np.sum(z * np.cos(arg))
    q2s = -np.sqrt(2.0 / N) * np.sum(z * np.sin(arg))
    q2 = float(np.hypot(q2c, q2s))
    phi2 = float(np.degrees(np.arctan2(q2s, q2c)) % 360)

    if N == 5:
        return {"Q": q2, "Phi": phi2}

    q3 = float(np.sqrt(1.0 / N) * np.sum(((-1.0) ** j) * z))
    Q = float(np.hypot(q2, q3))
    theta = float(np.degrees(np.arctan2(q2, q3))) if Q > 1e-9 else 0.0
    return {"Q": Q, "Theta": theta, "Phi": phi2}


# ------------------------------------------------------------------ CONFORMATIONS
def get_5atom_conformation(phi):
    idx = int(round((phi % 360) / 18.0)) % 20
    k = idx // 2
    return ENVELOPES[k] + " (enveloppe)" if idx % 2 == 0 else TWISTS[k] + " (twist)"


# Formes canoniques à 6 atomes (theta, phi) - Cremer & Pople 1975 / nomenclature IUPAC
# (les positions ont été vérifiées par la symétrie des déplacements z_j : Cs ou C2)
def _canonical_6():
    forms = [("Chaise (chair)", 0.0, 0.0), ("Chaise inversée (inverted chair)", 180.0, 0.0)]
    for k in range(6):
        forms.append(("Bateau (boat)", 90.0, 60.0 * k))
        forms.append(("Twist-boat (skew-boat)", 90.0, 60.0 * k + 30))
        forms.append(("Enveloppe (envelope)", 54.74, 60.0 * k))
        forms.append(("Enveloppe (envelope)", 125.26, 60.0 * k))
        forms.append(("Demi-chaise (half-chair)", 50.77, 60.0 * k + 30))
        forms.append(("Demi-chaise (half-chair)", 129.23, 60.0 * k + 30))
    return forms


def _unit(theta, phi):
    t, p = np.radians(theta), np.radians(phi)
    return np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])


def get_6atom_conformation(Q, theta, phi):
    """Forme canonique la plus proche (distance angulaire sur la sphère de Cremer-Pople).
    Les « zones » sont donc les cellules de Voronoï des 38 formes de référence : c'est une
    convention de classement, pas une frontière définie par Cremer-Pople."""
    if Q < 0.05:
        return "Quasi plan"
    v = _unit(theta, phi)
    best = max(_canonical_6(), key=lambda f: float(np.dot(v, _unit(f[1], f[2]))))
    return best[0]


# ------------------------------------------------------------------ GRAPHIQUES
def generate_cremer_5_plot(Q, Phi):
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(111, polar=True)
    width = np.radians(18)
    for k in range(10):
        pe, pt = np.radians(36 * k), np.radians(36 * k + 18)
        ax.bar(pe, R_MAX, width=width, color="lightgreen", alpha=0.35, edgecolor="none")
        ax.bar(pt, R_MAX, width=width, color="lightpink", alpha=0.35, edgecolor="none")
        ax.text(pe, R_MAX * LABEL_RADIUS, ENVELOPES[k], ha="center", va="center",
                fontsize=10, color="darkgreen", fontweight="bold")
        ax.text(pt, R_MAX * LABEL_RADIUS, TWISTS[k], ha="center", va="center",
                fontsize=9, color="darkred")
    ax.scatter(np.radians(Phi), min(Q, R_MAX), color="blue", s=90, zorder=5, edgecolor="black")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, R_MAX)
    ax.legend(handles=[Patch(color="lightgreen", alpha=0.6, label="Enveloppe (E), φ = 36°·k"),
                       Patch(color="lightpink", alpha=0.6, label="Twist (T), φ = 36°·k + 18°"),
                       plt.Line2D([], [], marker="o", color="w", markerfacecolor="blue",
                                  markeredgecolor="black", markersize=9, label="Composé")],
              loc="upper right", bbox_to_anchor=(1.35, 1.12), fontsize=8)
    ax.set_title("Pseudorotation (cycle à 5 atomes)", va="bottom", pad=40)
    ax.set_yticks([0.1, 0.2, 0.3, 0.4])
    ax.set_yticklabels([f"{v:.1f} Å" for v in [0.1, 0.2, 0.3, 0.4]], color="darkblue")
    ax.set_xticks(np.radians(np.arange(0, 360, 36)))
    ax.set_xticklabels([f"{a}°" for a in range(0, 360, 36)], color="darkorange")
    fig.tight_layout()
    return fig


def generate_cremer_6_plot(Theta, Phi):
    """Projection polaire : rayon = Theta (0-180°), angle = Phi."""
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(111, polar=True)
    for t, col, lab in [(0, "green", "Chaise (θ=0°)"), (180, "darkgreen", "Chaise inversée (θ=180°)")]:
        ax.scatter([0], [t], color=col, marker="s", s=60, label=lab, zorder=3)
    ph = np.radians(np.arange(0, 360, 60))
    ax.scatter(ph, [90] * 6, color="royalblue", marker="^", s=60, label="Bateaux (θ=90°)", zorder=3)
    ax.scatter(ph + np.radians(30), [90] * 6, color="deeppink", marker="D", s=50,
               label="Twist-boats (θ=90°)", zorder=3)
    for th, lab in [(54.74, "Enveloppes (θ=54,7°)"), (125.26, None)]:
        ax.scatter(ph, [th] * 6, color="orange", marker="o", s=40, label=lab, zorder=3)
    for th, lab in [(50.77, "Demi-chaises (θ=50,8°)"), (129.23, None)]:
        ax.scatter(ph + np.radians(30), [th] * 6, color="purple", marker="v", s=40, label=lab, zorder=3)
    ax.scatter(np.radians(Phi), Theta, color="red", s=110, edgecolor="black", zorder=5, label="Composé")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 180)
    ax.set_yticks([30, 60, 90, 120, 150, 180])
    ax.set_yticklabels([f"{x}°" for x in [30, 60, 90, 120, 150, 180]], color="darkblue")
    ax.set_xticks(np.radians(np.arange(0, 360, 30)))
    ax.set_xticklabels([f"{a}°" for a in range(0, 360, 30)], color="darkorange")
    ax.set_title("Carte polaire Cremer-Pople (cycle à 6 atomes)\nrayon = Θ, angle = Φ", va="bottom", pad=20)
    ax.legend(loc="upper right", bbox_to_anchor=(1.35, 1.12), fontsize=8)
    fig.tight_layout()
    return fig


def fig_to_base64(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", bbox_inches="tight", dpi=110)
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("utf-8")


# ------------------------------------------------------------------ RAPPORT HTML
def html_report(identifier, results):
    h = [
        "<html><head><meta charset='utf-8'><style>",
        "body{font-family:sans-serif;margin:20px;}",
        "h2{color:#2c3e50;} h3{color:#3498db;margin-top:1em;}",
        "table{border-collapse:collapse;margin:1em 0;width:100%;}",
        "td,th{border:1px solid #ddd;padding:8px;text-align:left;}",
        "th{background:#f2f2f2;} td.n{text-align:right;font-family:monospace;}",
        "img{max-width:100%;height:auto;margin:10px 0;border:1px solid #ddd;}",
        ".cycle{margin-bottom:30px;border-bottom:1px solid #eee;padding-bottom:20px;}",
        "</style></head><body>",
        f"<h2>Analyse de Puckering (Cremer-Pople) - {html.escape(str(identifier))}</h2>",
    ]
    if not results:
        h.append("<p>⚠️ Aucun cycle de 5 ou 6 atomes détecté.</p>")
    for i, res in enumerate(results, 1):
        h.append(f"<div class='cycle'><h3>Cycle {i} : {html.escape(' - '.join(res['atoms']))}</h3>")
        h.append("<table><tr><th>Paramètre</th><th>Valeur</th><th>Conformation</th></tr>")
        if res["type"] == 5:
            h.append(f"<tr><td>Q₂ (Å)</td><td class='n'>{res['Q']:.4f}</td><td rowspan='2'>{res['conf']}</td></tr>")
            h.append(f"<tr><td>Φ₂ (°)</td><td class='n'>{res['Phi']:.1f}</td></tr>")
        else:
            h.append(f"<tr><td>Q (Å)</td><td class='n'>{res['Q']:.4f}</td><td rowspan='3'>{res['conf']}</td></tr>")
            h.append(f"<tr><td>Θ (°)</td><td class='n'>{res['Theta']:.1f}</td></tr>")
            h.append(f"<tr><td>Φ (°)</td><td class='n'>{res['Phi']:.1f}</td></tr>")
        h.append("</table>")
        h.append(f"<img src='data:image/png;base64,{res['plot_b64']}' alt='Cremer-Pople'>")
        h.append("</div>")
    h.append("<p><i>Note : Φ dépend du sens de numérotation et de l'atome de départ ; "
             "ici le premier atome est celui d'indice le plus faible, parcours vers le voisin d'indice le plus faible.</i></p>")
    h.append("</body></html>")
    return "\n".join(h)


# ------------------------------------------------------------------ MAIN
def analyse_molecule(molecule):
    results = []
    for ring in molecule.rings:
        if len(ring.atoms) not in (5, 6):
            continue
        atoms = ordered_ring_atoms(ring)
        coords = [atom_xyz(a) for a in atoms]
        res = cremer_pople(coords)
        res["type"] = len(atoms)
        res["atoms"] = [a.label for a in atoms]
        if len(atoms) == 5:
            res["conf"] = get_5atom_conformation(res["Phi"])
            res["plot_b64"] = fig_to_base64(generate_cremer_5_plot(res["Q"], res["Phi"]))
        else:
            res["conf"] = get_6atom_conformation(res["Q"], res["Theta"], res["Phi"])
            res["plot_b64"] = fig_to_base64(generate_cremer_6_plot(res["Theta"], res["Phi"]))
        results.append(res)
    return results


def main():
    helper = ApplicationInterface()
    try:
        entry = helper.current_entry
        if entry is None:
            raise ValueError("Aucune entrée courante dans Mercury.")
        molecule = entry.molecule
        results = analyse_molecule(molecule)
        content = html_report(getattr(helper, "identifier", "") or entry.identifier, results)
    except Exception as e:
        content = ("<html><body><h2>Erreur - Analyse de Puckering</h2>"
                   f"<p style='color:red'>⚠️ {html.escape(str(e))}</p>"
                   f"<pre>{html.escape(traceback.format_exc())}</pre></body></html>")
    with open(helper.output_html_file, "w", encoding="utf-8") as f:
        f.write(content)


if __name__ == "__main__":
    main()