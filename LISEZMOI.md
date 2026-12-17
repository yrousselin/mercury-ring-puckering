# Analyse de la conformation des cycles (Cremer–Pople) pour Mercury

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25333643.svg)](https://doi.org/10.5281/zenodo.25333643)

*[English version: README.md](README.md)*

Script Python pour **Mercury** (CCDC). Il repère tous les cycles de 5 et 6 atomes de la structure ouverte et calcule leurs **paramètres de plissement de Cremer–Pople**. Les résultats s'affichent sous forme de rapport directement dans Mercury.

## Ce que fait le script

Pour chaque cycle de la structure courante :

- **Cycles à 5 atomes :** amplitude **Q₂** (Å) et phase **Φ₂** (°), avec le nom de la conformation (enveloppe *E* ou twist *T*, par exemple ¹E, ³T₂).
- **Cycles à 6 atomes :** amplitude totale **Q** (Å), **θ** et **φ** (°), avec la conformation de référence la plus proche (chaise, chaise inversée, bateau, twist-bateau, enveloppe, demi-chaise). En dessous de Q = 0,05 Å, le cycle est déclaré *quasi plan*.
- Un graphique par cycle : la roue de pseudorotation pour les cycles à 5 atomes, et une carte polaire (rayon = θ, angle = φ) pour les cycles à 6 atomes, avec les conformations de référence et la position de votre cycle.

Tout est regroupé dans un seul rapport HTML affiché par Mercury.

## Prérequis

| Quoi | Pourquoi | Où le trouver |
|---|---|---|
| **Mercury avec la CSD Python API** | exécute le script | [CCDC](https://www.ccdc.cam.ac.uk/) (licence CSD nécessaire) |
| numpy, matplotlib | calculs et graphiques | normalement déjà inclus dans la CSD Python API |

Il n'y a rien d'autre à installer.

## Installation

Les étapes sont les mêmes sur **macOS** et **Windows**.

1. Téléchargez `ring_puckering_mercury.py` : cliquez sur le nom du fichier ci-dessus, puis sur le bouton de **téléchargement** (icône flèche, en haut à droite de l'affichage du fichier).
2. Placez-le dans un dossier réservé à vos scripts Mercury, par exemple :
   - macOS : `~/Mercury_scripts/` (un dossier dans votre dossier personnel)
   - Windows : `C:\Users\<votre nom>\Mercury_scripts\`
3. Dans Mercury, ouvrez le menu **CSD Python API** → **Options…** → **Add Location**, puis choisissez ce dossier.
4. Le script apparaît alors dans le menu **CSD Python API** (selon la version de Mercury : **Calculate → Python Scripts**).

## Utilisation

1. Ouvrez une structure dans Mercury (fichier CIF ou entrée de la CSD).
2. Lancez **CSD Python API → ring_puckering_mercury**.
3. Le rapport s'ouvre dans Mercury au bout de quelques secondes.

**Remarque :** Φ dépend de l'atome de départ et du sens de parcours du cycle. Le script part toujours de l'atome d'indice le plus faible, puis va vers son voisin d'indice le plus faible : les résultats sont donc reproductibles.

## Limites

- Seuls les cycles de 5 et 6 atomes sont analysés.
- Pour les cycles à 6 atomes, le nom de la conformation est celui de la forme de référence *la plus proche* sur la sphère de Cremer–Pople. C'est une convention de classement, pas une frontière définie par Cremer et Pople.


## Comment citer

Si vous utilisez cet outil dans vos travaux, merci de le citer :

> Rousselin, Y. (2026). *Ring puckering analysis (Cremer–Pople) for Mercury* (version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25333643

Ce DOI renvoie toujours vers la dernière version ; chaque version a aussi son propre DOI sur Zenodo. Le bouton **Cite this repository** de GitHub donne la même référence aux formats APA et BibTeX.

## Crédits et références

- D. Cremer, J. A. Pople, *J. Am. Chem. Soc.* **1975**, 97, 1354–1358. Définition générale des coordonnées de plissement des cycles.
- Le script utilise la CSD Python API du Cambridge Crystallographic Data Centre (CCDC).
- Écrit par Yoann Rousselin avec l'aide de Claude (Anthropic) comme assistant de programmation.

## Licence

MIT. Voir [LICENSE](LICENSE). Vous pouvez utiliser, modifier et partager ce script librement, à condition de conserver la mention de copyright.

## Auteur

**Yoann Rousselin**, ingénieur de recherche CNRS (cristallographie), ICMUB, Dijon.
Questions ou signalement d'un problème : ouvrez une *Issue* sur cette page.
