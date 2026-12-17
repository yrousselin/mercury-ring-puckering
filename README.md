# Ring puckering analysis (Cremer–Pople) for Mercury

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25333643.svg)](https://doi.org/10.5281/zenodo.25333643)

*[Version française : LISEZMOI.md](LISEZMOI.md)*

A Python script for **Mercury** (CCDC) that finds every 5- and 6-membered ring in the structure you have open and computes its **Cremer–Pople puckering parameters**. The results appear as a report directly in Mercury.

## What it does

For each ring of the current structure:

- **5-membered rings:** puckering amplitude **Q₂** (Å) and phase angle **Φ₂** (°), with the conformation name (envelope *E* or twist *T*, e.g. ¹E, ³T₂).
- **6-membered rings:** total amplitude **Q** (Å), **θ** and **φ** (°), with the closest canonical conformation (chair, inverted chair, boat, twist-boat, envelope, half-chair). Rings with Q < 0.05 Å are reported as *nearly planar*.
- One plot per ring: a pseudorotation wheel for 5-membered rings, and a polar map (radius = θ, angle = φ) for 6-membered rings, showing the reference conformations and your ring.

Everything is gathered in a single HTML report shown by Mercury. The report is in French.

## Requirements

| What | Why | Where to get it |
|---|---|---|
| **Mercury with the CSD Python API** | runs the script | [CCDC](https://www.ccdc.cam.ac.uk/) (requires a CSD licence) |
| numpy, matplotlib | calculations and plots | normally already included in the CSD Python API |

Nothing else needs to be installed.

## Installation

The steps are the same on **macOS** and **Windows**.

1. Download `ring_puckering_mercury.py`: click the file name above, then the **download** button (arrow icon, top right of the file view).
2. Put it in a folder that you keep for your Mercury scripts, for example:
   - macOS: `~/Mercury_scripts/` (a folder in your home directory)
   - Windows: `C:\Users\<your name>\Mercury_scripts\`
3. In Mercury, open the **CSD Python API** menu → **Options…** → **Add Location**, and choose that folder.
4. The script now appears in the **CSD Python API** menu (on some Mercury versions: **Calculate → Python Scripts**).

## Usage

1. Open a structure in Mercury (CIF file or CSD entry).
2. Run **CSD Python API → ring_puckering_mercury**.
3. The report opens in Mercury after a few seconds.

**Note:** Φ depends on where numbering starts and on the direction around the ring. The script always starts from the ring atom with the lowest index and moves towards its lowest-index neighbour, so results are reproducible.

## Limitations

- Only 5- and 6-membered rings are analysed.
- For 6-membered rings, the conformation name is the *closest* reference form on the Cremer–Pople sphere. This is a classification convention, not a sharp boundary defined by Cremer and Pople.


## How to cite

If you use this tool in your work, please cite it:

> Rousselin, Y. (2026). *Ring puckering analysis (Cremer–Pople) for Mercury* (version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25333643

This DOI always points to the latest version; each release also has its own DOI on Zenodo. The **Cite this repository** button on GitHub gives the same reference in APA and BibTeX formats.

## Credits and references

- D. Cremer, J. A. Pople, *J. Am. Chem. Soc.* **1975**, 97, 1354–1358. General definition of ring puckering coordinates.
- The script uses the CSD Python API from the Cambridge Crystallographic Data Centre (CCDC).
- Written by Yoann Rousselin with the help of Claude (Anthropic) as a coding assistant.

## Licence

MIT. See [LICENSE](LICENSE). You can use, modify and share this script freely, provided you keep the copyright notice.

## Author

**Yoann Rousselin**, CNRS research engineer (X-ray crystallography), ICMUB, Dijon (France).
Questions or bug reports: please open an *Issue* on this page.
