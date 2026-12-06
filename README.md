# SN1/SN2 Predictor Engine

This branch runs the predictor in a Next.js web interface backed by Python and RDKit. The original Tkinter notebook is also included.

## Run the web app

Install Node.js 22.16 or later and activate a Python environment with RDKit and NumPy. For a new Conda environment, run:

```sh
conda create -n pathway-web -c conda-forge python=3.13 rdkit numpy
conda activate pathway-web
```

From the repository root on this branch:

```sh
npm ci
npm run dev
```

Open the local URL printed by Next.js and select **Predict reaction** to run the prefilled bromoethane example. Switch between **2D** and **3D**, select a pathway, and play or scrub the timeline. SMILES inputs work offline after installation. IUPAC names use the OPSIN service.

For elimination, enter 2-bromobutane (`CC(Br)CC`), select **E1** or **E2** under **Reaction**, then predict. Select an alkene in **Predicted pathway** to inspect its bond-line product or play its animation. E1 shows ionization followed by proton removal. E2 shows concerted anti elimination. These examples cover direct beta elimination from alkyl halides. Regioisomers are listed by connectivity; the viewer does not predict their yields or resolve E/Z ratios. **Compare pathways** includes elimination candidates at high temperature.

In fullscreen, click an atom to look from its position. **Exit atom POV** returns to an overview at the same timeline position. Drag to orbit, right-drag to pan, or scroll to zoom.

The server uses the active environment's `python`. Set `PREDICTOR_PYTHON` to an absolute interpreter path if needed. For a production build, run `npm run build` followed by `npm start` from the repository root, with the Python environment active.

## Build a substrate

Open **Molecule builder**. Start with the carbon atom, select an attachment site in the drawing, choose an element or group and a bond order, then click **Attach**. **Close a ring** connects two existing atoms. **Undo** reverses the last accepted edit. RDKit checks each attachment before the drawing changes.

The editor shows the canonical SMILES and looks up the IUPAC name. A small set of common names works offline. Other names require PubChem or NCI's Chemical Identifier Resolver and may be unavailable for a valid structure. Choose SN1, SN2, E1, E2, or the pathway comparison, then use the molecule in the reaction conditions form.

## Interpreting and checking the results

Click a mechanism percentage or the selected pathway share for its scoring explanation. The percentages distribute heuristic weight over eligible pathways. Only experiments under the specified conditions can establish actual product proportions. A product accessible by two mechanisms may require kinetic or stereochemical evidence to distinguish them.

Run `python -m unittest discover` in the RDKit environment. The complex-substrate checks compare expected isomeric SMILES for benzylic substitution and inversion, cycloalkyl elimination, substituted cyclohexane epimers, allylic dienes and polyene regioisomers. For menthyl chloride the conformer check retains the less substituted alkene. For neomenthyl chloride it also allows the more substituted alkene. Their product ratios and rate difference remain undetermined by this model. [Published cyclohexane example](https://openstax.org/books/organic-chemistry/pages/11-9-the-e2-reaction-and-cyclohexane-conformation)

## What It Does

Given a substrate molecule, this tool predicts whether an SN1 or SN2 reaction 
mechanism is favoured based on key structural and chemical factors including:

- Substrate class (primary, secondary, tertiary)
- Nucleophile strength
- Solvent polarity
- Leaving group ability
- Steric hindrance

The prediction engine encodes established organic chemistry principles into a 
rule-based decision framework, making it a practical educational and analytical 
tool for students and researchers exploring nucleophilic substitution chemistry.

## Motivation

SN1 and SN2 mechanisms are foundational to organic and materials chemistry — 
governing how molecules react, transform, and form new compounds. This project 
was built out of curiosity: to understand whether the decision rules chemists 
apply intuitively could be formalised computationally. The result is a working 
predictor that bridges chemistry knowledge and software engineering.

## Built With

- **Python** — core programming language
- **RDKit** — open-source cheminformatics library for molecular structure 
  analysis
- **Tkinter** — GUI framework for the interactive interface
- **Jupyter Notebook** — development and documentation environment

## Authors

- JV Shrivarshan
- Vishal Rajesh

Published February 2026
