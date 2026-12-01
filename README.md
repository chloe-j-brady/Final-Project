# Drug Galaxy

**Do drugs that look alike treat the same conditions?**

Live site: https://chloe-j-brady.github.io/Final-Project/

This is my final project for Intro to Data Visualization at Florida State University. I wanted to know if drugs that look alike actually treat the same conditions, so I built Drug Galaxy, an interactive 3D map of 2,136 approved drugs from ChEMBL. Every drug is drawn as its real molecule, and drugs that look alike sit close together.

## Main finding

A drug's 10 closest look-alikes share its body-system group 43.7% of the time, compared to 13.1% when the labels are shuffled. So look-alikes share a use about 3.3 times more often than chance, and all 14 groups beat chance. The pattern is strongest for close chemical relatives.

## What's on the site

- **The galaxy:** a 3D scatter plot (Three.js) where each drug is its real molecule. Switch between t-SNE and PCA layouts, color by group or by atom, and hover over a drug to see lines to its closest look-alikes.
- **The bar chart:** a D3 chart showing how many times more often than chance each group's look-alikes share its use. Click a bar to highlight that group in the galaxy.
- **The comparison panel:** click a drug to see how many of its 5 closest look-alikes treat the same thing, drawn side by side. Teal is the shared part and orange is what's different.

## How it works

1. **Collect:** downloaded every approved small-molecule drug from ChEMBL (3,311 entries) and got 3D shapes from PubChem.
2. **Clean:** stripped salts and merged duplicate entries, removed inorganic and very small molecules, leaving 2,136 drugs (1,792 with labels).
3. **Analyze:** turned each drug into a Morgan fingerprint, compared drugs with Tanimoto similarity, and tested each drug's 10 closest look-alikes against 100 random label shuffles.
4. **Machine learning (bonus):** compared PCA and tuned t-SNE for the 3D map, and used K-means as a blind test of whether chemistry alone sorts drugs by use.
5. **Visualize:** exported everything to JSON and built the website.

## Folders

- `data/raw` has the original ChEMBL download, `data/processed` has the cleaned data
- `pipeline` has the scripts that download, clean and export everything
- `notebooks` has the exploring, the analysis and the PCA/t-SNE/K-means work
- `site` is the website

## How to run it

Install the Python packages:

```
pip install rdkit chembl_webresource_client pandas numpy scikit-learn matplotlib requests
```

Run these from the main project folder, in this order:

```
python pipeline/fetch_chembl.py
python pipeline/clean.py
python pipeline/3D.py
```

Then run the notebooks (`explore.ipynb`, `analysis.ipynb`, `layout.ipynb`), and export the website data:

```
python pipeline/export.py
python pipeline/export_molecules.py
python pipeline/export_comparisons.py
```

To view the site on your computer:

```
cd site
python -m http.server
```

Then open http://localhost:8000.

## Credits

Data: ChEMBL (CC BY-SA 3.0), PubChem (public domain), and WHO ATC codes through ChEMBL.
Libraries: RDKit and RDKit.js (BSD), scikit-learn (BSD), pandas, NumPy, Matplotlib, Three.js (MIT), D3 (ISC).

Chloé Brady
