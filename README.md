## Environment
This project was developed using Python 3.11.18 and PyMOL.
Create and activate the Conda environment:

```bash
    conda create -n troponin279 python=3.11 -y
    conda activate troponin279
    python -m pip install -r requirements.txt
```
Register the notebook kernel:

```bash
    python -m ipykernel install --user --name troponin279
```

## Data
RCSB Protein Data Bank structures:
- 1SPY: https://www.rcsb.org/structure/1SPY
- 1AP4: https://www.rcsb.org/structure/1AP4
- 1MXL: https://www.rcsb.org/structure/1MXL

Each structure contains 40 NMR conformers.
The original PDB files are included in `data/`.
To download the data again:
```bash
    python download_data.py
```

## Analysis
Open `troponin_analysis.ipynb` in VS Code.
Select the troponin279 Python kernel and run all cells.
The structural analysis functions are contained in `analyze_troponin.py`.
The notebook includes numerical sanity checks, backbone RMSD calculations, interhelical angle measurements, SASA calculations, ensemble comparisons, and sensitivity analyses.
Numerical results are saved in `results/`.

## Figures and Visualizations
With the Conda environment activated, run:

```bash
    python plot_results.py
```
Open PyMOL in a fresh session. If an existing session is open, clear it using `reinitialize` first.
Navigate to the project directory using cd, then run:
```
    run pymol_figures.py
    make_figures .
```
Representative models:
- 1SPY: model 36, chain A
- 1AP4: model 23, chain A
- 1MXL: model 20, chain C

Return to the terminal with the Conda environment activated and run:

```bash
    python combine_figures.py
```

All figures are saved in `figures/`.

## Project Structure

- `data/`: Original PDB structures
- `results/`: Numerical results in CSV format
- `figures/`: Generated figures and PyMOL sessions
- `download_data.py`: PDB data retrieval
- `analyze_troponin.py`: Structural analysis functions
- `troponin_analysis.ipynb`: Computational workflow and validation
- `plot_results.py`: Quantitative figures
- `pymol_figures.py`: Molecular visualizations
- `combine_figures.py`: Assembly of molecular figure panels
- `requirements.txt`: Python dependencies

## AI Usage
ChatGPT was used to assist with computational coding and to simplify PyMOL commands for reproducibility. PyMOL visualizations were independently created through manual exploration and iterative adjustments, with ChatGPT subsequently used to streamline the commands needed to reproduce them. Black Formatter extension was used in VS Code to better organize the .py files and ensure they are legible/reproducible. Grammarly was used to correct grammar and spelling mistakes in the final write up.
