"""Run the analysis in order. Add --rasters to rebuild the rainfall tables and Fig. 1 from the original grids."""
import subprocess, sys
from pathlib import Path

steps = ["01_download_calibration", "02_modern_test", "03_fossil_floras", "04_leaf_monsoon_score", "05_climate_models", "07_figures_3_4_5", "check_results"]
if "--rasters" in sys.argv:
    steps = steps[:1] + ["00_download_rasters", "06_extract_from_rasters"] + steps[1:-1] + ["08_figure1", steps[-1]]
folder = Path(__file__).resolve().parent / "scripts"
for s in steps:
    print("==", s, flush=True)
    subprocess.run([sys.executable, str(folder / f"{s}.py")], check=True)
