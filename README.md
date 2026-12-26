# Fossil leaves, climate models and the wet:dry rainfall ratio

Data and code for:

> Ali, A., Spicer, R.A., Ali, P., Khan, M.A. *Wet before the Himalaya rose: fossil leaves and climate models challenge rainfall evidence for an early Asian monsoon in India, Tibet and South China.* Manuscript for Global and Planetary Change.

The study reports 85 leaf types from the late Paleocene to early Eocene Subathu Formation (Himachal Pradesh, India), measures how well CLAMP recovers the wet:dry rainfall ratio at 177 modern sites, and compares the leaves with nine DeepMIP early Eocene climate models.

## Run it

Python 3.10 or later.

```
pip install -r requirements.txt
python run_all.py
```

This takes under a minute. It writes the tables to `results/`, Figures 3, 4 and 5 to `figures/`, and then checks the results against the numbers printed in the paper.

The first step fetches two public calibration files from the [CLAMP website](http://clamp.ibcas.ac.cn). If the website refuses the scripted download, the script prints the two links. Open them in a browser, save both zip files in `raw/calibration/`, and run `python run_all.py` again.

To rebuild the rainfall tables in `data/` and Figure 1 from the original grids (about 420 MB to download):

```
pip install -r requirements-rasters.txt
python run_all.py --rasters
```

Figure 2 is a photographic plate and is not made by code.

## Files

| File in `data/` | Contents |
|---|---|
| `subathu_leaf_types.csv` | Scores of the 85 Subathu leaf types for 31 CLAMP traits (new data) |
| `published_flora_leaf_scores.csv` | Leaf scores of six floras, from the supplement to Ding et al. (2017) |
| `published_ratios.csv` | Rainfall estimates and ratios of eleven Paleogene floras, with the DOI of each source |
| `modern_site_regions.csv` | Region given to each of the 177 modern sites |
| `fossil_sites.csv`, `site_positions_55Ma.csv` | Modern site positions, and positions at about 55 Ma from the two rotations supplied with DeepMIP |
| `deepmip_site_monthly_rain.csv` | Monthly rain (mm) in nine models at six sites, pre-industrial (PI) and Eocene, 5° box |
| `deepmip_subathu_latitude_sweep.csv` | The same for Subathu when its Eocene latitude is changed |
| `worldclim_site_monthly_rain.csv` | Monthly rain (mm) today at the fossil sites, 5° box, from WorldClim 2.1 |
| `asia_grid_ratio.csv` | Wet:dry ratio at 371 land points in Asia, observed and in the pre-industrial runs |

| Script | Makes |
|---|---|
| `clamp.py` | The leaf-climate model and shared functions |
| `02_modern_test.py` | Table 1 and the error of the ratio |
| `03_fossil_floras.py` | Table 2, the uniform rerun and the published ratios |
| `04_leaf_monsoon_score.py` | Table 4 |
| `05_climate_models.py` | Table 3 and the effect of latitude |
| `07_figures_3_4_5.py`, `08_figure1.py` | Figures |
| `check_results.py` | Comparison with the paper |

## Method in brief

* CLAMP is rebuilt as a canonical correspondence analysis on four axes, with fossils placed passively and one quadratic curve for each climate variable. It returns the original CLAMP value of Subathu for all 22 variables.
* The wet:dry ratio is rain in the three wettest months over rain in the three driest, with each floored at 1 cm.
* Models are taken at the run closest to three times pre-industrial CO2: seven at 3×, NorESM1-F at 4× and INM-CM4-8 at 6×.

## Sources of third-party data

* PhysgAsia2 calibration: CLAMP website. Not copied here.
* DeepMIP model output and rotations: Steinig et al. (2024), <https://doi.org/10.1038/s41597-024-03773-4>, archive <https://doi.org/10.5281/zenodo.12706780>. Site values are extracted here.
* WorldClim 2.1: Fick and Hijmans (2017), <https://doi.org/10.1002/joc.5086>. The grids are not copied here.
* Natural Earth: public domain.
* Leaf scores of six floras: Ding et al. (2017), <https://doi.org/10.1130/G38583.1>.

## Licence

Code: MIT (`LICENSE`). The new Subathu leaf scores: CC BY 4.0. Third-party data keep the terms of their sources.

The code was written with the help of Claude (Anthropic).
