"""Optional, about 420 MB: the model output and rainfall grids behind the CSV files in data/ and behind Fig. 1."""
import io, urllib.request, zipfile
from clamp import RAW

WC = "https://geodata.ucdavis.edu/climate/worldclim/2_1/base/"
NE = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/"
DEEPMIP = "https://zenodo.org/api/records/12706780/files/sebsteinig/deepmip-web-app-v1.0.0.zip/content"


def get(url):
    print("downloading", url)
    return urllib.request.urlopen(url, timeout=900).read()


def main():
    for name, url in {"worldclim": [WC + "wc2.1_10m_prec.zip", WC + "wc2.1_5m_elev.zip"], "deepmip": [DEEPMIP]}.items():
        folder = RAW / name
        if folder.exists() and any(folder.iterdir()):
            print("already here:", folder)
            continue
        folder.mkdir(parents=True, exist_ok=True)
        for u in url:
            with zipfile.ZipFile(io.BytesIO(get(u))) as z:
                for m in z.namelist():
                    if name == "worldclim" or "/data/" in m:
                        z.extract(m, folder)
    folder = RAW / "naturalearth"
    folder.mkdir(parents=True, exist_ok=True)
    for n in ("ne_50m_coastline.geojson", "ne_50m_rivers_lake_centerlines.geojson"):
        if not (folder / n).exists():
            (folder / n).write_bytes(get(NE + n))


if __name__ == "__main__":
    main()
