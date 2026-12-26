"""Get the public PhysgAsia2 leaf scores and WorldClim2 climate of the 177 modern sites from the CLAMP website.

If the website refuses a scripted download, open the two links in a browser, put both zip files
in raw/calibration/ and run this script again. It unpacks them and checks they are the versions used.
"""
import hashlib, io, urllib.error, urllib.request, zipfile
from clamp import RAW

BASE = "http://clamp.ibcas.ac.cn/AZfiles/Asia2files/Asia2_zipped/"
FILES = {
    "PhysgAsia2AZ.csv": "2306674cafcf9eab84345b71f2f1d2618b162cf539aff94380404cc081c87bd6",
    "WorldClim2_GRIDMet_Asia2AZ_22var.csv": "3804f1f2cd383d87a3ff8c7173bcfffa07a3650675f22bd90eeed13af59303c1",
}
out = RAW / "calibration"
out.mkdir(parents=True, exist_ok=True)
missing = []
for name, digest in FILES.items():
    if (out / name).exists():
        print("already here:", name)
        continue
    local = out / (name + ".zip")
    try:
        blob = local.read_bytes() if local.exists() else urllib.request.urlopen(BASE + name + ".zip", timeout=120).read()
    except (urllib.error.URLError, TimeoutError) as error:
        print(f"could not download {name}: {error}")
        missing.append(BASE + name + ".zip")
        continue
    if hashlib.sha256(blob).hexdigest() != digest:
        raise SystemExit(f"{name}: this is not the version used in the paper")
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        member = [m for m in z.namelist() if m.split("/")[-1] == name and "__MACOSX" not in m][0]
        (out / name).write_bytes(z.read(member))
    print("saved:", name)
if missing:
    raise SystemExit("Open these links in a browser, save the files in raw/calibration/ and run this script again:\n  " + "\n  ".join(missing))
