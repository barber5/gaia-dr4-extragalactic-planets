#!/usr/bin/env python3
"""
Parallel download of raw ESA Gaia DR4 EPOCH_ASTROMETRY & EPOCH_RADIAL_VELOCITY
using DATA_STRUCTURE=DATAMODEL_STANDARD & RELEASE=Gaia DR4 for our top 8 halo/extragalactic candidates.
"""
import os, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
REPO_ROOT = Path(__file__).resolve().parent.parent

OUT_DIR = str(REPO_ROOT / "data" / "epochs")
os.makedirs(OUT_DIR, exist_ok=True)

TARGETS = [
    ("LP_576_37_ASOI02496",  "1732989587058316800", ["EPOCH_ASTROMETRY", "EPOCH_RADIAL_VELOCITY"]),
    ("LP_730_23_ASOI04289",  "3760531703472052352", ["EPOCH_ASTROMETRY", "EPOCH_RADIAL_VELOCITY"]),
    ("LP_719_26_ASOI03578",  "2994823009799571584", ["EPOCH_ASTROMETRY", "EPOCH_RADIAL_VELOCITY"]),
    ("G_17_27_ASOI04471",    "4354390509300721536", ["EPOCH_ASTROMETRY", "EPOCH_RADIAL_VELOCITY"]),
    ("WT_697_ASOI06281",     "6423042162885872768", ["EPOCH_ASTROMETRY", "EPOCH_RADIAL_VELOCITY"]),
    ("LP_888_25_ASOI00039",  "5055723587443420928", ["EPOCH_ASTROMETRY", "EPOCH_RADIAL_VELOCITY"]),
    ("G_165_38_ASOI06917",   "1457928611430109440", ["EPOCH_ASTROMETRY"]),
    ("TYC_3039_RVOI00044",   "1488224554820860288", ["EPOCH_RADIAL_VELOCITY", "EPOCH_PHOTOMETRY"]),
]

def fetch_one(args):
    label, sid, rtype = args
    out_path = os.path.join(OUT_DIR, f"{label}_{sid}_{rtype}.csv")
    if os.path.exists(out_path) and os.path.getsize(out_path) > 500:
        return f"CACHED {label} {rtype} ({os.path.getsize(out_path)} B)"
    url = (
        f"https://gea.esac.esa.int/data-server/data"
        f"?ID=Gaia+DR4+{sid}&RETRIEVAL_TYPE={rtype}"
        f"&DATA_STRUCTURE=DATAMODEL_STANDARD&FORMAT=csv&RELEASE=Gaia+DR4"
    )
    try:
        res = subprocess.run(
            ["curl", "-sSL", "-o", out_path, "-w", "%{http_code} %{content_type} %{size_download}", url],
            capture_output=True, text=True, timeout=120
        )
        info = res.stdout.strip()
        if not info.startswith("200"):
            head = open(out_path, errors="ignore").read(200).replace("\n", " ")
            if os.path.exists(out_path):
                os.remove(out_path)
            return f"FAIL   {label:22s} {rtype:22s} -> {info} | {head[:80]}"
        return f"OK     {label:22s} {rtype:22s} -> {info}"
    except Exception as ex:
        return f"ERR    {label:22s} {rtype:22s} -> {ex}"

def main():
    jobs = [(l, s, rt) for l, s, rts in TARGETS for rt in rts]
    print(f"Downloading {len(jobs)} raw Gaia DR4 epoch products in parallel (workers=6)...")
    with ThreadPoolExecutor(max_workers=6) as ex:
        for msg in ex.map(fetch_one, jobs):
            print(" ", msg, flush=True)

if __name__ == "__main__":
    main()
