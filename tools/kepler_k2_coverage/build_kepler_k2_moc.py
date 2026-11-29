#!/usr/bin/env python3
"""
Build a united Kepler + K2 spatial-coverage MOC from CCD-channel corner data.

No images are needed. Inputs:
  * K2 campaigns 0-19: k2-footprint.json from github.com/KeplerGO/K2FootprintFiles
    (channel corner RA/Dec per campaign, broken channels already excluded).
  * K2 engineering test field (K2fov campaign 1002) and the original Kepler field
    (K2fov campaign 1000, rolls 20 + 90*season): corners computed with the K2fov
    package from the pointing listed in K2fov's k2-campaign-parameters.json.

Usage:
  python3 -I build_kepler_k2_moc.py K2_FOOTPRINT_JSON OUTDIR [ORDER]
"""
import json
import sys
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np

warnings.filterwarnings("ignore")
from K2fov.fov import KeplerFov, channelFromModOut  # noqa: E402
from mocpy import MOC  # noqa: E402

K2_JSON = Path(sys.argv[1])
OUT = Path(sys.argv[2])
ORDER = int(sys.argv[3]) if len(sys.argv) > 3 else 12
OUT.mkdir(parents=True, exist_ok=True)

# Original Kepler field. Boresight from K2fov k2-campaign-parameters.json ("c1000").
# K2fov lists roll ~ 20 + 90*season but flags it "preliminary". A fit to the header of a
# Kepler target pixel file (KIC 7024511, Q11, channel 62, col 258, row 427; from the
# lightkurve test data) gives 32.84 deg for season 0 (5 arcsec residual), also consistent
# with nine well-known Kepler hosts all falling on silicon at 32-34 deg. We use the fit.
KEPLER = dict(ra=290.66666667, dec=44.5, roll0=32.84)
# K2 engineering test field ("c1002"), Feb 2014:
ENG = dict(ra=-1.3507626, dec=-2.1523890, roll=-156.4440683)
# Guide-sensor (FGS) modules are not science channels
FGS_MODULES = {1, 5, 21, 25}


def order_corners(ra, dec):
    """Sort polygon corners by angle around their centroid (tangent plane)."""
    ra, dec = np.radians(ra), np.radians(dec)
    v = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], 1)
    c = v.mean(0)
    c /= np.linalg.norm(c)
    e1 = np.cross([0, 0, 1.0], c)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(c, e1)
    ang = np.arctan2(v @ e2, v @ e1)
    idx = np.argsort(ang)
    return idx


def poly_moc(ra, dec):
    ra = np.asarray(ra, float) % 360.0
    dec = np.asarray(dec, float)
    idx = order_corners(ra, dec)
    return MOC.from_polygon(ra[idx] * u.deg, dec[idx] * u.deg, max_depth=ORDER)


def union_all(mocs):
    mocs = list(mocs)
    while len(mocs) > 1:  # pairwise tree union
        mocs = [mocs[i].union(mocs[i + 1]) if i + 1 < len(mocs) else mocs[i]
                for i in range(0, len(mocs), 2)]
    return mocs[0]


def fov_polygons(ra, dec, roll, broken):
    fov = KeplerFov(ra, dec, roll, brokenChannels=broken)
    c = np.array(fov.getCoordsOfChannelCorners())  # cols: module, output, corner, ra, dec
    polys = {}
    for row in c:
        mod, out = int(row[0]), int(row[1])
        if mod in FGS_MODULES:
            continue
        if channelFromModOut(mod, out) in broken:
            continue
        polys.setdefault((mod, out), []).append((row[3], row[4]))
    return polys


def area_deg2(m):
    return m.sky_fraction * 41252.96124941928


parts = {}
corners_out = {"note": "Channel corner RA/Dec (deg, ICRS) computed with K2fov", "kepler": {}}

# ---- Kepler prime mission: all 84 science channels, four roll seasons ----
kep_mocs = []
for season in range(4):
    roll = KEPLER["roll0"] + 90.0 * season
    polys = fov_polygons(KEPLER["ra"], KEPLER["dec"], roll, broken=[])
    corners_out["kepler"][f"roll{roll:g}"] = {
        f"{m}.{o}": {"ra": [p[0] for p in pts], "dec": [p[1] for p in pts]}
        for (m, o), pts in polys.items()
    }
    season_moc = union_all(poly_moc([p[0] for p in pts], [p[1] for p in pts])
                           for pts in polys.values())
    kep_mocs.append(season_moc)
    print(f"Kepler roll {roll:6.1f}: {len(polys)} channels, {area_deg2(season_moc):7.2f} deg2")
kepler = union_all(kep_mocs)
print(f"Kepler union of 4 rolls: {area_deg2(kepler):.2f} deg2")
parts["kepler"] = kepler

# ---- K2 campaigns 0-19 from the published footprint JSON ----
k2 = json.load(open(K2_JSON))
k2_mocs = []
for n in range(0, 20):
    chans = k2[f"c{n}"]["channels"].values()
    cm = union_all(poly_moc(ch["corners_ra"], ch["corners_dec"]) for ch in chans)
    k2_mocs.append(cm)
    print(f"K2 C{n:<2d}: {len(k2[f'c{n}']['channels']):2d} channels, {area_deg2(cm):6.2f} deg2")
parts["k2_campaigns_0_19"] = union_all(k2_mocs)

# ---- K2 engineering test field (K2fov c1002), modules 3 and 7 dead at that time ----
eng_polys = fov_polygons(ENG["ra"], ENG["dec"], ENG["roll"], broken=[5, 6, 7, 8, 17, 18, 19, 20])
eng = union_all(poly_moc([p[0] for p in pts], [p[1] for p in pts]) for pts in eng_polys.values())
print(f"K2 engineering field: {len(eng_polys)} channels, {area_deg2(eng):.2f} deg2")
parts["k2_engineering"] = eng

union = union_all([parts["kepler"], parts["k2_campaigns_0_19"], parts["k2_engineering"]])
print(f"UNION: {area_deg2(union):.2f} deg2 at order {ORDER}")

union.save(str(OUT / "kepler_k2_union.moc.fits"), format="fits", overwrite=True)
union.save(str(OUT / "kepler_k2_union.moc.json"), format="json", overwrite=True)
union.save(str(OUT / "kepler_k2_union.moc.ascii"), format="ascii", overwrite=True)
for name, m in parts.items():
    m.save(str(OUT / f"{name}.moc.fits"), format="fits", overwrite=True)
json.dump(corners_out, open(OUT / "kepler_channel_corners.json", "w"))
print("written to", OUT)
