# Phase A results (2026-12-11)

Data: NC SDD QL2 LiDAR (NAD83(2011) / NC ftUS, NAVD88 ft); 14 tiles in data/las_extracted.
Local frame: origin (1817120, 446211) ftUS. All data/*.npy/csv coordinates are local feet.

## Oval banking (LiDAR-measured; scripts/oval_banking.py; fit over 35 ft centred on the midline)
| Section | Bank (median) |
|---|---|
| East end (stn ~5086-0-190) | 23.9-24.2 deg apex; 22-23 over the rest of the turn |
| West end (stn ~1900-3100) | 22.2 deg |
| North straight | 8.4-8.9 deg |
| South straight | 7.3-8.1 deg (planar, rms 0.02 ft) |
Published: T1-2 22, T3-4 25, straights 8. Agreement within ~1 deg (east end likely T3-4, west T1-2; orientation unchecked).
Banking transitions blend over ~300 ft. Planar banked width 44-54 ft; wall crest to bank toe ~63 ft.
Midline 0.973 mi; banked-band outer edge 1.07 mi.

## Other facilities (asphalt skeleton = data/asphalt_skeleton.npz, picture data/skeleton.png)
Found in intensity map: infield road course, pit road, garage/paddock pads, a south "short track" pair (large oval + smaller loop, y -1000..-1500), south pit/parking apron with 7+ low buildings, dragway + staging/parking (NW, y ~1750-2050, x -2400..-900), connector roads. Skeleton is raw (tree/field noise present); needs cleanup in Phase C.

## Buildings (data/buildings.json, buildings.png)
28 class-6 clusters >=300 pts. #0 frontstretch grandstand complex 1154 x 247 ft footprint, roof p95 77 ft above ground; #2 NE tower/structure 235 x 65 ft, 55 ft; infield garage #1 431 x 81 ft, 14 ft; row of seven 110 x 24 ft pit-lot buildings at y ~ -690, 11 ft.
Cluster hulls are convex, so the stand arc is overestimated; splitting into stand sections is Phase D.

## Phase A close-out additions
- buildings_v2.json (data/): 37 verified buildings (roof cells with no ground returns or class 6), incl. dragway buildings at about (-1018,1921), (-841,1908), (-604,1763), the NE tower structure #2 (372x79 ft, 53 ft) and the frontstretch stand complex #0 (1216x253 ft, 52 ft p90 roof). Rejected 29 false positives (banked turns, road embankments). The "west hangar" at (-1700,350) is a ground-class paved pad (z 419-425 ft), not a building.
- Dragway (data/dragway_profile.json, dragway_west.png, dragway_west_points.npz): two lanes ~18 ft wide, centres about y=1773 and 1803 (30 ft apart), running east-west, start/staging end at x ~ -700, strip continues past x=-3700 (>3000 ft total, long shutdown/return). Surface falls ~1% westward (z 434 ft at x -780, 392 ft at x -3700). Intensity shows staging/parking east, buildings north. Far-west extent beyond -3700 not extracted.
- Missing LiDAR tile 237616 added; south short track complete (two nested ovals, x -500..560, y -1050..-1400).

## Known limits carried into Phase B
- Wall/catch fence only partly captured (class-1 gaps SE); model from the banked-surface edge plus photos.
- Banking fit window sits in lower-mid surface (upper lane may be 1-2 deg steeper); orientation of T1-2 vs T3-4 not verified against compass.
- Skeleton/centreline data for infield road course, pits, short tracks and dragway is raw; cleanup is a Phase C task.
- Dragway strip extent west of x=-3700 not captured.
