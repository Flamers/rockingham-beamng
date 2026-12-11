# The Rock (Rockingham Speedway, NC) for BeamNG.drive: Design

Status: design only, nothing built yet. Date: 2026-12-11.

## 1. Goal and success criteria

A drivable, faithful BeamNG.drive level of Rockingham Speedway (Rockingham, Richmond County, NC) containing:

- The 1.017 mi D-shaped oval with measured banking and cross-slope.
- Every secondary circuit: the infield road course (about 1.6 mi, 8 turns), pit road and pit exits, garage and infield access roads, and the adjacent Rockingham Dragway if it falls inside the map footprint.
- All facility buildings and grandstands.
- Surroundings (terrain, roads, trees, perimeter) to a believable radius.

Success means:

- Centreline elevation is within about 0.3 m of LiDAR.
- Banking is within 0.5 degrees of the surveyed values.
- A stock car holds the line through T1-T4 at speeds consistent with real-world lap times.
- The level loads with no errors and plays at 60 fps on a mid-range GPU.

## 2. Facts to anchor on (and what is still unverified)

| Item | Value | Confidence |
|---|---|---|
| Oval length | 1.017 mi (D-shaped) | High, multiple sources |
| Banking T1-T2 | 22 degrees | Medium. Some sources say a flat 25 for the whole oval |
| Banking T3-T4 | 25 degrees | Medium |
| Banking straights | about 8 degrees | Medium |
| Infield road course | about 1.6 mi, 8 turns | Medium |
| Built | 1965 flat; 1969 rebuilt as high-banked D-oval | High |

The quoted numbers are the published figures. The design does not trust them: LiDAR measurement (section 3.1) overrides them wherever the two disagree. The 22/25 split is the best-supported public figure, but "published banking" and "as-built banking" often differ by a degree or more. Note too that banking varies across the track width, with the top lane steeper than the bottom, so a single number is only an average.

## 3. Data sourcing (highest fidelity first)

### 3.1 Terrain and banking: airborne LiDAR
- Source: NC Spatial Data Download (sdd.nc.gov, needs a free NCID) and NC OneMap. These hold the statewide QL1/QL2 LiDAR, with raw LAS/LAZ point clouds and DEMs down to 3 ft. Pull the Richmond County tiles covering about a 4 km square around the track.
- Use the point cloud, not the pre-made DEM. The DEM is bare-earth interpolated and can smooth over the bank edge and the wall. Classified returns give ground (class 2), buildings (class 6) and vegetation separately. That is useful for building footprints and heights too.
- Cross-check against USGS 3DEP (1 m) and, if the NC tiles are old, any newer county flight.
- Banking extraction: classify ground points on the asphalt, then take perpendicular cross-sections every 5 m along the centreline (every 1 m through the turns). Fit a line or polynomial to each and record the slope. This gives bank angle by station and lane. It is the main data product and feeds the track mesh directly.
- Expected limit: QL2 is about 8 pts/m2 with roughly 10 cm vertical accuracy. That is good enough for banking to about 0.3 degrees on a 40 ft wide surface. It will not resolve kerbs, pit-wall lips or joints, which come from imagery and photos.

### 3.2 Layout: imagery and vector data
- NC OneMap orthoimagery (about 6 inch to 1 ft pixels) for plan geometry, track edges, paint, buildings, tree lines.
- Historic NC aerials for how the layout and buildings have changed since the 1960s. Choose one era as canon (recommended: the most recent configuration) and list the exceptions.
- OpenStreetMap and Richmond County GIS parcel and building footprints to seed the building footprints and roads outside the property.
- Satellite basemaps (Google, Bing) are reference-only for eyeballing. Their licences forbid extracting geometry or textures, so nothing from them goes into the shipped level.

### 3.3 Buildings and stands
- Footprints come from LiDAR class 6 plus orthoimagery. Eave and roof heights come from LiDAR.
- Detail (seat sections, tower, suite levels, signage) comes from photos. Sources: my own site visit if you can get there, Mapillary/Wikimedia Commons street and track-side photos, NASCAR press imagery for identification only, and 2000s-era broadcast screenshots as reference.
- Capacity and section naming come from public seating charts, to get the stand layouts right.
- Gap: public-domain photos of facility interiors are thin. Expect buildings to be exteriors plus a simplified interior.

### 3.4 Textures
- CC0 libraries: ambientCG, Poly Haven, and 3DTextures give asphalt, concrete, steel, corrugated metal, grass, gravel, sand and brick, all as PBR sets (albedo, normal, roughness, AO).
- Track-specific textures are authored by me from the reference photos: SAFER/Armco-style wall paint, start/finish line, apron striping, pit-road paint, sponsor-neutral signage, grandstand seat colours. They are painted in Substance-style procedural layers or in Blender and exported as albedo/normal/roughness maps.
- Real sponsor logos and the Rockingham trademark are left out or replaced by generic equivalents in anything distributed publicly (section 8).

## 4. Pipeline

```
LAZ tiles -> PDAL/LAStools -> classified ground + buildings + vegetation
  -> bare-earth heightmap (16-bit)          -> BeamNG terrain
  -> centreline + cross-section profiles    -> track mesh (Blender)
  -> building footprints + heights          -> building meshes (Blender)
Ortho + photos -> texture authoring         -> materials.json
All assets -> .dae + materials -> level folder -> World Editor assembly -> test
```

Tools: PDAL or LAStools (point-cloud processing), QGIS and GDAL (reprojection, rasters), Python (profile fitting and mesh generation), Blender (meshes, UVs, collision), GIMP/Krita (textures), BeamNG World Editor (F11), and the BeamNG Terrain and Road Importer where it fits.

### Stage 0: Setup
Pick the CRS (NC State Plane, NAD83, ft, EPSG:2264, or UTM 17N). Set the local origin at the start/finish line and keep one transform throughout so every dataset lines up.

### Stage 1: Terrain
- Rasterise ground returns to a square heightmap covering about 4 km x 4 km at 1 m/px (4096 px, a power of two, which the importer requires). Export as 16-bit PNG.
- Set min height and max height in the importer from the real elevation range, so vertical scale is correct. The BeamNG meters-per-pixel setting must equal the source resolution.
- Flatten the track and pit areas to a smooth base. The detailed surfaces are meshes (stage 2), not terrain, because the terrain grid cannot represent a 25 degree bank cleanly.
- Paint terrain material masks from the orthoimagery: grass, dirt, gravel, forest floor, sand.

### Stage 2: Oval track surface (the core asset)
- Fit a smooth centreline to the LiDAR-derived plan geometry.
- Build the surface as a Blender mesh swept along the centreline, with cross-section slope taken from the stage 3.1 profiles at each station. The lofted surface covers the apron, the racing surface and the run-off.
- Add the wall (concrete barrier, about 1 m tall), catch fence and its posts, grass infield apron, and the pit-road wall, each as separate objects.
- Collision: dedicated simplified collision meshes. Banked surfaces need dense enough triangles for tyres to hold, so the target is about 1 m longitudinal spacing in the turns.
- Why a mesh and not BeamNG DecalRoad: decal roads drape on the terrain and cannot reliably carry a 25 degree bank. A mesh gives exact control. I would check whether the World Editor's newer Road Architect tooling can carry measured superelevation before committing, but I expect the mesh route.

### Stage 3: Secondary tracks and roads
- Infield road course: an 8-turn circuit that joins the oval at the pit lanes, traced from the orthoimagery and levelled with LiDAR elevation. It is flatter than the oval, so DecalRoad on a terrain-conformed surface works here, with meshes only at crossings and bridges or tunnels.
- Pit road, pit exits, garage access, service roads, parking lots and the outer perimeter roads: DecalRoad on terrain, with lane lines.
- Rockingham Dragway (adjacent): modelled if inside the footprint, as a 1/4 mi strip with staging, timing tower and shutdown area.
- Include any kart/short track, test pads or skid pads found in the imagery. Which exist is unconfirmed until I review the imagery, so the list is created in stage 0 as a checklist.
- AI paths: define racing lines for oval and road course, plus a pit-lane path, so AI traffic and the in-game race mode work.

### Stage 4: Buildings and stands
- One Blender file per building group: grandstands (frontstretch, backstretch, turn stands), the tower and suites, pit-road structures, garage complex, infield buildings, the gate and ticket booths, and light towers and fences.
- Stands are modular. Build one seat-section module per stand type and instance it, with variants for roof or no roof, and tune LOD per instance.
- LODs: 3 levels per building, with the lowest around 5% of the polygon count. Grandstands are the main framerate risk, so they use instanced geometry and baked texture atlases.
- Ground-level interiors only where drivers can see them (garage and under-stand concourse), otherwise closed boxes.

### Stage 5: Materials and props
- A materials.json per asset group: albedo, normal, roughness (BeamNG uses PBR, so the rough/metal workflow). Texture sets are power-of-two sizes (1k-2k typical, 4k only for hero assets like the track surface).
- Props: tyre walls, SAFER barriers, flag stands, signage, pit equipment, light poles, trees (billboard LOD in the distance), grass clutter.
- Sky, lighting and time-of-day: sun position for Rockingham's latitude (about 35 N), with night-race lighting if wanted (light-tower emissive materials and the lighting setup are optional stretch work).

### Stage 6: Assembly and tuning
- Level folder layout: levels/rockingham/ with main.level.json, terrain, art/, facility/, scenarios, info.json and preview image.
- Place everything in the World Editor, add spawn points (pit, grid, road course), a timing/checkpoint setup, and a minimap.
- Tune: collision, LOD distances, texture streaming, and AI line quality.

## 5. Verification plan

Each check has a numeric pass criterion.

1. Terrain: sample 50 points against LiDAR. Error is within 0.3 m RMS.
2. Banking: export the in-game surface cross-sections and compare against the stage 3.1 table. Within 0.5 degrees at every station.
3. Plan geometry: overlay the track centreline on the orthoimagery in QGIS. Within 1 m.
4. Lap length: the centreline measures 1.017 mi +/- 0.5%.
5. Drive tests: run a stock-car-class vehicle around the oval at speed and confirm the car sticks to the banking with no collision spikes, snagging or phantom bumps. Run the road course, pit road, and each entry and exit.
6. Performance: 60 fps minimum with 20 AI cars on target hardware, and a clean log with no missing-asset errors.
7. Visual: side-by-side shots from the same positions as the reference photos.

## 6. Phasing

| Phase | Deliverable | Rough effort |
|---|---|---|
| A | Data pull, CRS, LiDAR processing, banking table | 1-2 days |
| B | Terrain and oval surface, drivable bare track | 2-3 days |
| C | Road course, pit road, secondary roads, AI | 2-3 days |
| D | Buildings and stands (greybox, then textured) | 1-2 weeks |
| E | Textures, props, vegetation, lighting | 3-5 days |
| F | Testing, optimisation, packaging | 2-3 days |

Phase B is the first point where it is worth testing in-game, and it already contains the highest-risk work.

## 7. Risks

- **Banking accuracy:** LiDAR may be old or partly obstructed. Fallback: published 22/25/8 values with a smooth transition profile.
- **Layout drift:** the track changed over the decades. Choose one date (current layout) up front.
- **Building interiors and fine detail:** limited by public photos. Fallback: simplified exteriors.
- **Performance:** grandstands and trees. Mitigation: instancing, LODs, billboards.
- **BeamNG tooling churn:** tutorials go stale quickly across versions, so each step is checked against the official BeamNG docs for the installed game version before starting. I have not yet confirmed the installed version.
- **Scale of the manual work:** a track this detailed is weeks of work. The phasing means you get a drivable oval early and fidelity afterwards.

## 8. Licensing and distribution

- LiDAR from NC SDD is public data, usable freely. Orthoimagery from NC OneMap is also public. Commercial satellite imagery is reference-only.
- CC0 textures can be used and shipped. Anything else needs its licence checked.
- The Rockingham Speedway name, logos and sponsor marks are trademarks. For a personal build this is fine. For a public upload (for example to the BeamNG repository), use neutral signage or get the permission needed.

## 9. Decisions (answered 2026-12-11)

1. **Layout era: current.** The canonical layout is the track as it stands now. Imagery and LiDAR from the newest available flight define it, and historic aerials are used only to explain odd features. Any removed or demolished structures are left out.
2. **Public release.** Consequences:
   - No Rockingham Speedway or "The Rock" marks, logos, sponsor marks or series branding in shipped assets. Signage uses neutral or invented text. The level title and description use descriptive wording (for example "NC high-banked D-oval, inspired by real-world track") and I'd check the BeamNG repository's rules on real-world locations before upload.
   - Every texture and mesh must be CC0, original, or under a licence that allows redistribution. I keep a per-asset licence log (source, licence, author) and ship it as credits.
   - No geometry or imagery taken from Google/Bing. Photos used as modelling reference stay unshipped.
   - The track layout itself is a public geographic fact, so modelling it is fine. Trademark and permission risk is in names and logos, and I'd flag it to you if the owners publish any terms on virtual recreations.
3. **Photos:** supplied later on request. Plan: build everything from LiDAR and imagery first, then list the specific buildings or details where photos would help most (grandstand faces, tower, garage, pit-road signage) and ask for them then.
4. **Still open (non-blocking):** BeamNG version and GPU spec for the polygon budget; whether night lighting is in scope. Defaults until you say otherwise: current stable BeamNG, mid-range GPU budget, no night lighting.

## Sources

- [Rockingham Speedway (Wikipedia)](https://wikipedia.com/wiki/Rockingham_Speedway)
- [ESPN track listing](https://www.espn.com/rpm/tracks/rockingham.html)
- [NC Spatial Data Download](https://sdd.nc.gov)
- [QL2/QL1 LiDAR collection (NC DEQ)](https://deq.nc.gov/media/10455/download)
- [BeamNG docs: terrain, heightmaps, materials](https://docs.beamng.com/modding/levels/level_creation/section2/)
- [BeamNG Terrain And Road Importer](https://documentation.beamng.com/beamng_tech/tools/terrainandroadimporter/)
