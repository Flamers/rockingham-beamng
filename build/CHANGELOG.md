# Changelog

## 0.8.0 (2026-12-12)
- Short-track fairing+bridge, paddock link, drag timing building moved, tunnel caps/pit roof, terrain under roads, conforming long-edge fix, new pine trees, dirt trimmed, junction stop bars

## 0.7.0 (2026-12-12)
- Welded single meshes per surface (union-triangulated), pit walls follow pit lane, infield openings in inner wall, smooth oval lines, banked short tracks closed, drag staging asphalt, buildings off roads, denser pines

## 0.6.0 (2026-12-12)
- Wider oval apron (measured), pit entry from turn 4 / exit into turn 2, connected infield road course (re-traced), per-track single meshes, one asphalt + one dirt road mesh with exact junction trimming, smoother tunnel terrain

## 0.5.0 (2026-12-11)
- Fence/leaf opacityMap, bark texture, new road/gravel textures, imagery-checked gravel, 4-lane highway, verges+wider road grading, tunnel wing caps, ground vegetation, woods asphalt patches removed

## 0.4.2 (2026-12-11)
- Walls: fixed flipped side faces (parts of the concrete wall were one-sided) and extended wall bottoms down to the ground

## 0.4.1 (2026-12-11)
- Docs: credits updated for new texture sets (Road012A, Asphalt026C, Grass001, Grass006)

## 0.4.0 (2026-12-11)
- Smoother oval edges and walls (Fourier-fitted); chain-link catch fence with posts; roads/pit/tunnel-link junctions merged; one-piece dragway with gantries and timing lines; lane and oval lines; tunnels tightened, grass caps; short-track cross-fall capped; new pine models; grass ground layers; Road012A asphalt; building facades, eaves, parapets

## 0.3.1 (2026-12-11)
- All roads (public, dragway, dirt, infield, pit) are now draped road meshes with the terrain carved flush; road decals kept invisible for AI only; terrain paint remains underneath as a fallback.

## 0.3.0 (2026-12-11)
- Smoother oval/walls/inner edge (heavier circular smoothing, walls built from the mesh edge); terrain paint anti-aliased and building footprints no longer painted; every building is now its own mesh+object with tiered swept grandstands; infield, pit and short-track roads are a draped asphalt road mesh (decals kept for AI only); two turn-4 infield tunnels with ramp trenches; clearance from track enforced for buildings (one removed); version shown in level title.

## 0.2.3 (2026-12-11)
- Wall gaps cut where the pit entrance and pit exit roads cross the inner oval wall and pit wall (visual and collision).

## 0.2.2 (2026-12-11)
- Raceway outer edge now follows the smoothed outer wall line and the surface extends over the paved apron to its measured inner edge (no gap); inner skirt; walls re-smoothed (no waviness).

## 0.2.1 (2026-12-11)
- Buildings rebuilt as clean box/gable meshes and fitted raked stand prisms (replaces noisy LiDAR-surface meshes); 16x16 clear texture; SAND ground model; empty main/MissionGroup items file.

## 0.2.0 (2026-12-11)
- Level files rewritten to the documented BeamNG formats (items.level.json, forest4.json, materials, DAE node layout); all 52 roads imported as DecalRoads; four spawn points; terrain painted (4 layers) and written as .ter v9; textures converted to PNG.

## 0.1.0 (2026-12-11)
- First package: oval, walls, fence, buildings, props, textures, roads, AI line (formats written from memory; superseded).
