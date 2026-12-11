# Format notes: what is documented, what is community-sourced, what is an assumption

Sources are BeamNG's own documentation (documentation.beamng.com) unless marked. Nothing has been loaded in BeamNG.

## Documented by BeamNG
| Item | Source page | How the level follows it |
|---|---|---|
| main/items.level.json: one JSON object per line, no array; SimGroup, objects with class/name/position/rotationMatrix(9)/scale(3) | level_formats/items, level_classes/simgroup | single flat file, MissionGroup SimGroup first, every object has `__parent` MissionGroup |
| TSStatic keys, collisionType values | level_classes/tsstatic | shapeName, collisionType "Collision Mesh" (or "None") |
| DecalRoad: nodes [x,y,z,width], material, drivability (-1 visual, 0.5, 1), improvedSpline/smoothness/detail, looped, overObjects, textureLength, renderPriority, autoLanes | level_classes/decalorad | used as documented; the AI oval is `looped` |
| SpawnSphere + info.json spawnPoints (`objectname` = SpawnSphere name), defaultSpawnPointName, previews | level_classes/spawn, level_formats/info | 4 spheres, previews are jpg crops |
| forest4.json: type, pos, rotationMatrix(9), scale (number); managedItemData.json (ForestItemData) | level_formats/forest | forest/rockingham_pine.forest4.json, art/forest/managedItemData.json |
| TerrainBlock keys (terrainFile, materialTextureSet, squareSize, maxHeight, position, ...) | level_classes/terrainblock, level_formats/terrain | theTerrain, position = lower-left corner (-2348, -2048, 80), maxHeight 66 |
| .ter v9 layout: u8 version, u32 size, u16 heights, u8 layer indices (255 = hole), u32 material count, names; little-endian | level_formats/terrain | written by scripts/phase_g1_terrain_paint.py |
| Terrain materials: art/terrains/main.materials.json, TerrainMaterial (5 texture groups, each base/macro/detail), TerrainMaterialTextureSet, PNG sources, power-of-two | level_formats/terrain | 4 materials, 1024 px, same file used for base/macro/detail |
| Object materials: main.materials.json, Stages[4] with version 1.5, baseColorMap/normalMap/roughnessMap/metallicFactor/roughnessFactor/baseColorFactor/useAnisotropic/alphaRef/translucent, PNG textures | file_formats/materials | levels/rockingham/main.materials.json |
| DAE: collision mesh named exactly `Colmesh-1`, objects parented to `start01` under `base00`, LOD suffix `_a<number>`, Z-up, metres, material name = mapTo, at least one UV set | levels/export_dae, level_creation/section11 | every shape uses base00 > start01 > <name>_a2 + Colmesh-1 |
| LevelInfo, TimeOfDay, ScatterSky, CloudLayer examples | level_classes/levelinfo, tod, skyweather | copied with the documented keys |

## From community codecs (not BeamNG documentation)
- Material names in the .ter are stored as a u8 length followed by UTF-8 bytes (not NUL-terminated); heightmap row 0 is the minimum-Y (south) edge; no trailing section; height = position.z + stored x maxHeight/65536. Source: github.com/bobberdolle1/RusNG (src/ivanovo2beam/beamng/ter.py, reports byte-identical round trips on shipped terrains) and github.com/yousifj129/CS1-to-BeamNG (tools/beamng_convert.py). Neither output is confirmed to load in BeamNG, and one community spec (mate-h/blender-ng) shows NUL-terminated names. This is the largest risk: if the level will not load the terrain, use the editor import fallback in TESTING.md.

## Assumptions (not documented anywhere I found)
- SpawnSphere forward axis: set so rotationMatrix columns are (right, forward, up) with identity facing +Y. If cars face backwards, change SPAWN_FORWARD_SIGN in scripts/phase_g2_assemble.py to -1 and rebuild.
- Normal maps: ambientCG NormalDX variants are used (DirectX convention). BeamNG's expected orientation is not stated.
- Material keys for alpha cut-out (fence) and the invisible AI road: only `alphaRef` and `translucent` are documented; there is no documented "doubleSided", AO, or invisible-material key, so the fence geometry carries both faces, AO maps are not wired, and the invisible road uses a fully transparent texture on a `translucent` material.
- The tree LOD suffix `_a2` is an arbitrary small pixel size so the mesh is always drawn.
- TimeOfDay uses documented keys with local-site values (latitude 34.97, longitude -79.6).
