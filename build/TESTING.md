# Assembly and test checklist (not yet run in BeamNG)

Package: rockingham_level_v<version>.zip. Put `levels/rockingham/` in your BeamNG user folder's `levels/` folder. See FORMAT_NOTES.md for what is verified and what is assumed.

## 1. Load
The terrain is already included (`rockingham.ter`, 4096 x 4096, 1 m, four painted layers). Start the level from the level list. If terrain fails to load or looks flipped/garbled:
- Fallback A: open the World Editor, import `rockingham_heightmap_4096_16bit.png` (1 m/px, max height 64, base z 81), then paint with the layer preview (terrain_layers_preview.png) as a guide. Delete `rockingham.ter` and the TerrainBlock line first.
- Fallback B (if only the vertical order is wrong): the importer has a flipYAxis option; the .ter writer assumes row 0 = south.
Check the console for lines skipped in `main/items.level.json` (an invalid line only disables that object).

## 2. Checks
| Check | Pass |
|---|---|
| Terrain | oval sits level with terrain; no ocean-floor gap; layers: grass, sand, asphalt around roads, gravel on dirt roads |
| Banking | car holds the line at speed in turns; roughly 24 deg ends, 8 deg straights |
| Walls and fence | collide; fence visible with cut-out gaps |
| Pit road | lane about 8 m wide between pit walls |
| Dragway | both lanes between the walls, running west |
| Buildings, stand | no holes in skirts; frame rate |
| Trees | 10,308 pines render and match the imagery |
| Roads | 52 DecalRoads visible on terrain with the right materials; AI follows `oval_ai_line` (invisible) |
| Spawns | four points listed in the spawn menu; cars face along the road (else flip SPAWN_FORWARD_SIGN) |
| Materials | no pink/warning textures |

## 3. Known gaps
- Terrain layer classes come from colour thresholds on the orthophoto; forested ground and shadows are rough.
- No start/finish painting was visible in the imagery; the line is placed in front of the main stand.
- Normal-map orientation, AO and invisible-road material are unconfirmed (FORMAT_NOTES.md).
