# Phase E outputs (textures and materials)

- levels/rockingham/art/textures/: 31 files, 29 MB. 8 ambientCG CC0 sets at 1K (Color, NormalDX, Roughness, AO) plus 2 original generated textures (chain-link fence with alpha, seat rows).
- levels/rockingham/art/shapes/materials.json: PBR materials for every mesh so far: rockingham_asphalt, _concrete, _building_wall, _roof, _grandstand, _fence (alpha cut-out, double sided), plus rockingham_dirt_road, _grass, _sand for roads and terrain layers, and rockingham_seats (not yet mapped to a mesh).
- CREDITS_LICENSES.md: per-asset licence log (source, licence, use, size). Contact sheet: textures_sheet.png.

## Caveats
- Nothing has been opened in BeamNG. The map keys (baseColorMap, normalMap, roughnessMap, ambientOcclusionMap) follow the v1.5 PBR layout from memory; check them against a stock BeamNG material in the editor and fix names in one place if they differ. Normal maps are the DirectX (NormalDX) variants.
- Texture tiling is set by the mesh UVs (about 3-6 m per tile). No terrain layer painting yet: the terrain still needs its material layers (grass, sand) assigned and a mask painted in the editor; mask_asphalt_4096.png and mask_track_carve_4096.png are ready to use for that.
- The oval surface uses the asphalt set with no start/finish line, apron striping or pit paint yet. Those need a decal or an authored texture.
- NC state data terms of use should be confirmed before the public release (noted in the log).
- Props (light poles, scoreboard, signs, trees, tyre walls) are still not built.
