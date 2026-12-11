# Phase B outputs

World frame: x east, y north, z up, metres. Origin = local origin (1817120, 446211) ftUS (NAD83(2011) NC ftUS, EPSG:6543); z = NAVD88 metres.

## Terrain (extended; supersedes the 2048 version)
- rockingham_heightmap_4096_16bit.png: 4096x4096, 1 m/px, image row 0 = north. Terrain CENTRE is world (-300, 0) m (x -2348..1748, y -2048..2048), NOT the world origin. z_min 81 m, height range 64 m (see terrain_meta_4096.json).
- Real LiDAR covers about 87% of the grid (25 full tiles plus strips; only the west and east margins are extrapolated) (mask_data_coverage_4096.png); outside it the terrain is a smooth extrapolation with no real relief.
- Includes the whole dragway strip (to x ~ -1830 m), the highway, the south short tracks and surroundings.
- mask_asphalt_4096.png (LiDAR intensity) for the asphalt material layer; mask_track_carve_4096.png marks where terrain was lowered 1 m under the oval mesh.
Editor steps (verify for your BeamNG version): create/choose a 4096 level, Terrain tools -> Import terrain -> PNG, 1 m/px, max height 64, base z 81, and position it so the heightmap centre sits at world (-300, 0).

## Oval surface
- art/shapes/rockingham_oval_surface.dae (visual, 2570 stations x 28 columns, 138,780 triangles)
- art/shapes/rockingham_oval_collision.dae (node Colmesh-1, half density)
- Fits LiDAR to 2.1 cm rms (max 42 cm at transitions); banking is the measured profile. Sits 0.4-1.6 m above the carved terrain.
- Stationing runs counter-clockwise (NASCAR direction). Length along midline 1566 m (0.973 mi).

## Not yet verified
BeamNG is not installed on this machine: nothing here has been loaded in-game.
