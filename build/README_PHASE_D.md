# Phase D outputs (walls, catch fence, grandstands, buildings)

All meshes are COLLADA, Z-up, metres, in the level's world frame (origin = local origin, z absolute). Place each visual DAE as a TSStatic at (0,0,0); the matching *_collision.dae (node `Colmesh-1`) goes in as its collision mesh. Built by scripts/phase_d3_build.py. Nothing has been loaded in BeamNG.

Files in levels/rockingham/art/shapes/:
| File | Content | Triangles |
|---|---|---|
| rockingham_walls.dae (+ _collision) | oval outer wall, oval inner wall, pit walls (2), dragway walls (2) | 35.7k |
| rockingham_fence.dae (+ _collision) | catch fence on the oval outer wall, double-sided, 14 ft above ground | 10.3k |
| rockingham_buildings.dae (+ _collision) | 37 buildings and the grandstands, roofs from the LiDAR surface | 97.9k |

## How each was derived
- **Oval outer wall**: LiDAR class-1 returns 2-5.5 ft above ground, histogrammed across the track edge per 2 ft station (+-80 ft window). 100% of the lap found, sits about 1 ft outside the planar track edge. Height 3.3 ft, thickness 1 ft. Base height comes from the measured track profile.
- **Oval inner wall**: same method, found for 80% of the lap, 37 ft inside the track edge. Gaps over 140 ft (the pit-road side of the frontstretch) are left open.
- **Catch fence**: tops out at 14 ft (from the 10-14 ft returns above the outer wall). Posts and mesh are not modelled; the Phase E fence texture needs an alpha cut-out.
- **Pit walls**: positions from the 0.5 ft orthophoto (track side +12.5 ft, infield side -30.5 ft from the pit reference line), 3.3 ft high, x -690..330 ft.
- **Dragway walls**: two straight lines fitted to LiDAR returns, 78-80 ft apart, 3 ft high, x -3950..-650 ft. They drift north-east at about 1.1% (I had the lanes level before; the lanes are now re-fitted to the walls and run to x -5950 ft).
- **Buildings and stands**: each hull from buildings_v2.json is filled with a 3 ft grid of the LiDAR roof surface (clipped to avoid spikes), with vertical skirts down to the terrain. This keeps the real tier profile of the frontstretch stand (checked against LiDAR at one cross-section; the stand's roof ridge is within 1 ft) but has no seats, columns or interior. Stands (#0 frontstretch, #2 NE) use the grandstand material; the rest use roof and wall materials.

## Not done
- Short-track walls: none were found (they are earth berms, which are in the terrain).
- Light poles, scoreboard, tunnel and bridge, spectator fencing, signage, trees, pit-stall detail and vehicles.
- Wall end caps and the pit entrance and exit openings.
- Fence lean and posts.
- Textures: all materials are placeholder colours until Phase E (CC0 only, no Rockingham marks).
