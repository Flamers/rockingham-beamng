# Phase C outputs (roads, secondary tracks, AI)

levels/rockingham/roads.json: 52 roads, 24.9 km, BeamNG Terrain-And-Road-Importer format (list of roads; nodes [x, y, z, width], metres, world frame of Phase B; z from the LiDAR ground). roads_meta.json: name, facility, surface, drivable flag, confidence. Do NOT run the oval through the importer's terraform step.
That tool is documented for BeamNG.tech; availability in BeamNG.drive is unconfirmed. Nothing is tested in-game.

| Group | Count | Source / confidence |
|---|---|---|
| infield_course | 7 | LiDAR-intensity trace; gaps to join in editor |
| south_short_tracks | 2 | LiDAR-intensity trace |
| pit (lane, stall apron, entrance, exit) | 4 | measured from 0.5 ft orthophoto; entrance/exit medium-low |
| dragway lanes | 2 | y measured from LiDAR; x -650..-5950 ft (strip end seen in orthophoto) |
| public_road | 17 | LiDAR class 11 (road surface) skeleton: highways, county roads. Dual carriageways come out as one wide road |
| imagery_roads | 20 | waypoint-guided min-cost trace on the 2 ft orthophoto (scripts/road_waypoints.json); dirt/asphalt flagged; medium |

## Pit road measurement (orthophoto, 0.5 ft/px, 17 stations along ~950 ft, outliers at 3 stations rejected)
- Wall-to-wall: 43.2 ft (13.2 m), sd ~1
- Asphalt lane (track-side wall to the concrete/asphalt edge): 26.8 ft (8.2 m)
- Concrete stall strip (infield side, inside the inner wall): 16.4 ft (5.0 m)
- Accuracy about +/- 2 ft: wall edges are read from shadow minima in the photo.
- Pit road centre line runs y = 295.5 + 0.108 (x + 670) ft local, from x = -690 to +330.

## Not traced
Parking-lot aisles and stall lines, solar-farm access roads (NE, S), the railway beside the east highway, farm/forest tracks outside the facility, dirt tracks under tree canopy, and any road beyond the imagery mosaic (x -7200..5600, y -3800..3800 ft).
