# Road surface check against the 2 ft orthophoto

Method: median RGB of the orthophoto sampled 3 ft either side of each road centreline (lane paint and deep shade removed). Asphalt roads in the data cluster at saturation <= 0.07 and R-B <= 0.05 (neutral grey); unpaved roads read tan (saturation 0.06-0.16, R-B 0.043-0.10).

| road | tagged | V | sat | R-B | verdict |
|---|---|---|---|---|---|
| infield_course_00 | asphalt | 0.55 | 0.05 | -0.008 | ok |
| infield_course_01 | asphalt | 0.74 | 0.05 | 0.033 | ok |
| infield_course_02 | asphalt | 0.56 | 0.05 | -0.011 | ok |
| infield_course_03 | asphalt | 0.61 | 0.04 | 0.012 | ok |
| infield_course_04 | asphalt | 0.57 | 0.05 | 0.003 | ok |
| infield_course_05 | asphalt | 0.51 | 0.08 | -0.019 | ok |
| infield_course_06 | asphalt | 0.61 | 0.03 | -0.005 | ok |
| south_short_tracks_00 | asphalt | 0.69 | 0.03 | 0.020 | ok |
| south_short_tracks_01 | asphalt | 0.67 | 0.03 | 0.016 | ok |
| dragway_lane_A | asphalt | 0.41 | 0.16 | -0.064 | ok |
| dragway_lane_B | asphalt | 0.65 | 0.12 | 0.027 | ok |
| pit_road_lane | asphalt | 0.71 | 0.04 | 0.031 | ok |
| pit_stall_apron | concrete | 0.82 | 0.02 | 0.016 | ok |
| pit_entrance | asphalt | 0.70 | 0.03 | 0.020 | ok |
| pit_exit | asphalt | 0.73 | 0.03 | 0.024 | ok |
| public_paved_00 | asphalt | 0.70 | 0.04 | 0.020 | ok |
| public_paved_01 | asphalt | 0.69 | 0.04 | 0.020 | ok |
| public_paved_02 | asphalt | 0.69 | 0.05 | 0.031 | ok |
| public_paved_03 | asphalt | 0.74 | 0.07 | 0.051 | ok |
| public_paved_04 | asphalt | 0.74 | 0.04 | 0.026 | ok |
| public_paved_05 | asphalt | 0.69 | 0.03 | 0.024 | ok |
| public_paved_06 | asphalt | 0.62 | 0.05 | 0.003 | ok |
| public_paved_07 | asphalt | 0.68 | 0.04 | 0.024 | ok |
| public_paved_08 | asphalt | 0.72 | 0.04 | 0.031 | ok |
| public_paved_09 | asphalt | 0.68 | 0.04 | 0.024 | ok |
| public_paved_10 | asphalt | 0.70 | 0.04 | 0.021 | ok |
| public_paved_11 | asphalt | 0.70 | 0.04 | 0.029 | ok |
| public_paved_12 | asphalt | 0.71 | 0.03 | 0.024 | ok |
| public_paved_13 | asphalt | 0.74 | 0.03 | 0.024 | ok |
| public_paved_14 | asphalt | 0.58 | 0.07 | -0.008 | ok |
| public_paved_15 | asphalt | 0.74 | 0.03 | 0.024 | ok |
| public_paved_16 | asphalt | 0.39 | 0.18 | -0.067 | ok |
| dragway_return_road | asphalt | 0.75 | 0.07 | 0.039 | ok |
| dragway_north_road_1 | asphalt | 0.62 | 0.05 | 0.018 | ok |
| dragway_north_road_2 | asphalt | 0.64 | 0.05 | 0.016 | ok |
| dragway_link_N | asphalt | 0.75 | 0.14 | 0.107 | asphalt tag looks unpaved -> changed to dirt |
| dragway_access_S | asphalt | 0.71 | 0.03 | 0.020 | ok |
| dragway_diagonal_S | asphalt | 0.74 | 0.06 | 0.045 | ok |
| dragway_service_S | asphalt | 0.72 | 0.06 | 0.039 | ok |
| dragway_south_apron_road | asphalt | 0.72 | 0.03 | 0.017 | ok |
| west_diagonal_road | dirt | 0.74 | 0.09 | 0.070 | unpaved confirmed |
| west_infield_pad_road | dirt | 0.75 | 0.11 | 0.086 | unpaved confirmed |
| west_field_road_W | dirt | 0.75 | 0.11 | 0.085 | unpaved confirmed |
| west_field_road_E | dirt | 0.70 | 0.13 | 0.086 | unpaved confirmed |
| oval_east_service_road | dirt | 0.72 | 0.06 | 0.045 | unpaved, low confidence (close to asphalt values) |
| east_long_dirt_road | dirt | 0.80 | 0.08 | 0.060 | unpaved confirmed |
| se_cross_road | dirt | 0.77 | 0.06 | 0.043 | unpaved, low confidence (close to asphalt values) |
| oval_west_south_service_road | dirt | 0.72 | 0.07 | 0.058 | unpaved confirmed |
| south_apron_ring_road | asphalt | 0.74 | 0.08 | 0.059 | asphalt tag looks unpaved -> changed to dirt |
| short_track_link | asphalt | 0.70 | 0.03 | 0.004 | ok |
| short_track_south_road | dirt | 0.67 | 0.16 | 0.102 | unpaved confirmed |
| dragway_parking_road_E | asphalt | 0.71 | 0.04 | 0.020 | ok |

Reclassified: dragway_link_N (R-B 0.107) and south_apron_ring_road (R-B 0.059, sat 0.08) from asphalt to dirt. No dirt road looked like asphalt.
Caveat: colour alone cannot tell gravel from packed clay or sandy dirt; tree shade lowers V and raises blue on dragway_lane_A and public_paved_16.