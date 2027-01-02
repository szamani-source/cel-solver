# 0241: The check of STL walls runs with the rules of the silo cases

Date: 2027-01-02. Status: accepted (chosen by Sia). Follow-up of 0185, 0226 and 0237.

## Context

`test_cut_wall_alignment.sh` empties a small silo for 0.1 s with four walls: the mesh boundary, and an STL wall on a mesh line, 2 mm beside it and 10 mm beside it.
The mass that has left may differ by 3 % at most. The usual one, at 10 mm, let out 3.7 % less (three runs: 3.1 to 3.7 %; 2.7 % with version 2.4.0).

## Finding

The check had only some of the rules that the setup tool writes into every silo case. Without `yieldShearJump no` and `slowFlowJump yes` the face
solver damps flowing sand with the elastic impedance. That drag depends on the cells, and the cut cells at an STL wall are smaller than those at a mesh
boundary. In the first tenth of a second, while the sand speeds up, this shows as a lower outflow. It is the same cause as in 0226, 0232 and 0237.

## Decision

The check runs with the complete set: `fullBlend yes`, `fullBlendVoid (0.02 0.2)`, `yieldShearJump no`, `slowFlowJump yes`. All limits stay.

## Results

The whole check passes, settling included (four runs, 2027-01-02).

| Against the wall that is a mesh boundary | on a mesh line | 10 mm beside it ("usual") | 2 mm beside it ("half": the wall cells are 48 % open) | limit |
| --- | --- | --- | --- | --- |
| Mass discharged in 0.05 s | +0.1 % | +0.4 % | +0.1 % | 1.5 % |
| Mass discharged in 0.1 s | +0.1 % | -0.4 % | +0.2 % | 3 % |
| Stress above the corner, mean of 81 to 100 ms | +2 % | -4 % | +12 % | 15 % |
| Wall cells against the cells inside, largest | 2 % | 2 % | 2 % | 5 % |

With the old rules the usual wall let out 3.7 % less in 0.1 s. The sand also leaves faster with the complete rules: 13.0 g in 0.1 s at the mesh wall, before 11.6 g.

The wall whose cells are cut in half stays the weakest one, as in 0226. Cells more than half open are the better choice (`tutorials/LESSONS.md`, Walls).
- The rules apply to this check alone. `hopper_corner_checks.py`, `plane_3d_checks.py` and `hopper_swings.py` import its file and keep the rules they had.
