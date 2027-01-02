# 0241: The check of STL walls runs with the rules of the silo cases

Date: 2027-01-02. Status: accepted (chosen by Sia). Follow-up of 0185, 0226 and 0237.

## Context

`test_cut_wall_alignment.sh` empties a small silo for 0.1 s with four walls: the mesh boundary, and an STL wall on a mesh line, 2 mm and 10 mm inside it.
The mass that has left may differ by 3 % at most. The STL wall at 10 mm let out 3.7 % less (three runs each: 3.1 to 3.7 %, and 2.7 % in version 2.4.0).

## Finding

The check had only some of the rules that the setup tool writes into every silo case. Without `yieldShearJump no` and `slowFlowJump yes` the face
solver damps flowing sand with the elastic impedance. That drag depends on the cells, and the cut cells at an STL wall are smaller than those at a mesh
boundary. In the first tenth of a second, while the sand speeds up, this shows as a lower outflow. It is the same cause as in 0226, 0232 and 0237.

## Decision

The check runs with the complete set: `fullBlend yes`, `fullBlendVoid (0.02 0.2)`, `yieldShearJump no`, `slowFlowJump yes`. All limits stay.

## Results

@RES@
