# Clamp refinement on a second sleeve

Frozen before solving on the holdout. The meridian vertices (radius, axial position in mm) are (2.5, 0), (4, 0), (4, 1.5), (3.75, 1.5), (3.25, 3.5), (3.25, 6), (2.5, 6). The thinner base, longer taper and larger bore change the aspect ratios.

Use the base-wall thickness T = 1.5 mm as the local length scale for clamp end effects. Transfer the trained linear ramp over T/2. Native background and clamp spacings are 0.625T and 0.25T. Gmsh uses 0.75T and 0.225T. Compare both against uniform meshes at their own background and the original uniform control fractions (0.5T native, 0.325T Gmsh). Use symmetric RCM and SuperLU NATURAL throughout. Apply the training geometry gates and 1% compliance tolerance including twice the last axisymmetric refinement difference. Retain every attempt on rotated STEP and IGES. Compare wall time from CAD import through audited solution.
