# Five exact determinants d and their binary64 approximations a, from Row.g.
# 6 * 11^3 = 7986 bounds the determinant of any of the exact Jacobians.
@rnd = float<ieee_64,ne>;
measured rnd= rnd(-0.8)*a0 + rnd(0.45)*a1 + rnd(0.45)*a2
              + rnd(0.45)*a3 + rnd(0.45)*a4;
exact = -0.8*d0 + 0.45*d1 + 0.45*d2 + 0.45*d3 + 0.45*d4;
{ d0 in [-7986,7986] /\ d1 in [-7986,7986] /\ d2 in [-7986,7986] /\
  d3 in [-7986,7986] /\ d4 in [-7986,7986] /\
  |a0-d0| <= 1b-32 /\ |a1-d1| <= 1b-32 /\ |a2-d2| <= 1b-32 /\
  |a3-d3| <= 1b-32 /\ |a4-d4| <= 1b-32
  -> |rnd(measured / 6) - exact / 6| <= 1b-33 }

# Separate the error in the weighted sum from the final division rounding.
measured / 6 - exact / 6 -> (measured - exact) / 6;
