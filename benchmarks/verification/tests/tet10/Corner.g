# x, y and z are signed exact normalized coordinates in [-1,1].
# The first vertex is zero. Each entry has one remaining vertex term
# and up to two edge terms (missing terms use zero).
@rnd = float<ieee_64,ne>;
r3 rnd= 3*rnd(x) + 4*rnd(y) + 4*rnd(z);
r1 rnd= rnd(x) + 4*rnd(y) + 4*rnd(z);
{ x in [-1,1] /\ y in [-1,1] /\ z in [-1,1] ->
  |r3 - (3*x + 4*y + 4*z)| <= 1b-48 /\
  |r1 - (x + 4*y + 4*z)| <= 1b-48 }
