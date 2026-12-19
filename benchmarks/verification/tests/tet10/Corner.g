# x, y and z are signed exact normalized coordinates in [-1,1].
# The first vertex is zero. Each entry has one remaining vertex term
# and up to two edge terms (missing terms use zero).
@rnd = float<ieee_64,ne>;
# Allow absolute input error from translation and binary scaling,
# including a second rounding for a subnormal result.
r3 rnd= 3*a + 4*b + 4*c;
r1 rnd= a + 4*b + 4*c;
{ x in [-1,1] /\ y in [-1,1] /\ z in [-1,1] /\
  |a-x| <= 1b-53 /\ |b-y| <= 1b-53 /\ |c-z| <= 1b-53 ->
  |r3 - (3*x + 4*y + 4*z)| <= 1b-47 /\
  |r1 - (x + 4*y + 4*z)| <= 1b-47 }
