# One of the 64 mixed determinants. Entry letters denote stored values.
@rnd = float<ieee_64,ne>;
r rnd= a*(e*i-f*h) + b*(f*g-d*i) + c*(d*h-e*g);
exact = x1*(x5*x9-x6*x8) + x2*(x6*x7-x4*x9) + x3*(x4*x8-x5*x7);
{ x1 in [-11,11] /\ x2 in [-11,11] /\ x3 in [-11,11] /\
  x4 in [-11,11] /\ x5 in [-11,11] /\ x6 in [-11,11] /\
  x7 in [-11,11] /\ x8 in [-11,11] /\ x9 in [-11,11] /\
  |a-x1| <= 1b-44 /\ |b-x2| <= 1b-44 /\ |c-x3| <= 1b-44 /\
  |d-x4| <= 1b-44 /\ |e-x5| <= 1b-44 /\ |f-x6| <= 1b-44 /\
  |g-x7| <= 1b-44 /\ |h-x8| <= 1b-44 /\ |i-x9| <= 1b-44
  -> |r - exact| <= 1b-32 }
