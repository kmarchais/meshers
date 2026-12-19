# New rounding error at one bisection, relative to the stored parents.
@rnd = float<ieee_64,ne>;
half rnd= 0.5*a + 0.5*b;
{ a in [-12,12] /\ b in [-12,12] -> |half - (0.5*a+0.5*b)| <= 1b-49 }
