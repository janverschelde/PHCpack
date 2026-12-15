with Generic_VecVecs;
with Double_rpSeries_Ring;
with Double_rpSeries_Vectors;

package Double_rpSeries_VecVecs is 
  new Generic_VecVecs(Double_rpSeries_Ring,Double_rpSeries_Vectors);

-- DESCRIPTION :
--   Defines vectors of vectors over the ring of real power series.
