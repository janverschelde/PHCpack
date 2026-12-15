with Generic_Laur_System_Functions;
with Double_rpSeries_Ring;
with Double_rpSeries_Ring.FField;
with Double_rpSeries_Vectors;
with Double_rpSeries_VecVecs;
with Double_rpSeries_Polynomials;
with Double_rpSeries_PolyFunctions;
with Double_rpSeries_PolySystems;

package Double_rpSeries_PolySysFun is
  new Generic_Laur_System_Functions(Double_rpSeries_Ring,
                                    Double_rpSeries_Ring.FField,
                                    Double_rpSeries_Vectors,
                                    Double_rpSeries_VecVecs,
                                    Double_rpSeries_Polynomials,
                                    Double_rpSeries_PolyFunctions,
                                    Double_rpSeries_PolySystems);

-- DESCRIPTION :
--   Defines functions for evaluating systems of Laurent polynomials
--   over series with real exponents in double precision.
