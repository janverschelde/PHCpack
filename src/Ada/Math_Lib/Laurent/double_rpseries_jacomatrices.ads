with Generic_Laur_Jaco_Matrices;
with Double_rpSeries_Ring;
with Double_rpSeries_Ring.FField;
with Double_rpSeries_Vectors;
with Double_rpSeries_VecVecs;
with Double_rpSeries_Matrices;
with Double_rpSeries_Polynomials;
with Double_rpSeries_PolyFunctions;
with Double_rpSeries_PolySystems;
with Double_rpSeries_PolySysFun;

package Double_rpSeries_JacoMatrices is
  new Generic_Laur_Jaco_Matrices(Double_rpSeries_Ring,
                                 Double_rpSeries_Ring.FField,
                                 Double_rpSeries_Vectors,
                                 Double_rpSeries_VecVecs,
                                 Double_rpSeries_Matrices,
                                 Double_rpSeries_Polynomials,
                                 Double_rpSeries_PolyFunctions,
                                 Double_rpSeries_PolySystems,
                                 Double_rpSeries_PolySysFun);

-- DESCRIPTION :
--   Defines Jacobian matrices for systems of Laurent polynomials, 
--   over the field of series with real exponents in double precision.
