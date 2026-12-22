with Standard_Floating_Numbers;         use Standard_Floating_Numbers;
with Standard_Complex_Numbers;          use Standard_Complex_Numbers;
with Standard_Complex_Vectors;
with Standard_Complex_Laurentials;
with Standard_Complex_Laur_Systems;
with Double_Real_Power_Series;          use Double_Real_Power_Series;
with Double_rpSeries_Vectors;
with Double_rpSeries_Polynomials;
with Double_rpSeries_PolySystems;

package Double_rpSeries_Functions is

-- DESCRIPTION :
--   Provides functions to evaluate a series with real exponents.

  function Eval ( s : Series; t : double_float ) return Complex_Number;
  function Eval ( s : Link_to_Series; t : double_float ) return Complex_Number;
  function Eval ( s : Series; t : Complex_Number ) return Complex_Number;
  function Eval ( s : Link_to_Series; t : Complex_Number )
                return Complex_Number;

  -- DESCRIPTION :
  --   Returns the value of the series s at the value of t.

  function Eval ( s : Double_rpSeries_Vectors.Vector; t : double_float )
                return Standard_Complex_Vectors.Vector;
  function Eval ( s : Double_rpSeries_Vectors.Vector; t : Complex_Number )
                return Standard_Complex_Vectors.Vector;

  -- DESCRIPTION :
  --   Returns the value of the series in s at the value of t.

  function Eval ( s : Double_rpSeries_Polynomials.Term; t : double_float )
                return Standard_Complex_Laurentials.Term;
  function Eval ( s : Double_rpSeries_Polynomials.Poly; t : double_float )
                return Standard_Complex_Laurentials.Poly;
  function Eval ( s : Double_rpSeries_Polynomials.Term; t : Complex_Number )
                return Standard_Complex_Laurentials.Term;
  function Eval ( s : Double_rpSeries_Polynomials.Poly; t : Complex_Number )
                return Standard_Complex_Laurentials.Poly;

  -- DESCRIPTION :
  --   Returns the value of the coefficient series in s at the value of t.

  function Eval ( s : Double_rpSeries_PolySystems.Laur_Sys;
                  t : double_float )
                return Standard_Complex_Laur_Systems.Laur_Sys;
  function Eval ( s : Double_rpSeries_PolySystems.Laur_Sys;
                  t : Complex_Number )
                return Standard_Complex_Laur_Systems.Laur_Sys;

  -- DESCRIPTION :
  --   Returns the value of the coefficient series in s at the value of t.

end Double_rpSeries_Functions;
