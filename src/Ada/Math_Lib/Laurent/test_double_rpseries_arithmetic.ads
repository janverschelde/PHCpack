with Standard_Integer_Numbers;          use Standard_Integer_Numbers;
with Standard_Floating_Numbers;         use Standard_Floating_Numbers;
with Double_Real_Power_Series;
with Double_rpSeries_Vectors;

package Test_Double_rpSeries_Arithmetic is

-- DESCRIPTION :
--   Tests the encapsulated arithmetic on real power series
--   via a square root computation.

  function Random_Series
             ( size : integer32; incpwr : double_float := 0.0;
               vrblvl : integer32 := 0 )
             return Double_Real_Power_Series.Series;
  function Random_Series
             ( size : integer32; incpwr : double_float := 0.0;
               vrblvl : integer32 := 0 )
             return Double_Real_Power_Series.Link_to_Series;

  -- DESCRIPTION :
  --   Returns a random series of the given size,
  --   which equals the index of truncation.
  --   The value of incpwr is increment for every power in the series.

  function Random_Series_Vector
             ( firstidx,lastidx,size : integer32;
               incpwr : double_float := 0.0; vrblvl : integer32 := 0 )
             return Double_rpSeries_Vectors.Vector;
  function Random_Series_Vector
             ( firstidx,lastidx,size : integer32;
               incpwr : double_float := 0.0; vrblvl : integer32 := 0 )
             return Double_rpSeries_Vectors.Link_to_Vector;

  -- DESCRIPTION :
  --   Returns a vector of range firstidx..lastidx,
  --   of random series of the given size.
  --   The value of incpwr is increment for every power in the series.

  procedure Write ( s : in Double_Real_Power_Series.Series );
  procedure Write ( s : in Double_Real_Power_Series.Link_to_Series );

  -- DESCRIPTION :
  --   Writes coefficients and powers of the series s.

  procedure Write ( v : in Double_rpSeries_Vectors.Vector );
  procedure Write ( v : in Double_rpSeries_Vectors.Link_to_Vector );

  -- DESCRIPTION :
  --   Writes all series in v.

  function Difference_Sum
             ( x,y : Double_Real_Power_Series.Series ) return double_float;
  function Difference_Sum
             ( x,y : Double_Real_Power_Series.Link_to_Series )
             return double_float;

  -- DESCRIPTION :
  --   Returns the sum of the differences between the coefficients
  --   and the power of the series x and y.

  -- REQUIRED : x.cff'range = y'cff'range, x.pwt'range = y.pwt'range.

  function Difference_Sum
             ( x,y : Double_rpSeries_Vectors.Vector ) return double_float;
  function Difference_Sum
             ( x,y : Double_rpSeries_Vectors.Link_to_Vector )
             return double_float;

  -- DESCRIPTION :
  --   Returns the Difference_Sum of all components in x and y.

  -- REQUIRED : x'range = y'range.

  procedure SQRT_Newton_Step
              ( x,A : in Double_Real_Power_Series.Link_to_Series;
                fx,dx : in out Double_Real_Power_Series.Link_to_Series );

  -- DESCRIPTION :
  --   Returns in dx the update of Newton's method to approximate
  --   the square root of A using the equation x^2 - A = 0, returning
  --   dx = fx/(2*x) at the current value for the approximation,
  --   where fx = x^2 - A.

  procedure Test_SQRT ( size : in integer32 );

  -- DESCRIPTION :
  --   Generates a random real power series of the given size and then
  --   runs Newton's method to approximate a square root of the series.

  procedure Main;

  -- DESCRIPTION :
  --   Prompts for the size of a real power series,
  --   generates a random series, and then applies Newton's method
  --   to compute a square root of the series.

end Test_Double_rpSeries_Arithmetic;
