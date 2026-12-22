with Standard_Integer_Numbers;          use Standard_Integer_Numbers;
with Standard_Floating_Numbers;         use Standard_Floating_Numbers;
with Standard_Complex_Numbers;          use Standard_Complex_Numbers;
with Standard_Complex_Vectors;
with Standard_Complex_Laurentials;
with Standard_Complex_Laur_Systems;
with Double_Real_Power_Series;
with Double_rpSeries_Vectors;
with Double_rpSeries_Matrices;
with Double_rpSeries_Polynomials;
with Double_rpSeries_PolySystems;
with Double_rpSeries_PolyMatrices;

package Test_Double_rpSeries_PolySystems is

-- DESCRIPTION :
--   Tests the operations on Laurent polynomial systems with coefficients
--   that are series with real exponents.

  procedure Write ( p : in Double_rpSeries_PolySystems.Laur_Sys );

  -- DESCRIPTION :
  --   Writes the polynomial system p.

  procedure Write ( A : in Double_rpSeries_PolyMatrices.Jaco_Mat );

  -- DESCRIPTION :
  --   Writes the polynomials in the matrix A.

  procedure Write ( A : in Double_rpSeries_Matrices.Matrix );

  -- DESCRIPTION :
  --   Writes the series in the matrix A.

  function Random_Make ( dim,tdx,nbr : in integer32 ) 
                       return Double_rpSeries_PolySystems.Laur_Sys;

  -- DESCRIPTION :
  --   Returns a random system of dimensiom dim, with series truncated
  --   at index idx, and nbr monomials in every polynomial.

  function Make_Newton_Homotopy
             ( dim,tdx,nbr : integer32;
               x : Double_rpSeries_Vectors.Vector )
             return Double_rpSeries_Polysystems.Laur_Sys;

  -- DESCRIPTION :
  --   Returns a system of dimension dim, with coefficients series
  --   truncated at index tdx, and nbr monomials in every polynomial,
  --   that has x as its solution.

  function Make_Factor
             ( dim,idx : integer32;
               s : Double_Real_Power_Series.Series )
             return Double_rpSeries_Polynomials.Poly;

  -- DESCRIPTION :
  --   Returns the factor x(idx) - s,
  --   as a polynomial in dim many variables.

  function Make_Factors
             ( s : Double_rpSeries_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys;

  -- DESCRIPTION :
  --   Returns the system where the k-th equation is x(k) - s(k),
  --   for k in s'range.

  function Make_Product_Homotopy
             ( dim,tdx,nbr : integer32;
               x : Double_rpSeries_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys;

  -- DESCRIPTION :
  --   Returns a product homotopy where the series x are in factors
  --   multiplied with nbr monomials with series truncated at index tdx.

  -- REQUIRED : x'range = 1..dim.

  function Constant_Coefficients
             ( x : Double_rpSeries_Vectors.Vector )
             return Standard_Complex_Vectors.Vector;

  -- DESCRIPTION :
  --   Returns the vector of complex coefficients of x.

  function Constant_Coefficient_Terms 
             ( p : Double_rpSeries_Polynomials.Poly ) 
             return Standard_Complex_Laurentials.Poly;
  function Constant_Coefficient_Terms 
             ( p : Double_rpSeries_PolySystems.Laur_Sys ) 
             return Standard_Complex_Laur_Systems.Laur_Sys;

  -- DESCRIPTION :
  --   Returns the polynomials with only the constant coefficient
  --   in each series coefficient of p.

  procedure Test_Random_Make ( dim,tdx,nbr : in integer32 );

  -- DESCRIPTION :
  --   Tests the making of a nbr random monomials of dimension dim
  --   and coefficient series truncated at index tdx,
  --   for a system of dim equations.

  procedure Test_Newton_Homotopy ( dim,tdx,nbr : in integer32 );

  -- DESCRIPTION :
  --   Generates a random system p of dimension dim,
  --   of nbr monomials in every polynomial,
  --   with series truncated at index tdx.
  --   Then defines the system q(x) = p(x) - p(s) for a random series s
  --   and tests the evaluation q(s).

  procedure Test_Product_Homotopy ( dim,tdx,nbr : in integer32 );

  -- DESCRIPTION :
  --   Generates a random system p of dimension dim,
  --   of nbr monomials in every polynomial,
  --   with series truncated at index tdx, and then multiplies
  --   the k-th polynomial with the factor x(k) - z(k),
  --   where z(k) is the k-th component of a random series solution.
  --   Tests whether the random series solution gives a zero residual.

  procedure Set_Constant_to_Zero
              ( p : in Double_rpSeries_Polynomials.Poly );
  procedure Set_Constant_to_Zero
              ( p : in Double_rpSeries_PolySystems.Laur_Sys );

  -- DESCRIPTION :
  --   For every coefficient series in p, sets the constant term to zero.

  function Make_Binomial
             ( dim,idx : integer32; cst : Complex_Number )
             return Double_rpSeries_Polynomials.Poly;

  -- DESCRIPTION :
  --   Returns the binomial x(1)*x(2)*..*x(idx) - cst.

  function Make_Binomials
             ( dim : integer32; cst : Standard_Complex_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys;

  -- DESCRIPTION :
  --   Returns the system where the i-th equation is the binomial
  --   x(1)*x(2)*..*x(i) - cst(i).

  function Make_Polyhedral_Homotopy
             ( dim,nbr : integer32; x : Double_rpSeries_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys;

  -- DESCRIPTION :
  --   Makes a polyhedral homotopy of dimension dim,
  --   with nbr monomials added to the binomial
  --   which uses the constants of x.

  procedure Test_Polyhedral_Setup ( dim,nbr : in integer32 );

  -- DESCRIPTION :
  --   A polyhedral homotopy starts with two binomials with constant
  --   coefficients, with a number of monomials added where each
  --   coefficient is t to some positive power in [1,2].
  --   Generates a system of dimension dim, with nbr monomials with
  --   coefficients as series truncated at index one.

  procedure Newton_LU_Step ( q : in Double_rpSeries_PolySystems.Laur_Sys;
                             x : in Double_rpSeries_Vectors.Vector;
                             tdx : in integer32 );

  -- DESCRIPTION :
  --   Does one Newton step on the system with series coefficients
  --   truncated at index tdx, starting at the constants of x.
  --   The LU factorization on the Jacobian matrix of the constant
  --   coefficient terms of q is applied.

  function Filter_Count
             ( cff : Standard_Complex_Vectors.Vector;
               tol : double_float := 1.0e-12 ) return integer32;

  -- DESCRIPTION :
  --   Returns the number of nonzero constants in cff,
  --   with respect to the tolerance tol, for use as truncation index.

  function Filter ( s : Double_Real_Power_Series.Series;
                    tol : double_float := 1.0e-12 )
                  return Double_Real_Power_Series.Series;
  function Filter ( s : Double_Real_Power_Series.Link_to_Series;
                    tol : double_float := 1.0e-12 )
                  return Double_Real_Power_Series.Link_to_Series;

  -- DESCRIPTION :
  --   Returns the series with all coefficients 
  --   of magnitude less than tol removed.

  procedure Newton_RP_Step ( q : in Double_rpSeries_PolySystems.Laur_Sys;
                             x : in Double_rpSeries_Vectors.Vector;
                             tdx : in integer32 );

  -- DESCRIPTION :
  --   Does one Newton step on the system with series coefficients
  --   truncated at index tdx, starting at the constants of x.
  --   Evaluates the Jacobian matrix of q properly at the series.

  procedure Test_Newton_Steps ( dim,tdx,nbr : in integer32 );

  -- DESCRIPTION :
  --   Generates a random Newton homotopy and then attempts to
  --   recover the solution with Newton's method.
  --   The recovery exploits the choice of all powers in [1.0, 2.0],
  --   which makes that no sums or multiples of power occur and
  --   then a simple LU factorization on a constant matrix suffices.

  procedure Test_Product_Steps ( dim,tdx,nbr : in integer32 );

  -- DESCRIPTION :
  --   Generates a random product homotopy and then attempts to
  --   recover the solution with Newton's method.
  --   The recovery exploits the choice of all powers in [1.0, 2.0],
  --   which makes that no sums or multiples of power occur and
  --   no solution of a linear system is needed.

  procedure Test_Polyhedral_Steps ( dim,tdx,nbr : in integer32 );

  -- DESCRIPTION :
  --   Generates a random polyhedral homotopy with powers of
  --   the coefficients in [1.0, 2.0].  Runs Newton's method.

  procedure Main;

  -- DESCRIPTION :
  --   Prompts for the parameters and then runs the tests.

end Test_Double_rpSeries_PolySystems;
