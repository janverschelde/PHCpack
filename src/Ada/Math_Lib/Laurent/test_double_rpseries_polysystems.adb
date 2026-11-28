with Ada.Text_IO;                       use Ada.Text_IO;
with Communications_with_User;
with Standard_Natural_Numbers;          use Standard_Natural_Numbers;
with Standard_Integer_Numbers_IO;       use Standard_Integer_Numbers_IO;
with Standard_Random_Numbers;
with Standard_Integer_Vectors;
with Double_Real_Power_Series;
with Double_rpSeries_Vectors;
with Double_rpSeries_Polynomials;
with Double_rpSeries_PolyFunctions;
with Test_Double_rpSeries_Arithmetic;
with Test_Double_rpSeries_Polynomials;

package body Test_Double_rpSeries_PolySystems is

  procedure Write ( p : in Laur_Sys ) is
  begin
    for i in p'range loop
      put("polynomial "); put(i,1); put_line(" :");
      Test_Double_rpSeries_Polynomials.Write(p(i));
    end loop;
  end Write;

  procedure Test_Random_Make ( dim,tdx,nbr : in integer32 ) is

    p : Laur_Sys(1..dim);

    use Test_Double_rpSeries_Polynomials;

  begin
    for i in 1..dim loop
      p(i) := Random_Polynomial(dim,tdx,nbr,0,9,1.0);
    end loop;
    Write(p);
  end Test_Random_Make;

  procedure Test_Newton_Homotopy ( dim,tdx,nbr : in integer32 ) is

    use Test_Double_rpSeries_Arithmetic;
    use Double_rpSeries_Polynomials;
    use Test_Double_rpSeries_Polynomials;

    p,q : Laur_Sys(1..dim);
    x : Double_rpSeries_Vectors.Vector(1..dim)
      := Random_Series_Vector(1,dim,tdx,1.0);
    y,z : Double_rpSeries_Vectors.Vector(1..dim);
    t : Term;

  begin
    t.dg := new Standard_Integer_Vectors.Vector'(1..dim => 0);
    for i in 1..dim loop
      p(i) := Random_Polynomial(dim,tdx,nbr,0,9,1.0);
      y(i) := Double_rpSeries_PolyFunctions.Eval(p(i),x);
      Double_Real_Power_Series.Copy(y(i),t.cf);
      q(i) := p(i) - t;
      Double_Real_Power_Series.Clear(t.cf);
    end loop;
    put_line("-> a random Newton homotopy :"); Write(q);
    for i in q'range loop
      z(i) := Double_rpSeries_PolyFunctions.Eval(q(i),x);
    end loop;
    put_line("a random vector :"); Write(x);
    put_line("its value at the Newton homotopy :"); Write(z);
    Double_rpSeries_Vectors.Clear(x);
    Double_rpSeries_Vectors.Clear(y);
  end Test_Newton_Homotopy;

  procedure Main is

    seed,dim,tdx,nbr : integer32 := 0;
    ans : character;

  begin
    new_line;
    put("Give the seed (0 for any seed) : "); get(seed);
    if seed = 0
     then seed := Standard_Random_Numbers.get_Seed;
     else Standard_Random_Numbers.Set_Seed(natural32(seed));
    end if;
    put("-> seed used : "); put(seed,1); new_line;
    new_line;
    put("Give the dimension : "); get(dim);
    put("Give the truncation index : "); get(tdx);
    put("Give the number of monomials : "); get(nbr);
    new_line;
    put_line("MENU to test systems with series coefficients :");
    put_line("  1. make a random systeml");
    put_line("  2. test a random Newton homotopy");
    put("Type 1 or 2 to select a test : ");
    Communications_with_User.Ask_Alternative(ans,"12");
    new_line;
    case ans is
      when '1' => Test_Random_Make(dim,tdx,nbr);
      when '2' => Test_Newton_Homotopy(dim,tdx,nbr);
      when others => null;
    end case;
    new_line;
    put("seed used : "); put(seed,1); new_line;
  end Main;

end Test_Double_rpSeries_PolySystems;
