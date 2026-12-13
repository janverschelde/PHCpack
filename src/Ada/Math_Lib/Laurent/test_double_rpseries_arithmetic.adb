with Ada.Text_IO;                       use Ada.Text_IO;
with Standard_Integer_Numbers_IO;       use Standard_Integer_Numbers_IO;
with Standard_Floating_Numbers_IO;      use Standard_Floating_Numbers_IO;
with Standard_Complex_Numbers;          use Standard_Complex_Numbers;
with Standard_Complex_Numbers_Polar;
with Standard_Floating_Vectors;
with Standard_Complex_Vectors;
with Test_Real_Powered_Series;

package body Test_Double_rpSeries_Arithmetic is

  function Random_Series
             ( size : integer32; incpwr : double_float := 0.0;
               vrblvl : integer32 := 0 )
             return Double_Real_Power_Series.Series is

    cff : Standard_Complex_Vectors.Vector(0..size);
    pwt : Standard_Floating_Vectors.Vector(1..size);

  begin
    if vrblvl > 0 then
      put("-> generating a series of size "); put(size,1); put_line(" ...");
    end if;
    Test_Real_Powered_Series.Random_Series(size,cff,pwt,incpwr);
    if vrblvl > 0
     then Test_Real_Powered_Series.Write(cff,pwt);
    end if;
    return Double_Real_Power_Series.make(cff,pwt);
  end Random_Series;

  function Random_Series
             ( size : integer32; incpwr : double_float := 0.0;
               vrblvl : integer32 := 0 )
             return Double_Real_Power_Series.Link_to_Series is

    res_rep : constant Double_Real_Power_Series.Series(size)
            := Random_Series(size,incpwr,vrblvl);
    res : constant Double_Real_Power_Series.Link_to_Series
        := new Double_Real_Power_Series.Series'(res_rep);

  begin
    return res;
  end Random_Series;

  function Random_Series_Vector
             ( firstidx,lastidx,size : integer32;
               incpwr : double_float := 0.0; vrblvl : integer32 := 0 )
             return Double_rpSeries_Vectors.Vector is

    res : Double_rpSeries_Vectors.Vector(firstidx..lastidx);

  begin
    for i in res'range loop
      res(i) := Random_Series(size,incpwr,vrblvl-1);
    end loop;
    return res;
  end Random_Series_Vector;

  function Random_Series_Vector
             ( firstidx,lastidx,size : integer32;
               incpwr : double_float := 0.0; vrblvl : integer32 := 0 )
             return Double_rpSeries_Vectors.Link_to_Vector is

    res_rep : constant Double_rpSeries_Vectors.Vector(firstidx..lastidx)
            := Random_Series_Vector(firstidx,lastidx,size,incpwr,vrblvl-1);
    res : constant Double_rpSeries_Vectors.Link_to_Vector
        := new Double_rpSeries_Vectors.Vector'(res_rep);

  begin
    return res;
  end Random_Series_Vector;

  procedure Write ( s : in Double_Real_Power_Series.Series ) is
  begin
    Test_Real_Powered_Series.Write(s.cff,s.pwt);
  end Write;

  procedure Write ( s : in Double_Real_Power_Series.Link_to_Series ) is
  begin
    Test_Real_Powered_Series.Write(s.cff,s.pwt);
  end Write;

  procedure Write ( v : in Double_rpSeries_Vectors.Vector ) is
  begin
    for i in v'range loop
      Write(v(i));
    end loop;
  end Write;

  procedure Write ( v : in Double_rpSeries_Vectors.Link_to_Vector ) is

    use Double_rpSeries_Vectors;

  begin
    if v /= null
     then Write(v.all);
    end if;
  end Write;

  function Difference_Sum
             ( x,y : Double_Real_Power_Series.Series ) return double_float is

    res : double_float := AbsVal(x.cff(0) - y.cff(0));

  begin
    for i in x.pwt'range loop
      res := res + AbsVal(x.cff(i) - y.cff(i));
      res := res + abs(x.pwt(i) - y.pwt(i));
    end loop;
    return res;
  end Difference_Sum;

  function Difference_Sum
             ( x,y : Double_Real_Power_Series.Link_to_Series )
             return double_float is

    use Double_Real_Power_Series;

  begin
    if x = null or y = null
     then return 1.0;
     else return Difference_Sum(x.all,y.all);
    end if;
  end Difference_Sum;

  function Difference_Sum
             ( x,y : Double_rpSeries_Vectors.Vector ) return double_float is

    res : double_float := 0.0;

  begin
    for i in x'range loop
      res := res + Difference_Sum(x(i),y(i));
    end loop;
    return res;
  end Difference_Sum;

  function Difference_Sum
             ( x,y : Double_rpSeries_Vectors.Link_to_Vector )
             return double_float is

    use Double_rpSeries_Vectors;

  begin
    if x = null or y = null
     then return 1.0;
     else return Difference_Sum(x.all,y.all);
    end if;
  end Difference_Sum;

  procedure SQRT_Newton_Step
              ( x,A : in Double_Real_Power_Series.Link_to_Series;
                fx,dx : in out Double_Real_Power_Series.Link_to_Series ) is

    two : constant complex_number := create(2.0);

  begin
    Double_Real_Power_Series.Copy(x,fx);
    Double_Real_Power_Series.Mul(fx,x);    -- fx = x^2
    Double_Real_Power_Series.Sub(fx,A);    -- fx = x^2 - A
    Double_Real_Power_Series.Copy(fx,dx);
    Double_Real_Power_Series.Div(dx,two);  -- dx = (x^2 - A)/2
    Double_Real_Power_Series.Div(dx,x);    -- dx = (x^2 - A)/(2*x)
  end SQRT_Newton_Step;

  procedure Test_SQRT ( size : in integer32 ) is

    rps : constant Double_Real_Power_Series.Link_to_Series
        := Random_Series(size);
    wrk,fx,dx : Double_Real_Power_Series.Link_to_Series;
    maxit : constant integer32 := 10;
    nbrit : integer32 := maxit;
    pwtwrk,pwtfx : double_float;
    done : boolean := false;
    idxfx : integer32;
    tol : constant double_float := 1.0e-12;

  begin
    put_line("a random power series :");
    Write(rps);
    Double_Real_Power_Series.Copy(rps,wrk);
    wrk.cff(0) := Standard_Complex_Numbers_Polar.Root(wrk.cff(0),2,1);
    for i in 1..maxit loop
      SQRT_Newton_Step(wrk,rps,fx,dx);
      Double_Real_Power_Series.Sub(wrk,dx);
      put("At step "); put(i,1); put_line(" dx :"); Write(dx);
      put("At step "); put(i,1); put_line(" fx :"); Write(fx);
      put("At step "); put(i,1); put_line(" x :"); Write(wrk);
      pwtwrk := wrk.pwt(wrk.pwt'last);
      idxfx := 1;
      pwtfx := fx.pwt(idxfx);
      while ((abs(REAL_PART(fx.cff(idxfx))) < tol)
         and (abs(IMAG_PART(fx.cff(idxfx))) < tol)) loop
        exit when (idxfx = fx.pwt'last);
        idxfx := idxfx + 1;
        pwtfx := fx.pwt(idxfx);
      end loop;
      put(" last exponent x : "); put(pwtwrk); new_line;
      put("first exponent fx :"); put(pwtfx);
      done := ((abs(REAL_PART(fx.cff(idxfx))) < tol)
           and (abs(IMAG_PART(fx.cff(idxfx))) < tol));
      if done
       then put_line("  converged, done!"); nbrit := i;
      end if;
      exit when done;
      if pwtwrk < pwtfx
       then put_line("  converged, done!"); nbrit := i; done := true;
       else put_line("  more steps needed ...");
      end if;
      exit when done;
    end loop;
    if done 
     then put("Converged in "); put(nbrit,1);
     else put("Did not converged after "); put(maxit,1);
    end if;
    put_line(" steps.");
  end Test_SQRT;

  procedure Main is

    size : integer32 := 0;

  begin
    new_line;
    put("Give the size of the series : "); get(size);
    Test_SQRT(size);
  end Main;

end Test_Double_rpSeries_Arithmetic;
