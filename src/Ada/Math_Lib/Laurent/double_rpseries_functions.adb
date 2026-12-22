with Standard_Mathematical_Functions;   use Standard_Mathematical_Functions;
with Standard_Complex_Numbers_Polar;    use Standard_Complex_Numbers_Polar;
with Standard_Integer_Vectors;

package body Double_rpSeries_Functions is

  function Eval ( s : Series; t : double_float ) return Complex_Number is

    res : Complex_Number := s.cff(0);
    val : double_float;

  begin
    for i in s.pwt'range loop
      val := t**s.pwt(i);
      res := res + s.cff(i)*val;
    end loop;
    return res;
  end Eval;

  function Eval ( s : Link_to_Series; t : double_float )
                return Complex_Number is

    zero : constant Complex_Number := Create(0.0);

  begin
    if s = null
     then return zero;
     else return Eval(s.all,t);
    end if;
  end Eval;

  function Eval ( s : Series; t : Complex_Number ) return Complex_Number is

    res : Complex_Number := s.cff(0);
    val : Complex_Number;

  begin
    for i in s.pwt'range loop
      val := Polar_Exponentiation(t,s.pwt(i));
      res := res + s.cff(i)*val;
    end loop;
    return res;
  end Eval;

  function Eval ( s : Link_to_Series; t : Complex_Number )
                return Complex_Number is

    zero : constant Complex_Number := Create(0.0);

  begin
    if s = null
     then return zero;
     else return Eval(s.all,t);
    end if;
  end Eval;

  function Eval ( s : Double_rpSeries_Vectors.Vector; t : double_float )
                return Standard_Complex_Vectors.Vector is

    res : Standard_Complex_Vectors.Vector(s'range);

  begin
    for i in s'range loop
      res(i) := Eval(s(i),t);
    end loop;
    return res;
  end Eval;

  function Eval ( s : Double_rpSeries_Vectors.Vector; t : Complex_Number )
                return Standard_Complex_Vectors.Vector is

    res : Standard_Complex_Vectors.Vector(s'range);

  begin
    for i in s'range loop
      res(i) := Eval(s(i),t);
    end loop;
    return res;
  end Eval;

  function Eval ( s : Double_rpSeries_Polynomials.Term; t : double_float )
                return Standard_Complex_Laurentials.Term is

    res : Standard_Complex_Laurentials.Term;

  begin
    res.cf := Eval(s.cf,t);
    res.dg := new Standard_Integer_Vectors.Vector'(s.dg.all);
    return res;
  end Eval;

  function Eval ( s : Double_rpSeries_Polynomials.Poly; t : double_float )
                return Standard_Complex_Laurentials.Poly is

    res : Standard_Complex_Laurentials.Poly;

    procedure Visit_Term ( trm : in Double_rpSeries_Polynomials.Term;
                           continue : out boolean ) is

      eva : Standard_Complex_Laurentials.Term := Eval(trm,t);

    begin
      Standard_Complex_Laurentials.Add(res,eva);
      Standard_Complex_Laurentials.Clear(eva);
      continue := true;
    end Visit_Term;
    procedure Visit_Terms is
      new Double_rpSeries_Polynomials.Visiting_Iterator(Visit_Term);

  begin
    Visit_Terms(s);
    return res;
  end Eval;

  function Eval ( s : Double_rpSeries_Polynomials.Term; t : Complex_Number )
                return Standard_Complex_Laurentials.Term is

    res : Standard_Complex_Laurentials.Term;

  begin
    res.cf := Eval(s.cf,t);
    res.dg := new Standard_Integer_Vectors.Vector'(s.dg.all);
    return res;
  end Eval;

  function Eval ( s : Double_rpSeries_Polynomials.Poly; t : Complex_Number )
                return Standard_Complex_Laurentials.Poly is

    res : Standard_Complex_Laurentials.Poly;

    procedure Visit_Term ( trm : in Double_rpSeries_Polynomials.Term;
                           continue : out boolean ) is

      eva : Standard_Complex_Laurentials.Term := Eval(trm,t);

    begin
      Standard_Complex_Laurentials.Add(res,eva);
      Standard_Complex_Laurentials.Clear(eva);
      continue := true;
    end Visit_Term;
    procedure Visit_Terms is
      new Double_rpSeries_Polynomials.Visiting_Iterator(Visit_Term);

  begin
    Visit_Terms(s);
    return res;
  end Eval;

  function Eval ( s : Double_rpSeries_PolySystems.Laur_Sys;
                  t : double_float )
                return Standard_Complex_Laur_Systems.Laur_Sys is

    res : Standard_Complex_Laur_Systems.Laur_Sys(s'range);

  begin
    for i in s'range loop
      res(i) := Eval(s(i),t);
    end loop;
    return res;
  end Eval;

  function Eval ( s : Double_rpSeries_PolySystems.Laur_Sys;
                  t : Complex_Number )
                return Standard_Complex_Laur_Systems.Laur_Sys is

    res : Standard_Complex_Laur_Systems.Laur_Sys(s'range);

  begin
    for i in s'range loop
      res(i) := Eval(s(i),t);
    end loop;
    return res;
  end Eval;

end Double_rpSeries_Functions;
