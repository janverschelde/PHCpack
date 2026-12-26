with unchecked_deallocation;
with Ada.Text_IO;
with Standard_Floating_Numbers_IO;
with Standard_Complex_Numbers_IO;
with Double_rpSeries_Operations;

package body Double_Real_Power_Series is

-- CONSTRUCTORS :

  function Make ( x : integer ) return Series is
  begin
    return Make(double_float(x),0);
  end Make;

  function Make ( x : integer32; tdx : integer32 ) return Series is

    res : Series(tdx);

  begin
    res.cff(0) := create(double_float(x));
    for i in 1..tdx loop
      res.cff(i) := create(0.0);
      res.pwt(i) := 0.0;
    end loop;
    return res;
  end Make;

  function Make ( x : integer64; tdx : integer32 ) return Series is

    res : Series(tdx);

  begin
    res.cff(0) := create(double_float(x));
    for i in 1..tdx loop
      res.cff(i) := create(0.0);
      res.pwt(i) := 0.0;
    end loop;
    return res;
  end Make;

  function Make ( x : double_float; tdx : integer32 ) return Series is

    res : Series(tdx);

  begin
    res.cff(0) := create(x);
    for i in 1..tdx loop
      res.cff(i) := create(0.0);
      res.pwt(i) := 0.0;
    end loop;
    return res;
  end Make;

  function Make ( x : complex_number; tdx : integer32 ) return Series is

    res : Series(tdx);

  begin
    res.cff(0) := x;
    for i in 1..tdx loop
      res.cff(i) := create(0.0);
      res.pwt(i) := 0.0;
    end loop;
    return res;
  end Make;

  function Make ( x : integer ) return Link_to_Series is
  begin
    return Make(double_float(x),0);
  end Make;

  function Make ( x : integer32; tdx : integer32 ) return Link_to_Series is

    rep : constant Series(tdx) := Make(x,tdx);
    res : constant Link_to_Series := new Series'(rep);

  begin
    return res;
  end Make;

  function Make ( x : integer64; tdx : integer32 ) return Link_to_Series is

    rep : constant Series(tdx) := Make(x,tdx);
    res : constant Link_to_Series := new Series'(rep);

  begin
    return res;
  end Make;

  function Make ( x : double_float; tdx : integer32 ) return Link_to_Series is

    rep : constant Series(tdx) := Make(x,tdx);
    res : constant Link_to_Series := new Series'(rep);

  begin
    return res;
  end Make;

  function Make ( x : complex_number;
                  tdx : integer32 ) return Link_to_Series is

    rep : constant Series(tdx) := Make(x,tdx);
    res : constant Link_to_Series := new Series'(rep);

  begin
    return res;
  end Make;

  function Make ( cff : Standard_Complex_Vectors.Vector;
                  pwt : Standard_Floating_Vectors.Vector ) return Series is

    res : Series(cff'last);

  begin
    res.cff(0) := cff(0);
    for i in 1..cff'last loop
      res.cff(i) := cff(i);
      res.pwt(i) := pwt(i);
    end loop;
    return res;
  end Make;

  function Make ( cff : Standard_Complex_Vectors.Vector;
                  pwt : Standard_Floating_Vectors.Vector )
                return Link_to_Series is

    rep : constant Series(cff'last) := Make(cff,pwt);
    res : constant Link_to_Series := new Series'(rep);

  begin
    return res;
  end Make;

-- ORDER OF A SERIES :

  function Order ( x : Series ) return double_float is
  begin
    if x.tdx = 0
     then return 0.0;
     else return x.pwt(x.tdx);
    end if;
  end Order;

  function Order ( x : Link_to_Series ) return double_float is
  begin
    if x = null then
      return 0.0;
    elsif x.tdx = 0 then
      return 0.0;
    else
      return x.pwt(x.tdx);
    end if;
  end Order;

-- EQUALITY AND COPY :

  function Equal ( a,b : Series;
                   tol : double_float := 1.0E-12 ) return boolean is
  begin
    if a.tdx > b.tdx then
      return Equal(a=>b,b=>a,tol=>tol);
    elsif AbsVal(a.cff(0) - b.cff(0)) > tol then
      return false;
    else
      for i in a.pwt'range loop                -- a.tdx <= b.tdx
        if AbsVal(a.cff(i) - b.cff(i)) > tol
         then return false;
        end if;
        if abs(a.pwt(i) - b.pwt(i)) > tol
         then return false;
        end if;
      end loop;
      for i in a.tdx+1..b.tdx loop 
        if AbsVal(b.cff(i)) > tol    -- are extra coefficients zero?
         then return false;
        end if;
        if abs(b.pwt(i)) > tol       -- are extra powers zero?
         then return false;
        end if;
      end loop;
      return true;
    end if;
  end Equal;

  function Equal ( a,b : Link_to_Series;
                   tol : double_float := 1.0E-12 ) return boolean is
  begin
    if a = null then
      if b = null
       then return true;
       else return false;
      end if;
    elsif b = null then
      return false;
    else
      return Equal(a.all,b.all,tol);
    end if;
  end Equal;

  function Is_Equal ( a,b : Link_to_Series ) return boolean is
  begin
    return Equal(a,b);
  end Is_Equal;

  procedure Copy ( a : in Series; b : in out Series ) is
  begin
    b.cff(0) := a.cff(0);
    for i in a.pwt'range loop
      exit when (i > b.pwt'last);
      b.cff(i) := a.cff(i);
      b.pwt(i) := a.pwt(i);
    end loop;
  end Copy;

  procedure Copy ( a : in Link_to_Series; b : in out Link_to_Series ) is
  begin
    Clear(b);
    b := Make(a.cff,a.pwt);
  end Copy;

-- NORMS and COMPARISONS :

  function AbsVal ( s : Series ) return double_float is

    res : double_float := AbsVal(s.cff(0));

  begin
    for i in s.pwt'range loop
      res := res + abs(s.pwt(i))*AbsVal(s.cff(i));
    end loop;
    return res;
  end AbsVal;

  function AbsVal ( s : Link_to_Series ) return double_float is
  begin
    if s = null
     then return 0.0;
     else return AbsVal(s.all);
    end if;
  end AbsVal;

  function AbsVal ( s : Series ) return Series is

    res : Series(s.tdx);

  begin
    res.cff(0) := Standard_Complex_Numbers.create(AbsVal(s.cff(0)));
    for i in res.pwt'range loop
      res.cff(i) := Standard_Complex_Numbers.create(AbsVal(s.cff(i)));
      res.pwt(i) := abs(s.pwt(i));
    end loop;
    return res;
  end AbsVal;

  function AbsVal ( s : Link_to_Series ) return Link_to_Series is
  begin
    if s = null then
      return null;
    else
      declare
        res_rep : constant Series(s.tdx) := AbsVal(s.all);
        res : constant Link_to_Series := new Series'(res_rep);
      begin
        return res;
      end;
    end if;
  end AbsVal;

  function "<" ( x,y : Series ) return boolean is

    avx : constant double_float := AbsVal(x);
    avy : constant double_float := AbsVal(y);
    res : constant boolean := (avx < avy);

  begin
    return res;
  end "<";

  function "<" ( x,y : Link_to_Series ) return boolean is

    avx : constant double_float := AbsVal(x);
    avy : constant double_float := AbsVal(y);
    res : constant boolean := (avx < avy);

  begin
    return res;
  end "<";

  function ">" ( x,y : Series ) return boolean is

    avx : constant double_float := AbsVal(x);
    avy : constant double_float := AbsVal(y);
    res : constant boolean := (avx > avy);

  begin
    return res;
  end ">";

  function ">" ( x,y : Link_to_Series ) return boolean is

    avx : constant double_float := AbsVal(x);
    avy : constant double_float := AbsVal(y);
    res : constant boolean := (avx > avy);

  begin
    return res;
  end ">";

-- REORDER A SERIES :

  function max ( x,y : double_float;
                 threshold : double_float := precision_threshold )
               return double_float is

  -- DESCRIPTION :
  --   Returns the maximum of x and y to compute the maximum order.
  --   The threshold ensures that no terms less than this threshold
  --   are removed when computing the maximum order.

    res : double_float;

  begin
    if x > y
     then res := x;
     else res := y;
    end if;
    if res < threshold
     then return threshold;
     else return res;
    end if;
  end max;

  procedure Reorder_Series
              ( op1a : in out Link_to_Series; result : in Series;
                ordres : in double_float; vrblvl : in integer32 := 0 ) is

  -- DESCRIPTION :
  --   Cuts the terms of the result of an operation to the given order.
 
  -- ON ENTRY :
  --   op1a     first operand of the operation with result as outcome;
  --   result   the outcome of an arithmetical operation;
  --   ordres   maximum order of op1a and the second operand;
  --   vrblvl   is the verbose level.
 
  -- ON RETURN :
  --   op1a     terms with zero coefficients and exponents
  --            higher than ordres are removed from the result.

    tdxres : integer32 := result.tdx; 
    iszero : boolean;

  begin
    if vrblvl > 0 then
      Ada.Text_IO.put_line("the input series result :");
      Standard_Complex_Numbers_IO.put(result.cff(0)); Ada.Text_IO.new_line;
      for i in result.pwt'range loop
        Standard_Complex_Numbers_IO.put(result.cff(i));
        Ada.Text_IO.put("  t**");
        Standard_Floating_Numbers_IO.put(result.pwt(i));
        Ada.Text_IO.new_line;
      end loop;
    end if;
    for i in result.pwt'range loop
      if -- ((REAL_PART(result.cff(i)) = 0.0) and
         --  (IMAG_PART(result.cff(i)) = 0.0)) or
         (result.pwt(i) > ordres)
       then
         tdxres := i-1; exit;
      end if;
    end loop;
    while tdxres > 0 loop -- remove trailing zero coefficients
      iszero := ((REAL_PART(result.cff(tdxres)) = 0.0) and
                 (IMAG_PART(result.cff(tdxres)) = 0.0));
      exit when not iszero;
      tdxres := tdxres - 1;
    end loop;
    if tdxres < 1 then
      tdxres := 1;
      iszero := true;
    else
      iszero := false;
    end if;
    declare
      newres : Series(tdxres);
    begin
      newres.cff(0) := result.cff(0);
      for i in newres.pwt'range loop
        exit when (i > result.pwt'last); -- patch for constraint_error ...
        newres.cff(i) := result.cff(i);
        newres.pwt(i) := result.pwt(i);
      end loop;
      if iszero -- in case of zero, set the correct order
       then newres.pwt(tdxres) := ordres;
      end if;
      Clear(op1a);
      op1a := new Series'(newres);
    end;
    if vrblvl > 0 then
      Ada.Text_IO.put_line("the output series :");
      Standard_Complex_Numbers_IO.put(result.cff(0)); Ada.Text_IO.new_line;
      for i in result.pwt'range loop
        Standard_Complex_Numbers_IO.put(result.cff(i));
        Ada.Text_IO.put("  t**");
        Standard_Floating_Numbers_IO.put(result.pwt(i));
        Ada.Text_IO.new_line;
      end loop;
    end if;
  end Reorder_Series;

-- ARITHMETICAL OPERATORS :

  function "+" ( s : Series; c : complex_number ) return Series is

    res : Series := s;

  begin
    res.cff(0) := s.cff(0) + c;
    return res;
  end "+";

  function "+" ( s : Link_to_Series;
                 c : complex_number ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s = null then
      res := Make(c,0);
    else
      res := Make(s.cff,s.pwt);
      res.cff(0) := res.cff(0) + c;
    end if;
    return res;
  end "+";

  function "+" ( c : complex_number; s : Series ) return Series is

    res : Series := s;

  begin
    res.cff(0) := c + s.cff(0);
    return res;
  end "+";

  function "+" ( c : complex_number;
                 s : Link_to_Series ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s = null then
      res := Make(c,0);
    else
      res := Make(s.cff,s.pwt);
      res.cff(0) := c + res.cff(0);
    end if;
    return res;
  end "+";

  procedure Add ( s : in out Series; c : in complex_number ) is
  begin
    s.cff(0) := s.cff(0) + c;
  end Add;

  procedure Add ( s : in out Link_to_Series;
                  c : in complex_number ) is
  begin
    if s = null
     then s := Make(c,0);
     else s.cff(0) := s.cff(0) + c;
    end if;
  end Add;

  function "+" ( s : Series ) return Series is

    res : constant Series(s.tdx) := s;

  begin
    return res;
  end "+";

  function "+" ( s : Link_to_Series ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s /= null
     then Copy(s,res);
    end if;
    return res;
  end "+";

  function "+" ( a,b : Series ) return Series is

    res : Series(a.tdx + b.tdx);

  begin
    Double_rpSeries_Operations.Add(a.cff,b.cff,a.pwt,b.pwt,res.cff,res.pwt);
    return res;
  end "+";

  function "+" ( a,b : Link_to_Series ) return Link_to_Series is

    rep : constant Series(a.tdx + b.tdx) := a.all + b.all;
    res : constant Link_to_Series := new Series'(rep);

  begin
    return res;
  end "+";

  procedure Add ( a : in out Series; b : in Series ) is

    res : Series(a.tdx + b.tdx);

  begin
    Double_rpSeries_Operations.Add(a.cff,b.cff,a.pwt,b.pwt,res.cff,res.pwt);
    a.cff(0) := res.cff(0);
    for i in 1..a.tdx loop
      a.cff(i) := res.cff(i);
      a.pwt(i) := res.pwt(i);
    end loop;
  end Add;

  procedure Add ( a : in out Link_to_Series; b : in Link_to_Series ) is
  begin
    if b /= null then
      if a = null then
        Copy(a=>b,b=>a);
      else -- a /= null and b /= null
        declare
          res : Series(a.tdx + b.tdx);
          ordres : constant double_float := max(Order(a),Order(b));
        begin
          Double_rpSeries_Operations.Add
            (a.cff,b.cff,a.pwt,b.pwt,res.cff,res.pwt);
          Reorder_Series(a,res,ordres);
        end;
      end if;
    end if;
  end Add;

  function "-" ( s : Series; c : complex_number ) return Series is

    res : Series(s.tdx) := s;

  begin
    res.cff(0) := s.cff(0) - c;
    return res;
  end "-";

  function "-" ( s : Link_to_Series;
                 c : complex_number ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s /= null then
      Copy(s,res);
      res.cff(0) := s.cff(0) - c;
    end if;
    return res;
  end "-";

  function "-" ( c : complex_number; s : Series ) return Series is

    res : Series(s.tdx) := s;

  begin
    res.cff(0) := c - s.cff(0);
    for i in 1..res.cff'last loop
      res.cff(i) := -res.cff(i);
    end loop;
    return res;
  end "-";

  function "-" ( c : complex_number;
                 s : Link_to_Series ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s = null then
      res := Make(c,0);
    else
      res := Make(s.cff,s.pwt);
      res.cff(0) := c - res.cff(0);
      for i in 1..res.cff'last loop
        res.cff(i) := -res.cff(i);
      end loop;
    end if;
    return res;
  end "-";

  procedure Sub ( s : in out Series; c : in complex_number ) is
  begin
    s.cff(0) := s.cff(0) - c;
  end Sub;

  procedure Sub ( s : in out Link_to_Series;
                  c : in complex_number ) is
  begin
    if s = null
     then s := Make(-c,0);
     else s.cff(0) := s.cff(0) - c;
    end if;
  end Sub;

  function "-" ( s : Series ) return Series is

    res : Series(s.tdx) := s;

  begin
    for i in res.cff'range loop
      res.cff(i) := -res.cff(i);
    end loop;
    return res;
  end "-";

  function "-" ( s : Link_to_Series ) return Link_to_Series is
  begin
    if s = null
     then return null;
     else return new Series'(-s.all);
    end if;
  end "-";

  procedure Min ( s : in out Series ) is
  begin
    for i in s.cff'range loop
      s.cff(i) := -s.cff(i);
    end loop;
  end Min;

  procedure Min ( s : in out Link_to_Series ) is
  begin
    if s /= null then
      for i in s.cff'range loop
        s.cff(i) := -s.cff(i);
      end loop;
    end if;
  end Min;

  function "-" ( a,b : Series ) return Series is

    res : Series(a.tdx + b.tdx);

  begin
    Double_rpSeries_Operations.Sub(a.cff,b.cff,a.pwt,b.pwt,res.cff,res.pwt);
    return res;
  end "-";

  function "-" ( a,b : Link_to_Series ) return Link_to_Series is

    rep : constant Series(a.tdx + b.tdx) := a.all - b.all;
    res : constant Link_to_Series := new Series'(rep);

  begin
    return res;
  end "-";

  procedure Sub ( a : in out Series; b : in Series ) is

    res : Series(a.tdx + b.tdx);

  begin
    Double_rpSeries_Operations.Sub(a.cff,b.cff,a.pwt,b.pwt,res.cff,res.pwt);
    a.cff(0) := res.cff(0);
    for i in 1..a.tdx loop
      a.cff(i) := res.cff(i);
      a.pwt(i) := res.pwt(i);
    end loop;
  end Sub;

  procedure Sub ( a : in out Link_to_Series; b : in Link_to_Series ) is
  begin
    if b /= null then
      if a = null then
        Copy(a=>b,b=>a);
        Min(a);
      else -- if a /= null and b /= null
        declare
          res : Series(a.tdx + b.tdx);
          ordres : constant double_float := max(Order(a),Order(b));
        begin
          Double_rpSeries_Operations.Sub
            (a.cff,b.cff,a.pwt,b.pwt,res.cff,res.pwt);
          Reorder_Series(a,res,ordres);
        end;
      end if;
    end if;
  end Sub;

  function "*" ( s : Series; c : complex_number ) return Series is

    res : Series(s.tdx) := s;

  begin
    for i in res.cff'range loop
      res.cff(i) := res.cff(i)*c;
    end loop;
    return res;
  end "*";

  function "*" ( s : Link_to_Series;
                 c : complex_number ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s /= null then
      Copy(s,res);
      for i in res.cff'range loop
        res.cff(i) := res.cff(i)*c;
      end loop;
    end if;
    return res;
  end "*";

  function "*" ( c : complex_number; s : Series ) return Series is

    res : Series(s.tdx) := s;

  begin
    for i in res.cff'range loop
      res.cff(i) := c*res.cff(i);
    end loop;
    return res;
  end "*";

  function "*" ( c : complex_number;
                 s : Link_to_Series ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s /= null then
      Copy(s,res);
      for i in res.cff'range loop
        res.cff(i) := c*res.cff(i);
      end loop;
    end if;
    return res;
  end "*";

  procedure Mul ( s : in out Series; c : in complex_number ) is
  begin
    for i in s.cff'range loop
      s.cff(i) := s.cff(i)*c;
    end loop;
  end Mul;

  procedure Mul ( s : in Link_to_Series; c : in complex_number ) is
  begin
    if s /= null then
      for i in s.cff'range loop
        s.cff(i) := s.cff(i)*c;
      end loop;
    end if;
  end Mul;

  function "*" ( a,b : Series ) return Series is

    size : constant integer32 := (a.tdx+1)*(b.tdx+1) - 1;
    res : Series(size);

  begin
    Double_rpSeries_Operations.Mul(a.cff,b.cff,a.pwt,b.pwt,res.cff,res.pwt);
    return res;
  end "*";

  function "*" ( a,b : Link_to_Series ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if a /= null and b /= null then
      declare
        size : constant integer32 := (a.tdx+1)*(b.tdx+1) - 1;
        rep : Series(size);
      begin
        Double_rpSeries_Operations.Mul
          (a.cff,b.cff,a.pwt,b.pwt,rep.cff,rep.pwt);
        res := new Series'(rep);
      end;
    end if;
    return res;
  end "*";
 
  procedure Mul ( a : in out Series; b : in Series ) is

    size : constant integer32 := (a.tdx+1)*(b.tdx+1) - 1;
    res : constant Series(size) := a*b;

  begin
    a.cff(0) := res.cff(0);
    for i in 1..a.tdx loop
      a.cff(i) := res.cff(i);
      a.pwt(i) := res.pwt(i);
    end loop;
  end Mul;

  procedure Mul ( a : in out Link_to_Series; b : in Link_to_Series ) is
  begin
    if b = null then
      Clear(a);
    elsif a /= null then
      declare
        size : constant integer32 := (a.tdx+1)*(b.tdx+1) - 1;
        res : constant Series(size) := a.all*b.all;
        ordres : constant double_float := max(Order(a),Order(b));
      begin
        Reorder_Series(a,res,ordres);
      end;
    end if;
  end Mul;

  function Inverse ( s : Series ) return Series is

    res : Series(s.tdx);

  begin
    Double_rpSeries_Operations.Inv(s.cff,s.pwt,res.cff,res.pwt);
    return res;
  end Inverse;

  function Inverse ( s : Link_to_Series ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s /= null then
      declare
        rep : constant Series(s.tdx) := Inverse(s.all);
      begin
        res := new Series'(rep);
      end;
    end if;
    return res;
  end Inverse;

  function "/" ( s : Series; c : complex_number ) return Series is

    res : Series(s.tdx) := s;

  begin
    for i in res.cff'range loop
      res.cff(i) := res.cff(i)/c;
    end loop;
    return res;
  end "/";

  function "/" ( s : Link_to_Series;
                 c : complex_number ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s /= null then
      declare
        rep : Series(s.tdx) := s.all;
      begin
        for i in rep.cff'range loop
          rep.cff(i) := rep.cff(i)/c;
        end loop;
        res := new Series'(rep);
      end;
    end if;
    return res;
  end "/";

  function "/" ( c : complex_number; s : Series ) return Series is

    res : Series(s.tdx) := Inverse(s);

  begin
    for i in res.cff'range loop
      res.cff(i) := res.cff(i)*c;
    end loop;
    return res;
  end "/";

  function "/" ( c : complex_number;
                 s : Link_to_Series ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if s /= null then
      declare
        rep : Series(s.tdx) := Inverse(s.all);
      begin
        for i in rep.cff'range loop
          rep.cff(i) := rep.cff(i)*c;
        end loop;
        res := new Series'(rep);
      end;
    end if;
    return res;
  end "/";

  procedure Div ( s : in out Series; c : in complex_number ) is
  begin
    for i in s.cff'range loop
      s.cff(i) := s.cff(i)/c;
    end loop;
  end Div;

  procedure Div ( s : in out Link_to_Series; c : in complex_number ) is
  begin
    if s /= null then
      for i in s.cff'range loop
        s.cff(i) := s.cff(i)/c;
      end loop;
    end if;
  end Div;

  function "/" ( a,b : Series ) return Series is

    size : constant integer32 := (a.tdx+1)*(b.tdx+1)-1;
    invb : constant Series(b.tdx) := Inverse(b);
    res : constant Series(size) := a*invb;

  begin
    return res;
  end "/";

  function "/" ( a,b : Link_to_Series ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if a /= null and b /= null then
      declare
        size : constant integer32 := (a.tdx+1)*(b.tdx+1)-1;
        invb : constant Series(b.tdx) := Inverse(b.all);
        rep : constant Series(size) := a.all*invb;
      begin
        res := new Series'(rep);
      end;
    end if;
    return res;
  end "/";

  procedure Div ( a : in out Series; b : in Series ) is

    size : constant integer32 := (a.tdx+1)*(b.tdx+1)-1;
    res : constant Series(size) := a/b;

  begin
    a.cff(0) := res.cff(0);
    for i in 1..a.tdx loop
      a.cff(i) := res.cff(i);
      a.pwt(i) := res.pwt(i);
    end loop;
  end Div;

  procedure Div ( a : in out Link_to_Series; b : in Link_to_Series ) is
  begin
    if a /= null and b /= null then
      declare
        size : constant integer32 := (a.tdx+1)*(b.tdx+1)-1;
        res : constant Series(size) := a.all/b.all;
      begin
        a.cff(0) := res.cff(0);
        for i in 1..a.tdx loop
          a.cff(i) := res.cff(i);
          a.pwt(i) := res.pwt(i);
        end loop;
      end;
    end if;
  end Div;

  function "**" ( a : Link_to_Series; b : integer32 ) return Link_to_Series is

    res : Link_to_Series;

  begin
    if a /= null then
      if b = 0 then
        res := Make(integer32(1),a.tdx);
      elsif b > 0 then
        Copy(a,res);
        for i in 2..b loop
          Mul(res,a);
        end loop;
      elsif b = -1 then
        res := Inverse(a);
        for i in 2..(-b) loop
          Div(res,a);
        end loop;
      end if;
    end if;
    return res;
  end "**";

-- DESTRUCTORS :

  procedure Clear ( s : in out Series ) is
  begin
    s.cff(0) := create(0.0);
    for i in 1..s.tdx loop
      s.cff(i) := create(0.0);
      s.pwt(i) := 0.0;
    end loop;
  end Clear;

  procedure Clear ( s : in out Link_to_Series ) is

    procedure free is new unchecked_deallocation(Series,Link_to_Series);
    
  begin
    if s /= null
     then free(s);
    end if;
  end Clear;

end Double_Real_Power_Series;
