with Ada.Text_IO;                       use Ada.Text_IO;
with Communications_with_User;
with Standard_Natural_Numbers;          use Standard_Natural_Numbers;
with Standard_Integer_Numbers_IO;       use Standard_Integer_Numbers_IO;
with Standard_Floating_Numbers_IO;      use Standard_Floating_Numbers_IO;
with Standard_Random_Numbers;
with Standard_Integer_Vectors;
with Standard_Floating_Vectors;
with Standard_Floating_VecVecs;
with Standard_Floating_VecVecs_IO;
with Standard_Complex_Vector_Norms;
with Standard_Complex_VecVecs;
with Standard_Complex_VecVecs_IO;
with Standard_Complex_Matrices;
with Standard_Complex_Laur_JacoMats;
with Standard_Complex_Laur_SysFun;
with Double_rpSeries_PolyFunctions;
with Double_Linear_rpSeries_Solver;
with Double_rpSeries_Functions;
with Test_Double_rpSeries_Arithmetic;
with Test_Double_rpSeries_Polynomials;
with Test_rpSeries_LU_Solver;

package body Test_Double_rpSeries_PolySystems is

  procedure Write ( p : in Double_rpSeries_PolySystems.Laur_Sys ) is
  begin
    for i in p'range loop
      put("polynomial "); put(i,1); put_line(" :");
      Test_Double_rpSeries_Polynomials.Write(p(i));
    end loop;
  end Write;

  procedure Write ( A : in Double_rpSeries_PolyMatrices.Jaco_Mat ) is
  begin
    for i in A'range(1) loop
      for j in A'range(2) loop
        put("polynomial ["); put(i,1); put(","); put(j,1); put_line("] :");
        Test_Double_rpSeries_Polynomials.Write(A(i,j));
      end loop;
    end loop;
  end Write;

  procedure Write ( A : in Double_rpSeries_Matrices.Matrix ) is
  begin
    for i in A'range(1) loop
      for j in A'range(2) loop
        put("series ["); put(i,1); put(","); put(j,1); put_line("] :");
        Test_Double_rpSeries_Arithmetic.Write(A(i,j));
      end loop;
    end loop;
  end Write;

  function Random_Make ( dim,tdx,nbr : in integer32 ) 
                       return Double_rpSeries_PolySystems.Laur_Sys is

    res : Double_rpSeries_PolySystems.Laur_Sys(1..dim);

    use Test_Double_rpSeries_Polynomials;

  begin
    for i in 1..dim loop
      res(i) := Random_Polynomial(dim,tdx,nbr,0,9,1.0);
    end loop;
    return res;
  end Random_Make;

  procedure Test_Random_Make ( dim,tdx,nbr : in integer32 ) is

    p : Double_rpSeries_PolySystems.Laur_Sys(1..dim)
      := Random_Make(dim,tdx,nbr);

  begin
    Write(p);
    Double_rpSeries_PolySystems.Clear(p);
  end Test_Random_Make;

  function Make_Newton_Homotopy
             ( dim,tdx,nbr : integer32;
               x : Double_rpSeries_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys is

    use Double_rpSeries_Polynomials;
    use Test_Double_rpSeries_Polynomials;

    res,p : Double_rpSeries_PolySystems.Laur_Sys(1..dim);
    y : Double_rpSeries_Vectors.Vector(1..dim);
    t : Term;

  begin
    t.dg := new Standard_Integer_Vectors.Vector'(1..dim => 0);
    for i in 1..dim loop
      p(i) := Random_Polynomial(dim,tdx,nbr,0,9,1.0);
      y(i) := Double_rpSeries_PolyFunctions.Eval(p(i),x);
      Double_Real_Power_Series.Copy(y(i),t.cf);
      res(i) := p(i) - t;
      Double_Real_Power_Series.Clear(t.cf);
    end loop;
    Double_rpSeries_Vectors.Clear(y);
    Double_rpSeries_PolySystems.Clear(p);
    return res;
  end Make_Newton_Homotopy;

  function Make_Factor
             ( dim,idx : integer32;
               s : Double_Real_Power_Series.Series )
             return Double_rpSeries_Polynomials.Poly is

    res : Double_rpSeries_Polynomials.Poly;
    trm : Double_rpSeries_Polynomials.Term;
    deg : Standard_Integer_Vectors.Vector(1..dim) := (1..dim => 0);

  begin
    deg(idx) := 1;
    trm.cf := Double_Real_Power_Series.make(1);
    trm.dg := new Standard_Integer_Vectors.Vector'(deg);
    res := Double_rpSeries_Polynomials.Create(trm);
    trm.dg(idx) := 0;
    trm.cf := new Double_Real_Power_Series.Series'(s);
    Double_rpSeries_Polynomials.sub(res,trm);
    Double_rpSeries_Polynomials.Clear(trm);
    return res;
  end Make_Factor;

  function Make_Factors
             ( s : Double_rpSeries_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys is

    res : Double_rpSeries_PolySystems.Laur_Sys(s'range);

  begin
    for k in s'range loop
      res(k) := Make_Factor(s'last,k,s(k).all);
    end loop;
    return res;
  end Make_Factors;

  function Make_Product_Homotopy
             ( dim,tdx,nbr : integer32;
               x : Double_rpSeries_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys is

    res : Double_rpSeries_PolySystems.Laur_Sys(1..dim);
    q : Double_rpSeries_PolySystems.Laur_Sys(1..dim)
      := Random_Make(dim,tdx,nbr);
    f : Double_rpSeries_PolySystems.Laur_Sys(1..dim) := Make_Factors(x);

    use Double_rpSeries_Polynomials;
    
  begin
    for i in res'range loop
      res(i) := f(i)*q(i);
    end loop;
    Double_rpSeries_PolySystems.Clear(f);
    Double_rpSeries_PolySystems.Clear(q);
    return res;
  end Make_Product_Homotopy;

  function Constant_Coefficients
             ( x : Double_rpSeries_Vectors.Vector )
             return Standard_Complex_Vectors.Vector is

    res : Standard_Complex_Vectors.Vector(x'range);

  begin
    for i in res'range loop
      res(i) := x(i).cff(0);
    end loop;
    return res;
  end Constant_Coefficients;

  function Constant_Coefficient_Terms 
             ( p : Double_rpSeries_Polynomials.Poly ) 
             return Standard_Complex_Laurentials.Poly is

    res : Standard_Complex_Laurentials.Poly
        := Standard_Complex_Laurentials.Null_Poly;

    procedure Visit_Term ( t : in Double_rpSeries_Polynomials.Term;
                           continue : out boolean ) is

      rt : Standard_Complex_Laurentials.Term;

    begin
      rt.cf := t.cf.cff(0);
      rt.dg := new Standard_Integer_Vectors.Vector'(t.dg'range => 0);
      for i in t.dg'range loop
        rt.dg(i) := t.dg(i);
      end loop;
      Standard_Complex_Laurentials.Add(res,rt);
      Standard_Complex_Laurentials.Clear(rt);
      continue := true;
    end Visit_Term;
    procedure Visit_Terms is
      new Double_rpSeries_Polynomials.Visiting_Iterator(Visit_Term);

  begin
    Visit_Terms(p);
    return res;
  end Constant_Coefficient_Terms;
 
  function Constant_Coefficient_Terms 
             ( p : Double_rpSeries_PolySystems.Laur_Sys ) 
             return Standard_Complex_Laur_Systems.Laur_Sys is

    res : Standard_Complex_Laur_Systems.Laur_Sys(p'range);

  begin
    for i in p'range loop
      res(i) := Constant_Coefficient_Terms(p(i));
    end loop;
    return res;
  end Constant_Coefficient_Terms;

  procedure Test_Newton_Homotopy ( dim,tdx,nbr : in integer32 ) is

    x : Double_rpSeries_Vectors.Vector(1..dim)
      := Test_Double_rpSeries_Arithmetic.Random_Series_Vector(1,dim,tdx,1.0);
    q : Double_rpSeries_PolySystems.Laur_Sys(1..dim)
      := Make_Newton_Homotopy(dim,tdx,nbr,x);
    y : Double_rpSeries_Vectors.Vector(1..dim);

  begin
    put_line("-> a random Newton homotopy :"); Write(q);
    for i in q'range loop
      y(i) := Double_rpSeries_PolyFunctions.Eval(q(i),x);
    end loop;
    put_line("a random vector :");
    Test_Double_rpSeries_Arithmetic.Write(x);
    put_line("its value at the Newton homotopy :");
    Test_Double_rpSeries_Arithmetic.Write(y);
    Double_rpSeries_Vectors.Clear(x);
    Double_rpSeries_Vectors.Clear(y);
    Double_rpSeries_PolySystems.Clear(q);
  end Test_Newton_Homotopy;

  procedure Test_Product_Homotopy ( dim,tdx,nbr : in integer32 ) is

    x : Double_rpSeries_Vectors.Vector(1..dim)
      := Test_Double_rpSeries_Arithmetic.Random_Series_Vector(1,dim,tdx,1.0);
    p : Double_rpSeries_PolySystems.Laur_Sys(1..dim)
      := Make_Product_Homotopy(dim,tdx,nbr,x);
    y : Double_rpSeries_Vectors.Vector(1..dim);

  begin
    for i in p'range loop
      y(i) := Double_rpSeries_PolyFunctions.Eval(p(i),x);
    end loop;
    put_line("a random vector :");
    Test_Double_rpSeries_Arithmetic.Write(x);
    put_line("its value at the product homotopy :");
    Test_Double_rpSeries_Arithmetic.Write(y);
    Double_rpSeries_Vectors.Clear(x);
    Double_rpSeries_Vectors.Clear(y);
    Double_rpSeries_PolySystems.Clear(p);
  end Test_Product_Homotopy;

  procedure Set_Constant_to_Zero
              ( p : in Double_rpSeries_Polynomials.Poly ) is

    procedure Visit_Term ( t : in Double_rpSeries_Polynomials.Term;
                           continue : out boolean ) is
    begin
      t.cf.cff(0) := Create(0.0);
      continue := true;
    end Visit_Term;
    procedure Visit_Terms is
      new Double_rpSeries_Polynomials.Visiting_Iterator(Visit_Term);

  begin
    Visit_Terms(p);
  end Set_Constant_to_Zero;

  procedure Set_Constant_to_Zero
              ( p : in Double_rpSeries_PolySystems.Laur_Sys ) is
  begin
    for i in p'range loop
      Set_Constant_to_Zero(p(i));
    end loop;
  end Set_Constant_to_Zero;

  function Make_Binomial
             ( dim,idx : integer32; cst : Complex_Number )
             return Double_rpSeries_Polynomials.Poly is

    res : Double_rpSeries_Polynomials.Poly;
    trm : Double_rpSeries_Polynomials.Term;

  begin
    trm.dg := new Standard_Integer_Vectors.Vector'(1..dim => 0);
    trm.cf := Double_Real_Power_Series.Make(Create(1.0),0);
    for i in 1..idx loop
      trm.dg(i) := 1;
    end loop;
    res := Double_rpSeries_Polynomials.Create(trm);
    trm.cf := Double_Real_Power_Series.Make(cst,0);
    for i in 1..idx loop
      trm.dg(i) := 0;
    end loop;
    Double_rpSeries_Polynomials.Sub(res,trm);
    Double_rpSeries_Polynomials.Clear(trm);
    return res;
  end Make_Binomial;

  function Make_Binomials
             ( dim : integer32; cst : Standard_Complex_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys is

    res : Double_rpSeries_PolySystems.Laur_Sys(1..dim);

  begin
    for i in 1..dim loop
      res(i) := Make_Binomial(dim,i,cst(i));
    end loop;
    return res;
  end Make_Binomials;

  function Make_Polyhedral_Homotopy
             ( dim,nbr : integer32; x : Double_rpSeries_Vectors.Vector )
             return Double_rpSeries_PolySystems.Laur_Sys is

    res : Double_rpSeries_PolySystems.Laur_Sys(1..dim);
    p : Double_rpSeries_PolySystems.Laur_Sys(1..dim) := Random_Make(dim,1,nbr);
    c : Standard_Complex_Vectors.Vector(1..dim);
    b : Double_rpSeries_PolySystems.Laur_Sys(1..dim);

    use Double_rpSeries_Polynomials;

  begin
    Set_Constant_to_Zero(p);
    put_line("-> some random monomials :"); Write(p);
    c(1) := x(1).cff(0);
    for i in 2..dim loop
      c(i) := c(i-1)*x(i).cff(0);
    end loop;
    b := Make_Binomials(dim,c);
    put_line("-> the binomials :"); Write(b);
    for i in res'range loop
      res(i) := b(i) + p(i);
    end loop;
    Double_rpSeries_PolySystems.Clear(p);
    Double_rpSeries_PolySystems.Clear(b);
    return res;
  end Make_Polyhedral_Homotopy;

  procedure Test_Polyhedral_Setup ( dim,nbr : in integer32 ) is

    x : Double_rpSeries_Vectors.Vector(1..dim)
      := Test_Double_rpSeries_Arithmetic.Random_Series_Vector(1,dim,0,1.0);
    q : Double_rpSeries_PolySystems.Laur_Sys(1..dim)
      := Make_Polyhedral_Homotopy(dim,nbr,x);
    x0,y : Double_rpSeries_Vectors.Vector(1..dim);

  begin
    put_line("-> a random vector :");
    Test_Double_rpSeries_Arithmetic.Write(x);
    put_line("-> the polyhedral homotopy :"); Write(q);
    for i in x0'range loop
      x0(i) := Double_Real_Power_Series.Make(x(i).cff(0),1);
    end loop;
    for i in q'range loop
      y(i) := Double_rpSeries_PolyFunctions.Eval(q(i),x0);
    end loop;
    put_line("-> the polyhedral homotopy evaluated at constants :");
    Test_Double_rpSeries_Arithmetic.Write(y);
    Double_rpSeries_Vectors.Clear(x);
    Double_rpSeries_PolySystems.Clear(q);
  end Test_Polyhedral_Setup;

  procedure Newton_LU_Step ( q : in Double_rpSeries_PolySystems.Laur_Sys;
                             x : in Double_rpSeries_Vectors.Vector;
                             tdx : in integer32 ) is

    dim : constant integer32 := x'last;
    dx,qx : Double_rpSeries_Vectors.Vector(1..dim);
    x0 : constant Standard_Complex_Vectors.Vector(1..dim)
       := Constant_Coefficients(x);
    q0 : Standard_Complex_Laur_Systems.Laur_Sys(1..dim)
       := Constant_Coefficient_Terms(q);
    jm : Standard_Complex_Laur_JacoMats.Jaco_Mat(1..dim,1..dim)
       := Standard_Complex_Laur_JacoMats.Create(q0);
    A0 : constant Standard_Complex_Matrices.Matrix(1..dim,1..dim)
       := Standard_Complex_Laur_JacoMats.Eval(jm,x0);
    Bcff,Xcff : Standard_Complex_VecVecs.VecVec(1..dim);
    Bpwr,Xpwr : Standard_Floating_VecVecs.VecVec(1..dim);
    err : double_float;

  begin
    for i in dx'range loop
      dx(i) := Double_Real_Power_Series.Make(x(i).cff(0),tdx);
    end loop;
    for i in q'range loop
      qx(i) := Double_rpSeries_PolyFunctions.Eval(q(i),dx);
    end loop;
    put_line("the random vector x :");
    Test_Double_rpSeries_Arithmetic.Write(x);
    put_line("the constant coefficients of x :");
    Test_Double_rpSeries_Arithmetic.Write(dx);
    put_line("the value of its constant coefficients :");
    Test_Double_rpSeries_Arithmetic.Write(qx);
    for i in qx'range loop
      Bcff(i) := new Standard_Complex_Vectors.Vector(qx(i).cff'range);
      for j in qx(i).cff'range loop
        Bcff(i)(j) := qx(i).cff(j);
      end loop;
      Bpwr(i) := new Standard_Floating_Vectors.Vector(qx(i).pwt'range);
      for j in qx(i).pwt'range loop
        Bpwr(i)(j) := qx(i).pwt(j);
      end loop;
    end loop;
    Test_rpSeries_LU_Solver.Solve_Linear_System(A0,Bcff,Bpwr,Xcff,Xpwr);
    put_line("The computed coefficients of the solution series :");
    Standard_Complex_VecVecs_IO.put_line(Xcff);
    put_line("The computed powers of the solution series :");
    Standard_Floating_VecVecs_IO.put_line(Xpwr);
    for i in dx'range loop
      for j in Xpwr(i)'range loop
        dx(i).cff(j) := -Xcff(i)(j);
        dx(i).pwt(j) := Xpwr(i)(j);
      end loop;
    end loop;
    put_line("the series dx :");
    Test_Double_rpSeries_Arithmetic.Write(dx);
    put_line("the series x :");
    Test_Double_rpSeries_Arithmetic.Write(x);
    err := Test_Double_rpSeries_Arithmetic.Difference_Sum(dx,x);
    put("-> the error :"); put(err,3); new_line;
    Double_rpSeries_Vectors.Clear(dx);
    Double_rpSeries_Vectors.Clear(qx);
    Standard_Complex_Laur_Systems.Clear(q0);
    Standard_Complex_Laur_JacoMats.Clear(jm);
  end Newton_LU_Step;

  function Filter_Count
             ( cff : Standard_Complex_Vectors.Vector;
               tol : double_float := 1.0e-12 ) return integer32 is

    res : integer32 := 0;

  begin
    for i in cff'range loop
      if AbsVal(cff(i)) > tol
       then res := res + 1;
      end if;
    end loop;
    return res;
  end Filter_Count;

  function Filter ( s : Double_Real_Power_Series.Series;
                    tol : double_float := 1.0e-12 )
                  return Double_Real_Power_Series.Series is

    tdx : constant integer32 := Filter_Count(s.cff);
    res : Double_Real_Power_Series.Series(tdx);
    idx : integer32 := 0;

  begin
    res.cff(idx) := s.cff(idx);
    for i in s.pwt'range loop
      if AbsVal(s.cff(i)) > tol then
        idx := idx + 1;
        res.cff(idx) := s.cff(i);
        res.pwt(idx) := s.pwt(i);
      end if;
    end loop;
    return res;
  end Filter;

  function Filter ( s : Double_Real_Power_Series.Link_to_Series;
                    tol : double_float := 1.0e-12 )
                  return Double_Real_Power_Series.Link_to_Series is

    use Double_Real_Power_Series;

  begin
    if s = null
     then return s;
     else return new Series'(Filter(s.all,tol));
    end if;
  end Filter;

  procedure Newton_RP_Step ( q : in Double_rpSeries_PolySystems.Laur_Sys;
                             x : in Double_rpSeries_Vectors.Vector;
                             tdx : in integer32 ) is

    dim : constant integer32 := x'last;
    dx,qx,bx,y : Double_rpSeries_Vectors.Vector(1..dim);
   -- jsm : Double_rpSeries_PolyMatrices.Jaco_Mat(1..dim,1..dim)
   --     := Double_rpSeries_PolyMatrices.Create(q);
   -- Ax : Double_rpSeries_Matrices.Matrix(1..dim,1..dim);
    q0 : Standard_Complex_Laur_Systems.Laur_Sys(1..dim)
       := Constant_Coefficient_Terms(q);
    jm : Standard_Complex_Laur_JacoMats.Jaco_Mat(1..dim,1..dim)
       := Standard_Complex_Laur_JacoMats.Create(q0);
    x0 : constant Standard_Complex_Vectors.Vector(1..dim)
       := Constant_Coefficients(x);
    A0 : constant Standard_Complex_Matrices.Matrix(1..dim,1..dim)
       := Standard_Complex_Laur_JacoMats.Eval(jm,x0);
    err : double_float;

  begin
    for i in dx'range loop
      dx(i) := Double_Real_Power_Series.Make(x(i).cff(0),0); -- tdx*nbr);
     -- dx(i).cff(1) := Create(1.0);
     -- dx(i).pwt(1) := 2.0;
    end loop;
   -- Ax := Double_rpSeries_PolyMatrices.Eval(jsm,dx);
   -- put_line("the Jacobian matrix :"); Write(jsm);
   -- put_line("the Jacobian matrix evaluated at the constants :"); Write(Ax);
    for i in q'range loop
      qx(i) := Double_rpSeries_PolyFunctions.Eval(q(i),dx);
      bx(i) := Filter(qx(i));
    end loop;
    put_line("the random vector x :");
    Test_Double_rpSeries_Arithmetic.Write(x);
    put_line("the constant coefficients of x :");
    Test_Double_rpSeries_Arithmetic.Write(dx);
    put_line("the value of its constant coefficients :");
    Test_Double_rpSeries_Arithmetic.Write(bx);
    Double_rpSeries_Vectors.Copy(bx,y);
    for i in y'range loop
      y(i).cff(0) := x(i).cff(0);
      for j in 1..tdx loop
        y(i).cff(j) := -bx(i).cff(j)/A0(i,i);
      end loop;
    end loop;
    put_line("the right hand side divided by the diagonal :");
    Test_Double_rpSeries_Arithmetic.Write(y);
    put_line("the random vector x :");
    Test_Double_rpSeries_Arithmetic.Write(x);
    err := Test_Double_rpSeries_Arithmetic.Difference_Sum(x,y);
    put("-> the error :"); put(err,3); new_line;
    Double_rpSeries_Vectors.Clear(dx);
    Double_rpSeries_Vectors.Clear(qx);
    Double_rpSeries_Vectors.Clear(bx);
    Standard_Complex_Laur_Systems.Clear(q0);
    Standard_Complex_Laur_JacoMats.Clear(jm);
   -- Double_rpSeries_PolyMatrices.Clear(jsm);
  end Newton_RP_Step;

  procedure Test_Newton_Steps ( dim,tdx,nbr : in integer32 ) is

    x : Double_rpSeries_Vectors.Vector(1..dim)
      := Test_Double_rpSeries_Arithmetic.Random_Series_Vector(1,dim,tdx,1.0);
    q : Double_rpSeries_PolySystems.Laur_Sys(1..dim)
      := Make_Newton_Homotopy(dim,tdx,nbr,x);

  begin
    Newton_LU_Step(q,x,tdx);
    Double_rpSeries_Vectors.Clear(x);
    Double_rpSeries_PolySystems.Clear(q);
  end Test_Newton_Steps;

  procedure Test_Product_Steps ( dim,tdx,nbr : in integer32 ) is

    x : Double_rpSeries_Vectors.Vector(1..dim)
      := Test_Double_rpSeries_Arithmetic.Random_Series_Vector(1,dim,tdx,1.0);
    q : Double_rpSeries_PolySystems.Laur_Sys(1..dim)
      := Make_Product_Homotopy(dim,tdx,nbr,x);

  begin
    put_line("-> a random product homotopy :"); Write(q);
    Newton_RP_Step(q,x,tdx);
    Double_rpSeries_Vectors.Clear(x);
    Double_rpSeries_PolySystems.Clear(q);
  end Test_Product_Steps;

  procedure Backward_Error
              ( p : in Double_rpSeries_PolySystems.Laur_Sys;
                z : in Double_rpSeries_Vectors.Vector;
                t : in double_float ) is

  -- DESCRIPTION :
  --   Computes the backward errors of z evaluated at several values of t,
  --   evaluated at the system p.
  
    zt : constant Standard_Complex_Vectors.Vector(z'range)
       := Double_rpSeries_Functions.Eval(z,t);
    pt : Standard_Complex_Laur_Systems.Laur_Sys(z'range)
       := Double_rpSeries_Functions.Eval(p,t);
    yz : constant Standard_Complex_Vectors.Vector(p'range)
       := Standard_Complex_Laur_SysFun.Eval(pt,zt);
    err : constant double_float
        := Standard_Complex_Vector_Norms.Max_Norm(yz);

  begin
   put("-> max norm :"); put(err,2); new_line;
    Standard_Complex_Laur_Systems.Clear(pt);
  end Backward_Error;

  procedure Backward_Errors
              ( p : in Double_rpSeries_PolySystems.Laur_Sys;
                z : in Double_rpSeries_Vectors.Vector ) is

  -- DESCRIPTION :
  --   Computes the backward errors of z evaluated at several values of t,
  --   evaluated at the system p.

  begin
    put_line("computing the backward error for t = 0.1 ...");
    Backward_Error(p,z,0.1);
    put_line("computing the backward error for t = 0.01 ...");
    Backward_Error(p,z,0.01);
    put_line("computing the backward error for t = 0.001 ...");
    Backward_Error(p,z,0.001);
    put_line("computing the backward error for t = 0.0001 ...");
    Backward_Error(p,z,0.0001);
  end Backward_Errors;

  procedure Test_Polyhedral_Steps ( dim,tdx,nbr : in integer32 ) is

    x : Double_rpSeries_Vectors.Vector(1..dim)
      := Test_Double_rpSeries_Arithmetic.Random_Series_Vector(1,dim,0,1.0);
    q : Double_rpSeries_PolySystems.Laur_Sys(1..dim)
      := Make_Polyhedral_Homotopy(dim,nbr,x);
    dx,qx,bx,y,fy : Double_rpSeries_Vectors.Vector(1..dim);
    q0 : Standard_Complex_Laur_Systems.Laur_Sys(1..dim)
       := Constant_Coefficient_Terms(q);
    jm : Standard_Complex_Laur_JacoMats.Jaco_Mat(1..dim,1..dim)
       := Standard_Complex_Laur_JacoMats.Create(q0);
    x0 : constant Standard_Complex_Vectors.Vector(1..dim)
       := Constant_Coefficients(x);
    A0 : constant Standard_Complex_Matrices.Matrix(1..dim,1..dim)
       := Standard_Complex_Laur_JacoMats.Eval(jm,x0);
    invA0 : constant Standard_Complex_Matrices.Matrix(1..dim,1..dim)
          := Double_Linear_rpSeries_Solver.Inverse(A0);
    ans : character;

  begin
    for i in dx'range loop
      dx(i) := Double_Real_Power_Series.Make(x(i).cff(0),tdx);
    end loop;
    for i in q'range loop
      qx(i) := Double_rpSeries_PolyFunctions.Eval(q(i),dx);
      bx(i) := Filter(qx(i));
    end loop;
    put_line("the right hand side :");
    Test_Double_rpSeries_Arithmetic.Write(bx);
    y := Double_Linear_rpSeries_Solver.Matrix_Multiply(invA0,bx);
    for i in y'range loop
      fy(i) := Filter(y(i));
    end loop;
    put_line("after multiplying with invA0 :");
    Test_Double_rpSeries_Arithmetic.Write(fy);
    for i in y'range loop
      fy(i).cff(0) := x(i).cff(0);
      for j in 1..fy(i).cff'last loop
        fy(i).cff(j) := -fy(i).cff(j);
      end loop;
    end loop;
    Backward_Errors(q,fy);
    new_line;
    put("Continue ? (y/n) ");
    Communications_with_User.Ask_Yes_or_No(ans);
    if ans = 'y' then
      declare
        jsm : Double_rpSeries_PolyMatrices.Jaco_Mat(1..dim,1..dim)
            := Double_rpSeries_PolyMatrices.Create(q);
        Ax : Double_rpSeries_Matrices.Matrix(1..dim,1..dim);
      begin
        Double_Real_Power_Series.precision_threshold := 3.0;
        Double_rpSeries_Vectors.Clear(qx);
        Double_rpSeries_Vectors.Clear(bx);
        for i in q'range loop
          qx(i) := Double_rpSeries_PolyFunctions.Eval(q(i),fy);
          bx(i) := Filter(qx(i));
        end loop;
        put_line("the right hand side :");
        Test_Double_rpSeries_Arithmetic.Write(bx);
        Ax := Double_rpSeries_PolyMatrices.Eval(jsm,fy);
        put_line("the evaluated Jacobian matrix :"); Write(Ax);
        Double_rpSeries_PolyMatrices.Clear(jsm);
        Double_rpSeries_Matrices.Clear(Ax);
      end;
    end if;
    Double_rpSeries_Vectors.Clear(x);
    Double_rpSeries_Vectors.Clear(dx);
    Double_rpSeries_Vectors.Clear(qx);
    Double_rpSeries_Vectors.Clear(bx);
    Double_rpSeries_Vectors.Clear(y);
    Double_rpSeries_Vectors.Clear(fy);
    Double_rpSeries_PolySystems.Clear(q);
    Standard_Complex_Laur_Systems.Clear(q0);
    Standard_Complex_Laur_JacoMats.Clear(jm);
  end Test_Polyhedral_Steps;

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
    put_line("  1. make a random system");
    put_line("  2. test a random Newton homotopy");
    put_line("  3. test Newton steps on random homotopy");
    put_line("  4. test a random product homotopy");
    put_line("  5. test Newton steps on a random product homotopy");
    put_line("  6. test setup of a random polyhedral homotopy");
    put_line("  7. test Newtonon random polyhedral homotopy");
    put("Type 1, 2, 3, 4, 5, 6, or 7 to select a test : ");
    Communications_with_User.Ask_Alternative(ans,"1234567");
    new_line;
    case ans is
      when '1' => Test_Random_Make(dim,tdx,nbr);
      when '2' => Test_Newton_Homotopy(dim,tdx,nbr);
      when '3' => Test_Newton_Steps(dim,tdx,nbr);
      when '4' => Test_Product_Homotopy(dim,tdx,nbr);
      when '5' => Test_Product_Steps(dim,tdx,nbr);
      when '6' => Test_Polyhedral_Setup(dim,nbr);
      when '7' => Test_Polyhedral_Steps(dim,tdx,nbr);
      when others => null;
    end case;
    new_line;
    put("seed used : "); put(seed,1); new_line;
  end Main;

end Test_Double_rpSeries_PolySystems;
