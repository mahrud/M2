TEST /// -- c.f. https://github.com/Macaulay2/M2/issues/1358
  R = QQ[x,y,z]
  I = ideal(z^2-y,y*z-x,y^2-x*z)
  M = coker (res I).dd_2
  F = sheaf(Spec R, M)
  assert(M == HH^0(F))
  assert(0 == HH^1(F))
///

TEST /// -- Hilbert polynomials, for projective and weighted projective varieties.
  R1 = ZZ/31991[u0,u1,u2,u3,u4]/(u2*u4-u3^2,u0*u3-u1*u2,u0*u4-u1*u3);
  X1 = Proj R1; -- a scroll of degree 3 in P^4, isomorphic to P^2 blown up at 1 point.
  assert(codim X1 == 2)
  P1 = hilbertPolynomial ProjectiveSpace(1);
  P2 = hilbertPolynomial ProjectiveSpace(2);
  assert(hilbertPolynomial X1 == -2*P1+3*P2)
  hilb1 = hilbertPolynomial(X1, Projective=>false); -- An element of the ring QQ[i].
  i = (class hilb1)_0;
  assert(hilb1 == (3/2)*i^2+(5/2)*i+1)

  R2 = QQ[x,y,z,Degrees=>{1,2,3}];
  X2 = Proj R2;
  hilb2 = hilbertPolynomial X2;
  i = (class hilb2)_0; -- This may not be the "same" ring QQ[i] as before.
  assert(hilb2 == (1/12)*i^2+(1/2)*i+(47/72))
///

TEST /// -- tests for weightedHilbertPolynomials
  debug Varieties
  kk = ZZ/32003

  -- in the standard graded case, there's just one Hilbert polynomial
  degs = splice {200:1};
  S = kk[#degs, Degrees => degs]
  elapsedTime hqp = weightedHilbertPolynomials S; -- <0.01s
  assert(hqp === hashTable { 0 => hilbertPolynomial(S, Projective => false) })

  -- the large dimension, low period regime
  degs = splice {70:1,1,5,5,5,5}; rho = lcm degs
  S = kk[#degs, Degrees => degs]
  elapsedTime hilbertSeries(S, Order => #degs * lcm degs); -- ~4.5s
  elapsedTime hqp = weightedHilbertPolynomials S; -- <1s
  assert all(values hqp, hp -> degree hp == {#degs - 1})
  assert all(#degs * rho, d -> hqp#(d % rho)[d] - hilbertFunction(d, S) == 0)

  -- the low dimension, high period regime
  degs = splice {1,1,7,7,7,7,280}; rho = lcm degs
  S = kk[#degs, Degrees => degs]
  elapsedTime hilbertSeries(S, Order => #degs * rho); -- ~3.5s
  elapsedTime hqp = weightedHilbertPolynomials S; -- <0.3s
  assert all(values hqp, hp -> degree hp == {#degs - 1})
  assert all(#degs * rho, d -> hqp#(d % rho)[d] - hilbertFunction(d, S) == 0)

  -- when gcd isn't 1 (degenerate case)
  degs = {5,10,15}; (rho, sig) = (lcm degs, gcd degs)
  S = kk[#degs, Degrees => degs]
  elapsedTime hilbertSeries(S, Order => (#degs + 1) * rho * sig); -- <0.1s
  elapsedTime hqp = weightedHilbertPolynomials S; -- <0.1s
  assert all(values hqp, hp -> degree hp == {#degs - 1})
  assert all((#degs + 1) * rho * sig,
      d -> (hqp#(d % rho)[d] ?? 0) - hilbertFunction(d, S) == 0)

  degs = {1,9,15,22}

  -- some weighted projective planes of mathematical interest
  -- cf. https://arxiv.org/pdf/1712.04635
  degs = {16,97, 683}; rho = lcm degs -- ???
  degs = {5, 77, 101}; rho = lcm degs -- ???
  degs = {7, 15, 26};  rho = lcm degs -- ~6s + ~2s
  degs = {7, 13, 16};  rho = lcm degs -- ~3s + ~1s
  degs = {9, 10, 13};  rho = lcm degs
  S = kk[#degs, Degrees => degs]
  elapsedTime hilbertSeries(S, Order => (#degs + 1) * rho); -- ~1.5s
  elapsedTime hqp = weightedHilbertPolynomials S; -- <0.7s
  assert all(values hqp, hp -> degree hp == {#degs - 1})
  assert all((#degs + 1) * rho,
      d -> hqp#(d % rho)[d] - hilbertFunction(d, S) == 0)
///

TEST ///
  S = ZZ/32003[u,v,w,x,y,z];
  I = minors(2,genericSymmetricMatrix(S,u,3));
  X = variety I;
  R = ring X;
  Omega = cotangentSheaf X;
  OmegaDual = dual Omega;
  assert ( module Omega == cokernel map(R^{3:-1}, , {{w, v, u}, {-y, -x, -v}, {-z, -y, -w}}) )
  assert ( module OmegaDual == image map(R^{3:1}, , {{y, x, v, 0, 0, z, y, w}, {w, v, u, -z, -y, 0, 0, 0}, {0, 0, 0, y, x, w, v, u}}) )

  -- also works in weighted projective space
  K3 = Proj(QQ[x,y,z,s, Degrees => {4,6,1,1}]/(y^2 - x^3 - z^8*x + z^12 + s^12))
  assert ( rank cotangentSheaf K3 === 2 )
///

TEST /// -- degreeOnCurve, the degree of a vector bundle on a curve,
  -- in projective space or weighted projective space.
  R1 = ZZ/2[x,y,z];
  X1 = Proj R1;
  R2 = R1/(x^6*y+y^6*z+z^6*x);
  X2 = Proj R2;
  S2 = canonicalSheaf X2;
  assert(degreeOnCurve S2 == 28) -- The curve X2 has genus g = 15, so deg(K_(X2)) = 2g-2 = 28.
  -- S3 = pullback(tangentSheaf X1, X2);
  -- assert(degreeOnCurve S3 == 21) -- Here det(T_(X1)) = O(3), which has degree (3)(7) = 21 on the curve X2.
  R4 = ZZ/31991[x0,x1,x2,Degrees=>{2,5,7}]/(x0^6-3*x1*x2);
  X4 = Proj R4;
  S4 = OO_X4(-3);
  assert(degreeOnCurve S4 == -18/35) -- Since the line bundle O(1) has degree 12/((2)(5)(7)) = 6/35 on the curve X4.
///

TEST /// -- Check isLocallyFree, for modules or coherent sheaves. A locally free sheaf need not have constant rank.
  R1 = QQ[x,y];
  R2 = R1/(x*(x-1), x*y);
  X2 = Spec R2; -- The disjoint union of an affine line and a point.
  M1 = R2^1/(x); S1 = sheaf M1;
  M2 = R2^1/(x-1,y); S2 = sheaf M2;
  M3 = R2^1/(x,y); S3=sheaf M3;
  assert(isLocallyFree M1)
  assert(isLocallyFree M2)
  assert(not isLocallyFree M3);
  assert(isLocallyFree(M1++M2++M2))
  assert(isLocallyFree S1)
  assert(isLocallyFree S2)
  assert(not isLocallyFree S3)
  assert(isLocallyFree(S1++S2++S2))
///

TEST ///
  R4 = QQ[u,v,w];
  R5 = R4/(u*v, u*w);
  X5 = Proj R5; -- The disjoint union of a projective line and a point.
  M6 = R5^1/(u); S6 = sheaf M6;
  M7 = R5^1/(v,w); S7 = sheaf M7;
  M8 = R5^1/(u,v); S8 = sheaf M8;
  assert(isLocallyFree S6)
  assert(isLocallyFree S7)
  assert(not isLocallyFree S8)
  assert(isLocallyFree(S6++S7++S7))
  assert(not isLocallyFree(M6++M7++M7))
///

TEST ///
  R0 = QQ[x,y,z];
  R1 = R0/(x*y+z^2);
  X1 = Proj R1;
  assert(dualizingSheaf X1 == OO_X1(-1))
  use R0;
  R2 = R0/(x*y);
  X2 = Proj R2;
  assert(dualizingSheaf X2 == OO_X2(-1))
  R3 = ZZ/31991[x,y,z,w,Degrees=>{1,1,2,3}];
  R4 = R3/(x^6+y^6+z^3+w^2);
  X4 = Proj R4;
  assert(dualizingSheaf X4 == OO_X4(-1))
///

TEST /// -- dual maps on named endpoints, including a proper tail and a nonzero degree
    R=QQ[x,y,z]; X=Proj R; F=sheaf(X,R^{1,0}); G=sheaf(X,R^{2,1,0})
    a=map(module G,module F,{{x,x*y},{1,y},{0,2}},Degree=>{0}); f=sheaf(X,a)
    T=truncate(3,module F,MinimalGenerators=>false); ft=map(G,F,a*inducedMap(module F,T),3)
    h=dual ft; assert(source h===dual G and target h===dual F)
    assert(h==map(dual F,dual G,transpose a) and h==dual f and isWellDefined h)
    g=z*id_G; assert(degree dual g=={1} and dual(g*ft)==h*dual g)
    assert(dual(id_F)==id_(dual F) and dual(h)==ft)
    P=sheaf(X,comodule ideal(x,y)); v=dual(z*id_P)
    assert(source v===dual P and target v===dual P and v==0 and degree v=={1})
///

TEST /// -- evaluate the dual of a nonfree map and invert a genuine tail on a double point
    S=QQ[x,t]; R=S/ideal(x^2); X=Proj R; P=sheaf(X,comodule ideal R_0); L=P(-1)
    E=P++P; M=module E; a=map(M,M,{{1,2},{3,4}}); f=sheaf(X,a); h=dual f
    assert(dual P!=0 and source h===dual E and target h===dual E)
    -- Pulling back each functional evaluates it on the columns of a.
    B=gens module dual E; j=inducedMap(module dual E,source matrix h)
    assert(B*cover(matrix h)==transpose(cover a)*B*cover j)
    d=dual(f,MinimalGenerators=>false); assert(source d===dual E and target d===dual E and d==h)
    d=dual(f,DegreeLimit=>6,Strategy=>Syzygies); assert(source d===dual E and target d===dual E and d==h)
    assert(try (dual(id_P,DegreeLimit=>0,Strategy=>Syzygies); false) else true)
    assert(dual(id_P,DegreeLimit=>1,Strategy=>Syzygies)==id_(dual P))
    -- The inverse of multiplication by t exists only on Proj.
    u=map(P,L,map(module P,module L,{{R_1}},Degree=>{0})); v=inverse u
    assert(numcols basis(0,Hom(module P,module L))==0)
    assert(source dual v===dual L and target dual v===dual P)
    assert(dual(v)*dual(u)==id_(dual P) and dual(u)*dual(v)==id_(dual L))
    O=OO_X^1; c=inducedMap(dual P,sheafHom(P,O)); e=inducedMap(dual L,sheafHom(L,O))
    assert((dual v)*e==c*sheafHom(v,O))
///

TEST /// -- the order of bounded Hom strategies preserves the requested sheaf action
    checkOrder=(R,strategies)->(
        X:=Proj R; P:=sheaf(X,comodule ideal R_0); O:=OO_X^1; f:=id_P; g:=id_O;
        scan(strategies,s->(
            H:=sheafHom(P,O,DegreeLimit=>0,Strategy=>s);
            h:=sheafHom(f,g,DegreeLimit=>0,Strategy=>s);
            assert(source h===H and target h===H and h==id_H);
            assert((h==0)===(s===Syzygies)))))
    A=QQ[x,t]; B=QQ[u,v]
    checkOrder(A/ideal x^2,{Default,Syzygies,Default})
    checkOrder(B/ideal u^2,{Syzygies,Default,Syzygies})
///

