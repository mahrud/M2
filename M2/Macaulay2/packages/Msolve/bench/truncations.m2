-- Resolve (S/I)_{>=d} over S with all differential matrices.
-- Run one example per process, e.g. EXAMPLE=four TRUNC=8 M2 --script truncations.m2
-- Use four or triple for intersections of quadrics, segreQ for P^1 x Q^3,
-- or segre22, segre112, segre1111 for products of projective spaces.
-- INPUT reports seconds for construction through truncate, then presentation.
-- TIME reports seconds for the frame, the maps and the entire calculation.
needsPackage "Msolve"
allowableThreads = 1

-- Return the ideal and the numerator of the Hilbert series with
-- denominator (1-t)^5. Use the Segre polarization on products.
fourfold = name -> (
    x := local x;
    n := (new HashTable from {
        "triple" => 8, "four" => 9, "segreQ" => 10, "segre22" => 9,
        "segre112" => 12, "segre1111" => 16})#name;
    S := (ZZ/32003)[x_0..x_(n-1)];
    if name == "triple" or name == "four" then (
        -- The Vandermonde coefficient matrix gives a smooth intersection.
        I := ideal apply(n-5, j -> sum(n, i -> (i+1)^j*S_i^2));
        return (I, apply(n-4, j -> binomial(n-5,j))));
    if name == "segreQ" then (
        B := genericMatrix(S,5,2);
        return (minors(2,B) + ideal flatten entries(transpose B * B), {1,5,2}));
    if name == "segre22" then return (minors(2,genericMatrix(S,3,3)), {1,4,1});
    sizes := if name == "segre112" then {2,2,3} else {2,2,2,2};
    y := local y;
    T := (ZZ/32003)[y_0..y_(sum sizes-1)];
    coords := {1_T};
    start := 0;
    for j in sizes do (
        coords = flatten apply(coords, u -> apply(j, i -> u*T_(start+i)));
        start = start+j);
    (ker map(T,S,coords), if name == "segre112" then {1,7,4} else {1,11,11,1}))

measure = (name,d) -> (
    local I; local h; local M; local A; local C; local F;
    ti := (elapsedTiming ((I,h) = fourfold name; M = truncate(d, coker gens I)))#0;
    tp := (elapsedTiming (A = presentation M))#0;
    print ("INPUT", name, d, ti, tp, numRows A, numColumns A);
    stdio << flush;
    tc := (elapsedTiming (C = msolveResolution(M, Threads => 1)))#0;
    tf := (elapsedTiming (F = complex C))#0;
    ranks := apply(length C + 1, i -> rank F_i);
    print ("TIME", name, d, tc, tf, ti+tp+tc+tf, sum ranks, ranks);
    stdio << flush;
    n := numgens ring A;
    hf := k -> if k < d then 0 else sum(#h, j -> h#j * binomial(k+4-j,4));
    coeff := k -> sum(n+1, j -> (-1)^j * binomial(n,j) * hf(k-j));
    T := degreesRing ring A;
    assert(hf(d) == numRows A and numRows A == rank F_0);
    assert(n*hf(d) - hf(d+1) == numColumns A);
    assert(poincare F == sum(d..d+n+1, k -> coeff(k)*T_0^k));
    assert((gens M * A) % gb I == 0);
    assert(F.dd_1 * F.dd_2 == 0);
    print ("PASS", name, d))

exampleName = getenv "EXAMPLE"
degreeString = getenv "TRUNC"
if member(exampleName, {null, ""}) then exampleName = "four"
if member(degreeString, {null, ""}) then degreeString = "4"
if not match("^[1-9][0-9]*$",degreeString) then error "expected a positive TRUNC"
measure(exampleName, value degreeString)
exit 0
