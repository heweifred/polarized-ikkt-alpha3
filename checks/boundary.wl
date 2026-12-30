(* The boundary terms of I_8[psi_0] = int d(beta) over Sigma, with the one-form beta = -zeta(3)/(3^6 Pi^4) Im(S dw) of
   data/beta.tsv:
     - d(beta) at the reference point of total_derivative.py;
     - no flux through the axis, the grounded plane, the faces of the conductors, and the corners between them;
     - the pole of beta at a rim, and its conversion to 2 zeta(3)/(9 Pi^2 alpha') e^(-2 Phi) r_6^2;
     - the flux through the D-instanton puncture, to be compared with puncture.py.

     WolframKernel -script checks/boundary.wl        (or wolframscript -file checks/boundary.wl)

   Conventions: w = rho + I z and its conjugate wb are independent variables, rho V = (f[w] + g[wb])/2 with f = W and g the
   conjugate of W. At a point all fields are functions of F = {f, f', ..., f^(5)} and G = {g, g', ..., g^(5)}. *)
$HistoryLength = 0;
check[ok_, text_] := If[TrueQ[ok], Print["PASS: " <> text], Print["FAIL: " <> text]; Abort[]];
zero[list_] := Union[Expand[Numerator[Together[list]]]] === {0};

rows = ToExpression["{" <> StringReplace[#, "\t" -> ","] <> "}"] & /@
  Select[ReadList[FileNameJoin[{DirectoryName[ExpandFileName[$InputFileName]], "..", "data", "beta.tsv"}], String],
    ! StringStartsQ[#, "#"] &];

(* 2 rho^2 V_rho times {1, h, x-3, a3, a4, a5, b3, b4, b5}, at rho = r *)
jet[F_, G_, r_] := With[{p = r (F[[2]] + G[[2]]) - F[[1]] - G[[1]]},
  {p, r^2 (F[[3]] - G[[3]]) - r (F[[2]] - G[[2]]), r^2 (F[[3]] + G[[3]]) - 3 p,
    r^3 F[[4]], r^4 F[[5]], r^5 F[[6]], r^3 G[[4]], r^4 G[[5]], r^5 G[[6]]}];

(* ---- d(beta) = -2 zeta(3)/(3^6 Pi^4) Re(dS/dwb) drho dz ---- *)
differential[] := Module[{r = (w + wb)/2, q, x, h, a, b, dx, dh, values, logs, prefactor, sum},
  q = jet[NestList[D[#, w] &, f[w], 5], NestList[D[#, wb] &, g[wb], 5], r];
  h = q[[2]]/q[[1]]; x = 3 + q[[3]]/q[[1]];
  a = q[[4 ;; 6]]/q[[1]]; b = Append[q[[7 ;; 9]], r^6 D[g[wb], {wb, 6}]]/q[[1]];
  dx := b[[1]] + x (2 - x + h)/2;
  dh := -b[[1]] + (h (1 - x + h) + x)/2;
  check[zero[Flatten[{r D[x, wb] - dx, r D[h, wb] - dh, r^3 D[q[[1]]/r^2, wb]/q[[1]] - (x - 2 - h)/2,
        Table[{r D[a[[j]], wb] - (j + 2 - x + h) a[[j]]/2,
          r D[b[[j]], wb] - b[[j + 1]] - (j + 2 - x + h) b[[j]]/2}, {j, 3}]}]],
    "derivatives of x, h, V_rho, a_j, b_j along wb, for an arbitrary W"];
  (* rho = V_rho = 1, V = V_z = 0, x = 6, h = -12 I, W''' ... W^(6) = 4+6I, -2+8I, 10-4I, -6-10I *)
  {x, h} = {6, -12 I}; a = {4 + 6 I, -2 + 8 I, 10 - 4 I}/2; b = {4 - 6 I, -2 - 8 I, 10 + 4 I, -6 + 10 I}/2;
  values = Join[a, Take[b, 3], {x, h, x - 3, x (x - 3) - h^2}];
  logs = Join[Table[(j + 2 - x + h)/2, {j, 3}], Table[b[[j + 1]]/b[[j]] + (j + 2 - x + h)/2, {j, 3}],
    {dx/x, dh/h, dx/(x - 3), ((2 x - 3) dx - 2 h dh)/(x (x - 3) - h^2)}];
  prefactor = x - 2 - h + (dx/x - dx/(x - 3))/2;
  sum = Total[Last[#] (Times @@ (values^Most[#])) (prefactor + Most[#].logs) & /@ rows];
  check[2 Re[sum]/3^6 ===
      203819259203098803348260652726531838509969242587/1231531598292080521692052820403387629568,
    "d(beta) = -zeta(3) Sqrt[2]/Pi^4 * " <> ToString[2 Re[sum]/3^6, InputForm] <>
      " at the reference point, as in total_derivative.py"]];

(* ---- expansions ----
   The sum of the rows is numerator/(x^9 t^4 d^7) with t = x-3 and d = x t - h^2. For each product of the a_j and b_j the
   numerator is stored as a list of rules {i, j} -> coefficient of t^i h^j.
   With Y1 = V_rho/rho and Y2 = (1/rho) dY1/drho one has t = rho^2 Y2/Y1, d = rho^2 (3 Y1 Y2 + rho^2 Y2^2 + (dY1/dz)^2)/Y1^2.
   Y1 and Y2 are harmonic in 6 and 8 dimensions and vanish on the plane and the conductors. By the maximum principle they are
   positive elsewhere, with nonzero normal derivatives (proofs.pdf). This fixes the orders of V_rho, t and d used below. *)
polynomial[{i_, j_, k_, l_, c_}] := c (3 + t)^(i + 9) h^j t^(k + 4) ((3 + t) t - h^2)^(l + 7);
numerator = GroupBy[rows, (Take[#, 6] &) -> (polynomial[Drop[#, 6]] &), CoefficientRules[Expand[Total[#]], {t, h}] &];
exponents = Flatten[KeyValueMap[Function[{key, rules}, Join[#, key] & /@ Keys[rules]], numerator], 1];

(* Truncated power series in a small parameter u are lists of coefficients; reduce brings a coefficient to normal form. *)
reduce = Expand;
coefficients[p_, n_] := PadRight[CoefficientList[p, u], n];
mul[p_, q_] := Table[reduce[Take[p, k].Reverse[Take[q, k]]], {k, Length[p]}];
powers[p_, m_] := NestList[mul[#, p] &, PadRight[{1}, Length[p]], m];
power[p_, m_] := Module[{s = {1}},                                 (* p^m for p = {1, ...} and rational m *)
  Do[AppendTo[s, reduce[Sum[(m i - k + i) p[[i + 1]] s[[k - i + 1]], {i, k}]/k]], {k, Length[p] - 1}]; s];
shift[p_, k_] := Take[Join[ConstantArray[0, k], p], Length[p]];

(* The numerator for {t, h, a3, a4, a5, b3, b4, b5} = u^(-pole) series, as {order, list}: u^(-order) times the series list *)
expansion[series_, pole_] := Module[{n = Length[First[series]], table, order = Max[exponents.pole], th, term},
  table = MapThread[powers, {series, Max /@ Transpose[exponents]}];
  th[i_, j_] := th[i, j] = mul[table[[1, i + 1]], table[[2, j + 1]]];
  term[key_, rules_] := Module[{sum = ConstantArray[0, n], k},
    Do[k = order - Join[rule[[1]], key].pole; If[k < n, sum += rule[[2]] shift[th @@ rule[[1]], k]], {rule, rules}];
    Fold[mul, reduce[sum], Table[table[[m + 2, key[[m]] + 1]], {m, 6}]]];
  {order, reduce[Total[KeyValueMap[term, numerator]]]}];

(* ---- axis rho = 0 ----
   Regularity requires W = Sum c_n (w-w0)^n with conjugate of c_n = -(-1)^n c_n, so jet = Sum c_n rho^n v_n. The v_n with
   n = 3, ..., 11 are a basis. Hence jet/(2 rho^2 V_rho) = Sum s_n v_n over n = 3, ..., 11 with s_n = O(rho^(n-3)); s_3, s_4 and
   s_5 are eliminated in favour of h = O(rho) and t = x-3 = O(rho^2). The numerator vanishes through O(rho^26), and
   V_rho^2 Sqrt[x/t]/(x^9 t^4 d^7) = O(rho^(-21)). *)
axis[] := Module[{v, q, s, order, list},
  v = Table[jet[NestList[D[#, w] &, w^n, 5], NestList[D[#, w] &, -(-w)^n, 5], w] /. w -> 1, {n, 3, 11}];
  q = Table[s[n], {n, 3, 11}].v;
  q = Expand[q /. First[Solve[Thread[Take[q, 3] == {1, h, t}], {s[3], s[4], s[5]}]]] /.
    Join[{h -> u h, t -> u^2 t}, Table[s[n] -> u^(n - 3) s[n], {n, 6, 11}]];
  {order, list} = expansion[coefficients[#, 27] & /@ Join[{q[[3]], q[[2]]}, Drop[q, 3]], ConstantArray[0, 8]];
  check[Det[v] =!= 0 && order === 0 && Union[list] === {0}, "axis: S = O(rho^6), no flux"]];

(* ---- plane z = 0 and faces z = z_a of the conductors ----
   V is constant there, so W = V_a w - I g(w - I z_a) with g real on the real axis (V_a = 0 on the plane). With
   u = I (z-z_a)/rho and c_k = rho^k g^(k)(rho) the derivatives are F_j = -I Sum c_(j+k) u^k/k!, apart from V_a, which drops out.
   c_2 is fixed by 2 rho^2 V_rho = -2 I u, and c_3 = 3 + e. The numerator vanishes through O(u^(-15)), and
   V_rho^2 Sqrt[x/t]/(x^9 t^4 d^7) = O(u^16). *)
faces[] := Module[{c, F, q, order, list},
  F = Table[Sum[c[j + k] u^k/k!, {k, 0, 8}], {j, 0, 5}] /.
      c[2] -> c[1] + 1 - Sum[(c[2 k + 2] - c[2 k + 1]) u^(2 k)/(2 k + 1)!, {k, 4}] /. c[3] -> 3 + e;
  q = Expand[jet[-I F, I F /. u -> -u, 1]/(-2 I)];
  {order, list} = expansion[coefficients[#, 7] & /@ Join[{Expand[q[[3]]/u], q[[2]]}, Drop[q, 3]], {0, 1, 1, 1, 1, 1, 1, 1}];
  check[coefficients[q[[1]], 9] === coefficients[u, 9] && order === 21 && Union[list] === {0},
    "plane and conductor faces: S = O((z-z_a)^2), no flux"]];

(* ---- corners between the axis and the plane or a conductor ----
   With w = rho + I n from the corner, regularity on the axis and the reflection at the face leave W = V_a w - I (g4 w^4 + g6 w^6 +
   g8 w^8 + ...), up to a uniform field, which drops out. Here g4 and g6 are nonzero, being the slopes of Y1 and Y2. So V_rho, h,
   x-3, d are monomials in rho and n times nonvanishing power series, S is rho^i n^j times a power series, and S = O(rho^6) on
   the axis and O(n^2) on the face give S = O(rho^6 n^2). *)
corners[] := Module[{F, q},
  F = NestList[D[#, w] &, -I (g4 w^4 + g6 w^6 + g8 w^8), 5];
  q = jet[F /. w -> rho + I n, -F /. w -> rho - I n, rho];
  q = Expand[{q[[1]]/(rho^3 n), I q[[2]]/rho^4, q[[3]]/(rho^5 n), ((3 q[[1]] + q[[3]]) q[[3]] - q[[2]]^2)/rho^8}];
  check[AllTrue[q, PolynomialQ[#, {rho, n}] &] && (q /. {rho -> 0, n -> 0}) === {16 g4, 16 g4, 96 g6, 256 g4^2},
    "corners: S = O(rho^6 n^2), no flux"]];

(* ---- rims: the pole of beta ----
   At the rim w_a = r0 + I z_a put w = w_a - u^2, so W = A_0 + A_2 u^2 + A_3 u^3 + ... . In u and its conjugate S is a Laurent
   series. Its flux through the half-turn |u| = const has a finite limit, since d(beta) is smooth, and only the term u^(-2)
   contributes to it. Here the conjugate jet G and all A_m are arbitrary, rho = r0 - u^2/2, and the coefficient of u^(-2) in S is
   that of (W'')^2. *)
rim[] := Module[{n = 16, r0, F, G, q, p, t, h, x, d, order, list, product},
  SeedRandom[1];
  check[And @@ Table[
      r0 = RandomInteger[{1, 99}]; G = RandomInteger[{1, 99}, 6];
      F = NestList[Expand[-D[#, u]/(2 u)] &, RandomInteger[{1, 99}, 19].Join[{1}, u^Range[2, 19]], 5];
      q = coefficients[#, n] & /@ Expand[u^{0, 1, 1, 3, 5, 7, 0, 0, 0} jet[F, G, r0 - u^2/2]];
      p = q[[1]]; q = mul[power[p/p[[1]], -1]/p[[1]], #] & /@ q;
      h = q[[2]]; t = q[[3]]; x = t + PadRight[{0, 3}, n]; d = mul[x, t] - mul[h, h];
      {order, list} = expansion[Join[{t, h}, q[[4 ;; 9]]], {1, 1, 3, 5, 7, 0, 0, 0}];
      (* S = u^(20-order) product; one order is lost in d, which starts at u^(-1) *)
      product = Fold[mul, Most[list], {Most[mul[p, p]], power[coefficients[1 - u^2/(2 r0), n - 1], -4],
          power[Most[x]/x[[1]], -17/2], power[Most[t]/t[[1]], -9/2], power[Rest[d]/d[[2]], -7]}]/(4 r0^4 x[[1]]^13 d[[2]]^7);
      d[[1]] === 0 && product[[order - 21]] === Coefficient[Expand[F[[3]]^2], u, -2], {3}],
    "rims: beta = -zeta(3)/(3^6 Pi^4) Im[(W'')^2 dw] + exact + regular, for 3 random jets of W and its conjugate"]];

(* ---- rims: from the pole of beta to the string coupling and the radius of S^6 ----
   (w-w_a)^(1/2) = e (p + I q) with e -> 0 at the rim, where rho V_rho = kappa Re(w-w_a)^(1/2), rho V_zz = -Re W'' and
   rho V_rhoz = -Im W'' with W'' = kappa/2 (w-w_a)^(-1/2) *)
geometry[] := Module[{Vr, Vzz, Vrz, delta, r6, dilaton, flux},
  {Vr, Vzz, Vrz} = kappa/ra {e p, -p/(2 e (p^2 + q^2)), q/(2 e (p^2 + q^2))};
  delta = 3 Vr Vzz + ra (Vrz^2 + Vzz^2);
  r6 = 6 Pi alpha ra Sqrt[Together[Together[(3 Vr + ra Vzz)/(ra Vzz)] /. e -> 0]];
  dilaton = Together[(54 Pi)^2 (3 Vr + ra Vzz)^2/(-3 ra^2 delta Vr Vzz)] /. e -> 0;
  check[zero[{r6 - 6 Pi alpha ra, dilaton - 1944 Pi^2 ra/kappa^2}],
    "rims: r_6^2 = 6 Pi alpha' rho_a and e^(2 Phi) = 1944 Pi^2 rho_a/kappa_a^2"];
  flux = -Zeta[3]/(3^6 Pi^4) (-2 Pi kappa^2/4);        (* the orientation induced from Sigma is clockwise around the rim *)
  check[zero[{flux - 2 Zeta[3]/(3^6 Pi^3) kappa^2/4, flux - 2 Zeta[3]/(9 Pi^2 alpha) r6/dilaton}],
    "rims: flux = 2 zeta(3)/(3^6 Pi^3) Res (W'')^2 dw = 2 zeta(3)/(9 Pi^2 alpha') e^(-2 Phi) r_6^2"]];

(* ---- puncture ----
   W = -(3 I/8) om^4 w^4 + I N/w^2 + 2 I O_3/w^4 + ... with N = Sum n_a N_a. In units with Lambda = 1 and 27 om^4 = 1 this is
   -I w^4/72 + u I (w^(-2) + oct w^(-4)/2)/1296 with u = 48 N/(om^4 Lambda^6) and oct = 4 O_3/(N Lambda^2), which is kept to first
   order. On the arc |w| = 1 everything is a function of s = z^2, linear in y = -I rho/z, with y^2 = 1 - 1/s. *)
circle[p_] := Expand[Expand[p] /. {z^m_ :> s^(m/2), y^m_ :> y^Mod[m, 2] (1 - 1/s)^Quotient[m, 2], oct^m_ /; m > 1 -> 0}];
average[p_] := With[{c = CoefficientList[p, s]},                   (* 1/Pi times the integral over the arc *)
  Total[c Table[Binomial[2 i, i]/(2 4^i), {i, 0, Length[c] - 1}]]];
puncture[] := Block[{reduce = circle}, Module[{F, q, p, th, h, x, d, lead, order, list, density},
  F = NestList[D[#, w] &, Expand[-I w^4/72 + u I (w^-2 + oct w^-4/2)/1296], 5];
  q = jet[F /. w^m_?Negative :> wb^-m, -F /. w -> wb /. wb^m_?Negative :> w^-m, I y z] /. {w -> I z (1 + y), wb -> -I z (1 - y)};
  q = Expand[Together[reduce[9 I/2 y q]/(1 - s)^2]];         (* 2 rho^2 V_rho = (2 I/9) y s (1-s) (1 + O(u)) *)
  q = coefficients[#, 6] & /@ ReplacePart[q, 3 -> Expand[q[[3]]/u]];
  p = q[[1]]; q = mul[power[p, -1], #] & /@ q;
  h = q[[2]]; th = q[[3]]; x = 3 PadRight[{1}, 6] + shift[th, 1]; d = mul[x, shift[th, 1]] - mul[h, h];
  {order, list} = expansion[Join[{th, h}, q[[4 ;; 9]]], {-1, 0, 0, 0, 0, 0, 0, 0}];
  (* x-3 = u (1-s)/3 lead (1 + O(u)) with lead = 1 + O(oct), d = (1-s)/s (1 + O(u)), V_rho^2 = s (1-s)/81 p^2, rho^2 = 1-s *)
  th = Expand[Together[3 th/(1 - s)]]; lead = th[[1]]; d = Expand[Together[s d/(1 - s)]];
  list = Fold[mul, list, {mul[p, p], power[x/3, -17/2], power[reduce[(2 - lead) th], -9/2], power[d, -7]}];
  density = reduce[s^8 (1 - s - s y) (1 - 9/2 (lead - 1)) list] /. y -> 0;                 (* Re(S w) u^(9/2) *)
  density = Expand[Together[density/(3^8 (1 - s)^11)]];
  check[order === 0 && AllTrue[density, PolynomialQ[#, s] &] &&
      Expand[-12 average /@ density] === {0, 0, 0, 0, 0, 282838081/48600 + 6362809/7290 oct},
    "puncture: flux = zeta(3) om^6 Sqrt[N]/(Sqrt[3] Pi^3) (282838081/48600 Lambda^2 + 12725618/3645 O_3/N + ...),\n" <>
      "      as in puncture.py"]]];

(check[Union[Length /@ rows] === {11}, ToString[Length[rows]] <> " rows in data/beta.tsv"];
  differential[]; axis[]; faces[]; corners[]; rim[]; geometry[]; puncture[];
  Print["PASS: all checks of boundary.wl"]);
