(* The planar matrix model, and the two constants c_1 and c_2 that the puncture could add to the match with type IIB:
     - the one-loop products give the momentum-space kernels, and the cuts of W are the conductors of the electrostatic problem;
     - the Wiener-Hopf factorization of D(p), the origin of zeta(3), and the exact shift om^4 N/108, equal to a constant axion
       offset;
     - the edge-residue formulas at orders zeta(3) and zeta(5), evaluated exactly on a three-parameter family of densities;
     - the exponent m = 7/3 that the term with c_1 needs, which is not an integer, and the identity by which the term with c_2 is
       not additive for two dilute balls. The assumptions that turn them into c_1 = 0 and c_2 = 0 are listed in proofs.pdf.

     WolframKernel -script checks/matrix.wl        (or wolframscript -file checks/matrix.wl)

   Notation: d[p] = D(p), b[s] = B(s), om4 = omega^4, Na = N_a. *)
$HistoryLength = 0;
check[ok_, text_] := If[TrueQ[ok], Print["PASS: " <> text], Print["FAIL: " <> text]; Abort[]];
zero[expr_] := Union[Flatten[{Expand[Numerator[Together[expr]]]}]] === {0};
d[p_] := (Sinh[p/6]/(p/6))^3/(Sinh[p/2]/(p/2));
b[s_] := Gamma[1 + s/(2 Pi)]/Gamma[1 + s/(6 Pi)]^3;

(* ---- kernels, for p > 0 ----
   Int dp Exp[I p r - J p] over p > 0 is 1/(J - I r), so 2 J/(J^2+r^2) = d/dJ Log[J^2+r^2] has the transform 2 Pi Exp[-J p], and
   that of -Log[J^2+r^2] is 2 Pi Exp[-J p]/p up to a constant, which cancels in the one-loop product. For blocks of sizes N_a and
   N_b the product runs over J = J0, J0+1, ..., J1-1 with J0 = |N_a-N_b|/2 and J1 = (N_a+N_b)/2. For a single species J0 = 0 and
   J1 = N_a. With g = Exp[p/6], x0 = Exp[-J0 p] and x1 = Exp[-J1 p], induction in J1 gives the sum over J. *)
kernels[] := Module[{sinh, factor, sum},
  check[zero[1/(J - I r) + 1/(J + I r) - 2 J/(J^2 + r^2)], "Fourier transform of Log[J^2 + rho^2]"];
  sinh[k_] := (g^k - g^-k)/2;                                               (* Sinh[k p/6] *)
  factor = 2 Pi/p (1 + 3 g^-4 - g^-6 - 3 g^-2);                             (* from J, J+2/3, J+1, J+1/3, times Exp[-J p] *)
  sum[y_] := 2 Pi/27 p (x0 - y) (sinh[1]/(p/6))^3/(sinh[3]/(p/2));
  check[zero[{sum[x0], sum[x1 g^-6] - sum[x1] - factor x1}],
    "one-loop products give the momentum-space kernels v_ab(p) for all N_a, N_b"];
  check[zero[Normal[Series[d[p], {p, 0, 4}]] - (1 - p^2/36 + 7 p^4/9720)], "D(p) = 1 - p^2/36 + 7 p^4/9720 + ..."];
  (* (2 Pi/27) |p| Exp[-a |p|] is the transform of 2/27 d/dr Re 1/(r + I a). So v_0 f = 2/27 d/dr Re W at height N_a/2, without the
     external part of W, which gives the one-body potential: the stationary point of E_0 has V = const on the cuts. *)
  check[zero[{(1/(a - I r)^2 + 1/(a + I r)^2)/27 - D[1/(r + I a) + 1/(r - I a), r]/27,
      onebody[0] - (om4 Na r^2/6 - om4 Na^3/72)}],
    "variation of E_0 = (2/27) d/drho Re W on the cuts, so V = Re W/rho is constant there"]];

(* 2/27 d/dr Re of the external part of W at height Na/2. An axion offset eta, V -> V - eta z, is W -> W + I eta w^2/2. *)
onebody[eta_] := With[{W = Function[w, -(3 I/8) om4 w^4 + I eta w^2/2]}, D[W[r + I Na/2] - W[r - I Na/2], r]/27];

(* ---- Wiener-Hopf factorization ---- *)
logb = FunctionExpand[Normal[Series[LogGamma[1 + s/(2 Pi)] - 3 LogGamma[1 + s/(6 Pi)], {s, 0, 7}]]];
phase = Expand[(logb /. s -> -s) - logb];
factorization[] := (
  check[FullSimplify[FunctionExpand[b[I p] b[-I p]]/d[p]] === 1, "Wiener-Hopf factorization: D(p) = B(I p) B(-I p)"];
  check[zero[Table[Coefficient[logb, s, k], {k, 0, 3}] - {0, 0, 1/72, -Zeta[3]/(27 Pi^3)}],
    "Wiener-Hopf factor: log B(s) = s^2/72 - zeta(3) s^3/(27 Pi^3) + ..."];
  check[zero[phase - (2 Zeta[3]/(27 Pi^3) s^3 + Zeta[5]/(81 Pi^5) s^5 + 13 Zeta[7]/(5832 Pi^7) s^7)],
    "log B(-s)/B(s) = 2 zeta(3) s^3/(27 Pi^3) + zeta(5) s^5/(81 Pi^5) + ..., odd in s"]);

(* ---- exact shift ----
   The pair term of E[f] is that of E_0[B(+-d) f] by the factorization. In the one-body term B(+-d) acts on the potential instead
   of f. *)
shift[] := Module[{B, smear, full, delta, axion, twoform, const},
  B = Normal[Series[Exp[logb], {s, 0, 2}]];
  smear[f_, sign_] := Sum[Coefficient[B, s, k] sign^k D[f, {r, k}], {k, 0, 2}];
  full = om4 Na r^2/6 - om4 (Na^3 - Na)/72;
  check[zero[Table[full - smear[onebody[0], sign] - om4 Na/108, {sign, {1, -1}}]],
    "exact shift: E[f] = E_0[B(+-d) f] + om^4 N/108"];
  delta = 3 Vr Vzz + rho (Vrz^2 + Vzz^2);
  axion[Vz_] := -I/(54 Pi) (3 Vr (Vz + rho Vrz) + rho Vz Vzz)/(3 Vr + rho Vzz);           (* C_0 and C_2 of the backgrounds *)
  twoform[V_, Vz_] := I alpha/27 (V - rho Vr/delta (Vz Vrz - 3 Vr Vzz));
  const = I eta/(54 Pi);
  check[zero[{onebody[eta] - onebody[0] + eta Na/27, onebody[-om4/4] - onebody[0] - om4 Na/108,
      axion[Vz - eta] - axion[Vz] - const,
      twoform[V - eta z, Vz - eta] - twoform[V, Vz] + 2 Pi alpha (z - rho Vr Vrz/delta) const}],
    "om^4 N/108 = -eta N/27 at eta = -om^4/4, where C_0 -> C_0 + c, C_2 -> C_2 + c B_2 with c = I eta/(54 Pi)"]];

(* ---- edge residues ----
   v_0 f_* is quadratic in rho on the cut, so there v_0 d^(2k+1) f_L = -v_0 d^(2k+1) f_R for k = 1, 2. The smooth part of v_0, and
   all v_ab with a != b, drop out of <f_R, v_0 d^(2k+1) f_R> by antisymmetry. With the resolvent G of f = f_R this leaves
      <f_R, v_0 d^(2k+1) f_L> = -2/27 Int f Re G^(2k+2) = (-1)^(k-1)/27 Res (G^(k+1))^2 dw,
   tested here for f(1-r) = r^(3/2) P(r), P = (2-r)^7 (q0 + q1 r + q2 r^2), 0 < r < 2. With r = 2 t^2 and L = ArcTanh[t],
      Re G(1-r) = Sum_m p_m (Sum_{j <= m+1} r^j 2^(m+3/2-j)/(m+3/2-j) - 2 r^(m+3/2) L) = 2^(3/2) (al L + be) on the cut.
   Derivatives keep this form with rational al (odd in t) and be (even). The integral follows from Int L/t = Pi^2/8 over 0 < t < 1
   and integration by parts for the other powers. The integrand is regular, so finite parts at t = 0 may be taken term by term. *)
contact[k_] := Module[{P = (2 - r)^7 (q0 + q1 r + q2 r^2), c, al, be, rest},
  c = CoefficientList[P, r]; P = P /. r -> 2 t^2;
  al = -2 t^3 P; be = Sum[c[[m + 1]] 2^m t^(2 j)/(m + 3/2 - j), {m, 0, 9}, {j, 0, m + 1}];
  Do[{al, be} = Together[{D[al, t], D[be, t] + al/(1 - t^2)}/(4 t)], {2 k + 2}];
  {al, be} = Expand[Together[32 t^4 P {al, be}]];                           (* f dr = 2^(3/2) t^3 P 4 t dt *)
  rest = Expand[Together[be - (al /. t^i_. :> If[i == -1, 0, (t^(i + 1) - 1)/((i + 1) (1 - t^2))])]];
  Expand[Coefficient[al, t, -1] Pi^2/8 + (rest /. t^i_. :> 1/(i + 1))]];
(* f = f1 r^(3/2) + f2 r^(5/2) + ... is the jump of W at the edge w_a, odd in v = (w-w_a)^(1/2). The even part is arbitrary. *)
residue[k_] := Coefficient[Expand[Nest[Expand[D[#, v]/(2 v)] &,
    Pi (f1 v^3 - f2 v^5 + f3 v^7) + Sum[analytic[m] v^(2 m), {m, 0, 5}], k + 1]^2], v, -2];
edges[] := Module[{coefficients},
  check[zero[{residue[1] - Pi^2 (3 f1/4)^2, residue[2] + 45 Pi^2/64 (14 f1 f3 - 5 f2^2),
      (residue[1] /. f1 -> 2 kappa/(3 Pi)) - kappa^2/4}],
    "edge asymptotics: Res (W'')^2 dw = Pi^2 lim (rho_a-rho) (f'')^2 = kappa^2/4, for any analytic part of W"];
  coefficients = Thread[{f1, f2, f3} -> Take[CoefficientList[(2 - r)^7 (q0 + q1 r + q2 r^2), r], 3]];
  check[zero[{contact[1] + residue[1]/2, contact[2] - residue[2]/2} /. coefficients],
    "Int f Re G^(2k+2) = (-1)^k/2 Res (G^(k+1))^2 dw, k = 1, 2, for f = r^(3/2) (2-r)^7 (q0 + q1 r + q2 r^2)"];
  (* the coefficients of s^3 and s^5 in B(-s)/B(s) are those of its logarithm *)
  check[zero[{Coefficient[phase, s, 3]/27 - 2 Zeta[3]/(3^6 Pi^3), -Coefficient[phase, s, 5]/27 + Zeta[5]/(3^7 Pi^5)}],
    "edge-residue formulas: 2 zeta(3)/(3^6 Pi^3) Res (W'')^2 dw; next order: -zeta(5)/(3^7 Pi^5) Res (W''')^2 dw"]];

(* ---- the constants c_1 om^(14/3) N^(5/6) and c_2 om^2/Sqrt[N] om dF_0/dom ----
   Point dipole W = -(3 I/8) om^4 w^4 + I N/w^2, in units om = Lambda = 1, with e = N/(om^4 Lambda^6). The metric over alpha',
   e^Phi, C_0, B_2 and C_2 are Sqrt[e] Lambda, e/(om^4 Lambda^2), om^4 Lambda^2/e, e Lambda and om^4 Lambda^3 times functions
   analytic in e. In units of the metric and e^Phi the two-forms are of order Sqrt[e] and occur in pairs. So local tree-level terms
   at relative order alpha'^3 scale as e^(-2 Phi) times the metric, om^14 N^(-3/2) Lambda^14 e^m with integer m, and Lambda^0
   needs m = 7/3. *)
constants[] := Module[{V, Vr, Vz, Vrz, Vzz, delta, fields, r2 = rho^2 + z^2, powers, m0},
  V = 3/2 z (rho^2 - z^2) + 2 e z/r2^2;
  {Vr, Vz, Vrz, Vzz} = {D[V, rho], D[V, z], D[V, rho, z], D[V, z, z]};
  delta = 3 Vr Vzz + rho (Vrz^2 + Vzz^2);
  (* the backgrounds: the square of the warp factor, the metric on Sigma and on S^2, e^(2 Phi), C_0, B_2, C_2 *)
  fields = {(3 Vr + rho Vzz)/(rho Vzz), -Vzz/Vr, -rho Vr Vzz/delta, (54 Pi)^2 (3 Vr + rho Vzz)^2/(-3 rho^2 delta Vr Vzz),
    -I/(54 Pi) (3 Vr (Vz + rho Vrz) + rho Vz Vzz)/(3 Vr + rho Vzz), z - rho Vr Vrz/delta, V - rho Vr/delta (Vz Vrz - 3 Vr Vzz)};
  check[zero[(Together[e^{-1, 0, 0, -2, 1, -1, 0} fields] /. e -> 0) -
      {16 rho^2/(3 r2^4), 3/rho, 3 z^2/rho, 9216 Pi^2/r2^8, I r2^4/(96 Pi), 64 z^3/r2^4, -24 z^3}],
    "point dipole: the fields are analytic in e = N/(om^4 Lambda^6) up to the powers of e above"];
  powers = {8, 0, 4} + {0, 0, 1} - 3/2 {-4, 1, -6} + m {-4, 1, -6};         (* of om, N, Lambda in e^(-2 Phi) Sqrt[e] Lambda e^m *)
  m0 = m /. First[Solve[Last[powers] == 0, m]];
  check[zero[powers - {14 - 4 m, m - 3/2, 14 - 6 m}] && m0 === 7/3 && ! IntegerQ[m0] && (powers /. m -> m0) === {14/3, 5/6, 0},
    "exponent condition: a local term om^(14/3) N^(5/6) Lambda^0 needs m = 7/3, which is not an integer"];
  (* Two dilute balls: F_0 -> -om^4/72 Sum n_a N_a^3 and om dF_0/dom = 4 F_0. With n_a N_a = l_a^2, N = l^2 and y_a = n_a N_a^3 the
     term with c_2 is proportional to (y1 + y2)/l, against y1/l1 + y2/l2 for separate balls. The difference is negative. *)
  check[zero[(y1 + y2)/l - y1/l1 - y2/l2 + y1 l2^2/(l l1 (l + l1)) + y2 l1^2/(l l2 (l + l2)) /.
      {l1 -> l (1 - x^2)/(1 + x^2), l2 -> 2 l x/(1 + x^2)}],
    "algebraic identity: om^2/Sqrt[N] om dF_0/dom of two dilute balls is not the sum over the separate balls"]];

(kernels[]; factorization[]; shift[]; edges[]; constants[];
  Print["PASS: all checks of matrix.wl"]);
