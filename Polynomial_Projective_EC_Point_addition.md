# EC Projective Point addition with polynomials as coordinates

Based on the "add-1998-cmo-2" addition formulas:

> Cost: 12M + 2S + 6add + 1 * 2.
>
> Source: 1998 Cohen-Miyaji-Ono "Efficient elliptic curve exponentiation using mixed coordinates", formula (3), plus common-subexpression elimination.
>
> Explicit formulas:
>
>     Y1Z2 = Y1*Z2
>     X1Z2 = X1*Z2
>     Z1Z2 = Z1*Z2
>     u = Y2*Z1-Y1Z2
>     uu = u^2
>     v = X2*Z1-X1Z2
>     vv = v^2
>     vvv = v*vv
>     R = vv*X1Z2
>     A = uu*Z1Z2-vvv-2*R
>     X3 = v*A
>     Y3 = u*(R-A)-vvv*Y1Z2
>     Z3 = vvv*Z1Z2

$P = (X_P, Y_P, Z_P)$

$Q = (X_Q, Y_Q, Z_Q)$

$u = Y_Q * Z_P - Y_P * Z_Q$

$\boxed{\frac{u}{y} = \frac{Y_Q}{y} * Z_P - \frac{Y_P}{y} * Z_Q}$

$\boxed{v = X_Q * Z_P - X_P * Z_Q}$

$\boxed{r = v^2 * X_P * Z_Q}$

$A = u^2 * Z_P * Z_Q - v^3 - 2r$

$A = y^2 * \left(\frac{u}{y}\right)^2 * Z_P * Z_Q - v^3 - 2r$

$\boxed{A = (x^3 + ax + b) * \left(\frac{u}{y}\right)^2 * Z_P * Z_Q - v^3 - 2r}$

$P + Q = (X_{P+Q}, Y_{P+Q}, Z_{P+Q})$

$\boxed{X_{P+Q} = v * A}$

$Y_{P+Q} = u(r - A) - v^3 * Y_P * Z_Q$

$\boxed{Y_{P+Q} = y * \left(\frac{u}{y} * (r - A) - v^3 * \frac{Y_P}{y} * Z_Q\right)}$

$\boxed{Z_{P+Q} = v^3 * Z_P * Z_Q}$

Tested to be faster than "add-2007-bl" for the purposes of this library.

# EC Projective Point doubling with polynomials as coordinates

Based on the "dbl-2007-bl" doubling formulas:

> Cost: 5M + 6S + 1 * a + 7add + 3 * 2 + 1 * 3.
>
> Source: 2007 Bernstein-Lange.
>
> Explicit formulas:
>
>     XX = X1^2
>     ZZ = Z1^2
>     w = a*ZZ+3*XX
>     s = 2*Y1*Z1
>     ss = s^2
>     sss = s*ss
>     R = Y1*s
>     RR = R^2
>     B = (X1+R)^2-XX-RR
>     h = w^2-2*B
>     X3 = h*s
>     Y3 = w*(B-h)-2*RR
>     Z3 = sss

$P = (X_P, Y_P, Z_P)$

$\boxed{w = a * Z_P^2 + 3 * X_P^2}$

$s = 2 * Y_P * Z_P$

$s = 2 * y * \frac{Y_P}{y} * Z_P$

$\boxed{\frac{s}{y} = 2 * \frac{Y_P}{y} * Z_P}$

$R = Y_P * s$

$R = y * \frac{Y_P}{y} * y * \frac{s}{y}$

$R = y^2 * \frac{Y_P}{y} * \frac{s}{y}$

$\boxed{R = (x^3 + ax + b) * \frac{Y_P}{y} * \frac{s}{y}}$

$\boxed{B = (X_P + R)^2 - X_P^2 - R^2}$

$\boxed{h = w^2 - 2*B}$

$2P = (X_{2P}, Y_{2P}, Z_{2P})$

$X_{2P} = h*s$

$X_{2P} = h * y * \frac{s}{y}$

$Y_{2P} = w*(B-h) - 2 * R^2$

$Z_{2P} = s^3$

$Z_{2P} = y^3 * \left(\frac{s}{y}\right)^3$

Multiply every coordinate of $2P$ by $y$, to elliminate $y$ from $X_{2P}$ and $Z_{2P}$, and introduce $y$ to $Y_{2P}$.

$X_{2P} = h * y^2 * \frac{s}{y}$

$\boxed{X_{2P} = h * (x^3 + ax + b) * \frac{s}{y}}$

$\boxed{Y_{2P} = y * (w*(B-h) - 2 * R^2)}$

$Z_{2P} = y^4 * \left(\frac{s}{y}\right)^3$

$\boxed{Z_{2P} = (x^3 + ax + b)^2 * \left(\frac{s}{y}\right)^3}$

Tested to be faster than "dbl-1998-cmo-2" for the purposes of this library.
