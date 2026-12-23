# The cost of all substitutions at a first success

Use the [fixed-cutoff test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts) at width $B=2^n$, with $\lambda=(\ln2)/150$. Suppose stride count $t$ passes and let $P$ be the monic irreducible polynomial from its ordinary reading, of degree $d$ and log Mahler measure $H$. Assume no quotient of distinct conjugates is a root of unity. This holds for a unit attaining a strict degree record. We consider $t\to\infty$. Put

~~~math
          Q(X)=\prod_{i=1}^t P(X^i),\qquad D=\deg Q=dt(t+1)/2.
~~~

The [lifting and strict margin](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) give $`tH<\lambda`$, $D\le B/150$ and identify the array count with the number of distinct length-$`B`$ binary remainders modulo $Q$.

## The restriction on an extra factor

For a monic integral polynomial $F$ with unit constant term, write $`f_F(w)`$ for the log covolume of its first $w$ coefficient shifts and

~~~math
      H_F=\ln M(F),\qquad J_F(w)=f_F(w)-wH_F,\qquad
      R_2(F)=\sum_{z:F(z)=0}\mathop{\mathrm{mult}}_z(F)^2
~~~

where the sum uses distinct roots. For $F=1$ these quantities are zero. Set

~~~math
       w=B t^9,\qquad W=B t^{11},\qquad X_0=t^2 J_P(w).
~~~

**Theorem.** We have

~~~math
        \boxed{\displaystyle
          J_Q(W)\asymp X_0\gg d t^2 H^{-1/3}\ln t .}                 \tag{1}
~~~

The product uses every substitution, including small indices and all composites. The lower bound deals with cancellation among their angular moments.

In the lattice of length-$`B`$ integral multiples of $Q$ choose the greatest-rank minimizer $M$ of

~~~math
       \ln\det M+u(B-\mathop{\mathrm{rank}}M),\qquad u=\ln\sqrt2 ,
~~~

using covolumes in spans. It is nonzero. Its primitive polynomial gcd with positive leading coefficient is $G=QR$, monic with unit constant term. Write $g=\deg G$, $r=\deg R$. Then

~~~math
      \boxed{\displaystyle
        X_0\ll B\left(1+\frac{\ln t}{\ln(B/g)}\right)+J_R(W).}       \tag{2}
~~~

In particular at least one of the following holds with absolute constants.

* $B\gg d t^2 H^{-1/3}$, in particular $B\gg d t^{7/3}$.
* $`J_R(W)\gg X_0`$ and $`R_2(R)\gg X_0/\ln B`$.

When $R=1$ the stronger conclusion is $`B\gg X_0`$. Thus for $B=o(d t^2 H^{-1/3})$ the fitted lattice cannot have just the prescribed gcd, or even an extra squarefree factor of degree $o(d t^2 H^{-1/3}\ln t/\ln B)$.

[Arbitrary cyclotomic corrections](#removing-arbitrary-cyclotomic-corrections) can be excluded entirely in that small-width range. There is a further restriction there. Suppose each power through $t$ is injective on the distinct roots of $R$ and their images for different powers are disjoint. Repeated roots with their original multiplicities are allowed. Then

~~~math
               \boxed{\displaystyle
                      rH_R\gg X_0/t\gg dtH^{-1/3}\ln t .}            \tag{3}
~~~

This rules out small-height corrections with these power properties even if their multiplicities are large.

At a **first success** the failure at $B/2$ gives a converse constraint on $`X_0`$,

~~~math
                 (\lambda-tH)B\ll X_0+D\ln(2B/D).                  \tag{4}
~~~

In particular, when $G=Q$ and $\lambda-tH$ stays bounded below by a positive constant, the first successful width satisfies $`B\asymp X_0`$. These restrictions leave open cancellation by extra factors in the general case.

## A quadratic estimate for the substitution operator

On the circle in turns let $\mathcal B$ be the bilinear pairing with $`V(x)=-\ln|1-e^{2\pi\mathrm i x}|`$ and write $\mathcal E$ for its quadratic form. For a bounded nonnegative density $\nu$ write $`\nu_a`$ for its pushforward under multiplication by $a$, and $`a^*\nu`$ for the full pullback with density $a\nu(ax)$ and mass $a\int\nu$. Thus $`\widehat{a^*\nu}(j)`$ equals $a\widehat\nu(j/a)$ if $a\mid j$ and zero otherwise.

Set $A=\mathcal E(\nu)>0$ and $`M_{ab}=\mathcal B(\nu_a,\nu_b)`$. Suppose that for all $a,b\le t$,

~~~math
        M_{ab}\le\mathbf1_{a=b}A+(a+b)\epsilon,\qquad
        t\epsilon\ln t=o(A).
~~~

Then for $`\rho=\sum_{i\le t}i^*\nu`$,

~~~math
 \boxed{\displaystyle
  (7/4-\zeta(2)-o(1))A
    \le\frac{2\mathcal E(\rho)}{t^2}\le(1+o(1))A.}                    \tag{5}
~~~

Indeed for $i=ka,j=kb$ with $\gcd(a,b)=1$, the Fourier series gives $`\mathcal B(i^*\nu,j^*\nu)=k M_{ab}`$. Consequently

~~~math
 \frac{2\mathcal E(\rho)}{t^2}
       =(1+1/t)A+\sum_{a\ne b}c_{ab}M_{ab},\qquad
  c_{ab}=\mathbf1_{(a,b)=1}
         \frac{\lfloor t/m\rfloor(\lfloor t/m\rfloor+1)}{t^2},
          \quad m=\max(a,b).
~~~

Use the weights

~~~math
        w_1=w_2=\sqrt{1+2/t}/2,\qquad
        w_a=\sqrt{1+a/t}/a\quad(3\le a\le t).
~~~

They are decreasing, and $`0\le c_{ab}\le (1+m/t)/m^2\le w_a w_b`$ since $m\ge2$. In particular

~~~math
      \sum_a w_a^2=\zeta(2)-3/4+o(1)<1,\qquad
      \sum_{a,b}w_aw_b(a+b)\ll t\ln t .
~~~

The upper estimate follows at once. For the lower one, replace the off-diagonal coefficients by $`w_aw_b`$ at a cost at most $O(t\epsilon\ln t)$. This is a lower bound because only the positive parts of $`M_{ab}`$ need controlling. Add the diagonal and use $`\mathcal E(\sum_a w_a\nu_a)\ge0`$. Subtracting its diagonal costs at most $`A\sum_a w_a^2+O(t\epsilon\ln t)`$, proving (5).

## The optimizing density

For a monic unit polynomial $F$ of degree $b$ let $`\mu_F`$ be the sum of Poisson probabilities at its folded roots $`z/\max(1,|z|)^2`$, with atoms on the boundary. We use the [density formula and width comparison (3)](../2026-12-21/ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-volume-estimate-with-all-the-extra-factors-present) at a number of shifts $s$ with $s/b$ sufficiently large. The maximizing density $`\nu_F`$ of mass $b$ with $`0\le\nu_F\le s+b`$ satisfies

~~~math
 \begin{aligned}
 J_F(s)&\le\mathcal L_F(s)
       :=\max_\xi(\mathcal B(\mu_F,\xi)-\tfrac12\mathcal E(\xi))
        =s\delta_F+\tfrac12\mathcal E(\nu_F)\le J_F(s)+b/2,
 \\ V*(\mu_F-\nu_F)&=h_F-\delta_F,\quad h_F\ge0,\quad\int h_F=\delta_F,
        \qquad s\delta_F\ll (J_F(s)+b)/\ln(s/b).
 \end{aligned}                                                       \tag{6}
~~~

The maximum uses the same mass and density constraints. For $s'\ge s$,

~~~math
       J_F(s')+b\ll (J_F(s)+b)
                   \left(1+\frac{\ln(s'/s)}{\ln(s/b)}\right).         \tag{7}
~~~

The quantities $`J_F`$ are nonnegative, nondecreasing and concave by orthogonalizing the shifts.

Suppose $F$ has the power properties imposed on $R$ in (3). Then

~~~math
       \mathcal B((\nu_F)_a,(\nu_F)_b)
         \le \mathbf1_{a=b}\mathcal E(\nu_F)
              +(a+b)(\deg F)(H_F+\delta_F)
                       \qquad(1\le a,b\le t).                       \tag{8}
~~~

Here $a,b$ are power indices. For different powers sum $`V*\nu_F\le V*\mu_F+\delta_F`$ over all preimages to obtain the analogous bound after powering, with error $`a\delta_F`$ at $a$. Apply the two comparisons in the pairing and use the [folded resultant estimate (8)](../2026-12-21/linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess). The powered polynomials with multiplicities are coprime, monic and integral. For the diagonal use the identity

~~~math
     \mathcal E((\nu_F)_a)
               =\sum_{\zeta^a=1}\mathcal B(\nu_F,\zeta\nu_F),
~~~

where $`\zeta\nu_F`$ denotes rotation. Keep the identity term unchanged. The product of differences of original roots against their nonidentity rotations is a nonzero algebraic integer invariant under Galois by the assumed injectivity. Thus the summed log resultant cost has the same sign as for distinct powers. The two potential comparisons cost at most $`2(a-1)(\deg F)\delta_F`$. This proves (8). The hypotheses hold for $P$ by the quotient condition and the distinct absolute heights of different powers.

## Transferring the quadratic estimate to the determinant

Take $`\nu=\nu_P`$ in (6) at $w$. We have

~~~math
    A=\mathcal E(\nu)\sim 2J_P(w),\qquad J_P(w)\gg dH^{-1/3}\ln t .
~~~

In fact the [long-width bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $`J_P(\lceil dH^{-9}\rceil)\gg dH^{-1/3}\ln(1/H)`$. If this width exceeds $w$ use (7) with $\ln(w/d)\ge9\ln t$ and $`H<\lambda/t`$ to get the asserted lower bound. Otherwise use monotonicity. The energy comparison now follows from (6). Estimate (8) supplies (5) since

~~~math
    \frac{td(H+\delta_P)\ln t}{A}
                    \ll H^{1/3}+\frac{td}{w}=o(1).
~~~

Define $\rho$ as in (5). The root measure of $Q$ is $`\sum_{i\le t}i^*\mu_P`$. The identity $`V*(i^*\nu)(x)=(V*\nu)(ix)`$ gives

~~~math
      V*(\mu_Q-\rho)=\sum_{i\le t}h_P(ix)-t\delta_P .
~~~

The density of $\rho$ has mass $D$ and cap at most $(w+d)t(t+1)/2\le W+D$. Testing at $W$ yields

~~~math
       J_Q(W)+D/2\ge \tfrac12\mathcal E(\rho)-Dt\delta_P .
~~~

Here $`Dt\delta_P=o(t^2 A)`$ by (6). For the upper bound first work at $s=tw$ and use the same potential identity with the maximizing density $`\nu_{Q,s}`$ at $s$. Then

~~~math
       J_Q(s)\le \sqrt{\mathcal E(\rho)\mathcal E(\nu_{Q,s})}
                        +(s+D)t\delta_P
             \ll \sqrt{t^2 A(J_Q(s)+D)}+t^2 A .
~~~

This gives $`J_Q(s)\ll t^2 A`$, and (7) from $s$ to $W$ gives the upper bound in (1).

## The lattice at the actual successful width

The [binary lattice comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) yields

~~~math
        \ln\det M+uh\le48\lambda B=0.64uB,\qquad
           h=B-\mathop{\mathrm{rank}}M .
~~~

Thus $M\ne0$ and $h\le0.64B$. A maximal-rank minimizer contains the sum of any two minimizers. Indeed the product of the determinants of the intersection and the sum is at most the product of the determinants, by projection. Consequently both end coordinates occur. Otherwise shift all rows one position toward the missing endpoint, obtaining a second minimizer whose sum with the original increases rank. The increase follows by considering the extreme nonzero coordinate on the shifted side.

Write $G$ for the primitive gcd. Then $Q\mid G$ and $g\le h$. In an integral basis of $M$ with increasing last nonzero positions, every orthogonalized residual remains a real polynomial multiple of $G$, with a nonzero integer leading coefficient. Its norm is at least $`M(G)/|\mathop{\mathrm{lc}}G|`$ times that coefficient in absolute value, by Jensen and Parseval. The coefficient is a multiple of $`\mathop{\mathrm{lc}}G`$ by Gauss's lemma. Thus $\ln\det M\ge (B-h)\ln M(G)$, so $`\ln M(G)\le0.64u<\ln2`$. This and the nonzero constant coefficient give monicity and unit constant term. The notation $M(G)$ here denotes Mahler measure.

We claim

~~~math
             f_G(B-g)\ll B,\qquad
             J_G(W)\ll B\left(1+\frac{\ln t}{\ln(B/g)}\right).       \tag{9}
~~~

For completeness use the [shift argument for the actual gcd (5)](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-lattice-and-its-first-interval-of-shifts). In width $B+j$ sum the shifts of $M$ through $j$. Every rank increase costs at most $u$ per new rank in log determinant, by projection and minimality tested on the intersection with the new copy. Each increase is at least one by the last coordinate. For some $j\le h$ the next increase is just one since the rank is at most $B+j$. The rational span at that step consists of all fitting multiples of $G$. Indeed a polynomial subspace of dimension $l$ whose sum with its one-step shift has dimension $l+1$ consists of the first $l$ shifts of its gcd in rational span. To see this, the subspace of vectors whose shift still belongs has dimension $l-1$. Its sum with its shift has dimension at least $l$ when $l>1$, giving the assertion by induction. Both endpoints occur, so these shifts fill the width. Saturation over the integers gives the full shift lattice by monic division, of log determinant at most $\ln\det M+u(h+j)$. Monotonicity gives the first bound of (9).

To apply (7), first increase $B-g$ to a fixed large multiple of $B$ by concavity at cost only a fixed factor since $B-g\ge0.36B$. This proves the second bound of (9).

## What a cancelling factor must supply

At width $W$ for each of $G,Q,R$ put $`L_F=J_F(W)+\deg F`$. The identity $`\mu_G=\mu_Q+\mu_R`$ implies

~~~math
                  L_Q\ll L_G+L_R,\qquad L_R\ll L_G+L_Q.               \tag{10}
~~~

For the first inequality test with $`\nu_Q`$. In the pairing against $`\mu_G`$ use (6) to bound it above by $`\sqrt{\mathcal E(\nu_Q)\mathcal E(\nu_G)}+(W+D)\delta_G`$. In the pairing against $`\mu_R`$ use the lower bound $`-\sqrt{\mathcal E(\nu_Q)\mathcal E(\nu_R)}-D\delta_R`$. This gives the claim by (6) and Cauchy–Schwarz. Interchange $Q,R$ for the other inequality. The constant polynomial needs no estimate.

As $g\le B$, (1), (9) and (10) prove (2). Also for any such $R$,

~~~math
          J_R(W)\le\tfrac12 R_2(R)\ln(W+r)+rH_R .
~~~

Indeed the [remainder Gram identity](../2026-12-21/superadditivity-of-the-toeplitz-obstacle-and-binary-growth.md#the-contribution-of-a-repeated-root) uses the Taylor rows at each root $z$ of orders $`0\le j<\mathop{\mathrm{mult}}_z(R)`$. The square of the determinant of the change of basis is a nonzero integer by the confluent Vandermonde formula and Galois invariance. Each row has norm at most $`(W+r)^{j+1/2}\max(1,|z|)^{W+r}`$. Hadamard gives the bound. Since $t\le B$ and $`H_R\le0.64u`$, we obtain the stated multiplicity restriction. When $R=1$, the preliminary estimate $B\gg dt^2 H^{-1/3}$ makes $\ln(B/g)\gg\ln t$ and (2) gives $`B\gg X_0`$.

Now suppose $B=o(dt^2 H^{-1/3})$. By (1), (9) and (10),

~~~math
                  L_G=o(X_0),\qquad L_R\asymp X_0.
~~~

Use the density $\rho$ from (5), of mass $D$, cap at most $W+D$ and energy comparable to $`X_0`$. We have

~~~math
  \mathcal B(\mu_Q,\rho)\ge\mathcal E(\rho)-Dt\delta_P\gg X_0,
       \qquad \mathcal B(\mu_G,\rho)
                  \le\sqrt{\mathcal E(\nu_G)\mathcal E(\rho)}
                              +(W+D)\delta_G=o(X_0).
~~~

Consequently $`\mathcal B(\mu_R,\rho)\le-cX_0`$ for some absolute $c>0$. By (6), $`D\delta_R=o(X_0)`$, giving

~~~math
       \mathcal B(\nu_R,\rho)
         =\mathcal B\left(\sum_{i\le t}(\nu_R)_i,\nu\right)
                         \le-cX_0/2 .
~~~

It follows from $`\mathcal E(\nu)\asymp X_0/t^2`$ that

~~~math
              \mathcal E\left(\sum_{i\le t}(\nu_R)_i\right)
                                      \gg t^2X_0 .                   \tag{11}
~~~

If the stated power hypotheses on $R$ hold, (8) bounds the left side by $`O(tX_0+t^3r(H_R+\delta_R))`$. The part with $`\delta_R`$ is $`o(t^2 X_0)`$ since $r\le B$ and $W=Bt^{11}$. This proves (3).

## Using failure at half the width

Suppose the stride count $t$ first succeeds at width $B$. At width $B/2$ use the prime construction of [the reverse implication (4)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) for this same $P$. It applies since $d\le D\le B/150$, $`H<\ln2`$ and $B$ tends to infinity. Every difference divisible by $Q$ gives identical arrays there. Hence the log number of binary remainders modulo $Q$ at $B/2$ is greater than $\lambda B/2$. The [projected cube bound (9)](../2026-12-22/recovering-the-ordinary-binary-count-from-the-angular-sum.md#what-the-binary-collision-count-detects) bounds that log number above by

~~~math
             \tfrac B2 tH+J_Q(B/2)+O(D\ln(2B/D)).
~~~

Monotonicity and (1) prove (4). If $G=Q$ then $B/D\to\infty$ by the preceding lower bound, so $D\ln(2B/D)=o(B)$. A fixed positive margin at the first success gives $`B\ll X_0`$ as claimed.

## Removing arbitrary cyclotomic corrections

The extra factor conditions can be imposed on just the nontorsion part. Write $R=NC$ where $C$ contains all the cyclotomic factors with their multiplicities. In the range $B=o(dt^2 H^{-1/3})$ we have

~~~math
       \boxed{\displaystyle J_N(W)\gg X_0,\qquad
                     R_2(N)\gg X_0/\ln B .}                          \tag{12}
~~~

In particular a correction consisting entirely of cyclotomic factors is impossible, regardless of their multiplicities. Inequality (3) also holds with $`r,H_R`$ replaced by $`\deg N,H_N`$ if the power hypotheses hold just for $N$.

Here is the averaging argument. Work with the same $`L_F`$ as in (10). For a scale $`Y\ge X_0`$ with $`L_C=O(Y)`$ we claim

~~~math
                     \mathcal B(\sigma,\mu_C)\ge-o(Y)                \tag{13}
~~~

in either of the following cases.

* $\sigma=\rho$ from (5).
* $`\sigma=\nu_N`$ at $W$, if $`L_N=O(Y)`$ and the power hypotheses hold for $N$.

Both densities have mass at most $B$ and cap at most $W+B$. For any cyclotomic product $J$, with arbitrary repetitions,

~~~math
                  \mathcal B(\sigma,\mu_J)
                          \le (\deg J)\big(O(1)+O(tY/W)\big).
~~~

For $`\nu_N`$ this follows from (6), the folded resultant and $`H_N\le H_G`$. For $\rho$ use $`V*\rho\le V*\mu_Q+t\delta_P`$ and $`H_Q=tH`$. Here $`t\delta_P\ll t A/w\ll X_0 t/W`$.

For a prime $q$ let $`C'_q`$ have multiplicity at primitive roots of order $a$ equal to that of $C$ at order $qa$. Then $C$ divides $`C(X^q)C'_q(X^q)`$, and

~~~math
              L_{C'_q}\ll Y/q\qquad(5\le q\le t).
~~~

Indeed the $q-2$ middle layers of $C$ under powering by $q$ equal $`C'_q`$. At an order $a$ coprime to $q$, just one preimage has order $a$ and the rest have order $qa$. If $q\mid a$ all have order $qa$. The [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2W$, followed by (7), gives $`(q-2)J_{C'_q}(W)\le J_C(2qW)\ll L_C`$. Also $`\deg C'_q\le\deg C/(q-1)`$.

At any fixed such prime the quotient by $C$ has degree $O(qB)$. Since $`B=o(X_0)`$ and $tB/W\to0$, factoring over the preimages gives

~~~math
     \mathcal B(\sigma,\mu_C)
           \ge \mathcal B(\sigma_q,\nu_C)
                   +\mathcal B(\sigma_q,\nu_{C'_q})-o(Y).
~~~

Indeed to replace the two root measures by their optimizers at $W$ costs $O(BY/W)$ using (6). We take zero density for a constant polynomial.

For fixed primes $q,r\ge5$ the required bound is

~~~math
        \mathcal B(\sigma_q,\sigma_r)
             \ll \frac{\min(q,r)}{\max(q,r)}Y+o_{q,r}(Y)             \tag{14}
~~~

as a one-sided upper estimate with uniform coefficient on the first term. For $`\nu_N`$ use (8), since $`(\deg N)(H_N+\delta_N)\ll B(1+Y/W)=o(Y)`$. For $\rho$ write $c=(q,i)$, $e=(r,j)$, $l=\gcd(i/c,j/e)$. The pushforward of $`i^*\nu`$ under $q$ is $`c(i/c)^*\nu_{q/c}`$. Hence the pairing of this measure with the corresponding one for $r,j$ is

~~~math
       c e l\,\mathcal B\left(\nu_{qj/(cel)},\nu_{ri/(cel)}\right)
          \le cel\,\mathbf1_{qj=ri} A+(qj+ri)d(H+\delta_P).
~~~

We can apply (8) through any power here because $P$ satisfies the hypotheses at every power. Summing the last term over $i,j\le t$ costs $`O_{q,r}(t^3d(H+\delta_P))=o_{q,r}(X_0)`$. At distinct primes the equality requires $i=qk,j=rk$, giving $cel=qrk$. This sums to at most $t^2\min(q,r)/\max(q,r)$. At equal primes the contribution is $`\sum_{i\le t}i(q,i)\le 2t^2`$. This proves (14).

Choose any finite number $m$ of primes starting above $m+5$, increasing by at least a factor two at each step. By (14) the energy of the average of the $`\sigma_q`$ is $`O(Y/m)+o_m(Y)`$. The pairings against the common $`\nu_C`$ therefore have mean bounded in absolute value by $`O(Y/\sqrt m)+o_m(Y)`$. Against $`\nu_{C'_q}`$ use the individual energy bound in (14) and the extra $1/q$ in $`L_{C'_q}`$, with the same conclusion. First let $t$ tend to infinity, then $m$ tend to infinity. This proves (13).

If $`L_N=o(X_0)`$ on a subsequence, (10) applied to $R=NC$ gives $`L_C=O(X_0)`$. Then (13) with $\sigma=\rho$ implies $`\mathcal B(\rho,\mu_C)\ge-o(X_0)`$, while (6) and Cauchy–Schwarz give $`\mathcal B(\rho,\mu_N)\ge-o(X_0)`$. This contradicts the negative pairing preceding (11). As $`\deg N=o(X_0)`$, we obtain $`J_N(W)\gg X_0`$, and the Taylor bound gives (12).

Finally assume the power hypotheses for $N$. Take $`Y=X_0+L_N`$, so (10) gives $`L_C=O(Y)`$. Test (6) for $N$ with its own optimizer. Since $`\mu_N=\mu_R-\mu_C`$, (13) gives

~~~math
       J_N(W)\le\sqrt{\mathcal E(\nu_R)\mathcal E(\nu_N)}
                            +(W+B)\delta_R+o(Y)
                  \ll \sqrt{X_0Y}+X_0+o(Y).
~~~

Thus $`L_N=O(X_0)`$ and $`L_C=O(X_0)`$. Using (13) once more with $\rho$ shows $`\mathcal B(\mu_N,\rho)\le-c'X_0`$ for a positive constant. The proof of (11) and (3) now applies to $N$ alone.

The fixed-cutoff jump problem still requires control of the nontorsion part of the extra factors. The assumptions giving (3) need not hold for that part.
