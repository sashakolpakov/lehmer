# A simultaneous inequality for all rational power ratios and rotations

## The gain over the degree bound

Take a nontorsion algebraic unit $\alpha$ such that distinct conjugates have no root of unity as quotient. Write $P$ for its monic minimal polynomial, $\alpha_i$ for the conjugates, and

~~~math
 d=\deg P,\quad H=\ln M(P),\quad D=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|,
 \quad L=\ln D,\quad Z=D/L,\quad h=H Z^3.
~~~

Use $L,Z,h$ when $D$ is large. As $H\to0$, one has $D\to\infty$ and $h\ge9/4-o(1)$ by the [discriminant bound](a-radial-saving-in-the-powered-discriminant-bound.md). We give a gain that does not require many expanding roots.

For positive integers $a,b,q$ with $\gcd(a,b)=1$, excluding $(1,1,1)$, set

~~~math
 \begin{aligned}
 F_{a,b,q}(X)&=\prod_{\mathop{\mathrm{ord}}\zeta=q}
                      \prod_{j=1}^d(X^a-\zeta\alpha_j^b),
 \\ \Omega_{a,b,q}
   &=\frac1d\ln|\mathop{\mathrm{Res}}(P,F_{a,b,q})|
     =\frac1d\ln\left|\prod_{\mathop{\mathrm{ord}}\zeta=q}
                        \prod_{i,j}(\alpha_i^a-\zeta\alpha_j^b)\right|.
 \end{aligned}
~~~

These are nonnegative real numbers computed from integers. Their different denominators, numerators and rotations can all be tested at once. The **finite bound** below uses one real parameter for the entire infinite list.

**A quantitative consequence.** Suppose $H\to0$ and $h=O(1)$. For any set $\mathcal I$ of triples, possibly varying with the unit, with

~~~math
   \sum_{\mathcal I} a\phi(q)=o(Z^2),\qquad
   \sum_{\mathcal I}\frac{b^2}{a}\phi(q)=o(Z^6 L^2),
~~~

one has

~~~math
 \boxed{\displaystyle
      \frac{3}{2\sqrt h}+
       \sum_{\mathcal I}\frac{\Omega_{a,b,q}^2}{D^2 a\phi(q)}
            \le 1+o(1).}                                              \tag{1}
~~~

For example this covers the whole box $a,b,q\le Z^{2/5}/L$, or all rotations $a=b=1$, $2\le q\le Z/L$. A lower bound $\delta>0$ on the sum, with $\delta<1$, would raise the lower coefficient for $h$ to $9/(4(1-\delta)^2)$. We do not have such a lower bound in general.

**At the original prime.** Let $p$ have bit length $n$ and let $x$ have order at least $n$. Put

~~~math
         g=\frac1n\ln\left|\left\{\sum_{l=0}^{n-1}\epsilon_l x^l:
                                    \epsilon_l\in\{0,1\}\right\}\right| .
~~~

If $g(\ln n/\ln\ln n)^3=O(1)$, there is a unit as above, obtained from a factor vanishing at $x$, for which (1) holds with $h$ replaced by $g(\ln n/\ln\ln n)^3$. In particular approaching $9/4$ forces the sum to vanish. In this case **every fixed power** of that unit has log absolute polynomial discriminant $o(d\ln d)$. We also prove convergence in total variation for the small prime divisors of the frequencies carrying its angular energy.

## The finite bound

For $K\ge2$ an integer put

~~~math
 C=D+1+\ln(K/d),\qquad
 \epsilon=\frac{d\ln2}{2KH},\qquad A_{a,b,q}=a\phi(q),\qquad
 B_{a,b,q}=(b+\epsilon a)\phi(q).
~~~

Take $C>0$. Use $i$ for a triple, and $r_+$ for $\max(0,r)$. For every $\eta>0$ there is a **single** $t\ge0$ with

~~~math
 \boxed{\displaystyle
     \frac{2\eta t^2}{H}-2(\eta+1+\epsilon)t
     +\sum_i\frac{\big(\Omega_i-t(\eta A_i+B_i)\big)_+^2}{C A_i}
                                          \le C.}                     \tag{2}
~~~

In particular the nonnegative series converges at that $t$. The same inequality holds with the larger observations $R_i$ defined below.

### The polynomials are disjoint

The polynomials $F_i$ are monic integral by Galois invariance. All their roots have absolute logarithmic Weil height $(b/a)H/d$. Equality of roots between two tests would therefore force the same reduced fraction $b/a$. For a fixed fraction, equality then forces equal conjugates and equal rotations by the hypothesis on torsion quotients. The same reasoning shows that each polynomial is squarefree and coprime to $P$, and that $P_b$, the minimal polynomial of $\alpha^b$, has degree $d$. We have $\deg F_i=d A_i$ and $\ln M(F_i)=b\phi(q)H$.

We shall use

~~~math
       |\mathop{\mathrm{disc}} F_i|
          \ \ge\ a^{d A_i}|\mathop{\mathrm{disc}}P_b|^{A_i}
          \ \ge\ |\mathop{\mathrm{disc}}P|^{A_i}.                         \tag{3}
~~~

For each $\zeta$ the polynomial of the rotated roots $\zeta\alpha_j^b$ has the same absolute discriminant as $P_b$. Substitution of $X^a$ raises this absolute discriminant to the $`a`$th power and contributes a factor $a^{ad}$ by the derivative product, since the constant term has modulus one. The squared resultants between distinct rotations together give a nonzero rational algebraic integer by Galois invariance. Finally $\mathbb Z[\alpha^b]$ has finite index in $\mathbb Z[\alpha]$, and the discriminant gains the square of the index.

### A quadratic inequality with positive weights

Fold $z$ to $x_z=z$ for $|z|\le1$, and to $1/\bar z$ otherwise. Use the [finite Fourier minorant (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients) at $K$. Write its weights as $w_l$ and give each polynomial $F$ the vector

~~~math
          v(F)_l=\sqrt{\frac{w_l}{dl}}\sum_{F(z)=0}x_z^l,
                                         \qquad 1\le l\lt K .
~~~

Take the real part of the Hermitian inner product. The denominator always uses the original $d$. Write $v_0=v(P)$, $A_0=1$, $B_0=1+\epsilon$ and $v_i=v(F_i)$. For any two distinct indices, including zero,

~~~math
      \langle v_i,v_j\rangle
         \le H(A_i B_j+A_j B_i)
                  -d^{-1}\ln|\mathop{\mathrm{Res}}(F_i,F_j)|,
               \qquad F_0=P.                                         \tag{4}
~~~

Indeed this is the [folded resultant estimate (2)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff). The two terms involving $\epsilon$ absorb exactly $d A_i A_j(\ln 2)/K$. Applying the same argument to distinct pairs within a polynomial, and paying at most $1+\ln K$ per diagonal root before division by $d$, gives by (3)

~~~math
                         \|v_i\|^2\le C A_i+2H A_i B_i .
~~~

Define

~~~math
                   R_i=H(B_i+(1+\epsilon) A_i)-\langle v_0,v_i\rangle
                                      \ge \Omega_i.
~~~

Take any finitely supported nonnegative real weights $u_i$ on the nonzero indices and put $W=1+\sum_i A_i u_i$, $U=1+\epsilon+\sum_i B_i u_i$. Expand the squared norm of $v_0+\sum_i u_i v_i$. The remaining off-diagonal resultants have absolute value at least one. It follows that

~~~math
     0\le C\left(1+\sum_i A_i u_i^2\right)
                   +2HWU-2\sum_i R_i u_i .                           \tag{5}
~~~

### Optimizing all the weights at once

On a finite sublist let $c_i=\eta A_i+B_i$ and $c_0=\eta+1+\epsilon$. Minimize

~~~math
        f(t)=\frac{2\eta t^2}{H}-2c_0t
                    +\sum_i \frac{(R_i-c_i t)_+^2}{C A_i}
~~~

on $t\ge0$. The derivative at zero is negative. At the minimum, with $u_i=(R_i-c_i t)_+/(C A_i)$ on the sublist and zero elsewhere,

~~~math
                2\eta t/H=c_0+\sum_i c_i u_i=\eta W+U .
~~~

Now $2HWU\le H(\eta W+U)^2/(2\eta)$. With this upper bound the right side of (5) is exactly $C-f(t)$, proving (2) on the sublist with $R_i$. The quadratic part of $f$ bounds all these minimizers in one compact interval. Exhaust the indices and take a converging subsequence. For each finite initial segment its left side at the limiting parameter is at most $C$, by continuity and nonnegativity of the omitted terms. Taking the supremum over initial segments proves (2) with $R_i$, hence also with $\Omega_i$.

## The cost of the ordinary prime powers

Assume now $H\to0$ and $h=O(1)$. Use

~~~math
 K=\lceil dD^{10}\rceil,\qquad X=\frac{D^2}{L\sqrt h},\qquad
 \eta=\frac{2X}{3},\qquad t=zL/X .
~~~

Then $C=D+O(L)$, $\epsilon=O(D^{-7})$, $\ln X\sim2L$. Take $t$ supplied by the stronger version of (2). Divide through by $D$. The first term becomes $4z^2/(3\sqrt h)$ and the linear term is $O(z/Z)$. Hence $z$ is bounded.

For any prime $p$, $F_{1,p,1}=P_p\equiv P\bmod p$ by Frobenius. Therefore $R_{1,p,1}\ge\Omega_{1,p,1}\ge\ln p$, by taking the norm of $P_p(\alpha)$. Retain these indices, temporarily omitting a set of $o(Z^2)$ of them. The number $z$ stays bounded away from zero. Otherwise the primes $p\le B X$ with any fixed sufficiently large $B$ would already contradict (2), by the prime number theorem. More explicitly, the lower bound from these primes after division by $D$ is

~~~math
      \frac{1}{2\sqrt h}\int_0^B
          \big(2-z(2/3+y)\big)_+^2\,dy+o(1).
~~~

Indeed $X/\ln X\sim Z^2/(2\sqrt h)$ and $\ln p/L\to2$ uniformly when $p/X$ stays in compact subintervals of $(0,B]$. The contribution near zero is bounded by a constant times the relative length in the limit. Each omitted prime costs $O(Z^{-2})$ in this lower bound. These estimates are uniform for bounded $z$.

We can now take $B$ a fixed constant containing the support for all such $z$. Adding the quadratic term gives a lower bound $f_0(z)/\sqrt h+o(1)$ with

~~~math
           f_0(z)=\frac{4z^2}{3}+\frac{(2-2z/3)_+^3}{6z}.
~~~

This strictly convex function has unique minimum $3/2$ at $z=3/4$. Strict convexity follows also from the integral of squared positive parts together with the strictly convex quadratic. Thus the ordinary primes alone cost at least $3/(2\sqrt h)+o(1)$. If $h\to9/4$, then $z\to3/4$.

There is a consequence on the whole infinite list at that endpoint. For each fixed $\delta>0$,

~~~math
 \sum_{i\notin\{(1,p,1):\,p\ {\rm prime}\}}
 \frac{\big(R_i-(1+\delta)L\phi(q)
                         (a/2+3b/(4X))\big)_+^2}{D^2 a\phi(q)}
                                  \longrightarrow 0.                  \tag{6}
~~~

Indeed the threshold in (6) eventually dominates $t(\eta A_i+B_i)$ simultaneously, and the ordinary primes and quadratic term exhaust the right side of (2).

For (1), omit from the prime calculation just those primes whose triples belong to $\mathcal I$. There are $o(Z^2)$ by hypothesis. On $\mathcal I$,

~~~math
       \sum_{\mathcal I}\frac{[t(\eta A_i+B_i)]^2}{D^2 A_i}
           \ll \frac1{Z^2}\sum_{\mathcal I} a\phi(q)
              +\frac1{Z^2X^2}\sum_{\mathcal I}\frac{b^2}{a}\phi(q)
           =o(1).
~~~

By the triangle inequality in the weighted Euclidean norm we can therefore replace $(R_i-t(\eta A_i+B_i))_+$ by $R_i$ at cost $o(1)$ in the normalized sum of squares. This proves (1) even with $R_i$ in place of $\Omega_i$.

## A lower bound for arbitrary signed divisor tests

Keep $h=O(1)$, $K=\lceil dD^{10}\rceil$, and let $Q=\lfloor Z/L\rfloor$. Give $1\le l<K$ the probability $`\mathbb P_*(l)=|(v_0)_l|^2/A`$, with $`A=\|v_0\|^2`$. We verify $A>0$ below. Write $\mathbb E_0$ for ordinary periodic averaging, using a common period, and $`c_q(l)=\sum_{\mathop{\mathrm{ord}}\zeta=q}\zeta^l`$. Set $c=3/(2\sqrt h)$.

For **arbitrary real** $u_q$ and $T(l)=\sum_{q\le Q}u_qc_q(l)$ we have

~~~math
 \boxed{\displaystyle
  c\,(\mathbb E_0 T)^2
             \le \frac A D\,\mathbb E_*T^2+o(1)\mathbb E_0 T^2 .}      \tag{7}
~~~

Here $c-o(1)\le A/D\le1+o(1)$. This adds a lower estimate to the [previous upper estimate for squares](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#comparing-squares-of-divisor-tests). It will let us detect a deficit on **any** set of divisibility patterns.

Normalize $\sum_q\phi(q)u_q^2=\mathbb E_0T^2=1$ and take $u_1\ge0$ by changing the overall sign. Thus $\sum_q\phi(q)|u_q|\le Q$. Put $T^+=\sum_q |u_q|c_q$. Use the vectors at the ordinary primes with weights

~~~math
     w'_p=\frac{3L}{2D}\left(1-\frac{p}{2X}\right)_+,\qquad
     V=\sum_p w'_p\,v(P_p).
~~~

By the prime number theorem,

~~~math
 \begin{aligned}
 W'=\sum w'_p&\sim\frac{3X}{4D},
 &U'=\sum p w'_p&\sim\frac{X^2}{2D},
 \\ \sum (w'_p)^2&=\frac{3}{4\sqrt h}+o(1),
 &\frac2D\sum w'_p\ln p&=\frac{3}{\sqrt h}+o(1).
 \end{aligned}
~~~

The three integrals of $1-y/2$, $y(1-y/2)$ and $(1-y/2)^2$ on $[0,2]$ are $1,2/3,2/3$. The same calculation as (5) now gives

~~~math
    \|V\|^2\le C\sum(w'_p)^2+2HW'(U'+\epsilon W')
                          \le (c+o(1))D .
~~~

Further, $\langle v_0,V\rangle\le-\sum w'_p\ln p+H(U'+(1+2\epsilon)W')\le(-c+o(1))D$ by Frobenius. Taking $T=1$ in the argument that follows already shows $A\ge(c-o(1))D$. The other inequality for $A$ follows from the diagonal bound.

The vector $c_q v_0$ is exactly $v(F_{1,1,q})$ for $q>1$. Thus by (4) the additional terms in $\langle T^+v_0,V\rangle$ cost at most $QH(U'+(1+2\epsilon)W')=O(QL)=o(D)$. Consequently

~~~math
       0\le\|T^+v_0+u_1 V\|^2
                 \le \|T^+v_0\|^2-c D u_1^2+o(D).
~~~

This use of the absolute values is reversible to the required accuracy. For $q\ne r$ including one, (4) bounds $\langle c_qv_0,c_rv_0\rangle$ above by $2H(1+\epsilon)\phi(q)\phi(r)$. Hence

~~~math
       \|T^+v_0\|^2-\|Tv_0\|^2
                     \le 4H(1+\epsilon)Q^2=o(D).
~~~

Since $\mathbb E_0T=u_1$, this proves (7).

For later use, if $u_q\ge0$, the same off-diagonal argument gives the sharper upper bound

~~~math
            \|Tv_0\|^2\le (A+o(D))\mathbb E_0 T^2.                   \tag{8}
~~~

Indeed $c_qc_r$ is a nonnegative integer combination of $c_j$ with constant coefficient $`\mathbf1_{\{q=r\}}\phi(q)`$. This follows by multiplying the two lists of primitive roots, whose product multiplicities are constant over primitive roots of each given order. Pair each nonconstant summand with the energy by (4) at the center, and use $T(0)^2\le Q^2\mathbb E_0T^2$. With arbitrary signs splitting the two parts costs at most a factor two.

In particular

~~~math
         \sum_{2\le q\le Q}\frac{(\mathbb E_*c_q)^2}{\phi(q)}
                                    \le 1-c+o(1).                     \tag{9}
~~~

To see this, the positive parts of the expectations contribute $o(1)$ by (4) and $A\gg D$. Let $U$ be the sum on the left restricted to negative expectations and take $T=1+F$ where

~~~math
              F=\sum_{2\le q\le Q}
                       \frac{(-\mathbb E_*c_q)_+}{\phi(q)} c_q .
~~~

Then $`\mathbb E_*F=-U`$ and $`\mathbb E_*F^2\le(1+o(1))U`$ by (8). Cauchy–Schwarz implies $U=O(1)$. Apply (7) to $T$ to obtain $c\le(A/D)(1-U)+o(1)$, proving (9).

## Small prime exponents on the frequencies

Let $Y=Z^{o(1)}$ with $Y\ge2$. Under $`\mathbb P_*`$ record the entire vector of exponents $v_p(l)$ for primes $p\le Y$. The comparison law $\mathbb P_0$ makes them independent, with

~~~math
            \mathbb P_0(v_p\ge a)=p^{-a}\qquad(a\ge0).
~~~

It agrees with ordinary periodic averaging on tests of bounded valuations. Let $\delta_Y$ be total variation distance, the supremum of absolute probability differences over events in this vector. Then

~~~math
 \boxed{\displaystyle
        \frac{3}{2\sqrt h}+4\delta_Y^2\le 1+o(1).}                     \tag{10}
~~~

Also, uniformly in such events $\mathcal B$,

~~~math
                \mathbb P_*(\mathcal B)
                    \ge c\,\mathbb P_0(\mathcal B)^2-o(1).           \tag{11}
~~~

In particular the approach to $9/4$ forces **total variation convergence**, including all prime powers. This uses (7) and (9) at a growing set of rotation orders. The following approximation detail avoids an extra factor of $\ln\ln Z$ in the permitted log of $Y$.

First enlarge $Y$ if necessary so it tends to infinity. Truncate $v_p$ at $e_p=\lfloor\ln Y/\ln p\rfloor$. The probability of any change under $\mathbb P_0$ is at most $\sum_{p\le Y}p^{-e_p-1}=O(Y^{-1/2})$, by splitting at $\sqrt Y$. Under $`\mathbb P_*`$ the same estimate has an extra $O(YH(1+\epsilon)/A)=o(1)$. In fact $`m\mathbf1_{\{m\mid l\}}=\sum_{q\mid m}c_q(l)`$ and the nonconstant terms have expectations at most $2H(1+\epsilon)\phi(q)/A$ by (4).

Regard the truncated vector as a divisor of $\prod_{p\le Y}p^{e_p}$. For any indicator $f$ of this vector we construct a linear combination $T$ of $c_q$ for $q\le\sqrt Q$ such that

~~~math
             \mathbb E_0|T-f|^2+\mathbb E_*|T-f|^2=o(1),
                     \qquad \mathbb E_0 T^4=O(1).                     \tag{12}
~~~

Group the primes into bins $Y^{2^{-j-1}}<p\le Y^{2^{-j}}$ for $j\ge0$, and write $\widetilde v_p=\min(v_p,e_p)$. Set $V_j=\sum_{p\ {\rm in\ bin}\ j}\widetilde v_p$. Choose integers $s\to\infty$ slowly enough that

~~~math
            Y^{\sum_{j\ge0}(s+j)2^{-j}}=Y^{2s+2}\le \sqrt Q .
~~~

A bin is bad when $V_j>s+j$. Under $\mathbb P_0$ we have uniformly in $j$

~~~math
      \mathbb E_0\left[(3/2)^{V_j}
              \prod_{p\ {\rm in\ bin}\ j}(1+2\widetilde v_p)^4\right]\ll1.       \tag{13}
~~~

Indeed each local sum is $1+O(1/p)$ by the geometric law, even at $p=2$. The reciprocal prime sum in a bin is bounded by the prime number theorem and partial summation. Thus the probability of any bad bin is $O((2/3)^s)$.

Use divisor inversion to write $f=\sum_{m\mid l}u_m$, supported on divisors of the truncating product. Each coefficient is a signed sum of at most $2^{\omega(m)}$ indicator values, where $\omega$ counts distinct primes. Form $T$ by keeping just divisors for which the sum of the exponents in each bin $j$ is at most $s+j$. Each retained divisor is at most $\sqrt Q$, so $T$ is in the required span. On good inputs it is exact. More generally, sum first over the good bins in the inversion. This evaluates those coordinates at their actual values, leaving the same inversion of the restricted indicator on the bad bins only. Consequently

~~~math
              |T|\le\prod_{j\ {\rm bad}}
                             \ \prod_{p\ {\rm in\ bin}\ j}(1+2\widetilde v_p).
~~~

By independence of the bins under $\mathbb P_0$ and (13), the fourth moment is bounded by $\prod_j(1+O((2/3)^{s+j}))=1+o(1)$.

To control bad inputs under $`\mathbb P_*`$, let $G_j$ count divisors of $l$ supported on the $`j`$th bin, within the truncation, having total exponent exactly $s+j$. This is at least one on a bad bin, is in the span up to $\sqrt Q$, and is bounded by $\prod_{p\ {\rm in\ bin}\ j}(1+2\widetilde v_p)$ on $V_j\ge s+j$ and zero otherwise. Equation (13) yields $\mathbb E_0G_j^2\ll(2/3)^{s+j}$. The upper estimate following (8) transfers this bound to $`\mathbb E_*G_j^2`$. Hence the probability of any bad bin is $o(1)$ under either law. Also $T^2$ is in the span up to $Q$ by the product rule for Ramanujan sums, so the same upper estimate gives $`\mathbb E_*T^4\ll1`$. Cauchy–Schwarz on the bad inputs proves (12).

Finally use (7) and $A/D\le1+o(1)$ on $T$ to get (11). Applying (9) to the nonconstant coefficients of $T$ gives

~~~math
   |\mathbb E_*T-\mathbb E_0T|^2\le
                       (1-c+o(1))\mathop{\mathrm{Var}}_0(T).
~~~

By (12) the variance is at most $1/4+o(1)$ and the difference on the left agrees with the probability difference up to $o(1)$. This proves (10).

## Transfer to the original prime and to fixed powers

For $g$ as above, the [inverse theorem at the given prime](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit reducing to $x$ of degree at most $n/40$ and log measure at most $g$ once $g<u=(\ln2)/68$. Partition its conjugates by torsion quotients. Take $\alpha$ to be the product over one class. Transitivity gives classes of equal size $e$, and each class product is a root of unity times the $`e`$th power of one member. The class products are conjugate, pairwise distinct, and no two have torsion quotient. Their log measure is unchanged by this operation. The resulting $\alpha$ need not itself reduce to $x$.

Now $D\le\ln d\le\ln n$ and $D\to\infty$, so $h\le g(\ln n/\ln\ln n)^3$ by monotonicity. Thus both (1) and (10) apply with this larger scalar in place of $h$. The same applies to the [cutoff for the alternating sum](an-exact-central-binomial-bound-for-the-alternating-sum-on-one-multiplier.md#how-fast-the-threshold-for-equality-can-move) by using the minimizing ordinary word of length $k^2$ in that proof and replacing $n$ in the scalar by $k^2$.

If $g(\ln n/\ln\ln n)^3\to9/4$, we must have $D\sim\ln d\sim\ln n$ and $h\to9/4$. For each fixed $m$,

~~~math
 \frac{\ln|\mathop{\mathrm{disc}} P_m|-\ln|\mathop{\mathrm{disc}} P|}{d}
       =\sum_{\substack{q\mid m\\q>1}}\big(\Omega_{1,1,q}-\Lambda(q)\big)
       =o(D).
~~~

The identity follows by factoring each difference of $`m`$th powers, omitting equal indices and using $\ln\Phi_q(1)=\Lambda(q)$ for $q>1$, where $\Phi_q$ is cyclotomic and $\Lambda$ is the von Mangoldt function. The estimate follows from (1). This proves the assertion about every fixed power. The argument gives quantitative improvements when a discrepancy survives. It leaves open whether a discrepancy must survive, and does not establish a positive absolute lower bound on $g$.
