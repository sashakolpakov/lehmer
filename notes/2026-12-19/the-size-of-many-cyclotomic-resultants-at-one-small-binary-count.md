# The size of many cyclotomic resultants at one small binary count

The main estimate is a bound on a sum of squares. It controls the log resultants of a unit polynomial with many cyclotomic polynomials at once, including the ones whose orders share prime factors with our test strides. A sufficiently large value of this sum would improve the fourth-root growth exponent to $2/5$.

The [short relation theorem](a-short-relation-forces-growth-on-the-whole-word.md) uses a polynomial vanishing at the given unit. The polynomials tested here have only roots of unity. We combine many prime strides into a single polynomial, then compare it with a product of cyclotomic polynomials with independently chosen multiplicities. Repeating **both** sides keeps the estimate valid for long lists.

## The determinant estimate

Let $\alpha$ be a nontorsion algebraic unit, $P$ its minimal polynomial and $d$ its degree. Take any monic integer multiple $F$ of $P$ with nonzero constant term and **no cyclotomic factor**. Write $D=\deg F$ and $T_F(N)$ for the Euclidean volume of the first $N$ coefficient shifts of $F$. Let $E$ be any upper bound on $D+\ln T_F(N)$, and put

~~~math
       R=N/d,\qquad U=(N/E)^{1/3},\qquad L=\ln U.
~~~

Suppose $U$ sufficiently large. Use all primes $q\in[Q,4Q]$ for $Q=c_0 U^2 L$, with $c_0$ a sufficiently small absolute constant, and call this set $\mathcal Q$. Write $t=|\mathcal Q|\asymp U^2$, and let $P_q$ be the minimal polynomial of $\alpha^q$. For any monic product $B$ of cyclotomic polynomials put

~~~math
 c(B)=\ln|\mathop{\rm Res}(P,B)|,\qquad
 z(B)=\frac1t\sum_{q\in\mathcal Q}\ln|\mathop{\rm Res}(P_q,B)|.
~~~

All logarithms are natural, and all these log resultants are nonnegative by integrality.

**Theorem 1.** Write $\Phi_m$ for the cyclotomic polynomial of order $m$, and $\varphi(m)=\deg\Phi_m$. Let $I_m=1$ when at least half the test primes either do not divide $m$ or satisfy $\deg P_q=d$, and $I_m=0$ otherwise. For any finite set $\mathcal M$ of positive integers satisfying

~~~math
                    \sum_{m\in\mathcal M}\varphi(m)
                           \le c\,\frac{E\ln(2N)}{L^2}
~~~

one has the simultaneous bound

~~~math
     \boxed{\displaystyle
       \sum_{m\in\mathcal M}\frac{I_m c(\Phi_m)^2+z(\Phi_m)^2}{\varphi(m)}
                          \ll \frac{E\ln(2N)}{U^2} .}                 \tag{1}
~~~

We have $I_m=1$ automatically for $\ln m\le c_2 U^2 L$ with $c_2$ sufficiently small, or for units with no torsion quotients of distinct conjugates. The $z$ terms can always be retained. In particular in the powered sum one can use every $m\le c_1\sqrt{E\ln(2N)}/L$ at once. The same upper bound holds with denominator $m$. All constants are absolute.

For example, if either quadratic sum on the left is at least $\eta d\ln(2N)$ for a fixed $`\eta>0`$, then $E/d\gg_\eta U^2$. Using $U^3=R/(E/d)$ gives

~~~math
         \boxed{\displaystyle E\gg_\eta d\, R^{2/5} .}                \tag{2}
~~~

This is a conditional improvement over the [unconditional fourth-root estimate (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) of order $d R^{1/4}(\ln R)^{3/4}$. The required lower bound on a quadratic sum remains open.

**Theorem 2.** For every integer $1\le m\le c E/L$,

~~~math
   \boxed{\displaystyle
          z(T^m-1)\ll
               \frac{\sqrt{m E\ln(2+U E/(Lm))}}{U}.}                  \tag{3}
~~~

Here $T$ is the polynomial variable. This bounds the average of the log absolute norms of $\alpha^{qm}-1$ in the fields $\mathbb Q(\alpha^q)$. The same bound holds for

~~~math
       c(T^m-1)=\ln |N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^m-1)|
~~~

when at least half the primes in $\mathcal Q$ either do not divide $m$ or preserve the degree of $\alpha$. This includes every prime period $m$ in the range. At ordinary minima with $m\asymp d$ the [earlier sparse polynomial bound](../2026-12-18/a-uniform-resultant-bound-for-sparse-polynomials-at-slow-binary-multipliers.md#two-terms-give-a-nearly-quadratic-dependence-on-the-local-excess) gives a stronger estimate for this last norm. We compare both estimates below.

## Proof

### One polynomial for all the prime strides

Set $W=\lfloor N/(4Q)\rfloor\asymp U E/L$. The [disjoint block estimate](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives $D\ll E/L$ since $N/D\ge U^3$. For each $q$ take $V_q$ whose roots are the $`q`$th powers of the roots of $F$, with the **maximum** multiplicity in each fiber. They are monic integral polynomials. Put

~~~math
                   V=\mathop{\rm lcm}_{q\in\mathcal Q} V_q .
~~~

The [union degree and restriction estimates (2)–(3)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) give

~~~math
        \min\{N/Q,\deg V\}\ll \sqrt t\,E/L,\qquad
                        T_{V_q}(W-\deg V_q)\le T_F(N).
~~~

By the [prime counts in this interval](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides), for fixed $c_0$ and sufficiently large $U$ we have $t\asymp c_0 U^2$ with absolute implied constants. The ratio of the first upper bound to $N/Q$ is $O(c_0^{3/2})$. Thus choosing $c_0$ small enough gives $\deg V\le W/4$. This also ensures all degrees fit in the restriction estimate.

Write $t_W(G)=\ln T_G(W-\deg G)$ for a monic polynomial fitting this width, with $T_G(0)=1$. By the [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) applied successively to these least common multiples,

~~~math
                       t_W(V)\le\sum_q t_W(V_q)\le t E.                \tag{4}
~~~

Here all the discarded log resultants are nonnegative by integrality. The polynomial $V$ contains the product of all $P_q$ because their maximum root moduli are distinct and each is irreducible. It has no cyclotomic factors, since none of the original roots is torsion.

### A bound for general cyclotomic products

Take pairwise coprime nonconstant monic products $B_i$ of cyclotomic polynomials. Write $b_i=\deg B_i$ and choose any positive numbers $e_i$ such that

~~~math
     e_i\ge \ln T_{B_i}(W)+b_i,\qquad
     \sum_i b_i\le c E/L,\qquad \sum_i e_i\le C U^2 E .
~~~

We claim

~~~math
             \boxed{\displaystyle
                   \sum_i z(B_i)^2/e_i\ll_C E/U^2 .}                  \tag{5}
~~~

For any nonnegative integer multiplicities $a_i$ with $\sum_i a_i b_i\le W/2$, apply the shift volume inequality at width $W$ to $V$ and $`B=\prod_i B_i^{a_i}`$, which are coprime. The log resultant contains all the contributions from the $P_q$. Since the $B_i$ are pairwise coprime, apply that inequality again to build up their product. By (4) and [the finite Toeplitz power bound (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial),

~~~math
       t\sum_i a_i z(B_i)
           \le \ln|\mathop{\rm Res}(V,B)|
           \le t E+\sum_i t_W(B_i^{a_i})
           \le t E+\sum_i a_i^2 e_i .                                \tag{6}
~~~

Here constant inputs contribute zero. The same disjoint block estimate as above gives $e_i\gg b_i L$, since $W/b_i\gg U$.

Let $`Z^2=\sum_i z(B_i)^2/e_i`$, and assume $`Z>0`$. Choose

~~~math
                  a_i=\left\lceil
                         \frac{\sqrt{t E}\,z(B_i)}{Z e_i}
                       \right\rceil .
~~~

The total degree fits because

~~~math
   \sum_i a_i b_i
        \le \sum_i b_i+
                     \sqrt{t E}\left(\sum_i b_i^2/e_i\right)^{1/2}
         \ll c E/L+\sqrt c\, U E/L\le W/2
~~~

for small enough fixed $c$. Also $`\sum_i a_i^2 e_i\le 2t E+2\sum_i e_i\ll_C t E`$. Equation (6) now gives $`t\sqrt{t E}\, Z\ll_C t E`$, proving (5).

### Repeating both sides for a list of orders

We prove the $z$ part of (1) first. We can take the degree constant in its hypothesis to be twice the one for the final result, by choosing $c$ small enough. Put $r=N^2$, $b_m=\varphi(m)$ and $`e_m=b_m\ln(2N)`$. At the enlarged width $rW$ we have

~~~math
           t_{rW}(V^r)\le r^2(t_W(V)+\deg V/2)\ll r^2 t E .           \tag{7}
~~~

For the first step use [the Toeplitz comparison (7) and the lower bound following (8)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#upper-and-lower-determinant-estimates). Explicitly take $k=W-\deg V$ and form the density of mass $k$ used there. With $f=\ln |V|$ on the circle, the proof gives

~~~math
           f\le A+\mathcal V*\rho,\qquad
           \ln T_V(k)\ge k A+\tfrac12\mathcal E(\rho)-\deg V/2,
~~~

where $\mathcal V(x)=-\ln|2\sin\pi x|$ and $`\mathcal E(\rho)=\int\rho(\mathcal V*\rho)`$. In its upper bound use symbol $e^{2rf}$ at size $rk$. The log volume is at most $r^2(k A+\mathcal E(\rho)/2)$, as claimed. One can make both bounds before removing the smoothing as in the reference. The second step uses (4) and $\deg V\le W/4\ll t E$.

For each $m\in\mathcal M$ we have

~~~math
                     \ln T_{\Phi_m}(rW)+b_m\ll e_m .
~~~

Indeed the [embedding estimate](the-determinant-at-the-onset-of-many-signed-ratios.md#the-two-volume-bounds) gives $`\ln T_{\Phi_m}(rW)\le(b_m/2)\ln(rW+b_m)`$. The rows of powers have norm $\sqrt{rW+b_m}$ and the absolute discriminant is a positive integer. Here $W\le N$ and $b_m\ll N\ln(2N)$.

Now put $`Z^2=\sum_{m\in\mathcal M}z(\Phi_m)^2/e_m`$. Assuming $`Z>0`$, take

~~~math
         a_m=\left\lceil
                   \frac{r\sqrt{t E}\,z(\Phi_m)}{Z e_m}
              \right\rceil .
~~~

As before,

~~~math
     \sum_m a_m b_m
        \le \sum_m b_m+
            r\sqrt{t E}\left(\sum_m b_m/\ln(2N)\right)^{1/2}
        \le rW/2
~~~

since the first term is $O(N\ln(2N))$ and the second is $`O(\sqrt c\, r U E/L)`$. Also $\sum_m a_m^2 e_m\le 2r^2t E+2\sum_m e_m\ll r^2t E$. Comparing $V^r$ with $`\prod_m\Phi_m^{a_m}`$ exactly as in (6) gives

~~~math
            r^2 t\sqrt{t E}\, Z
               \le rt\sum_m a_m z(\Phi_m)
               \ll r^2t E+\sum_m a_m^2 e_m\ll r^2t E.
~~~

Thus $Z^2\ll E/t$, as needed. The extra factor $r$ in the available width allows the rounded weights even when the sum of the original degrees is large.

### Passing to the original unit at every order

Write $z_q(B)=\ln|\mathop{\rm Res}(P_q,B)|$ so $z$ is their mean. If $q\nmid m$ the $`q`$th power permutes the roots of $B=\Phi_m$, and also those of $B=T^m-1$. For each root $y$ of $P_q$ we have $\prod_{x^q=y}B(x)=\pm B(y)$ by factoring over the roots of $B$. The preimages over all $y$ include the roots of $P$ once each. The remaining preimages are a Galois-stable set of algebraic integers and their $B$ values multiply to a nonzero integer. Thus $z_q(B)\ge c(B)$, regardless of the degree of $P_q$.

If $q\mid m$ and $\deg P_q=d$, the same conclusion for $T^m-1$ follows from divisibility of $\alpha^{qm}-1$ by $\alpha^m-1$ in the same field. For the cyclotomic polynomial, use instead $`\Phi_m(T)\mid\Phi_{m/q}(T^q)`$, giving $`c(\Phi_m)\le z_q(\Phi_{m/q})`$ by degree preservation.

Thus at each $m$ with $I_m=1$,

~~~math
      c(\Phi_m)\le2z(\Phi_m)+2 Y_m,\qquad
      Y_m=\frac1t\sum_{\substack{q\in\mathcal Q\\q\mid m}}
                                    z_q(\Phi_{m/q}).
~~~

Let $\mathcal M'$ consist of the indices $m/q$ occurring here. Since $\varphi(qa)\ge(q-1)\varphi(a)$, its total degree is at most $t/(Q-1)$ times the original degree sum. This factor is $O(1/L)$. By Cauchy–Schwarz, nonnegativity and the bound already proved,

~~~math
 \begin{aligned}
    \sum_{m\in\mathcal M}\frac{I_m Y_m^2}{\varphi(m)}
       &\le\frac1{t(Q-1)}
           \sum_{a\in\mathcal M'}\frac{\sum_{q\in\mathcal Q}z_q(\Phi_a)^2}
                                           {\varphi(a)}
       \\ &\le \frac{t}{Q-1}\sum_{a\in\mathcal M'}
                             \frac{z(\Phi_a)^2}{\varphi(a)}
       \ll \frac{E\ln(2N)}{U^2}.
 \end{aligned}
~~~

This proves (1). At most $\ln m/\ln Q$ test primes divide $m$, proving the automatic range. For (3) use the one-input bound (5) and split the shifts of $T^m-1$ into orthogonal classes modulo $m$. A class of $r$ consecutive differences has squared volume $r+1$ by its maximal minors. Thus

~~~math
          \ln T_{T^m-1}(W)\le\tfrac m2\ln(2+W/m).
~~~

Take $e=m(1+\ln(2+W/m))$. This is $O(E)$ since $m\le c E/L$, $W\asymp U E/L$, and the expression increases with $m$. For the original norm use the comparison at each allowed prime as above.

## The size of the excess at ordinary minima

At width $n=2^j$ let $\alpha$ minimize the log number $S$ of distinct binary sums among nontorsion units. The [finite lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives such a unit at any minimizing pair in the corresponding prime experiment for sufficiently large $j$. Write $s=S/n$ and take the full gcd $G$ of the greatest-rank minimizing relation lattice at threshold $\ln\sqrt2$. Put

~~~math
                 h=\ln M(G),\qquad X=S-nh .
~~~

Suppose $s$ and $X/S$ sufficiently small. The [full gcd estimate (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $0\lt X$, $\deg G\ll X$ and $\ln T_G(n)-nh\ll X$. On deleting the cyclotomic factors of $G$ we obtain $F$, with

~~~math
               \deg F+\ln T_F(n)-nh\ll X .
~~~

This is the [cyclotomic removal (2)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#removing-the-cyclotomic-factors). Its proof needs only the bounds just stated for $G$, minimality and small $X/S$. The additional upper bound on $X$ by a later decrease in that reference is automatic by [the two-block estimate (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width).

At $N=\lceil X/s\rceil\le n$, monotonicity of the shift excess and $h\le s$ allow $E=C_2 X$ for a large absolute $C_2$, so that $U\asymp s^{-1/3}$ and $L\asymp\ln(1/s)$. Indeed $X\gg1$ since $\deg G\ge d$. For every $\mathcal M$ as in (1), and including the $c$ terms only where permitted, we obtain

~~~math
     \boxed{\displaystyle
       \sum_{m\in\mathcal M}\frac{I_m c(\Phi_m)^2+z(\Phi_m)^2}{\varphi(m)}
                         \ll X s^{2/3}\ln(2X/s).}                     \tag{8}
~~~

In particular a quadratic sum at least $\eta d\ln(2X/s)$ would give $X\gg_\eta d s^{-2/3}$. This would improve on the [fourth-root estimate (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) of order $d s^{-1/3}\ln(1/s)$. The two-block estimate would charge this larger amount to $2S-\ln|A_{2n}(\alpha)|$, where $A_{2n}(\alpha)$ denotes the corresponding set of binary sums at twice the length. These implications use a lower bound for a sum of squares which is still missing.

### Comparison at a prime period comparable with the degree

Here is why a large **single** norm at a prime $m\asymp d$ cannot supply a similar hypothesis. Write

~~~math
        H=\ln M(P)\le h\le s,\qquad
        K=\frac{X}{d U L},\qquad K\gg1.
~~~

The last bound follows from the fourth-root estimate. Thus $m\le c E/L$ eventually and (3) gives

~~~math
       \frac{z(T^m-1)}d\ll
              \sqrt{\frac{K L}{U}\ln(2+K U^2)} .
~~~

In particular at $K\asymp1$ this is $O(L/\sqrt U)$. At most one test prime divides $m$, so the same holds for $c(T^m-1)/d$ by (3). For the latter the [sparse binomial estimate (5)](../2026-12-18/a-uniform-resultant-bound-for-sparse-polynomials-at-slow-binary-multipliers.md#two-terms-give-a-nearly-quadratic-dependence-on-the-local-excess) is stronger. At $v=m H/d\ll s\asymp U^{-3}$ it gives

~~~math
      \frac{c(T^m-1)}d\ll\sqrt v\,\ln^{5/2}(e/v)
                              \ll\frac{L^{5/2}}{U^{3/2}} .
~~~

This also holds uniformly for all $1\le m\le d$ by monotonicity at small $v$, without any prime condition or smallness assumption on $X/S$. Consequently a lower bound $\eta d$ for this unpowered log norm with fixed $`\eta>0`$ is impossible as $s\to0$.

For the powered norm at a test prime $q$, the absolute logarithmic height of $(\alpha^q)^m$ is $q v\ll L/U$. Applied directly at $\alpha^q$, that same sparse binomial estimate gives

~~~math
     \frac{z_q(T^m-1)}d
          \ll \frac{\deg P_q}{d}\sqrt{qv}\,\ln^{5/2}(e/(qv))
          \ll \frac{L^3}{\sqrt U}.
~~~

Thus when $K\asymp1$ the averaged estimate from (3) saves two logarithmic factors over that direct substitution in the earlier inequality (5). At these particular periods we can recover the same order even pointwise by keeping the degree in the proof of that inequality, as follows.

For every $a\ge1$, the degree $D_a=\deg(\alpha^a)$ is at least the number $r$ of classes of conjugates modulo roots of unity. The [product of the members of one class](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree) is a nontorsion unit of degree $r$ and log measure $H$. The [degree bound (8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) therefore implies $r\gg U^4$ for $H\le s$ sufficiently small. In fact $H\gg1/\ln^3(2r)$.

Take $\beta=\alpha^a$, with absolute logarithmic height $w=aH/d$, and $`0<\epsilon<1/2`$. In the [discriminant calculation for (5)](../2026-12-18/a-uniform-resultant-bound-for-sparse-polynomials-at-slow-binary-multipliers.md#two-terms-give-a-nearly-quadratic-dependence-on-the-local-excess), keep the dimension $D_a$ and use $\rho=1-\epsilon$. It gives

~~~math
  \frac{\ln|N_{\mathbb Q(\beta)/\mathbb Q}(\beta-1)|}{D_a}
     \le w-\tfrac12\ln\rho+
           \sqrt{\left(2w-\tfrac12\ln\rho+
                      \frac{\ln(1/\epsilon)}{D_a}\right)\ln(1/\epsilon)} .
~~~

Indeed the discriminant estimate there bounds the sum of the squared folded moments weighted by $\rho^j/j$ by the first parenthesis under the radical. Apply Cauchy–Schwarz to the smoothed logarithm with these same weights. At $a=qm$ take $\epsilon=U^{-1}$. Since $w\ll L/U$ this yields $z_q(T^m-1)/d\ll L/\sqrt U$ using the invariance of the conjugate mean under field extension. At $a=m$ take $\epsilon=U^{-3}$ for $c(T^m-1)/d\ll\sqrt L/U^{3/2}$. These comparisons explain why the new growth implication uses the quadratic sum.

## A bound in terms of the measure alone

Let $P$ be the minimal polynomial of any nontorsion unit with $`H=\ln M(P)>0`$ sufficiently small. Write $J=\ln d$ and for a small absolute $c_3$ put

~~~math
      k=\left\lfloor c_3\sqrt d\,\frac{J}{\ln J}\right\rfloor,
       \qquad
      \mathcal R(P)=\sum_{m\le k}
          \frac{\ln^2|\mathop{\rm Res}(P,\Phi_m)|}{\varphi(m)} .
~~~

Then

~~~math
 \boxed{\displaystyle
          H\gg\min\left\{J^{-3/2},
                     \ \left(\frac{\mathcal R(P)}{d J^2}\right)^{3/2}
                     \right\}.}                                      \tag{9}
~~~

If all powers preserve degree, the second entry alone is a lower bound up to an absolute factor. In either case a lower bound $\mathcal R(P)\gg d\ln d$ would give $H\gg J^{-3/2}$.

The degree tends to infinity as $H$ tends to zero by finiteness in bounded degree and measure. By the [degree lower bound (8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs), $H\gg(\ln J/J)^3$. Take

~~~math
              F=P,\qquad N=\lceil d J/H\rceil,\qquad E=10d J .
~~~

Here $\ln N=J+O(\ln J)$. The [embedding estimate](the-determinant-at-the-onset-of-many-signed-ratios.md#the-two-volume-bounds) gives

~~~math
                d+\ln T_P(N)
                       \le d+(N+d-1)H+\tfrac d2\ln(N+d)\le E .
~~~

Thus $U\asymp H^{-1/3}$ and $L\ll\ln J$, so that $k^2\le c E\ln(2N)/L^2$ for small enough $c_3$. If all powers preserve degree, the $c$ terms in (1) are available without further restrictions. Otherwise for (9) it suffices to treat $H\le J^{-3/2}$, giving $U\gg\sqrt J$, hence $\ln k\le c_2 U^2 L$ eventually. In both cases (1) gives $\mathcal R(P)\ll d J^2 H^{2/3}$ in the required range.

For instance at $H\ll(\ln J/J)^3$ we get $\mathcal R(P)\ll d(\ln J)^2$. The distinction from a separate estimate for each period matters. Even for the smaller sum with denominator $m$ through $\sqrt d$, applying the binomial estimate separately via $c(\Phi_m)\le c(T^m-1)$ and summing its squares divided by $m$ only gives $O(d^{3/2} H J^5)$. These estimates leave open how large the sum must be.

### More prime strides when there are no extra factors

For a somewhat shorter list one can improve the conditional conclusion of (9). Take

~~~math
       k_*=\left\lfloor c_4\sqrt{\frac{d J}{\ln J}}\right\rfloor,\qquad
       \mathcal R_*(P)=\sum_{m\le k_*}
                 \frac{\ln^2|\mathop{\rm Res}(P,\Phi_m)|}{\varphi(m)}
~~~

with $c_4$ sufficiently small. Then

~~~math
 \boxed{\displaystyle
       H\gg\min\left\{\frac{\ln J}{J},
               \ \frac{\mathcal R_*(P)^2}{d^2 J^3\ln J}\right\}.}        \tag{10}
~~~

In particular $`\mathcal R_*(P)\gg d\ln d`$ would give $H\gg1/(J\ln J)$.

Indeed suppose $H\le c_5(\ln J)/J$ for sufficiently small fixed $c_5$. Keep $F=P$, $N$ and $E$ as in (9). Now use

~~~math
     R=N/d\asymp J/H,\quad Q=c_6\sqrt{R\ln R},\qquad
     W=\lfloor N/(4Q)\rfloor
~~~

and define $\mathcal Q,t,V,z$ afresh with this choice. Since $H\gg(\ln J/J)^3$, we have $\ln R\asymp\ln J$. With $c_6$ fixed and sufficiently small, the prime counts give

~~~math
           t\asymp \sqrt{J/(H\ln J)},\qquad
           \deg V=\sum_{q\in\mathcal Q}\deg P_q\le d t\le W/4 .
~~~

Indeed the ratio $d t/W$ is $O(c_6^2)$, and here every $V_q$ equals $P_q$. Thus (4) holds by restriction to each stride, without having to estimate the degree of a union with extra factors. Choose $c_5$ small after fixing $c_6$. Then $t\ge10J/\ln J$ for large $J$. Since $\ln Q\ge(\ln J)/2$ eventually, at most half the test primes can divide any single order through $`k_*`$. Hence $`c(\Phi_m)\le2z(\Phi_m)`$ there.

For completeness, the argument for (7) still works since $W\asymp d t\ll t E$. With $b_m=\varphi(m)$ and $`e_m=b_m\ln(2N)`$ as before we have

~~~math
      \sum_{m\le k_*} b_m\le k_*^2\ll c_4^2 d t,\qquad
      \sum_{m\le k_*} e_m\ll t E .
~~~

Thus in the rounded degree bound after (7) the second term is $O(c_4 r d t)$ by $E\asymp d\ln(2N)$ and the first is $O(c_4^2 d t)$. They fit for sufficiently small $c_4$. This proves

~~~math
              \mathcal R_*(P)\ll E\ln(2N)/t
                         \ll d J^{3/2}\sqrt{H\ln J},
~~~

as required for (10). The estimates give no positive lower bound for $`\mathcal R_*(P)`$.
