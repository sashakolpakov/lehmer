# Derivative growth from the first reading at the original multiplier

Let $p$ be a sufficiently large prime, $n=\lceil\log_2p\rceil$, $x\ne0$ modulo $p$ and $z$ any integer representative. Use all binary polynomials $W$ of degree below $n$. At depth $t$ compare two counts.

* The Hasse reading takes $W(z+V)$ modulo $(p,V^t)$.
* The joint reading takes $W(z+V)$ modulo $(p,V)^t$. This reads the coefficient at $V^i$ modulo $p^{t-i}$ for $0\le i<t$.

Let $h_t$ and $s_t$ be the respective log counts divided by $n\ln2$. Both start at zero and reach one by $t=n$. Write

~~~math
      a=h_1=s_1,\qquad R=\ln n,\qquad
      D_{\rm H}=\sum_{t\ge1}(1-h_t),\qquad
      D_{\rm J}=\sum_{t\ge1}(1-s_t).
~~~

Thus $a$ is the ordinary log support of subset sums of $1,x,\ldots,x^{n-1}$ divided by $n\ln2$. The two sums are the derivatives at one of the generating polynomials of the increments.

## Bounds with no choice of a new multiplier

**Theorem.** At this same $x$ for all $t\ge1$,

~~~math
      \boxed{\begin{aligned}
         s_t&\gg \min(1,ta,t^2a/R),
         \\ h_t&\gg \min(1,ta,t^2a/R,t/R),
         \\ D_{\rm J}&\ll 1/a+\sqrt{R/a},
         \\ D_{\rm J}&\le D_{\rm H}\le D_{\rm J}+O(R).
      \end{aligned}}                                                     \tag{1}
~~~

The lower estimates can always be combined with $s_t\ge h_t\ge a$. In particular for $t\ge\ln n$ both counts have normalized logarithm at least $c\min(1,ta)$, even when $a$ is unknown. When $a\ln n\le1$, both endpoint derivatives are $O(1/a)$. There are no exceptional primes and even the order condition on $x$ is unnecessary.

For a comparison between any two depths $u\le t$, see (8) and (10) below.

There is an individual comparison of the whole Hasse partition with an integer polynomial. For an irreducible monic integer polynomial $P$ let $b_t(P)$ be the log count of remainders of the words modulo $P^t$ over the integers divided by $n\ln2$. Use a formal empty choice with $b_t=1$ for $t>0$, and put $b_t=0$ for $t\le0$ in both cases. There is one choice, possibly empty, such that

~~~math
        b_{t-\lceil C R\rceil}\le h_t\le s_t\le b_t
                             \qquad(t\ge1).                             \tag{2}
~~~

The comparisons hold at the level of the equality relations themselves. With a suitable choice the total difference between $b_t$ and $s_t$ is $O(\sqrt R)$. If $x$ has order at least $n$, a nonempty choice below will always be the polynomial of a nontorsion unit.

## Exact comparison of binary word differences

For nonzero $Z=W-W'$ let $r(Z)$ be the multiplicity at $x$ of its reduction, and $\nu(Z)$ its order at $\mathfrak m=(p,X-z)$. Then $r(Z)\ge\nu(Z)$ and both orders add on products of monic polynomials. For the latter assertion use the lowest homogeneous part in $p,X-z$ over $\mathbb F_p$. Remove an initial monomial and choose the sign to give a monic polynomial with constant coefficient $\pm1$. These operations preserve the orders. Call a monic irreducible factor marked if it vanishes at $x$ modulo $p$.

Take a sufficiently small absolute $\delta>0$. Among all monic irreducible unit polynomials marked at $x$, there is at most one with

~~~math
             d=\deg P\le\delta n/R,\qquad H=\ln M(P)\le\delta .        \tag{3}
~~~

Indeed the discriminant of one such polynomial, or the product of two different ones taken as a single polynomial, has absolute value at most $D^D\exp(2(D-1)H')$ for total degree $D$ and total log measure $H'$, by Hadamard on the Vandermonde rows. This is less than $p$ for small $\delta$. It is nonzero but divisible by $p$ in the two-polynomial case. The same bound for one polynomial shows that its marked root is simple. For order at least $n$, a cyclotomic candidate would have conductor at most $2n^2<p$ by $\varphi(k)\ge\sqrt{k/2}$ and hence conductor equal to the order of $x$. Its degree would then be $\gg n/\ln\ln n$ by the [totient argument after (5)](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#a-slope-condition-and-the-polynomial-it-supplies), contradicting (3).

Use this candidate $P$ if it exists. For any other marked factor $Q$ of degree $d_Q$ in $Z$, put $H_Q=\ln M(Q)$ and $e_Q=r(Q)$. The discriminant has valuation at least $e_Q-1$ at $p$. Indeed the Sylvester matrix of $Q,Q'$ loses at least this rank modulo $p$ by the common factor $(X-x)^{e_Q-1}$, so its determinant is divisible by $p^{e_Q-1}$. As $Q$ fails (3),

~~~math
       e_Q \le 1+\frac{d_Q\ln n+2d_QH_Q}{\ln p}
                       \ll d_Q R/n+H_Q .
~~~

Sum with the multiplicities in $Z$, using $\deg Z<n$ and $\ln M(Z)\le\frac12\ln n$ by Parseval and Jensen. Writing $`j=\mathop{\mathrm{ord}}_P Z`$, or $j=0$ for the empty choice, gives

~~~math
                      j\le\nu(Z)\le r(Z)\le j+CR .                     \tag{4}
~~~

This proves (2), including the case when there are no small marked polynomials. In particular $h_t\ge s_{t-\lceil CR\rceil}$ with the zero extension on the left of depth one. Summing proves the last line of (1).

## A multiplicative comparison for the joint reading

Suppose (3) supplies $P$. Put $D_P=\sum_{t\ge1}(1-b_t(P))$. Then

~~~math
    \boxed{\displaystyle
       b_{\lceil t/(1+\theta)\rceil}(P)\le s_t\le b_t(P),\qquad
       D_P\le D_{\rm J}\le(1+\theta)D_P,\qquad
                       \theta=C_1dR/n.}                              \tag{5}
~~~

In particular the ordinary partition agrees exactly with evaluation at a root of $P$.

To see this, write $Z=P^j B$ with $P\nmid B$. Since $\nu(P)=1$, the difference $\nu(Z)-j$ equals $\nu(B)$. The product rule for the $j$-th Hasse derivative gives $Z^{[j]}\equiv(P')^j B\bmod P$. Thus

~~~math
     p^{\nu(B)}\ \mid\ \mathrm{Res}(P,B)
                       \mid\ \mathrm{Res}(P,Z^{[j]})\ne0.
~~~

The first divisibility follows by reducing the multiplication-by-$`B`$ matrix on $\mathbb Z[X]/(P)$ at the simple $p$-adic root lifting $x$. Indeed the root lifts uniquely one digit at a time since $P'(x)\ne0\bmod p$. The value of $B$ there is divisible by $p^{\nu(B)}$, and the determinant includes this factor over $\mathbb Z_p$. For the second divisibility use the congruence modulo $P$ and multiplicativity of the norm.

Evaluation of the derivative at the $d$ complex roots gives

~~~math
                  (\nu(Z)-j)\ln p\le (j+1)dR+nH.
~~~

For $j=0$ the right side is below $\ln p$. If $j\ge1$ and $\nu(Z)>j$, absorb $nH$ on the left by integrality. Hence $\nu(Z)\le(1+\theta)j$, proving the count comparison in (5). If a random integer $K$ has mass $b_{k+1}-b_k$ at $k\ge0$, then $D_P=\mathbb E K$ and the upper bound on $D_{\rm J}$ is $\mathbb E\lfloor(1+\theta)K\rfloor\le(1+\theta)D_P$.

The [native repeated-root estimates (1)–(2)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md) give

~~~math
    b_t(P)\gg\min(1,tH+t^2d/n),\qquad
       D_P\ll \min(1/H,\sqrt{n/d}),                                   \tag{6}
~~~

including $H=0$ by the convention $1/0=\infty$. Thus (5) gives $D_{\rm J}-D_P\ll R\sqrt{d/n}\ll\sqrt R$. The [norm packing upper bound (11)](when-the-abel-limit-commutes-with-growing-prime-size.md#a-first-derivative-with-two-sided-bounds) yields

~~~math
              s_u\le b_u(P)\le \frac{uH}{\ln2}+Cdu^2 R/n
                                      \qquad(1\le u\le n).             \tag{7}
~~~

The packing argument only uses that $P$ is monic irreducible with nonzero discriminant.

For $1\le u\le t\le n$ write $v=t/u$. Since $\theta$ is bounded, (5)–(7) imply

~~~math
                  s_t\gg\min(1,v s_u,v^2s_u/R).                       \tag{8}
~~~

Indeed either $uH$ or $du^2R/n$ is at least an absolute constant times $s_u$. Also $a\ll H+dR/n$, so $D_{\rm J}\ll1/a+\sqrt{R/a}$ by (5)–(6).

## When there is no candidate

For the joint reading we prove in this case

~~~math
                   s_t\gg\min(1,t^2/R),\qquad
                   D_{\rm J}\ll\sqrt R .                              \tag{9}
~~~

The second estimate gives the asserted total error for the empty choice in (2). The first implies (8) since $s_u\le1$.

For $1\le t\le n$ let $\lambda$ be the minimum of log covolume divided by rank over nonzero integer sublattices of the joint kernel at depth $t$. Assume $\lambda<R$. The [slope construction through (7)](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#the-minimum-slope-at-one-root) gives a primitive polynomial $F$ of degree below $n$, with nonzero constant term, and

~~~math
     \ln M(F)\le\lambda,\quad t\le\nu(F)+O(\sqrt\lambda),\quad
              S=\sum_i d_i b_i^2\ll n\lambda .
~~~

Here the primitive irreducible factors have degrees $d_i$ and multiplicities $b_i$. The construction uses the joint congruence and the quadratic multiplicity estimate, independently of order. All leading coefficients are prime to $p$ since $M(F)\le e^\lambda<n$. The [confluent discriminant estimate before (6)](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#a-discriminant-estimate-including-repeated-factors) before its cyclotomic exclusion gives, with $e_i$ the joint orders of the factors,

~~~math
       \nu(F)^2-\sum_i b_i^2 e_i
                \le (S R+2n\ln M(F))/\ln p\ll \lambda R .
~~~

Every marked factor either has log measure above $\delta$ or has degree above $\delta n/R$. Indeed an irreducible with log measure at most $\delta$ and nonzero constant coefficient is a unit polynomial up to sign. Hence $b_i\ll\lambda+\sqrt{\lambda R}\ll\sqrt{\lambda R}$ for $e_i>0$ by the measure bound or the bound on $S$. It follows that $\nu(F)^2\ll\nu(F)\sqrt{\lambda R}+\lambda R$, and therefore

~~~math
                         \lambda\gg \min(R,t^2/R).
~~~

The same statement is immediate if $\lambda\ge R$. By [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $s_t\gg\min(1,\lambda)$. In fact any lattice of rank $k$ costs at least $(n-k)\ln\sqrt2+k\lambda$ at the binary threshold. For the sum use $1-s_t\ll\exp(-c\exp(2\lambda))$ from the Gaussian estimate in the slope argument. The terms with $t\le R$ sum to $O(\sqrt R)$ by integral comparison after scaling by $\sqrt R$. For $R<t\le n$ the sum is $o(1)$. This proves (9).

For a scalar form of (8), the [lift comparison](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#a-single-lift-at-every-depth) gives log counts at all depths within $O(\ln n)$ of the joint log counts for a proportion $1-o(1)$ of the $p^2$ integer lifts of $x$ in $[1,p^3)$. The individual and summed errors there hold for any $x\ne0$. At the ordinary reading there is no error. For multipliers of order at least $n$ the log counts are $\gg n(\ln\ln n/\ln n)^3$ already at the first reading by the [all-prime bound (3)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md), so the relative errors are $o(1)$ uniformly in depth.

## The lower bound for Hasse readings

We show for $v=t/u$ that

~~~math
           h_t\gg\min(1,t/R,v s_u,v^2 s_u/R)
                                \qquad(1\le u\le t\le n).             \tag{10}
~~~

This gives the Hasse bound of (1) at $u=1$. We may assume $b=h_t$ is sufficiently small. Use the minimizing lattice for the Hasse kernel at threshold $\ln\sqrt2$, of cost $O(nb)$ by binary comparison. The [shift and saturation argument (6)–(7)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#capturing-every-relevant-minimizing-lattice) gives a monic gcd $G$ with unit constant term and

~~~math
        r(G)\ge t,\qquad
        \deg G+D_G(4n)\ll nb,\qquad \ln M(G)\ll b ,
~~~

where $D_G(w)$ is the log covolume of the first $w$ shifts. This part of the argument only requires a local ideal. The saturation index of the lattice generated by translates in width $5n$ is below $p$, so the gcd still belongs to the Hasse kernel.

Put $`j=\mathop{\mathrm{ord}}_P G`$, zero in the empty case. The [weighted multiplicity estimate (6)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) gives $\deg G\ll nb/\ln(1/b)$ and, for a nonempty choice, $dj^2\ll nb/\ln(1/b)$. Apply the discriminant estimate of (4) to each marked factor of $G$ other than $P$, now using the smaller bounds for the degree and log measure of $G$. This gives

~~~math
             t\le r(G)\le j+C b\big(1+R/\ln(1/b)\big).                \tag{11}
~~~

Thus either $b\gg t/R$, or $j\ge t/2$ with a nonempty choice. In the latter case $jH\ll b$ and $dj^2/n\ll b$. Substitution into (7) gives $s_u\ll b(v^{-1}+R v^{-2})$ and proves (10). For $t\ge n$ both readings are injective, so the lower bounds continue to hold. This finishes (1).

## The logarithmic gain at intermediate depths

For $w>0$ let $\psi(w)=w\ln(1+1/w)$. This is increasing and comparable to $\min(1,w(1+\ln^+(1/w)))$. At the original multiplier, take any $1\le u\le t$ and $v=t/u$. Then

~~~math
   \boxed{\begin{aligned}
       s_t &\gg \min(vs_u,\psi(v^2s_u/R)),
       \\ h_t &\gg \min(vs_u,\psi(v^2s_u/R),\psi(t/R)).
   \end{aligned}}                                                     \tag{12}
~~~

For $u=1$ these inequalities imply the pointwise lower bounds in (1) since $\psi(w)\gg\min(1,w)$. The term $\psi(v^2s_u/R)$ can be relevant even for Hasse readings when $vs_u$ and $t/R$ are both small.

To prove (12) for $s_t$ when (3) has a candidate, use the full [quadratic estimate (1)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md). It gives

~~~math
                       b_t(P)\gg\min(1,tH+\psi(t^2d/n)).
~~~

Use (5) and (7) as in (8), noting that multiplication of the argument of $\psi$ by a fixed positive constant changes its value by at most a fixed factor.

Without a candidate take $b=s_t$ small, and use the low-cost gcd argument of (11) now in the joint kernel. It gives $\nu(G)\ge t$, log measure $O(b)$ and $S\ll nb/\ln(1/b)$ by the same weighted multiplicity estimate. Each marked factor has degree above $\delta n/R$ since $b$ is small, so its multiplicity is $O(\sqrt{bR/\ln(1/b)})$. The confluent discriminant bound used in (9) gives

~~~math
                    t^2\le\nu(G)^2\ll bR/\ln(1/b).
~~~

Here the degree times log measure term divided by $\ln p$ is $O(b^2/\ln(1/b))$ and the linear term in $\nu(G)$ is absorbed by completing the square. Thus $b\gg\psi(t^2/R)$, which implies the first line of (12).

For the Hasse estimate return to (11). Since the first bit gives $b\ge1/n$, we have $\ln(1/b)\le R$, so the $1$ in the parentheses is at most the second term. If $j<t/2$ then $b\gg\psi(t/R)$. Otherwise (7) gives $s_u\ll b/v+Rb/(v^2\ln(1/b))$. Either the first term dominates and $b\gg vs_u$, or $b\gg\psi(v^2s_u/R)$. In both inversions we use the elementary implication $w\ll b/\ln(1/b)\Rightarrow b\gg\psi(w)$ for small $b$, by monotonicity and substitution.

## When a large endpoint derivative forces exact agreement

If $D_{\rm J}>C_0\sqrt R$ for a sufficiently large absolute $C_0$, there is necessarily a nonempty choice of $P$ in (3), by (9). Equations (5) and (6) force

~~~math
                  d\ll n/D_{\rm J}^2,\qquad H\ll 1/D_{\rm J}.
~~~

The binary partitions by the two readings and by remainders modulo $P^t$ all agree exactly for

~~~math
                1\le t\le c D_{\rm J}^2/R.                           \tag{13}
~~~

Indeed if $Z=P^jB$ with $P\nmid B$ and $j<t$, the derivative resultant estimate used in (5) gives $\nu(B)=0$ since $(j+1)dR+nH<\ln p$ for sufficiently small $c$. Hence $B(x)\ne0$ modulo $p$ and $r(Z)=\nu(Z)=j$. In the other direction $P^t\mid Z$ implies both congruences. In particular if $D_{\rm J}/R\to\infty$, (13) extends to an unbounded multiple of the endpoint derivative itself.

These estimates recover growth at the prescribed multiplier from an earlier count. They do not supply a uniform lower bound for $a$.

## The leading constant across a long interval of depths

For every sequence with $1\le u\le t$, $v=t/u$, $b=h_t\to0$ and

~~~math
                          \frac{R}{v\ln(1/b)}\longrightarrow0 ,
~~~

one has the sharper conclusion

~~~math
                         h_t\ge(1-o(1))\,v s_u.                        \tag{14}
~~~

Thus when the later Hasse reading is still slow, a sufficiently long interval of depths admits linear growth with leading constant one, using even the joint count at the earlier depth. In particular the conclusion applies at $u=1$ whenever $t\ge\ln n$ and $h_t\to0$.

Indeed by (11), $j\ge(1-o(1))t$. Write $B$ for the minimizing lattice cost in the proof there. The [asymptotic comparison (3)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) gives $B\le(1+o(1))nb\ln2$. Its hypothesis holds since multiplication by $X$ acts invertibly on the Hasse quotient for $x\ne0$, and $B/n=O(b)$. In detail, $B$ is asymptotic to the negative log peak, which is bounded above by the log support. In the construction of $G$ the $5n-\deg G$ shifts at width $5n$ have log volume at most $5B$. Jensen on the orthogonalized shifts gives

~~~math
      jH\le\ln M(G)\le\frac{5B}{5n-\deg G}\le(1+o(1)) b\ln2 .
~~~

Use $dj^2\ll nb/\ln(1/b)$ and (7) to conclude

~~~math
               s_u\le (1+o(1))\frac b v
                      +O\left(\frac{bR}{v^2\ln(1/b)}\right).
~~~

This proves (14), also with the later log support replaced by the corresponding negative log peak divided by $n\ln2$ on the left. For that version retain $B$ in the leading term and use that peak cost and log support are comparable by binary comparison.
