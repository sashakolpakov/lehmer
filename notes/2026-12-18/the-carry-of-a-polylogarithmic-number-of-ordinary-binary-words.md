# The carry of a polylogarithmic number of ordinary binary words

The conditional difference test can use ordinary powers with no binary place weights. At width $n=2^j$ take $q=\lceil(\ln(j+2))^3\rceil$ independent copies of the ordinary word. This is $O((\ln\ln n)^3)$ copies. We show that the exact cost of the zero carry, conditioned on a return of the two adjacent blocks together, detects the full spectral obstruction. The two blocks have **disjoint** positions. We use a different Gram minimum, allowing multiples and a slowly growing degree penalty. Using more adjacent blocks also allows $O_\epsilon((\ln\ln n)^{1+\epsilon})$ copies for every fixed $\epsilon>0$.

## Experiment and result

Use all monic integer polynomials $F$ with $|F(0)|=1$ and at least one root which is not a root of unity. They may be reducible and may have repeated roots. Write $d=\deg F$ and let $D_F(h)$ be the log volume of the first $h$ shifts of $F$ in coefficient norm, with $D_F(0)=0$. At threshold $t>0$ and width $n$ set
~~~math
    A_t(n)=\min\left(\{nt\}\cup
        \{D_F(n-d)+td:\ d\le n\}\right).
~~~
Write
~~~math
     n=2^j,\qquad q_j=\lceil(\ln(j+2))^3\rceil,\qquad
     t_j=\tfrac3{10}\ln q_j,\qquad a_j=A_{t_j}(n)/n.
~~~
Take any minimizing $F_j$ and **any** irreducible factor $Q_j$ with a nontorsion root. Use sufficiently large $j$ throughout. The minimum is a finite calculation. The degree-ten benchmark gives $a_j<0.17$ eventually. Every shift adds a fresh leading coefficient one, so $d<n$ and $`D_F(n-d)\ge\ln\|F\|_2`$ for a candidate that could win. Scores are compared by exponentiating ten times the log scores, giving integer comparisons.

At a suitable prime choose a reducing root $x$ of $Q_j$ of order at least $2n$. For $m=n,2n$ let $c_m$ be the probability that $q_j$ independent ordinary binary sums on $1,x,\ldots,x^{m-1}$ agree in total with $q_j$ further independent sums. Thus the Fourier coefficients of **one** ordinary binary word suffice.
~~~math
      c_m=\frac1p\sum_{b\bmod p}\left(
          \prod_{i=0}^{m-1}\cos^2(\pi b x^i/p)\right)^{q_j}.
~~~
Use the same prime, multiplier and $q_j$ at both widths. If $X,Y$ are independent differences of the two totals at width $n$, put
~~~math
     C_j=-\ln\Pr(X=0\mid X+x^nY=0)=\ln(c_{2n}/c_n^2)\ge0 .
~~~
For the prime it suffices to take any $p>(2nq_j)^{\deg Q_j}M(Q_j)^{2n}$ admitting this reducing root. In fact a nonzero difference at a complex root has absolute norm at most the displayed bound by multiplication over embeddings. The same bound excludes orders below $2n$ by the norm of a power minus one. Such primes exist, and one prime suffices for any finite range by the [splitting construction](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#obtaining-the-matrices-from-one-finite-cyclic-group).

**Theorem.** For any choices as above, uniformly for large $J$,
~~~math
   \boxed{\displaystyle
     1+\sum_{j=j_0}^J \frac{C_j}{2^j a_j}\asymp 1+\ln(1/a_J).}          \tag{1}
~~~
Consequently convergence of this series is equivalent to the uniform positive exponential bound on the ordinary binary support at every sufficiently large prime and every multiplier of order at least its bit length. The same criterion holds if the denominator $2^j a_j$ in the sum is replaced by $-\ln c_n$ at that index.

In comparison with the [conditional shared-coordinate experiment](the-abel-trace-from-a-conditional-binary-sum-in-one-prime-cycle.md), the number of copies is independent of the norm of the minimizing polynomial. No box of possible shared values is tested. The proof compares ordinary collisions from below with a Gram minimum and from above with the particular minimizer at the adjoining width. It does not establish convergence of the series.

## The minimum and its drops

For fixed $F$, the increments of $D_F$ decrease, by minimizing the norm of $F$ times a monic polynomial and shifting the minimizer. Each increment is at least $\ln M(F)$ by Jensen and Parseval. The function equal to $nt$ before degree $d$ and the smaller of $nt$ and $D_F(n-d)+td$ afterwards is concave and nondecreasing. Indeed $D_F(h)/h$ is decreasing, so the switch to the determinant occurs with increment at most $t$. Equivalently use linear interpolation of $D_F$ before taking this minimum. Taking the infimum over $F$ preserves concavity and monotonicity. Thus
~~~math
                \Delta_t(n)=2A_t(n)-A_t(2n)\ge0.
~~~
Write $d_j=\deg F_j$, $h_j=n-d_j$,
~~~math
    G_j=2D_{F_j}(h_j)-D_{F_j}(2h_j),\qquad
    L_j=2n(a_j-a_{j+1}).
~~~
Here $G_j$ is the sum of the logarithmic principal-angle terms of the two adjacent blocks of $h_j$ shifts by the [Schur complement identity (1)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#matrices-and-rates). As $d_j\le n a_j/t_j=o(n)$ and $D_{F_j}(h_j)/h_j\le 2a_j$, testing $F_j$ at the next width gives
~~~math
    L_j\ge G_j+(2t_j-t_{j+1}-2a_j)d_j
         \ge G_j+\tfrac12 t_j d_j .
~~~
Testing it at the previous width gives $L_{j-1}\le G_j+t_jd_j$. Indeed $n/2-d_j\le h_j/2$, and $2D_F(k)-D_F(2k)$ increases by monotonicity of the increments of $D_F$. Thus
~~~math
    L_{j-1}\le G_j+t_jd_j\le 2L_j,\qquad
              a_j/2\le a_{j+1}\le a_j .                               \tag{2}
~~~
The lower bound on $a_{j+1}$ follows by monotonicity in width and threshold. Since $t_j\to\infty$ and $t_j=o(n)$, the limit of $a_j$ is the infimum of $\ln M(Q)$ for minimal polynomials of nontorsion units. Use the Jensen lower bound and test each such fixed $Q$ for the reverse inequality. The convergence $D_Q(k)/k\to\ln M(Q)$ follows from the [Gram bounds](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices). Also $a_j\gg j^{-3}$ by the [degree lower bound](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima). The equivalence with the [ordinary finite-field problem](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums) now applies. By (2),
~~~math
       1+\sum_{j=j_0}^J \frac{L_j}{2^j a_j}\asymp 1+\ln(1/a_J).          \tag{3}
~~~

## Bounding the cost of arbitrary sublattices by the next drop

Here is a comparison that avoids assuming the shifts of a minimizing multiple have any prescribed short basis. Fix a nontorsion unit with minimal polynomial $Q$. For the lattice of integer multiples of $Q$ of degree below $m$ use
~~~math
 B_t(m)=\min_M\left((m-\mathop{\mathrm{rank}} M)t+\ln\det M\right),
~~~
where $M$ runs over all sublattices and $\det$ means covolume in the span. This depends on $Q$. Whenever $A_t(n)/n\le\ln2$, uniformly in $Q$,
~~~math
 \boxed{\displaystyle
        B_t(n)\ge A_t(n)-\frac{A_t(n)}{nt}\Delta_t(n).}                 \tag{4}
~~~
Only the case $B_t(n)<A_t(n)$ needs proof.

Use the largest-rank minimizer $M_m$ and its codimension $k_m$. It is saturated in $\mathbb Z^m$ by divisibility over the rationals and minimality. Each rank-$`r`$ orthogonal quotient of $M_m$ has determinant at most $e^{rt}$ by comparing with its kernel. Each positive rank-$`r`$ lattice in the projection of the relation lattice off $M_m$ has determinant strictly greater than $e^{rt}$ by lifting and the tie rule. These facts place every isometric copy of a minimizing lattice inside the largest-rank minimizer of a kernel containing that copy. Otherwise its projection would contract one of the orthogonal quotients just considered. This proves uniqueness and gives both inclusions $M_m,TM_m\subseteq M_{m+1}$ after padding. When nonzero $M_m$ uses both end coordinates by shifting back into the same width. In particular its rank increases by at least one at the next width, so $k_m$ is nonincreasing from $n$ onwards.

The costs $B_t(m)$ are also concave in $m$. Indeed place the width-$`m`$ minimizer on each of two consecutive overlapping intervals offset by one. Their sum is admissible at width $m+1$ and their intersection at $m-1$. The product of these two covolumes is at most the product for the original lattices by orthogonal projection off their intersection, and the ranks add. Hence $B_t(n+l)\le (1+l/n)B_t(n)$.

For some $0\le l\le k_n$ we have $k_{n+l}=k_{n+l+1}$. At width $m=n+l$ the rational span $V$ of $M_m$ then satisfies $\dim(V+TV)=\dim V+1$. It consists of consecutive shifts of one polynomial. To see this, let $r=\dim V$ and intersect $V$ with the condition $Tf\in V$. This gives a space of dimension $r-1$. Requiring successively $T^i f\in V$ loses at most one dimension each time, by applying the same condition to $T^{i-1}f$. Thus a nonzero $f$ and its first $r-1$ positive shifts lie in $V$ and form a basis. The two active endpoints force $f(0)\ne0$ and degree $m-r$. Take the primitive integer generator $P$ with positive leading coefficient. It is divisible by $Q$, and saturation and Gauss's lemma give all integer multiples fitting the width as $M_m$.

If $P$ fails either unit-coefficient condition, then $\ln M(P)\ge\ln2$. Jensen gives $B_t(m)\ge\min(t,\ln2)m$, contradicting $B_t(m)/m\le B_t(n)/n<A_t(n)/n$ under the stated restriction.

It follows that $B_t(m)\ge A_t(m)$. By concavity of both costs,
~~~math
   B_t(n)+l B_t(n)/n\ge A_t(n)+l(A_t(2n)-A_t(n))/n.
~~~
Now $l\le k_n\le B_t(n)/t\le A_t(n)/t$. Rearranging proves (4).

## A growing threshold in the Gaussian comparison

For a positive integer $q$ let $s_m(Q,q)$ be minus the log collision probability of the total of $q$ ordinary words of length $m$ at a root of $Q$. At $t=(3/10)\ln q$, for all sufficiently large $q$ and absolute $c,C>0$, we have
~~~math
 \begin{aligned}
   s_m(Q,q)&\ge B_t(m)-C m\exp(-c q^{2/5}),
   \\ s_m(Q,q)&\le D_F(m-d)+(\tfrac12\ln q+C)d
                   \qquad (Q\mid F,\ d=\deg F\le m).
 \end{aligned}                                                       \tag{5}
~~~
Here $F$ is any polynomial allowed in the minimum. For the upper bound take the remainders of $1,T,\ldots,T^{m-1}$ in the power basis modulo $F$ as columns of $R$. Then $\det(RR^{\mathsf T})=\exp(2D_F(m-d))$ by [complementary minors (4)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality) and $RR^{\mathsf T}\succeq I_d$. The sum of the $q$ random remainders has covariance $(q/4)RR^{\mathsf T}$. Add independent uniform $[0,1)^d$ noise and apply the Gaussian entropy upper bound. The differential entropy equals the discrete Shannon entropy before adding noise, which dominates the collision entropy. Reduction from $F$ to $Q$ can only increase the collision probability.

For the lower bound put $\sigma=\sqrt{q/2}$ and denote the whole relation lattice by $\Lambda$. Write $`\Theta_L(v)=\sum_{z\in L}\exp(-\|z\|^2/(2v^2))`$. Fourier inversion and the [periodized Gaussian majorant (5)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel) give
~~~math
           \exp(-s_m(Q,q))\le
                 \Theta_\Lambda(\sigma)/\Theta_{\mathbb Z}(\sigma)^m.
~~~
Use a largest-rank minimizer $M$ at threshold $u=t+C_0$, with $C_0$ a sufficiently large absolute constant. Write $`k=m-\mathop{\mathrm{rank}}M`$ and let $\Gamma$ be the projection of $\Lambda$ off $M$. By the quotient properties above both $e^{-u}\Gamma$ and $`e^u M^*`$ are weakly stable, meaning every sublattice has determinant at least one. The dual assertion follows by taking the dual of each orthogonal quotient. By the [weakly stable Gaussian bound (2) and the projection inequality (3)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice),
~~~math
 \begin{aligned}
      \Theta_\Lambda(\sigma)&\le\Theta_M(\sigma)\Theta_\Gamma(\sigma),
      \\ \Theta_\Gamma(\sigma)&\le(C_1\sigma e^{-u})^k,
      \\ \Theta_{M^*}(1/(2\pi\sigma))
         &\le\exp\big(Cm\exp(-c\sigma^2 e^{-2u})\big).
 \end{aligned}
~~~
For the second inequality apply the stable bound at width one to $e^{-u}\Gamma$, then increase the width to $\sigma e^{-u}\ge1$ using that $`\Theta_L(v)/v^{\mathop{\mathrm{rank}}L}`$ is decreasing by Poisson summation. Its rank is at most $k$. For the third use the stable bound at width $e^u/(2\pi\sigma)$, which tends to zero. The constant $C_1$ is absolute and independent of $C_0$.

Finally Poisson summation gives $`\Theta_M(\sigma)=(\sqrt{2\pi}\sigma)^{m-k}\Theta_{M^*}(1/(2\pi\sigma))/\det M`$ and $\Theta_{\mathbb Z}(\sigma)\ge\sqrt{2\pi}\sigma$. Choose $C_0$ large enough to absorb $(C_1/\sqrt{2\pi})^k$ into $e^{C_0k}$. Since $\sigma^2 e^{-2u}\asymp q^{2/5}$ we get
~~~math
     s_m(Q,q)\ge kt+\ln\det M-Cm\exp(-c q^{2/5}).
~~~
Comparing this particular lattice with the threshold-$`t`$ minimum proves (5).

## Summing the two errors

Abbreviate $t=t_j$, $q=q_j$, and $S_m=s_m(Q_j,q_j)$. At $m=n$ and $m=2n$, (4) and (5) imply
~~~math
      S_m\ge A_t(m)-\frac{a_j}{t_j}\Delta_t(m)
                           -Cm\exp(-c q_j^{2/5}),                     \tag{6}
~~~
since $A_t(m)/m\le a_j$. For $m=2^i$, $i=j,j+1$, monotonicity in the threshold and testing the minimizer at $2m$ for threshold $t_j$ give
~~~math
    0\le\Delta_t(m)\le L_i+
                       2m a_j(t_{i+1}-t_j)/t_j .
~~~
In detail, at $2m$ this minimizer has degree at most $2m a_j/t_j$, since its score is at most $2m a_j$. Increasing the threshold on this candidate costs at most the indicated error. Therefore with nonnegative numbers $\rho_j$ satisfying $\sum_j\rho_j<\infty$ we have
~~~math
   S_{2^i}\ge A_{t_j}(2^i)-(a_j/t_j)L_i-n a_j\rho_j
                          \qquad (i=j,j+1).                           \tag{7}
~~~
Indeed the error after division by $n a_j$ is at most a constant times
~~~math
          a_j\frac{t_{j+2}-t_j}{t_j^2}
                    +\frac{\exp(-c q_j^{2/5})}{a_j}.
~~~
The first sum converges by telescoping reciprocals, since $t_{j+2}/t_j\to1$. The second converges since $q_j^{2/5}\ge(\ln(j+2))^{6/5}$ and $a_j\gg j^{-3}$. For the upper bound on $C_j$ below it is useful to replace $A_{t_j}(2n)$ by $A_{t_{j+1}}(2n)$ in (7). The additional error is bounded by $2n a_j(t_{j+1}-t_j)/t_j$, whose normalized sum need not converge. We avoid this loss by using the degree of the minimizer at the lower threshold.

In fact the same proof as (2) at fixed $t$ gives
~~~math
   \Delta_t(2n)\ge (t-2a_j)d',
~~~
where $d'$ is the degree of a minimizer at width $2n$ for $t$. Thus
~~~math
   A_{t_{j+1}}(2n)-A_t(2n)\le
          \frac{t_{j+1}-t_j}{t_j-2a_j}\Delta_t(2n).
~~~
The coefficient is $o(1)$. Inserting the displayed bound for $\Delta_t(2n)$ costs $o(1)L_{j+1}$ plus a summable normalized error since $(t_{j+1}-t_j)(t_{j+2}-t_j)/t_j^2$ is summable. After increasing $\rho_j$ we conclude
~~~math
     S_{2n}\ge 2n a_{j+1}-o(1)L_{j+1}- n a_j\rho_j.                   \tag{8}
~~~

Now $C_j=2S_n-S_{2n}$. For a lower bound use (7) at $n$ and the upper bound in (5) with $F_j$ at $2n$. Extending $2h_j$ shifts by the remaining $d_j$ costs at most $2a_j d_j$. Since $\tfrac12\ln q_j=\tfrac53t_j$, we obtain
~~~math
 \begin{aligned}
   C_j&\ge G_j+(t_j/3-C-2a_j)d_j
                    -2(a_j/t_j)L_j-2n a_j\rho_j
      \\ &\ge \tfrac14 L_{j-1}-o(1)L_j-2n a_j\rho_j .
 \end{aligned}                                                       \tag{9}
~~~
In the last step use (2) and $t_j\to\infty$. For an upper bound use (5) at $n$ and (8) to get
~~~math
       C_j\le L_j+2(2t_j/3+C)d_j+o(1)L_{j+1}+n a_j\rho_j
                 \ll L_j+L_{j+1}+n a_j\rho_j .                        \tag{10}
~~~
Normalize by $n a_j$ and sum. The previous term in (9) has weight at least half its own normalized weight since $a_{j-1}\ge a_j$, and the next term in (10) has weight at most twice its own. The normalized $L_j$ are bounded by two, so the endpoints cost $O(1)$. The $o(1)$ term in (9) is absorbed by starting sufficiently far out. Equations (9), (10) and (3) prove (1). Finally $S_n\asymp n a_j$ follows directly from (7), (5) and $t_jd_j\le n a_j$, proving the alternative normalization.

The same argument works for $q_j=\lceil(\ln(j+2))^{2+\epsilon}\rceil$ for any fixed $\epsilon>0$. Take $t_j=\beta\ln q_j$ with
~~~math
         \tfrac14<\beta<\tfrac12\left(1-\frac1{2+\epsilon}\right).
~~~
The coefficient $2\beta-1/2$ is positive in (9), and $(2+\epsilon)(1-2\beta)>1$ ensures summability of the Gaussian error. Here (5) uses $q^{1-2\beta}$ in its exponential error, and the positive fraction in the last line of (9) can depend on $\beta$.

## Fewer copies by checking several cuts at once

For any fixed $\epsilon>0$ take
~~~math
          q_j=\lceil(\ln(j+2))^{1+\epsilon}\rceil,\qquad
          t_j=\beta\ln q_j,\qquad
          0<\beta<\frac{\epsilon}{2(1+\epsilon)} .
~~~
Choose a fixed power of two $b=2^s$ such that $b\beta>1/2$. Take the same minimizing rule and use the carry cost
~~~math
           C_{j,b}=\ln(c_{bn}/c_n^b)=bS_n-S_{bn}.
~~~
It is minus the log probability of zero in every block conditional on zero in the concatenation. In the prime selection replace $2n$ by $bn$ throughout. Then (1) holds with $C_{j,b}$ in place of $C_j$ and constants depending on the fixed parameters.

Indeed (2)–(4) are unchanged. In (5) the Gaussian exponent now contains $q^{1-2\beta}$, still giving summability in (6). In (7) take $j\le i\le j+s$ and use $t_{j+s+1}-t_j$ for the increment. The same telescoping proof works since $s$ is fixed. At width $bn$ the proof of (8) gives
~~~math
      S_{bn}\ge bn a_{j+s}-o(1)L_{j+s}-n a_j\rho_j
~~~
with a summable sequence of normalized errors, by bounding the increase of the threshold using $\Delta_t(bn)/(t-2a_j)$ for the degree there.

For the lower bound note $D_{F_j}(bh_j)\le (b/2)D_{F_j}(2h_j)$ by decreasing increments. Extending by $(b-1)d_j$ shifts costs at most $2(b-1)a_jd_j$. Thus (7) and (5) give
~~~math
    C_{j,b}\ge \frac b2 G_j+
        \left(\left(b-\frac1{2\beta}\right)t_j-C-2(b-1)a_j\right)d_j
                      -o(1)L_j-bn a_j\rho_j .
~~~
The first two terms together bound a positive constant times $L_{j-1}$ by (2). In the other direction (5) and the bound on $S_{bn}$ give
~~~math
    C_{j,b}\ll_{b,\beta} n(a_j-a_{j+s})+t_jd_j+L_{j+s}+n a_j\rho_j
          \ll_{b,\beta} \sum_{i=j}^{j+s}L_i+n a_j\rho_j .
~~~
The fixed shifts in the sum cost bounded factors after normalization as in (10). This proves the claim. Equivalently use the largest ordinary two-block cost at one of the $s$ possible starting widths, since
~~~math
   C_{j,b}
      =\sum_{i=0}^{s-1}2^{s-1-i}
                        \ln(c_{2^{i+1}n}/c_{2^i n}^2)
~~~
and each term is nonnegative. The proof still requires a growing number of independent ordinary words.
