# Two integer tests at four widths of one prime cycle

A bound on the number of strict increases in a sequence of determinant minima would give uniform exponential growth of ordinary binary sums. We can restrict to sequences that pass two simultaneous rounding tests. One uses three doubled widths. The other uses two adjacent widths. Their target integers have to agree through the **same** parameter at every depth.

## A problem stated entirely with finite integers

Let $n=4m$ and let $p$ be a prime with $2^{n-1}<p<2^n$. Choose $x$ of multiplicative order at least $n$ modulo $p$. At widths $w=m,2m,n-1,n$ put
~~~math
              K_t(w)=\min_A 4^{w-l}\det(AA^{\mathsf T})^3 .
~~~
Minimize over $l$ independent integer rows of length $w$ whose coefficient polynomials are divisible by $(T-x)^t$ modulo $p$, including the empty choice. At depth zero $K_0(w)=1$. The minima are [finite calculations using bounded maximal minors](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md).

Call a positive length $L$ admissible if at **each** of the four widths
~~~math
                1=K_0(w)\lt K_1(w)<\cdots\lt K_L(w)\lt K_{L+1}(w)=4^w           \tag{1}
~~~
and the following tests hold. Form the positive rationals
~~~math
      C_t=\frac{K_t(2m)^3}{K_t(m)^2K_t(n)},\qquad
      R_t=\frac{K_t(n)}{K_t(n-1)} .
~~~
There must be a single integer $a\ge0$ such that for $1\le t\le L$,
~~~math
 \boxed{\displaystyle
       \left|C_t-64^{a t^2}\right|\le n^{-1/2},\qquad
       \left|n\left(\frac{R_t}{R_1^t}-1\right)-6a t(t-1)\right|
                                                       \le n^{-1/2}.} \tag{2}
~~~
If $a=0$, also require
~~~math
           |C_t-1|+\left|\frac{R_t}{R_1^t}-1\right|
                                      \le2^{-\lfloor\sqrt n\rfloor}.    \tag{3}
~~~
All comparisons can be made by clearing denominators and squaring. The first test at $t=1$ fixes $a$ uniquely if it exists. In particular the test on $C_t$ is in **absolute** error, even when its target is a very large integer.

**Remaining problem.** Bound the admissible length by an absolute constant for all sufficiently large $m$. It suffices to do so along any unbounded sequence of $m$.

Let $L_m$ be the largest such $L$ over the prime interval and its multipliers, with default zero. Let $`H_*`$ be the infimum of the log Mahler measures of nontorsion algebraic units. Then, with $u=(\ln2)/3$,
~~~math
          \boxed{\displaystyle
          \lim_{m\to\infty} L_m=\left\lceil\frac u{H_*}\right\rceil-1 .} \tag{4}
~~~
At $`H_*=0`$ the limit is infinite. In particular the remaining problem is equivalent to a uniform positive exponential rate for the number of subset sums of $1,x,\ldots,x^{n-1}$ at **all** sufficiently large primes of any bit length $n$ and all multipliers of order at least $n$. This last equivalence also follows from [the single-value Tauberian test (7)](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#sharp-bounds-at-each-bit-length).

The upper bound in (4) follows already from (1). There are exactly $L+1$ increases at width $n$, so the [all-order estimate (7)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#counting-strict-increases-at-every-eligible-order) bounds this number by $`\lceil u/H_*\rceil`$ when $`H_*>0`$. We prove the matching lower bound including (2) and (3).

## A determinant expansion with a first correction

Let $F$ be a fixed monic integer polynomial of degree $d>0$ with $F(0)\ne0$. Write $H_F=\ln M(F)$, write $r_z$ for the multiplicity of a distinct root $z$, and let $T_F(w-d)$ be the covolume of the first $w-d$ coefficient shifts of $F$. We use
~~~math
       \ln T_F(w-d)=wH_F+\tfrac12\sum_{|z|=1}r_z^2\ln w
                         +c_F+\frac{b_F}w+O_F(w^{-2}).                 \tag{5}
~~~
If there are no unit-circle roots, the error after the constant term is $O_F(e^{-c w})$ for some $c=c(F)>0$. The constants in these estimates may depend on the polynomial.

Here is a proof allowing repeated roots. Form the $w$ by $d$ matrix $E_w$ with columns
~~~math
                 (j^k z^j)_{0\le j\lt w},\qquad 0\le k\lt r_z ,
~~~
taking $j^0=1$. The square $E_d$ is invertible since evaluation by these columns gives the derivatives $`(T\,d/dT)^k`$ at the nonzero roots. The map $E_w E_d^{-1}$ records the remainders of the successive monomials modulo $F$ in the power basis, one per row. Thus by [complementary minors (4)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality),
~~~math
                  T_F(w-d)^2=\frac{\det(E_w^* E_w)}{|\det E_d|^2}.
~~~

Leave the columns with $|z|<1$ unchanged. For $|z|>1$ use $(w-1-j)^k z^{j-w}$ instead, a triangular change of absolute determinant $|z|^{-wr_z}$ at this root. For $|z|=1$ multiply the column by $w^{-k-1/2}$. The absolute determinant of the entire change is
~~~math
                    e^{-wH_F}w^{-\sum_{|z|=1}r_z^2/2}.
~~~
It remains to expand the normalized Gram determinant through order $1/w$.

Group the interior columns and the reversed exterior columns into two blocks. Each Gram block converges exponentially to a positive definite matrix of inner products of infinite square-summable sequences. Positivity follows from confluent evaluation on a finite initial segment, using the reciprocal nodes for the reversed block. The cross terms between these two blocks are exponentially small, by splitting the sum at $w/2$. This proves the asserted estimate when there are no unit-circle roots.

For each unit-circle root $z$ its own Gram block has entries
~~~math
            \frac1w\sum_{j=0}^{w-1}(j/w)^{k+l}
                 =\frac1{k+l+1}+\frac{c_{kl}}w+O_F(w^{-2})
~~~
by the power sum formula. The leading matrix is positive definite by integration of squares of polynomials. Between two different unit-circle roots the entries are $O_F(1/w)$ by summing a geometric progression against the monotone weights $(j/w)^{k+l}$.

Take the Schur complement of the two off-circle blocks together, omitting empty blocks. With the unit columns on the right, the cross matrices from the interior and reversed exterior blocks to the block at $z$ have the respective forms
~~~math
        w^{-1/2}\big(U_z+O_F(w^{-1})\big),\qquad
        z^{w-1} w^{-1/2}\big(V_z+O_F(w^{-1})\big)
~~~
for fixed matrices $U_z,V_z$. Indeed polynomial moments against the exponentially decreasing sequences converge exponentially. At the reversed end put $l=w-1-j$ and use $(j/w)^k=1+O_F((1+l)/w)$. In each diagonal Schur block the phase cancels against its conjugate, since the inverse between the two off-circle blocks is exponentially small. Each diagonal block is consequently a fixed positive definite matrix plus a fixed matrix divided by $w$ plus $O_F(w^{-2})$. The off-diagonal blocks are $O_F(1/w)$, and enter the determinant only to second order since the leading matrix is block diagonal. Taking logarithms and undoing the column scaling proves (5).

## Exact minimizers for a fixed factor

Fix a minimal polynomial $P$ of a nontorsion algebraic unit with $H=\ln M(P)<u$. Take $d=\deg P$ and
~~~math
                        L=\lceil u/H\rceil-1 .
~~~
For large $m$ choose an $n$-bit prime and a root $x$ of $P$ modulo that prime of order above $2n^2$. Such a pair exists for every sufficiently large $m$ by the [prime selection for a fixed factor](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial). All claims below hold at every such pair for large enough $m$ depending on $P$.

For $1\le t\le L+1$ use the cost
~~~math
           (w-\mathop{\mathrm{rank}}M)u+\ln\det M .
~~~
Its minimum over lattices in the modular kernel is $\ln K_t(w)/6$. At each of the four widths it agrees with the minimum for the integer multiples of $P^t$ for all large $m$. To see this, every row of a greatest-rank minimizing lattice is divisible by $P^t$. The [short-basis argument for (10)](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial) gives a basis of lengths at most $we^u$. If a basis row has multiplicity $k<t$ at $P$, its Hasse derivative of order $k$ has nonzero resultant with $P$ divisible by $p$. The log absolute resultant is at most
~~~math
                 wH+d\big(u+(k+3/2)\ln w\big)<\ln p ,
~~~
since $w\le n$ and $H<u<\ln2$. Conversely every multiple of $P^t$ belongs to the modular kernel.

At $t=L+1$, Jensen on orthogonalized rows gives log covolume at least $tH$ per rank, so the minimum cost is $wu$. Indeed use row echelon form over the integers with different leading degrees and project each row off those of lower degree. This keeps its nonzero integer leading coefficient, and divisibility over the reals by $P^t$, giving norm at least $e^{tH}$.

For $1\le t\le L$ we claim that at **all sufficiently large widths** the greatest-rank minimizer for the integer multiples of $P^t$ is the entire lattice of multiples. Use all widths in this argument, independently of the prime. The full lattice has cost $wtH+O_{P,t}(\ln w)$ by (5), below $wu$ eventually. Hence the chosen minimizer is nonzero. Its two paddings by an initial or a terminal zero lie inside the next chosen minimizer by the [projection comparison](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase). Their joint rank increases by at least one by considering the highest occupied position. The codimension therefore eventually stabilizes.

At all widths after stabilization the [consecutive-shift argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) shows that the rational span consists of the multiples of one primitive polynomial $G_w$ of degree equal to this codimension. Indeed both endpoints are used since otherwise an isometric shift in the same kernel contradicts maximality of the span. Saturation in the integers follows from saturation in the kernel and Gauss's lemma. Since $G_{w+1}$ divides $G_w$ and the degrees are equal, the positive-leading generators are eventually one fixed polynomial $G$.

We have $P^t\mid G$ and $\ln M(G)\le tH$ by Jensen and comparison with the full lattice as $w\to\infty$. Thus $G/P^t$ has measure one and nonzero constant coefficient. It is monic and every one of its roots has modulus one, by the integer leading and constant coefficients. Any extra root would strictly increase the coefficient of $\ln w$ in (5) without changing the leading term. The codimension terms in the two costs are constant, so this is impossible. Hence $G=P^t$, proving the claim.

## Extracting the same integer twice

Let $2a$ be the number of unit-circle roots of $P$. They occur in conjugate pairs since neither $1$ nor $-1$ is a root. By the exact minimizers and (5), at all four widths for $1\le t\le L$ we have
~~~math
            \ln K_t(w)=6wtH+6a t^2\ln w+c_t+\frac{b_t}w
                                                +O_{P,t}(w^{-2}).     \tag{6}
~~~
The constants absorb the fixed codimension term. These estimates and $LH<u$ give (1).

For the first test, $3(2m)-2m-4m=0$ and $3\ln(2m)-2\ln m-\ln(4m)=\ln2$. It follows that
~~~math
         \ln C_t=6a t^2\ln2+O_{P,t}(1/n),\qquad
         C_t=64^{a t^2}+O_{P,t}(1/n).
~~~
For the second test use the adjacent widths. The constant $b_t$ in the first correction in (6) gives
~~~math
       \ln R_t=6tH+\frac{6a t^2}n+O_{P,t}(n^{-2}),\qquad
       n(R_t/R_1^t-1)=6a t(t-1)+O_{P,t}(1/n).
~~~
If $a=0$, both unscaled tests have exponentially small errors by (5). Since $P$ and the list of depths are fixed before letting $m$ grow, (2) and (3) follow simultaneously. The constants are allowed to grow with $P$. No uniform asymptotic expansion as the degree varies is required.

This proves $\liminf L_m\ge\lceil u/H\rceil-1$ for every fixed $P$ in the stated range, which is nonempty by the [degree-ten example](one-reversible-pair-for-the-exact-binary-growth-threshold.md). Letting $H$ approach the infimum from above proves (4), including the case of an integral limiting quotient by continuity of the ceiling from below.

The two tests separate the contribution of roots on the circle from the exponential growth term. An absolute upper bound on the length of a sequence passing both tests remains open.
