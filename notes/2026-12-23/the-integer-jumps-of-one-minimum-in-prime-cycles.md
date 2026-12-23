# The integer jumps of one minimum in prime cycles

One finite minimum at each index gives a sequence of rounded slopes. Its successive differences are eventually **nonnegative integers**. Only the positive differences enter the convergence question. Their support has finite reciprocal sum unconditionally. We give the additional weight needed for an equivalence, an Abel integral and a pointwise sufficient inequality restricted to the jumps.

## The count and the test

At each integer $k\ge2$ take $n=k^4$. At each $n$-bit prime $p$ and each multiplier $x$ of order at least $n$, start with

~~~math
                   A=\sum_{i=0}^{n-1}\{0,x^i\}\subseteq\mathbb F_p.
~~~

Replace the set by its sum with itself $k^3$ times, keeping distinct elements each time. Thus the final set $B$ has digits from zero through $2^{k^3}$. Write $`C_k`$ for the **minimum cardinality of this final set** over the inputs. Define

~~~math
 \begin{aligned}
     R_k&=\min\{2^{-20},\,k^{-4}\log_2 C_k\},
     \\ D_k&=\left\lfloor k(k+1)(R_k-R_{k+1})+\tfrac12\right\rfloor,
     \\ J_k&=D_k-D_{k-1},\qquad T_k=kR_k-D_{k-1}+\tfrac12\qquad(k\ge3).
 \end{aligned}                                                       \tag{1}
~~~

Use the constant option for an empty list. Rounding and comparisons with rational bounds in (1) use only integer powers of the counts and two. The constant option lets the proof use a small fixed range of rates.

**Theorem.** For all sufficiently large $k$,

~~~math
      0\le D_{k-1}\le D_k,\qquad 0\le J_k\lt T_k,\qquad
      \sum_{k\ge3}\frac{|J_k|}{k}<\infty .                            \tag{2}
~~~

In particular $`\sum_{J_k>0}1/k<\infty`$. The following are equivalent.

1. There is an absolute $\epsilon>0$ such that the original binary set $A$ has at least $e^{\epsilon n}$ elements at every sufficiently large bit length $n$ and every input of order at least $n$.
2. The series below converges, ignoring any initial terms where $`T_k\le0`$.

~~~math
                   \boxed{\displaystyle
                       \sum_{J_k>0}\frac{J_k}{T_k}<\infty .}          \tag{3}
~~~

Moreover set $L(k)=(\ln\ln k/\ln k)^3$ and $\lambda(k)=L(k)/\ln k$. If growth fails then

~~~math
   \boxed{\displaystyle
       \limsup_{\substack{k\to\infty\\J_k>0}}
            \frac{D_k}{k\lambda(k)}\ \ge\ \frac{27}{4\ln 2}.}         \tag{4}
~~~

Thus $`D_k\le9 k\lambda(k)`$ at every sufficiently large **jump** would suffice. Only three neighboring minima enter this check. Neither (3) nor this pointwise bound is proved here.

## Recovering the slopes to less than one integer

Let $\gamma=2^{-20}$. For a nontorsion algebraic unit $\theta$ write $d$ for its degree and $`h=\log_2 M(\theta)`$ for its log Mahler measure in bits. Put

~~~math
      r(t)=\min\big(\{\gamma\}\cup\{h+d/t:0\lt h\le\gamma\}\big),
          \qquad r_\infty=\lim_{t\to\infty}r(t).
~~~

Include the constant option as $(d,h)=(0,\gamma)$. Only $d\le\gamma t$ can win. Coefficient bounds give finitely many polynomials at each bounded degree. Thus $r$ decreases weakly to the clipped infimum of $h$. By the [fixed unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit), assertion 1 holds exactly when $`r_\infty>0`$.

We need high accuracy at adjacent integers. Uniformly for large $k$,

~~~math
                        |R_k-r(k)|\ll\frac{\ln k}{k^3}.              \tag{5}
~~~

For the upper bound take any winning unit. It has a reduction at an $n$-bit prime with order at least $n$ by the [prime realization argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes). In that argument take $n=k^4$ and keep the auxiliary $`b=\lceil\log_2 k\rceil`$. The field degree is $O(k)$ and the log discriminant is $O(k\ln k)$ as before. The two scale conditions still hold since $n/(k\ln k)\to\infty$, and the order exclusion with $2^{\lfloor n/2\rfloor-kb^2}$ is still negligible. The [packing bound (4)](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction) at digit cap $q=2^{k^3}$ gives

~~~math
            \log_2 |B|\le nh+d\log_2(1+2nq)
                         \le nh+k^3d+O(d\ln n).
~~~

This proves the upper half of (5), including the constant option by definition.

For the reverse bound suppose $`R_k<\gamma`$. Fix a minimizing input, so $`C_k^2<p`$. We recall the [smaller alphabet lift](../2026-12-21/recovering-the-degree-by-rounding-a-single-doubling-ratio.md#lifting-a-smaller-alphabet-first), giving details for the present larger alphabet. Set $Q=\lfloor q/(4n)\rfloor$. Take all nonzero integer rows of length $n$ with entries in $[-Q,Q]$ vanishing at $x$ modulo $p$. There is a signed row with coefficients in $`\{-1,0,1\}`$, since $2^n>p$. Removing its initial zeros leaves another such row with nonzero constant term.

The monic gcd of the rows is integral with unit constant term by this trimmed row. It belongs to the rational span of the shifts by $0,\ldots,n-1$ of the rows in width $2n$. Indeed in a polynomial Bézout identity reduce all multipliers except the one on the trimmed row modulo that row. The remaining multiplier also has degree below $n$ by comparing degrees. If an integral vector of this span had nonzero reading, the readings of the integral vectors would fill the group. Subtracting integer multiples of a basis chosen among the shifts reduces all basis coefficients to $[-1/2,1/2]$ without changing any reading. The resulting entries have absolute value at most $nQ$. Splitting into two words of length $n$ and translating their digit intervals shows that there are at most $`C_k^2<p`$ readings, a contradiction.

Consequently the gcd vanishes at $x$. Choose a monic irreducible factor vanishing there and let $\theta$ be a root. All equalities on digits zero through $Q$ agree at $x$ and $\theta$, by divisibility in one direction and reduction in the other. In particular $`(Q+1)^d\le C_k`$, whence $d\le(\gamma+o(1))k$. The unit $\theta$ cannot be a root of unity. Such an order $u$ would satisfy $u\ge n$ by reduction, whereas $`\varphi(u)\ge u/(1+\log_2 u)`$ exceeds the degree bound.

Write $`S=\log_2 |A|`$. The [small binary count inequality (10)](../2026-12-19/ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives $S\ge nh$ since $S\le\gamma n$ and the binary partition lifts. With $a=\lfloor(Q+1)/2\rfloor$, add digits zero through $a-1$ on the first $d$ powers to $a$ times an arbitrary binary reading. These fit the cap $Q$ and give $`a^d|A|`$ distinct values. The first $d$ powers are a basis modulo $a$ in $\mathbb Z[\theta]$, so the added digits are recovered first. Thus

~~~math
               \log_2 C_k\ge nh+d\log_2 a
                          \ge nh+k^3 d-O(d\ln n).
~~~

This proves (5). The large digit range has made the error smaller than the change in $1/k$ between consecutive indices.

## Nonnegative jumps and the exact tail

Choose a minimizing degree $`d_k`$ for $r(k)$. Comparing each winner at the other argument gives

~~~math
        d_k\le k(k+1)(r(k)-r(k+1))\le d_{k+1}.                       \tag{6}
~~~

By (5), replacing $r$ by $R$ changes the middle expression by $O(\ln k/k)=o(1)$. Both endpoints are integers. Thus the rounded slope lies in the **same closed interval**, even at ties. In particular

~~~math
                    0\le d_{k-1}\le D_{k-1}\le d_k\le D_k
                                                        \le d_{k+1}.
~~~

Rounding alone costs at most $1/(2k(k+1))$ in a difference of rates. Summing gives the uniform tail formula

~~~math
       \left|R_N-r_\infty-\sum_{k\ge N}\frac{D_k}{k(k+1)}\right|
                                  \le\frac1{2N}.                    \tag{7}
~~~

For large $N$, expand $`D_k=D_{N-1}+\sum_{i=N}^k J_i`$ in the nonnegative sum. Adding $1/(2N)$ absorbs the possible negative rounding error and gives

~~~math
        \boxed{\displaystyle
          0\le\frac{T_N}{N}-r_\infty-\sum_{i\ge N}\frac{J_i}{i}
                                  \le\frac1N .}                      \tag{8}
~~~

This proves absolute convergence in (2). By the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md), each minimizing height at $N$ or $N+1$ is at least $(9/(4\ln2)-o(1))L(N)$. Indeed the involved degrees are at most $N$ and bounded degrees have a positive minimum. Using $`D_N\le d_{N+1}`$, (5) and $r(N)\ge r(N+1)$ gives

~~~math
  T_N-J_N=NR_N-D_N+\tfrac12
     \ge (9/(4\ln2)-o(1))N L(N)-d_{N+1}/(N+1).
~~~

This proves the strict positivity in (2).

## Convergence at the Abel boundary

Put $`s_k=T_k/k`$. By definition of the rounded slopes,

~~~math
          s_{k+1}=s_k-J_k/k+e_k,\qquad
                     -1/(k(k+1))\le e_k\le0 .
~~~

The half in $`T_k`$ makes this error one-sided. In fact $`e_k`$ is the negative fractional part of $`k(k+1)(R_k-R_{k+1})+1/2`$ divided by $k(k+1)$. Since $`s_k-J_k/k\gg L(k)`$, the errors after taking logarithms have convergent absolute sum. For any sufficiently large starting index $m$,

~~~math
    \sum_{k=m}^{N-1}-\ln(1-J_k/T_k)
                   =\ln(s_m/s_N)+O\left(\frac1{mL(m)}\right).        \tag{9}
~~~

Indeed $`\sum_{k\ge m}1/(k^2 L(k))\ll1/(mL(m))`$ by summing over dyadic intervals. By (8), $`s_N\to r_\infty`$. For terms in $[0,1)$ convergence of their sum is equivalent to convergence after applying $u\mapsto-\ln(1-u)$, by comparison near zero. This proves (3).

Equivalently the power series $`\sum_{k\ge m}(J_k/T_k)z^k`$ has a finite Abel limit at one. Its nonnegative coefficients give the equivalence by monotone convergence. The series for the **unnormalized** jumps already has finite integral

~~~math
       \int_0^1\sum_{k\ge m} J_k z^{k-1}\,dz
              =\sum_{k\ge m}J_k/k .
~~~

The difference between this integral and $`T_m/m`$ determines $`r_\infty`$ to within $1/m$ by (8). The missing bound is on the normalized jumps in (3).

Finally, if growth fails, then $`r_\infty=0`$ and $`R_N\ge(9/(4\ln2)-o(1))L(N)`$. But

~~~math
            \sum_{k\ge N}\frac{\lambda(k)}{k+1}
                                     \sim\tfrac13 L(N)
~~~

by integral comparison. Thus (7) forces the lower bound (4) for the upper limit over all $k$. Since $`D_k`$ is constant between positive jumps and $k\lambda(k)$ is eventually increasing to infinity, the same upper limit is attained along the jump indices. This proves (4).

## A generating function with only one possible pole

The one-sided error lets us treat the increments as **disjoint intervals**. Fix any sufficiently large starting index $m$ so that (2) applies, $`s_k<1`$ and $`s_k-J_k/k\gg L(k)`$ throughout $k\ge m$. Put $`b_k=s_k-J_k/k`$. Then

~~~math
          0\lt s_{k+1}\le b_k\le s_k,\qquad
                         0\le b_k-s_{k+1}\le 1/(k(k+1)).
~~~

The intervals $`(b_k,s_k]`$ have positive length exactly at jumps. At $`\mathop{\mathrm{Re}}z<1`$ form the Mellin integral

~~~math
    F(z)=\sum_{k\ge m}\int_{b_k}^{s_k} x^{-z}\,dx
        =\sum_{r\ge0}\frac{M_r}{r!}z^r\quad (|z|<1),\qquad
    M_r=\sum_{k\ge m}\int_{b_k}^{s_k}\ln^r(1/x)\,dx.
~~~

Disjointness gives absolute convergence of the integral and $`0\le M_r\le r!`$. There are exactly two alternatives.

* Under uniform growth, $F$ is entire and $`M_r=O(C^r)`$ for some finite $C$.
* Under failure, $F(z)-1/(1-z)$ is entire. For some constant $C$ and every sufficiently large $r$,

~~~math
                   0\le r!-M_r\le (3\ln r+C)^r .                  \tag{10}
~~~

In particular the normalized moments have limit zero or one. **Any fixed fractional saving** $`M_r\le(1-\epsilon)r!`$ along an unbounded sequence would prove uniform exponential growth. A much smaller saving already suffices. For any fixed $\delta>0$, it is enough to have

~~~math
             M_r\le r!-\big((3+\delta)\ln r\big)^r                  \tag{11}
~~~

at arbitrarily large orders. Equivalently the pole coefficient $`\lim_{s\uparrow1}(1-s)F(s)`$ must vanish. Determining which alternative holds remains open.

To prove this, the intervals together with the rounding gaps $`(s_{k+1},b_k]`$ partition $`(r_\infty,s_m]`$. In the growth case $`r_\infty>0`$, which gives the first alternative directly. In the other case subtraction from the full integral yields

~~~math
       \frac1{1-z}-F(z)=\int_{s_m}^1 x^{-z}\,dx+
                               \sum_{k\ge m}\int_{s_{k+1}}^{b_k}x^{-z}\,dx .
~~~

On any compact set of $z$ with $`\mathop{\mathrm{Re}}z\le B`$ for $B>0$, the terms of the series are bounded by $`O_B(k^{-2}(\ln k)^{3B})`$ since $`s_{k+1}\gg L(k+1)`$. Thus the right hand side is entire. For the moment estimate group the gaps by $`l\le\ln k<l+1`$. Each group has total length $O(e^{-l})$, and on it $`\ln(1/x)\le C_0+3\ln(l+2)`$. For large $r$, the maximum over $l\ge0$ of

~~~math
          e^{-l/(2r)}(C_0+3\ln(l+2))
~~~

is $O(\ln(r+2))$. More precisely the maximum is at most $3\ln r+O(1)$. Up to $l=6r$ this follows by discarding the exponential, and beyond $6r$ the expression decreases. Taking the $r$-th power and summing with the remaining $e^{-l/2}$ gives (10), enlarging the additive constant to absorb the fixed multiplier and the bounded logarithm on $`[s_m,1]`$. This argument gives the size of the rounding contribution at every order. Controlling the union of the jump intervals near zero is the remaining problem.

No particular starting index has to be certified for (11). For a definition starting at $k=3$, keep just the intervals with $`0<b_k<s_k\le1`$ and take their union. This changes the eventual union by at most finitely many intervals at positive distance from zero, so the moment error is $`O(C_1^r)`$ and the same alternative and test hold.
