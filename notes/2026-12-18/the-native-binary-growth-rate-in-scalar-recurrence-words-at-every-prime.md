# The native binary growth rate in scalar recurrence words at every prime

Let $Y_m(\alpha)$ count the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{m-1}$, where $\alpha$ is any nontorsion algebraic unit. Let $C_m(\alpha)$ be the probability that two independent fair binary words have equal sums. Define the two optimal rates

~~~math
 b=\inf_\alpha\lim_{m\to\infty}\frac{\ln Y_m(\alpha)}m,\qquad
 b_2=\inf_\alpha\lim_{m\to\infty}\frac{-\ln C_m(\alpha)}m .
~~~

Both limits for each unit exist and equal the infimum over the widths. Concatenation gives $Y_{m+l}\le Y_mY_l$ and $C_{m+l}\ge C_mC_l$.

Fix any function $L(n)\to\infty$. For each odd prime $p$, put $n=\lceil\log_2p\rceil$. Use every squarefree monic $F\in\mathbb F_p[T]$ with degree $f$ satisfying

~~~math
       20\ln n\le f\le\min(n,L(n)\ln n)
~~~

and with every root nonzero of multiplicative order greater than $2n\ln n$ in its residue field. In $A=\mathbb F_p[T]/F$ put $x=T\bmod F$. For an $\mathbb F_p$-linear functional $\ell:A\to\mathbb F_p$, use the scalar word with successive weights $\ell(1),\ell(x),\ldots,\ell(x^{n-1})$. Its endpoint is an ordinary subset sum in $C_p$. The weights obey the recurrence $F$ and can involve several geometric progressions over extension fields. Write $Y_n(\ell,F)$ and $C_n(\ell,F)$ for its support size and collision probability. Take the lower median of the support sizes over all functionals and the arithmetic mean of the collision probabilities.

**Theorem.** Along the entire sequence of primes,

~~~math
 \begin{aligned}
  \lim_{p\to\infty}\frac1n\ln\min_F {\rm med}_{\ell}Y_n(\ell,F)&=b,
  \\ \lim_{p\to\infty}\frac{-1}{n}\ln\max_F {\mathbb E}_{\ell}C_n(\ell,F)&=b_2 .
 \end{aligned}
 \tag{1}
~~~

The test families are nonempty for all sufficiently large primes. The lower bound for each limit uses every eligible recurrence. The upper bound uses one recurrence per prime, obtained from a fixed unit by taking roots of dyadic order. Thus an independent lower support exponent $s$ along any single unbounded sequence of primes implies that *every* nontorsion unit has logarithmic Mahler measure at least $s$. The same conclusion holds for the collision exponent. At thresholds $0<s\le\ln2$ this forces the unsigned modular partition count to have exponential base exactly $64$. Its positive lower estimate at one fixed threshold remains open. [Modular partition theorem](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#a-positive-count-with-sharp-exponential-benchmark-64)

For comparison, the published equivalence for single geometric progressions has a different prime quantifier. For every $\epsilon>0$ there must exist $\delta>0$ such that at most $O_\epsilon(X^\epsilon)$ primes up to $X$ admit a multiplier of order at least $(\log_2p)\log_2\log_2\log_2p$ with $Y_n(x)\le p^\delta$. The published definition tests all polynomial degrees through $\lfloor\log_2p\rfloor$. At odd primes the sets are nested, and the largest degree gives exactly the $n$ sites here. Equation (1) uses recurrence words to recover the optimal rates along every prime subsequence. [Original finite-field equivalence, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## Scalar projections and small supports

Write $Y_n(A)$ and $C_n(A)$ for the unprojected word at $x$. Any difference of two distinct elements of $A$ lies in the kernel of a uniform functional with probability $1/p$. Thus any specified set of $D$ endpoints projects injectively with probability at least $1-\binom D2/p$. For $D=\min(Y_n(A),\lfloor\sqrt p/2\rfloor)$ this exceeds one half. In particular the median is at least $D$ and at most $Y_n(A)$. For collisions, conditioning on whether the two endpoints in $A$ coincide gives the exact identity

~~~math
        {\mathbb E}_\ell C_n(\ell,F)=C_n(A)+(1-C_n(A))/p.
        \tag{2}
~~~

## One common characteristic-zero factor

If the binary word has a collision in $A$, its signed difference gives a monic integer polynomial $Q$ with constant coefficient $\pm1$, degree less than $n$ and coefficients of absolute value at most one. Trim off zero ends and adjust the sign, using that $x$ is invertible. Then $F$ divides its reduction modulo $p$.

Take a $\mathbb Q$-basis $E_1,\ldots,E_v$ from all signed differences of colliding words in $A$, so $v\le n$. There are integers $0\le a_i\le n$ such that $E=\sum a_i E_i$ avoids every irreducible factor of $Q$ failing to divide the whole basis. Indeed each such factor rules out at most a fraction $1/(n+1)$ of the coefficient grid by fixing all but one coefficient. There are fewer than $n$ factors. Consequently every irreducible factor of $Q$ dividing $E$ divides every signed collision. Also $F$ divides $E$ modulo $p$.

Let $D$ be the product of the irreducible factors of $Q$ dividing $E$, with their full multiplicities in $Q$. Write $Q=DB$. The nonzero integer $|\mathop{\mathrm{Res}}(B,E)|$ is at most $(3n^3)^{2n}$. Indeed it is the absolute value of the first nonzero coefficient of $\mathop{\mathrm{Res}}_T(Q,E+Z)$ as a polynomial in $Z$. Each root of $D$ contributes a factor $Z$ and the remaining product at $Z=0$ is $\mathop{\mathrm{Res}}(B,E)$. On $|Z|=1$, the Euclidean norms of the Sylvester rows are at most $3n^3$, since $`\|E\|_2\le n^{5/2}`$. Hadamard's inequality and Cauchy's estimate give the bound. If $B=1$ interpret the resultant as one.

If no factor of $D$ had a root of $F$ in its reduction, then $F$ would divide both $B$ and $E$ modulo $p$. Multiplication by $E$ on $\mathbb Z[T]/B$ would have nullity at least $f$ after reduction, so $p^f$ would divide its nonzero determinant. For $B=1$ the divisibility $F\mid B$ is already impossible. For all sufficiently large $n$, $p^f>(3n^3)^{2n}$. Therefore some irreducible factor $P$ of $D$ has a root of $F$ in its reduction and divides all signed collisions in $A$.

This $P$ is a unit polynomial and is noncyclotomic. If it were $\Phi_t$, its reduction would have all root orders at most $t$ and $\varphi(t)<n$. But $t/\varphi(t)\le1+\log_2t$ since the $`i`$th distinct prime divisor is at least $i+1$. For sufficiently large $n$, every $t>2n\ln n$ has $t/(1+\log_2 t)>n$. This contradicts the order requirement. Thus for a complex root $\alpha$ of $P$ the native word identifies every pair of words identified in $A$. It follows that $Y_n(A)\ge Y_n(\alpha)\ge e^{bn}$ and $C_n(A)\le C_n(\alpha)\le e^{-b_2 n}$. These bounds also hold for the collision-free word, whose support size is $2^n$.

The fixed-unit support estimate $Y_l(\alpha)\le l^{O_\alpha(1)}M(\alpha)^l$ follows by counting lattice points in embedding coordinates, or from the power-basis zonotope estimate. As $C_l\ge1/Y_l$, the degree-ten benchmark gives $b_2\le b\le\ln M(P_0)<(\ln2)/2$. Thus the truncation at $\lfloor\sqrt p/2\rfloor$ and the term $1/p$ in (2) preserve both asymptotic lower exponents. [Power-basis estimate](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

## A witness at each individual prime

Fix a nontorsion unit $\alpha$ of degree $d$ and logarithmic Mahler measure $H>0$. At an arbitrary large prime $p$ let $z$ be a root of its reduced minimal polynomial, of degree $f_0\le d$ and order $r$. Since $p$ divides the nonzero norm of $\alpha^r-1$, direct expansion over the embeddings gives $\ln p\le d\ln2+rH$. In particular $r\gg_\alpha n$ at every sufficiently large prime.

Choose a power of two $j$ in $[C_\alpha\ln n,2C_\alpha\ln n]$ with a fixed $C_\alpha$ large enough that $j/2\ge20\ln n$ and $jr>2n\ln n$. For every Frobenius conjugate $z'$ of $z$, take all solutions of $y^j=z'$ having **exact** order $jr$. Their product polynomial, with one monic linear factor per root, is Frobenius stable and squarefree. There are at least $j/2$ such roots per conjugate. Indeed among the primitive $`jr`$th roots the map $y\mapsto y^j$ surjects onto the primitive $`r`$th roots, with fibers of size $\varphi(jr)/\varphi(r)$, equal to $j$ for $r$ even and $j/2$ for $r$ odd. Surjectivity follows by lifting a unit residue modulo $r$ to a unit residue modulo $jr$. All orders used are prime to $p$.

Call this product $F$. Its degree lies between $j/2$ and $dj$, which meets both degree bounds eventually for any chosen $L(n)\to\infty$. The quotient $A$ satisfies $P_\alpha(x^j)=0$ for the native minimal polynomial $P_\alpha$ of $\alpha$. Consequently evaluation $\alpha\mapsto x^j$ defines a ring homomorphism $\mathbb Z[\alpha]\to A$. Partition the first $n$ exponents by their residues modulo $j$ and let $l_a$ be the lengths of the resulting progressions. Reducing each native word of length $l_a$ along the homomorphism gives

~~~math
     Y_n(A)\le\prod_{a=0}^{j-1}Y_{l_a}(\alpha),\qquad
     C_n(A)\ge\prod_{a=0}^{j-1} C_{l_a}(\alpha).
~~~

For the second inequality, simultaneous equality of native endpoints on all progressions implies equality in $A$. The underlying bits on these progressions are independent. Since all $l_a$ equal $\lfloor n/j\rfloor$ or $\lceil n/j\rceil$ and tend to infinity, normalizing and taking the upper limit gives the respective native rates at $\alpha$. Projecting can only reduce support and increase collision probability. Taking the infimum over fixed $\alpha$ proves (1).

If $p\equiv3,5\bmod8$, one can require $F$ to be irreducible along this subsequence. Select a single root $y$ of exact order $jr$. Its degree is at least $\mathop{\mathrm{ord}}_j(p)=j/4$ for dyadic $j\ge8$. Indeed $v_2(p^2-1)=3$, and each further squaring of $p^2$ adds one to this valuation. It is at most $dj$ since it solves $P_\alpha(T^j)=0$. Increase $C_\alpha$ to retain the degree lower bound. The same homomorphism and both progression estimates apply.

The argument recovers the optimal native exponents, without identifying them with the exact Mahler infimum. Their positivity is equivalent to a positive Mahler gap by the fixed-unit upper bound above and the known native maximum-atom estimate in the other direction. [Native maximum-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## One common scalar for recurrences with few coefficients

Let $\tau=M(P_0)$ be the degree-ten benchmark, let $J$ be the least power of two at least $20\ln n$, and put $l=\lceil n/J\rceil$. Choose any $D(n)\to\infty$. Use only

~~~math
       F(T)=Q(T^J),\qquad Q\in\mathbb F_p[T]\ \text{monic irreducible},
       \qquad \deg Q\le D(n),\quad f=J\deg Q\le n .
~~~

Require every root of $F$ to have order greater than $2n\ln n$, and require $Q$ to divide a nonzero polynomial of degree below $l$ with coefficients in $`\{-1,0,1\}`$. Since $p$ is odd and $Q(0)\ne0$, $F$ is squarefree. For $k<n$, evaluate the degree-below-$`f`$ remainder of $T^k$ modulo $F$ at $t\in\mathbb F_p$. By monic division the weight at $aJ+i<n$, $0\le i<J$, is

~~~math
                    t^i\big(T^a\bmod Q\big)(t^J).
 \tag{3}
~~~

Write $Y_n(t,F),C_n(t,F)$ for the resulting scalar support and collision probability. Outside at most $p^{\log_2\tau+o(1)}$ values of $t$ at each prime, **one common $t$ works for every candidate**. The two limits in (1) hold with the median and mean replaced by these single evaluations and the optima taken over this restricted family. This allows $t$ to be a primitive root, since $\varphi(p-1)\ge(p-1)/(1+\log_2(p-1))$.

### Which recurrences suffice

A unit arbitrarily close to either optimal rate can be chosen with $H=\ln M(\alpha)<\ln2$. Indeed both optimal rates are at most $\ln\tau<(\ln2)/4$, whereas the native maximum-atom inequality bounds both rates below by $(1-e^{-2H})/2$, at least $3/8$ if $H\ge\ln2$. For this fixed unit any residual root $z$ at a sufficiently large prime has order $r>n/2$ by the norm estimate above. For even $r$, set $v=z$ and $e=1$. For odd $r$, set $v=-z^{(r+1)/2}$ and $e=2$. In both cases $v^e=z$, the order of $v$ is even and at least $r$, and $v\in\mathbb F_p(z)$. Its minimal polynomial $Q$ has degree at most the fixed degree of $\alpha$. All $`J`$th roots of each conjugate of $v$ have order $`J\,\mathrm{ord}(v)`$, since $J$ is dyadic and $\mathrm{ord}(v)$ is even. This verifies the order condition.

In $A=\mathbb F_p[T]/Q(T^J)$ there is a homomorphism $\mathbb Z[\alpha]\to A$ with $\alpha\mapsto x^{eJ}$, since the native minimal polynomial vanishes at every conjugate of $v^e$. The progression argument with $eJ$ progressions bounds the vector support exponent or the vector collision exponent from above by the corresponding rate at $\alpha$, up to $o(1)$. Each rate chosen is strictly below $\ln2$, so the vector word has a collision at every sufficiently large prime. Decomposing its nonzero signed difference by exponent classes modulo $J$ gives a nonzero signed polynomial of degree below $l$ divisible by $Q$. Indeed $1,x,\ldots,x^{J-1}$ are a basis over $\mathbb F_p[x^J]$ by monic division. This proves existence of the restricted witnesses at every large prime. The earlier lower bounds for the vector word use only $20\ln n\le f\le n$ and the root-order condition.

### Preserving all the scalar counts at once

There are at most $l3^l$ candidates, by counting the distinct irreducible factors of each short signed polynomial. Set $B=\lfloor\tau^n\rfloor$. For each $F$ choose $k=\min(Y_n(A),B)$ distinct vector endpoints. Two distinct representatives of degree below $f$ evaluate equally at at most $f-1$ values of $t$. Thus the number of colliding pairs among the $k$ points summed over all $t$ is at most $(f-1)\binom{k}{2}$. Fewer than $k/2$ images require at least $k/2$ colliding pairs, so this happens at most $fk$ times. Applying the same root bound with the collision probability weights gives

~~~math
       \sum_{t\in\mathbb F_p}\big(C_n(t,F)-C_n(A)\big)\le f-1 .
~~~

Thus at most $fB$ choices have excess greater than $1/B$. Outside a common set of size at most $2nl3^lB=p^{\log_2\tau+o(1)}$, every candidate satisfies

~~~math
       Y_n(t,F)\ge\tfrac12\min(Y_n(A),B),\qquad
       C_n(t,F)\le C_n(A)+1/B .
~~~

Since $b_2\le b\le\ln\tau$, these preserve both lower exponents even at equality. Projection can only decrease support and increase collision probability, so the witnesses give the upper exponents uniformly in $t$.

### An ordinary geometric progression in each direction

For $Q(T)=T-v$ the weights in (3) become $t^i v^a$. Thus one may test rectangular arrays of ordinary powers of two elements of $\mathbb F_p$, with the last row shortened to give exactly $n$ sites. Along any density-one set of primes the **lower limits** of the two normalized optima restricted to these linear candidates are $b$ and $b_2$, respectively, for any choices of $t$ outside the exceptional sets above. Give an empty family the support $2^n$ and collision probability $2^{-n}$. The lower bounds hold at every prime. For the opposite inequalities, every fixed near-minimizing unit has a degree-one root at a positive density of primes, including the completely split primes of its normal closure. At those primes $v\in\mathbb F_p$ in the witness construction, so $Q$ is linear. Arbitrarily close choices of unit prove both liminf claims. The all-prime limit uses the larger recurrence family. [Chebotarev application to marked roots](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

The freedom to choose $t$ matters. At primes where $P_0$ has a degree-one root $z$, take the corresponding $v$ above. Then $v$ reduces a root of one of the two fixed signed polynomials $P_0(T)$ and $P_0(T^2)$. All their complex roots are algebraic units of bounded degree and measure. The signed relation qualifies $T-v$ for the restricted family once $l>20$. For an integer $t$, group the binary sums by $a$. They are values at $v$ of integral polynomials of degree below $l$ with coefficients of magnitude at most $J\max(1,|t|)^J$. For a fixed algebraic lift $\beta$, the number of such native endpoints is at most
$\exp(l\ln M(\beta)+O_\beta(\ln l+\ln J+J\ln(2+|t|)))$.
Indeed the embedding box has side lengths $O(lJ\max(1,|t|)^J\max(1,|\sigma\beta|)^l)$ in each real coordinate, using both coordinates at complex places. Thickening by one fixed fundamental cell bounds its lattice-point count. Reduction only lowers that count. Thus for each fixed integer $t$ these examples have normalized scalar support exponent tending to zero on this positive-density prime set. The same holds uniformly for integer representatives with $\ln(2+|t|)=o(n/J)$.
