# Two readings of one integer word

There is an exact common threshold for three finite tests. One uses a gcd at a single prescribed power of two. The second asks for one simultaneous collision in a prime cycle. The third uses a polynomial gcd. The logarithm of the threshold, divided by the prime stride plus one, converges to the infimum of positive log Mahler measures.

The [earlier prime-stride criterion](../2026-12-19/one-early-binary-collision-and-one-prime-stride-at-every-degree.md) uses two independently chosen collisions. Here one signed word supplies both readings. The integer test fixes the evaluation point in advance, and the rank test at the end uses the same family of words at every smaller degree.

## A test using only integers

Take a prime $r\ge17$ and put

~~~math
  m=\lfloor\sqrt r\rfloor,\qquad
  Y=2^{8mr^2},\qquad X=Y^2,\qquad
  D=\left(\prod_{j=1}^{2m^2}(X^j-1)\right)^m .
~~~

For an integer word $`(a_0,\ldots,a_m)`$ with $`a_0\ne0`$ and cost $`B=\sum_i|a_i|\le 2^{r+1}`$ form

~~~math
   U=\sum_{i=0}^m a_iX^i,\qquad
   V=\sum_{i=0}^m a_i X^{ri},\qquad
   G=\gcd(U,V),\qquad W=\frac{G}{\gcd(G,D)} .
~~~

Let $`B_r`$ be the minimum cost giving $W>Y$. The cap makes the search finite. Both readings are nonzero by domination of their leading term.

**Remaining inequality.** Prove that there exists an absolute $c>0$ such that for infinitely many prime $r$, every word of cost below $\exp(cr)$ satisfies

~~~math
                      \boxed{G\le Y\gcd(G,D).}                        \tag{1}
~~~

One may take $`c<\ln2`$. This is equivalent to uniform exponential growth of ordinary binary subset sums. The finite equivalence and the limit below do not prove (1).

## The same threshold in a prime cycle

Instead of the condition $W>Y$, ask that there exist a prime $`Y<p\le Y^{10m}`$ and a nonzero residue $x$ of multiplicative order at least $`\lceil\log_2 p\rceil`$ such that

~~~math
              \boxed{\sum_i a_i x^i=\sum_i a_i x^{ri}=0\bmod p.}      \tag{2}
~~~

The minimum is **exactly the same**. Equivalently, two different words of nonnegative digits give identical sums at both multipliers. Their first digits differ. After cancelling common digits at each site, their combined digit sum is the cost.

In fact, for **every** word below the stricter cap $`B<2^{r+1}`$ the two tests agree, and both are equivalent to

~~~math
 \begin{gathered}
     F(T)=\sum_i a_i T^i,\qquad
     F(\alpha)=F(\alpha^r)=0
     \\ \text{for some nontorsion algebraic unit }\alpha .
 \end{gathered}                                                       \tag{3}
~~~

## The quantitative bound

For $s\ge2$ let $`h_s`$ be the least positive $\ln M(P)$ for monic irreducible integer polynomials of degree at most $s$ and constant term $\pm1$. It exists since a degree and measure bound gives a coefficient bound, and $T^2-T-1$ is available. Then

~~~math
    \boxed{\displaystyle
      h_{\lfloor m/2\rfloor}\le
      \frac{\ln B_r}{r+1}
      \le h_{\lfloor m/2\rfloor}+\frac{m\ln2}{r+1}.}                 \tag{4}
~~~

Thus the finite error refers to the indicated degree cutoff. There is no estimate here for the difference between that cutoff and the unrestricted infimum $`h_*=\inf_s h_s`$. In particular $`\ln B_r/(r+1)\to h_*`$ along all primes. A positive lower bound along any unbounded subsequence would suffice by the [equivalence with ordinary binary growth](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums).

For a generating function interpretation, $`\sum_{r\ge17,\ r\ {\rm prime}} z^r/B_r`$ has radius $`\exp(h_*)`$ by the root test. There is also a positive Abel average with no prime density estimate needed,

~~~math
   \lim_{z\uparrow1}
     \frac{\sum_{r\ge17,\ r\ {\rm prime}} z^r(\ln B_r)/(r+1)}
          {\sum_{r\ge17,\ r\ {\rm prime}} z^r}=h_* .                \tag{5}
~~~

Indeed the denominator diverges, so every fixed prefix has vanishing weight and (4) controls the tail. Positivity of this limit is precisely the missing assertion.

## Removing torsion and taking a resultant

Divide $F$ by its content and all its cyclotomic factors with multiplicity, leaving $`F_0\in\mathbb Z[T]`$. A cyclotomic polynomial of degree at most $m$ has order $j\le2m^2$ since $\varphi(j)^2\ge j/2$ by the prime power formula. The removed cyclotomic product evaluated at $X$ divides $D$.

The condition $`a_0\ne0`$ excludes a common power of the base coming from initial zero digits. In (2) no removed cyclotomic factor vanishes at $x$ since the order exceeds $2m^2$. It suffices to remove factors in the first slot.

Consider the integer $`R=\mathop{\mathrm{Res}}(F_0(T),F(T^r))`$. In (2) it is divisible by $p$. For the integer test, write $b$ for the content. At each prime the valuation of $G$ is bounded by the sum of the valuations of $b$, $D$ and $`\gcd(F_0(X),V)`$, by looking at the two slots. As this last gcd divides $R$ by the integral resultant identity, we have $W\mid bR$. If $R\ne0$, its product over the roots of $`F_0`$, including the leading coefficient factor, gives

~~~math
      |bR|\le B^{1+m} M(F_0)^{mr}
             \le B^{1+m+mr}\lt Y .
~~~

Here $`M(F_0)\le M(F)\le B`$ by multiplicativity and the circle bound. This contradicts either test. Thus there is a common nonzero root $\alpha$ which is not a root of unity.

## The effect of the prime stride

Put $K=\mathbb Q(\alpha)$, $K'=\mathbb Q(\alpha^r)$ and $`e=[K:K']\le m<r-1`$. The relative norm $\eta$ of $\alpha$ satisfies $\eta^r=(\alpha^r)^e$. Choose integers $u,v$ with $ue+vr=1$. Then $\gamma=\eta^u(\alpha^r)^v$ belongs to $K'$ and $\gamma^r=\alpha^r$. If $\alpha\ne\gamma$, their ratio would generate the $`r`$th cyclotomic field inside $K$, contradicting $[K:\mathbb Q]\le m$. Thus the degree is preserved.

Write $`P,P_r`$ for the primitive irreducible integer polynomials of $\alpha,\alpha^r$ with positive leading coefficients. We have $`M(P_r)=M(P)^r`$. Indeed the resultant of $T^r-Z$ and $P(T)$ in $T$ has roots the $`r`$th powers of the conjugates without repetitions, and leading coefficient of absolute value $`|\mathop{\mathrm{lc}} P|^r`$. It is primitive since modulo any prime the reduction of $P$ is a nonzero polynomial coprime to $T^r-Z$ over the rational function field in $Z$. This also covers primes at which the degree of $P$ drops because the first polynomial is monic in $T$.

Since $M(P)>1$ by Kronecker's theorem, the two factors are distinct. Both divide $F$, so

~~~math
              (r+1)\ln M(P)\le\ln B,\qquad
              2\deg P\le m.                                        \tag{6}
~~~

For $`B<2^{r+1}`$ the measure is below two, forcing both the leading and constant coefficients of $P$ to have absolute value one. This proves (3) and the required lower bound.

## Returning to one prescribed base

Suppose (3) holds under the strict cap. Put $d=\deg P$, $`H=\ln M(P)<\ln2`$. Both $F(T)$ and $F(T^r)$ are divisible by $P(T)$. Therefore $G$ is a multiple of $`|P(X)|\ge(X-2)^d`$, since each conjugate has modulus below two. For each $j$,

~~~math
  \gcd(P(X),X^j-1)\le|\mathop{\mathrm{Res}}(P,T^j-1)|
                                  \le 2^d e^{jH}.
~~~

None of these resultants vanish. Consequently

~~~math
    \log_2\gcd(P(X),D)\le m\sum_{j\le2m^2}(d+j)
                 \le 4m^5\le\tfrac12\log_2 Y .
~~~

For the middle inequality use $d\le m/2$ and $m\ge4$. As $n/\gcd(n,D)$ is increasing under divisibility, $W\ge (X-2)^d/\sqrt Y>Y$.

## Finding a prime in the stated finite range

Keep the same unit and put $Z=Y^6$. Consider the product of $`|P(i)|`$ for the $Z$ integers $`Z<i\le2Z`$. Its log is at least $dZ\ln(Z-2)$. We give the prime count to ensure that the order condition in (2) holds within the finite range.

For a prime $p\le Y$ factor $P$ over the algebraic closure of the local field, normalizing $`v_p(p)=1`$. For a single root $\lambda$ and $t>0$, the integers with $`v_p(i-\lambda)\ge t`$ occupy at most one class modulo $p^{\lceil t\rceil}$. The valuations are nonnegative by integrality and bounded by $d\ln(3Z)/\ln p$ since they sum over the roots to $`v_p(P(i))`$. Integrating the count in $t$ gives

~~~math
      \sum_i v_p(i-\lambda)\le Z/(p-1)+d\ln(3Z)/\ln p .
~~~

Summing over roots and primes, the small primes contribute at most

~~~math
        d Z (2\ln Y+2)+d^2 Y\ln(3Z)
~~~

to the log product. Indeed $`\sum_{p\le Y}(\ln p)/p\le2\ln Y`$ by counting multiples in $Y!$, and $`\sum_{n\ge2}(\ln n)/(n(n-1))\le2`$ by $\ln n\le\sqrt{n-1}$ for $n\ge2$ and $`\sum_{j\ge1}1/((j+1)\sqrt j)\le 1/2+1/(3\sqrt2)+\int_2^\infty dx/((1+x)\sqrt x)<2`$ by monotonicity.

The primes above $Y$ thus contribute at least $2dZ\ln Y$. Each such prime has at most $d$ residue roots and so contributes at most $d^2(Z/Y+1)\ln(3Z)$. There are at least $Y/(7d)$ distinct such primes. All are at most $(3Z)^d\le Y^{10m}$.

If a residue root of $P$ has order at most $Y^{1/4}$, the corresponding prime divides the nonzero integer

~~~math
       \prod_{1\le j\le Y^{1/4}}|\mathop{\mathrm{Res}}(P,T^j-1)|.
~~~

Its base-two logarithm is at most $`dY^{1/4}+Y^{1/2}<Y/(7d)`$. Hence there is a prime on the list with a root $x$ of order above $`Y^{1/4}>10m\log_2 Y`$. This gives (2) since $P$ divides both polynomial readings.

## Existence below the cap and the upper bound

Take a unit attaining $`h_{\lfloor m/2\rfloor}`$ and use $`F=P P_r`$. This has degree at most $m$ and cost at most

~~~math
              2^{2\deg P} M(P)^{r+1}
                       \le 2^m\exp((r+1)h_{\lfloor m/2\rfloor})
~~~

by expanding the products of linear factors. Even if this estimate exceeds the strict cap, the same construction with $T^2-T-1$ has cost at most $`16((1+\sqrt5)/2)^{r+1}<2^{r+1}`$ for $r\ge17$. Thus a candidate below the strict cap always exists. Both minima lie there, agree by the equivalence, and satisfy (4).

## All degree cutoffs in one finite test

Keep the same $r,m,Y$. For fixed admissible $p,x$ let $\mathcal V(A)$ be the rational span of the words satisfying (2) of cost at most $A$, now **allowing** $`a_0=0`$. Define $`B_{r,s}`$ to be the least $A$ at which some admissible $p,x$ gives

~~~math
                     \dim\mathcal V(A)\ge m+1-2s .
~~~

For each integer $2\le s\le\lfloor m/2\rfloor$ one has simultaneously

~~~math
     \boxed{\displaystyle
       h_s\le\frac{\ln B_{r,s}}{r+1}
                   \le h_s+\frac{2s\ln2}{r+1}.}                     \tag{7}
~~~

To see the lower bound we need the same factor for all relations at a given $p,x$. Suppose a nonzero relation has cost below $2^{r+1}$. Divide off any initial power of $T$, which preserves both congruences. Choose an irreducible primitive factor $P$ vanishing at $x$ modulo $p$. The content is below $p$ and the order excludes cyclotomic factors. The preceding resultant proof with $P$ in the first slot shows that $P$ is a unit polynomial and (6) holds. For **any** other nonzero relation $A(T)$ of cost below that cap, both resultants

~~~math
             \mathop{\mathrm{Res}}(P,A(T)),\qquad
             \mathop{\mathrm{Res}}(P,A(T^r))
~~~

vanish modulo $p$ and have absolute value below $p$ by the very same root bound. Thus $`P P_r`$ divides every such relation. The space of multiples has dimension $m+1-2\deg P$, so the rank requirement forces $\deg P\le s$. The reverse bound follows by taking a minimizing $P$ and using all shifts of $`P P_r`$ through degree $m$ at the same prime and root. As before, the golden ratio supplies a candidate below the strict cap of rank at least $m-3$.

For even $m$ the largest $s$ in (7) uses rank one and its threshold is exactly $`B_r`$ by shifting off initial zeros. For odd $m$ it uses rank two. Formula (4) applies to rank one in either parity.

There is also exact recovery for each minimizing polynomial at its own prime and root. In fact take any monic irreducible polynomial $P$ of a nontorsion unit with degree at most $m/2$ and $M(P)\le(1+\sqrt5)/2$. Then $`2^m M(P)^{r+1}<2^{r+1}`$ for $r\ge17$, so at the prime furnished by the construction the monic gcd $J$ of the nonzero relations of cost below $2^{r+1}$ is precisely $`P P_r`$. Moreover

~~~math
                      \gcd(J(T),J(T^r))=P(T)
~~~

with monic normalization. Indeed a root of $`P_r`$ raised to the $`r`$th power has log measure $r^2\ln M(P)$ by applying the degree argument twice. Such a root cannot be shared. Thus the single finite family contains the full polynomials giving all the degree minima. The sizes of the family and the integers in it make this a theoretical reduction.

## What the derivatives at one detect

Let $`F(z)=\sum_{r\ge17,\ r\ {\rm prime}}z^r/B_r`$, reusing the letter for the series. **Every fixed derivative is finite at one**, even without the uniform gap. But their growth has the exact limit

~~~math
 \boxed{\displaystyle
     \lim_{n\to\infty}\left(\frac{F^{(n)}(1)}{n!}\right)^{1/n}
        =\frac{1}{e^{h_*}-1},}                                       \tag{8}
~~~

where the right side is infinite for $`h_*=0`$. Moreover one can replace $F^{(n)}(1)/n!$ by the genuinely finite sum

~~~math
     C_n=\sum_{\substack{n\le r\le n(\ln n)^4\\ r\ {\rm prime}}}
                                  \binom rn\frac1{B_r}
                       \qquad(n\ge17).                              \tag{9}
~~~

Thus it suffices to bound $`C_n`$ by $A^n$ with **one fixed** $A$ along any unbounded sequence of $n$. The unconditional estimate obtained here is

~~~math
             C_n^{1/n}\ll \left(\frac{\ln n}{\ln\ln n}\right)^3 .
~~~

To prove these assertions, (4) and the [one-variable bound (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) give
$`\ln B_r\gg r(\ln\ln r/\ln r)^3`$. This ensures absolute convergence of every differentiated series up to the circle. It also bounds the discarded tail in (9) by $\exp(-\Omega(n\ln n))$. Indeed for $r\ge n(\ln n)^4$,

~~~math
       \ln\binom rn\le n(1+\ln(r/n))=o(r/(\ln r)^3)
~~~

uniformly. The ratio is largest at the lower endpoint for large $n$, as seen by differentiation. On dyadic intervals the remaining exponent $-c r/(\ln r)^3$ has magnitude at least a fixed multiple of $2^{j/2} n\ln n$ on interval $j\ge0$, enough to sum even over all integers. On the retained range use $`\ln B_r\ge a_n r`$ with $`a_n=c'(\ln\ln n/\ln n)^3`$ for sufficiently small $c'>0$. Summation over integers gives the claimed unconditional bound by

~~~math
        \sum_{r\ge n}\binom rn e^{-a r}
                    =\frac{1}{1-e^{-a}}\frac1{(e^a-1)^n}
                           \qquad(a>0).
~~~

When $`h_*>0`$ take $`a=h_*`$ in this same upper estimate by (4). For the reverse inequality fix **any** $`a>h_*`$. Then $`B_r\le e^{ar}`$ for all sufficiently large primes. By the prime number theorem choose primes $`r_n`$ with $`r_n/n\to t=1/(1-e^{-a})`$. They fall in (9) eventually. Stirling's formula applied to this single term gives

~~~math
       \liminf_{n\to\infty}\frac{\ln C_n}{n}
            \ge t\ln t-(t-1)\ln(t-1)-at=-\ln(e^a-1).
~~~

Let $a$ decrease to $`h_*`$. This proves (8) for both sums, including divergence of the roots when $`h_*=0`$. Merely establishing convergence of every regularized moment would therefore miss the distinction. The required constant bound on the roots is open.
