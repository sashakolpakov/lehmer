# All finite lists of growth rates at consecutive powers

## Two fixed positive targets in one prime cycle

For a prime $p$ put $n=\lceil\log_2 p\rceil$, $m=\lfloor\sqrt{n/\ln(n+1)}\rfloor$. For each $y\in\mathbb F_p^\times$ count ordinary binary subset sums, using natural logs,

~~~math
          S_v(y)=\sum_{i=0}^{v-1}\{0,y^i\},\qquad
          L_v(y)=\frac1v\ln |S_v(y)|,\qquad
          I_v(y)=\ln\frac{|S_{v+1}(y)|}{|S_v(y)|} .
~~~

An observation at stride $j$ for $x$ is admitted if $x$ has order at least $m^2$, $1\le j\le m$ and $L_m(x^j)\le1/200$. Its value is $L_n(x^j)$.

Use the two numbers

~~~math
                       a=\frac1{400},\qquad b=\frac{\sqrt2}{400}.
~~~

**Theorem.** Uniform positive exponential growth of binary subset sums is equivalent to the following assertion. There is an absolute $\delta>0$ such that at every sufficiently large prime and every pair of admitted consecutive strides $j,j+1$ for the same $x$,

~~~math
       \boxed{\displaystyle
         \max\{|L_n(x^j)-a|,\ |L_n(x^{j+1})-b|\}\ge\delta .}          \tag{1}
~~~

It suffices that this hold on a proportion tending to one of the primes at any unbounded sequence of bit lengths. Both target counts grow exponentially. The unresolved estimate in (1) concerns joint approximation.

More generally, if uniform growth fails, take any finite list $t_0,\ldots,t_{s-1}$ in $(0,1/200)$, repetitions allowed. Fix $\delta>0$. There is a fixed starting index $J$, as large as desired, such that a positive proportion of the primes at **every** sufficiently large bit length admit $\gg m$ distinct multipliers $x$, each with all $J+i$ admitted and

~~~math
      \max_{0\le i\lt s}
      \max\{|L_v(x^{J+i})-t_i|,\ |I_v(x^{J+i})-t_i|\}<\delta
                                \quad\text{for every }m\le v\le n.    \tag{2}
~~~

Each such $x$ also satisfies

~~~math
                   \sqrt p<\mathrm{ord}_p(x^j)\le(p-1)/2
                                 \qquad(1\le j\le m).
~~~

In particular the equivalence in (1) holds even when restricted to multipliers with this order condition. The proportion and the implied constant can depend on the fixed construction. Each multiplier works throughout, for both the average rate and the gain at **each single step**. By concatenating a list of all words on any fixed finite alphabet of such rates, a single sequence of consecutive powers realizes every word of any prescribed finite length up to the given tolerance.

## Separation when there is a gap

Let $h$ be the infimum of positive log Mahler measures of algebraic units. Uniform growth is equivalent to $h>0$ by the [comparison at the ordinary minimum](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths).

For admitted strides the [common spacing (1)](a-common-spacing-for-the-counts-at-powers-of-one-multiplier.md#an-arithmetic-statement-about-ordinary-binary-sums) gives approximations to $L_n(x^j),L_n(x^{j+1})$ of the form $u\lambda,v\lambda$, where $u,v$ are positive integers, both products are at most $1/200$, and $\lambda\ge h$. The errors are at most $E=2m\ln(2n)/n$. For integers at most $B$,

~~~math
      |v-\sqrt2 u|=\frac{|v^2-2u^2|}{v+\sqrt2u}
                               \ge\frac1{(1+\sqrt2)B} .
~~~

Take $B=1/(200\lambda)$ and let $D$ denote the left side of (1). Subtracting $\sqrt2$ times the first approximation from the second gives

~~~math
            \boxed{\displaystyle
                      D+E\ge\frac{200\lambda^2}{(1+\sqrt2)^2}.}        \tag{3}
~~~

This proves (1) if $h>0$. Even without that hypothesis it gives a lower bound of order $(\ln\ln n/\ln n)^6$ for $D$ since $\lambda$ is attained through degree $m/40$. A close pair therefore supplies a nontorsion unit of log measure at most $(1+\sqrt2)\sqrt{(D+E)/200}$, realized also by a multiplier at the original prime.

## Prescribing the rates

Assume $h=0$. Shrink the tolerance to keep the target intervals inside $(0,1/200)$. Choose pairwise distinct primes $q_i>s$ and one real $A$ so large that

~~~math
                      |A/q_i-t_i|<\delta/4\qquad(0\le i\lt s).
~~~

This is possible by taking $A$ large first and applying the prime number theorem to each fixed proportional interval about $A/t_i$. The number needed is fixed even at repeated targets.

Write $M=\prod_i q_i$. By the Chinese remainder theorem choose an arbitrarily large positive integer $J$ with $J\equiv-i\bmod q_i$ for every $i$. Thus

~~~math
           \gcd(J+i,M)=q_i,\qquad
                 \left|\frac{(J+i)A}{Jq_i}-t_i\right|<\delta/2
~~~

for large $J$, since no $q_i$ divides a nonzero difference of two indices.

Take a nontorsion unit $\theta$ of arbitrarily small log measure $H>0$, minimizing positive log measure through a degree cutoff, with ties broken by least degree. In $F=\mathbb Q(\theta)$ all positive powers generate $F$ and every $X^r-\theta$ is irreducible over $F$. Here is the [degree argument](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#how-a-vanishing-infimum-produces-alternation). A merger of conjugates under powering gives a lower-degree unit of log measure at most $H$ by multiplying the conjugates within a fiber. The products form one orbit with possible repetitions and preserve the total positive log modulus with repetitions. Also, a proper monic factor of degree $0<l<r$ gives a unit in $F$ whose $`r`$th power is $\theta^l$, by multiplying its roots. Its log measure is at most $lH/r$, again impossible.

Choose a positive integer $b_0\equiv1\bmod M$ such that $b_0H$ is within $MH$ of $A/J$. As $H$ can be arbitrarily small after fixing all other parameters, we can ensure

~~~math
              \left|\frac{(J+i)b_0H}{q_i}-t_i\right|
                         <3\delta/4,\qquad b_0H<1/200.
~~~

Use one root $\gamma$ of $\gamma^M=\theta^{b_0}$. For $j=J+i$ we claim that

~~~math
 [\mathbb Q(\gamma^j):F]=M/q_i,\qquad
                  H_i=\ln M(\gamma^j)=\frac{j b_0 H}{q_i}.           \tag{4}
~~~

Here $M(\cdot)$ denotes Mahler measure. Indeed $(\gamma^j)^{M/q_i}=\theta^{b_0 j/q_i}$ generates $F$. The exponent $b_0j/q_i$ is coprime to $M/q_i$. By Bézout the field contains an $`(M/q_i)`$th root of $\theta$, giving the degree by irreducibility. Multiplying the absolute logarithmic height by the degree gives (4). The same argument for exponent one gives $\ln M(\gamma)=b_0H$.

This fixes $\gamma$ before varying the prime. The numbers $H_i$ can be taken within any prescribed positive tolerance of $t_i$ by shrinking $\delta$ at the outset. Write $j_i=J+i$ and let $P_i$ be the minimal polynomial of $\gamma^{j_i}$, of fixed degree $d_i$. Include an extra index $\star$ for the multiplier itself, with $j_\star=q_\star=1$, $P_\star$ the minimal polynomial of $\gamma$, $d_\star=\deg P_\star$ and $H_\star=b_0H$.

## Returning to one prime

The [fixed-field prime count](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) in $\mathbb Q(\gamma,\sqrt\gamma)$ gives a positive proportion of primes at every sufficiently large bit length with a square reduction $y$ of $\gamma$. We can require

~~~math
                        m\sqrt p<\mathrm{ord}_p(y)\le(p-1)/2 .
~~~

Indeed, use the [small-order exclusion for a fixed unit](../2026-12-17/forcing-an-equilateral-triangle-among-ordinary-subset-sums.md#forcing-the-prescribed-shape-at-primes-with-slow-growth) with a slightly larger upper endpoint. For $X<p\le2X$ put $Y=\sqrt X/\ln X$. Orders through $Y$ force $p$ to divide the product of the nonzero norms of $\gamma^a-1$ for $1\le a\le Y$. Its log absolute value is $O_\gamma(Y^2)$, costing $o(X/\ln X)$ primes. For an order $u$ with $Y<u\le m\sqrt p$ the complementary divisor $(p-1)/u$ also exceeds $Y$ for large $X$, since $m=o(\ln X)$. The smaller of these divisors lies in $(Y,\sqrt{2X}]$. By [Ford's shifted-prime divisor estimate](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#removing-the-remaining-narrow-interval-of-divisors) this costs $o(X/\ln X)$ primes as well, because $\ln(\sqrt{2X}/Y)/\ln Y\to0$. The upper bound follows from the square reduction.

## Many roots and exact binary partitions

Put

~~~math
                       B_0=b_0 M\prod_{i=0}^{s-1}j_i .
~~~

For every $\ell\ge1$ coprime to $B_0(p-1)$ let $x_\ell$ be the unique solution of $x_\ell^\ell=y$. Its order equals that of $y$. Hence every $x_\ell^j$ with $1\le j\le m$ has order in $(\sqrt p,(p-1)/2]$. Distinct indices $\ell\le m$ give distinct multipliers since the common order exceeds $m$.

Choose $\gamma_\ell^\ell=\gamma$. For every index $i$, including $\star$, the minimal polynomial of $\gamma_\ell^{j_i}$ is

~~~math
                           P_i(T^\ell).                               \tag{5}
~~~

Indeed $(\gamma_\ell^{j_i})^{\ell M/q_i}=\theta^{b_0j_i/q_i}$ generates $F$. As $b_0j_i/q_i$ is coprime to $\ell M/q_i$, the same Bézout and irreducibility argument as in (4) gives relative degree $\ell M/q_i$ over $F$, hence absolute degree $\ell d_i$. This proves (5). Its log measure remains $H_i$, and $x_\ell^{j_i}$ is a root modulo $p$.

For every fixed multiplicity $r\ge1$ the binary partitions through width $n+1$ agree exactly at the two readings. More precisely, for every difference $D$ of two such words,

~~~math
          P_i(T^\ell)^r\mid D\ \text{in }\mathbb Z[T]
          \quad\Longleftrightarrow\quad
          (T-x_\ell^{j_i})^r\mid D\ \text{in }\mathbb F_p[T].
~~~

This holds for all sufficiently large $n$ uniformly over the chosen indices $\ell=O(m)$, including $\ell=1$ for the original reduction of $\gamma$. Indeed the [Taylor coefficient norm bound](a-common-spacing-for-the-counts-at-powers-of-one-multiplier.md#reading-a-small-unit-at-the-full-length) applies since

~~~math
                 \ell d_i r\ln(n+2)+(n+1)H_i<\ln p .
~~~

Here each $d_i$ is fixed, $m\ln(n+2)=o(n)$ and $H_i<1/200$.

## Every width and every increment

For each listed power $\beta=\gamma^{j_i}$ the [binary support estimate](a-common-spacing-for-the-counts-at-powers-of-one-multiplier.md#reading-a-small-unit-at-the-full-length) gives $L_u(\beta)\to H_i$ in characteristic zero. Also $I_u(\beta)\to H_i$ by the [pointwise overlap theorem (1)](../2026-12-20/pointwise-binary-overlaps-by-replacing-the-last-block.md#the-relative-estimate) at widths $u+1,u$, since $H_i<1/200<\tfrac14\ln(49/48)$. Fix an integer $L\ge1$ so that both errors are less than $\delta/4$ for every $u\ge L$ and every listed power. Increase $L$ if necessary so that $L\ge40\max_i d_i$, including the index $\star$. Thus for $\ell\le m/L$ even $\ell d_i\le m/40$, and exact transfer holds simultaneously for all multiplicities through $\lfloor20n/(m\ln(n+2))\rfloor$.

For $1\le\ell\le m/L$ as above, write $v=u\ell+w$, $0\le w<\ell$. By (5) the first $\ell$ powers of $\gamma_\ell^{j_i}$ are linearly independent over $\mathbb Q(\beta)$. Separating positions by their residue modulo $\ell$ therefore gives, after exact transfer,

~~~math
             |S_v(x_\ell^{j_i})|
                  = |S_u(\beta)|^{\ell-w}|S_{u+1}(\beta)|^w .
~~~

For $m\le v\le n$, $L_v(x_\ell^{j_i})$ is a weighted average of $L_u(\beta),L_{u+1}(\beta)$ with weights $u(\ell-w)/v,(u+1)w/v$. Increasing $v$ by one lengthens exactly one class of size $u$, giving $I_v(x_\ell^{j_i})=I_u(\beta)$. Since $u\ge L$, both quantities are within $\delta/4$ of $H_i$. This proves (2), including admission because $J+s\le m$ eventually and the target intervals lie below $1/200$.

Finally a positive proportion of the primes still have $\gg m$ eligible indices $\ell\le m/L$. Use the [fixed-field coprimality estimate](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset). For a fixed cutoff $Z$ exceeding all prime factors of $B_0$, Brun–Titchmarsh gives

~~~math
     \mathbb E_{p\ \mathrm{of\ bit\ length}\ n}
     \sum_{\substack{Z\lt q\le m,\ q\ \mathrm{prime}\\q\mid p-1}}\frac1q
                 \ll\sum_{q>Z}\frac1{q^2}\ll\frac1Z .
~~~

On a positive proportion still having the required reduction the sum is at most $C/Z$ for a fixed sufficiently large $C$. Avoiding all prime factors through $Z$ leaves

~~~math
            \frac{m}{L}\prod_{q\le Z,\ q\ \mathrm{prime}}(1-1/q)+O_Z(1)
~~~

indices. The product is $\gg Z^{-1/2}$ by including every odd integer from three through $Z$ in place of the odd primes. Larger prime factors of $p-1$ exclude at most $Cm/(LZ)$ more indices. Taking $Z$ sufficiently large and fixed proves the claimed multiplicity.

Applying (2) to $a,b$ contradicts (1) for any proposed tolerance, even on a proportion tending to one along any unbounded sequence of bit lengths. This completes both directions.
