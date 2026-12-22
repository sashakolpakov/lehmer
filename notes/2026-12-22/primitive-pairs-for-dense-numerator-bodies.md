# Primitive pairs for dense numerator bodies

We bound the proportion of covered frequencies that remain covered at every integer multiple through $T$. The loss in the relative bound is exponential in the degree. We keep the actual set of binary denominators and the volume of the actual numerator body in both counts.

There are two improvements. The reduction from many denominators to one holds down to a smaller density at every input. Then, subject to a volume condition at the final precision, the comparison of two counts costs $e^{O(d)}$ in place of $e^{O(d\ln(2d))}$. The volume condition holds automatically at polynomial lengths with just two conjugates off the circle.

## Statements

Use the [progression notation](long-progressions-of-covered-frequencies.md#the-uniform-bound). Fix an integer $L\ge68$, put $m=Ln$ and take any $n$-bit prime $p$ and $x$ of order at least $m$. Let $A$ be the ordinary subset sums of the first $m$ powers starting at one. Write

~~~math
 \begin{aligned}
    U(Q)&=\{\xi\in\mathbb F_p^\times:\ \exists b\in A\setminus\{0\},
              \|\xi b x^i/p\|\le 1/(mQ)\quad(0\le i\lt m)\},
    \\ D_T&=\{\xi\in\mathbb F_p^\times:\ k\xi\in U(64n)
                                       \quad(1\le k\le T)\},
    \\ \mu&=|U(64n)|/(p-1),\qquad \delta_T=|D_T|/(p-1).
 \end{aligned}
~~~

The norm signs denote distance to the nearest integer. In this note $`c>0`$ is a sufficiently small absolute constant and $C$ denotes large absolute constants which may change. All results hold for sufficiently large $n$ depending on $L$.

**One denominator.** If $`\mu>\exp(-c(\ln n)^2)`$, the [degree estimate (4)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#one-aligned-frequency-gives-a-degree-bound) supplies a nontorsion unit $\beta$ reducing to $x$, of degree $d\le 2c\ln n$ and log measure $H$ with $`mH<\ln p`$. For all integers $`8n\le T<p`$,

~~~math
                 U(64nT)\subseteq D_T\subseteq U(8nT).              \tag{1}
~~~

The previous threshold for this argument had $\ln\ln n$ dividing the exponent.

**Relative count.** Put $r=1/(64mn)$ and $V=r^d e^{-mH}$. For the same inputs and lengths we have

~~~math
       \boxed{\displaystyle
        pV/T^d\ge (Cd^2)^d
           \quad\Longrightarrow\quad
                 \delta_T\le e^{Cd}\,T^{-d}\mu .}                   \tag{2}
~~~

If $pV/T^d\ge n^d$ then also $`\delta_T\ge e^{-Cd} T^{-d}\mu`$. Both statements hold directly given a nontorsion lift with $d\le2c\ln n$ and $`mH<\ln p`$. In particular the constants in (2) are uniform as $d$ grows in this range.

**When the condition is automatic.** Let $h$ be the number of conjugates off the unit circle. For any fixed $`B>1`$, the two-sided estimate applies throughout $8n\le T\le n^B$ if

~~~math
                     \binom d{h/2}\le \frac{\ln n}{2\ln4}.          \tag{3}
~~~

This includes $h=2$ throughout the stated degree range. Indeed let $M=e^H$. The number of expanding roots is $h/2$ by [reciprocity at small measure](../2026-12-21/a-relative-totient-obstruction-and-separated-windows-of-powers.md#inversion-on-the-cyclotomic-part). At this cutoff one can check reciprocity directly by the argument there with base field $\mathbb Q$, since $`H<(\ln2)/68`$ gives $`2e^H\sqrt{1-e^{-2H}}<1`$ and the constant coefficient is a unit. Up to sign $M$ is the product of the expanding roots. Its degree $g$ is at most the binomial in (3), and the modulus of any conjugate is at most $M$. The nonzero algebraic integer $2-M^L$ therefore satisfies

~~~math
          2-M^L\ge4^{1-g},\qquad
          \ln p-mH\ge n(2-M^L)/2-\ln2 .
~~~

Thus (3) leaves a margin $\gg\sqrt n$ in the second inequality, while $`d\ln(64mnT)+d\ln n=O_{L,B}((\ln n)^2)`$.

At $T=8n$ the relative estimate still involves $n^{-d}$ instead of a second factor $\mu$. At fixed lifts the [precise progression counts (13)](long-progressions-of-covered-frequencies.md#the-exponent-and-the-remaining-length) give the same power in the relative estimate. These results leave the question at linear length open.

## Bounding a product of denominator coordinates

Use $P$ for the minimal polynomial, $O=\mathbb Z[\beta]$ and $N$ for the field norm. Count both embeddings of a complex pair in products. For a conjugate $z$ put $`u_z=|\ln|z||`$ and $`B_z=\max(1,|z|^m)`$. For any two binary readings $b,b'$ in the order,

~~~math
          \prod_z\max(|b_z|,|b'_z|)
           \le e^{mH+Cd}(m/\sqrt d)^{d-2}(d/H)^2 .                 \tag{4}
~~~

We prove this by separating most of the angles at the scale of the word. Remove one expanding and one contracting conjugate with $`u_z\ge H/d`$ each. Their factors after division by $`B_z`$ are at most $Cd/H$ by geometric summation.

Among the remaining roots with $`u_z\le m^{-1/2}`$ greedily retain a maximal set with angles separated by $m^{-1/4}$ radians on the circle. Let $q$ be the number discarded from this group. Each discarded root is within $C m^{-1/4}$ of a retained one. In the Vandermonde matrix on the first $d$ powers subtract the row of such a retained root from each discarded row. Every resulting difference has Euclidean norm at most $C d^{3/2} m^{-1/4}$ since $d=O(\ln n)$. The other rows have norms at most $`\sqrt d\max(1,|z|^{d-1})`$. The nonzero integer discriminant and Hadamard's inequality give

~~~math
          1\le d^{d/2}e^{dH}(Cd m^{-1/4})^q,\qquad
                 q\ll d\ln(2d)/\ln m .                              \tag{5}
~~~

For the retained roots of modulus at most one, evaluate the same binary word on all such roots. The row vectors of length $m$ have squared norm at most $m$, and any two distinct rows have absolute inner product at most $C m^{1/4}$ by summing a geometric series. Indeed the denominator $`|1-z\overline{z'}|`$ is bounded below by a constant times the angular separation. The maximum row sum of absolute values of the Gram matrix is $O(m)$. The sum of the squared absolute evaluations is therefore $O(m^2)$.

For the retained expanding roots apply the same argument to the reversed word at $1/z$ after dividing the evaluations by $`B_z`$. The remaining roots with $`u_z>m^{-1/2}`$ contribute $O(dm)$ to the sum of squares by geometric summation. All these estimates hold for each of the two words, and hence for their coordinatewise maximum. Each of the $q$ discarded roots contributes at most $m$ to the normalized product as a single factor.

Apply the arithmetic-geometric mean inequality to the squares on the $k=d-2-q$ regular roots. Their normalized product is at most $(Cm/\sqrt k)^k$, with value one if $k=0$. Since $(d/k)^{k/2}\le e^{Cd}$ and $d^{q/2}\le e^{Cd}$ by (5), multiplying the bounds proves (4).

### Iterating prime steps

Recall the [numerator lattice](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#the-numerator-lattice) $\Lambda$ with quotient map $`\pi:\Lambda\to\mathbb F_p`$ of kernel $O$. Thus $\pi(bw)=\bar b\pi(w)$ for reduction $b\mapsto\bar b$, and $`p|Nw|\ge1`$ on nonzero lattice points. Use the norm

~~~math
             \|w\|_*=\max_{0\le i\lt m}|\lambda(w\beta^i)|,
     \qquad \lambda(w)=\sum_z w_z/P'(z),
~~~

where $\lambda$ extracts the coefficient of $\beta^{d-1}$. Since $`r\|P\|_1\le r2^d e^H<1`$, aligned numerators at every radius at most $r$ lift with the stated real phase bounds. We use the [two-vector estimate (4)](long-progressions-of-covered-frequencies.md#a-product-estimate-with-no-root-separation), whose proof only needs $m\ge2d$ and $`H<1`$.

For $`\xi\in D_T`$ start with $\xi=\pi(w)/\bar b$ and $`\|w\|_*\le r/t`$ at $t=1$. At an intermediate step set $Z=\min(T,8nt)$ and choose a prime $`Z/8<k\le Z`$ not dividing $Nb$. This is possible by the [prime product bound](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#returning-to-a-single-subset-sum) as $Z\ge8n$ and $`0<|Nb|\le m^d e^{mH}<2^{2n}`$. Write $k\xi=\pi(w')/\bar b'$ with $`\|w'\|_*\le r`$. The element $kb'w-bw'$ lies in $O$. Combining (4) with the two-vector estimate bounds its absolute norm by

~~~math
 \begin{aligned}
     &e^{Cd}(m/\sqrt d)^{d-2}(d/H)^2
                            \big(C\sqrt d\,r(1+k/t)\big)^d
     \\ &\qquad\le e^{Cd}m^{-2}d(d/H)^2\lt1 .
 \end{aligned}
~~~

Here $1/H\ll(\ln(2d))^3$ by the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) and finiteness at bounded degree. The last inequality holds for small enough absolute $c$. Hence $kb'w=bw'$. Multiplication by $b$ is invertible modulo $kO$, so $bO+kO=O$. Since $b(w'/k)=b'w$ and $k(w'/k)=w'$ both lie in $\Lambda$, we have $w'/k\in\Lambda$. This represents $\xi$ with denominator $b'$ and numerator norm at most $r/k$. Repeat with $t=k$ if $`Z<T`$, increasing $t$ by a factor greater than $n$. At $Z=T$ we get $`k>T/8`$. This proves the upper inclusion of (1). The lower inclusion uses one denominator throughout.

## The numerator body and its lattice points

In proving (2) we can assume $`D_T`$ nonempty. Even without the volume condition in (2) this forces $pV\ge n^{9d/10}$. Indeed a nonzero point $w\in\Lambda$ of norm $`\|w\|_*\le 8r/T`$ exists by (1). Hence $`1/p\le |Nw|\le (C\sqrt d/T)^d V`$ by the numerator product bound.

Let

~~~math
       K=\{w:\|w\|_*\le r\},\qquad
       A_*=\frac{\mathop{\rm vol}(K)}{\det\Lambda}.
~~~

Here $K$ is in the real embedding space and $\det$ means covolume. We need comparable counts in small translates and in congruence classes. For an ideal $J\subset O$ of finite index $f$ coprime to $p$, set

~~~math
                     \Gamma_J=\{w\in\Lambda:pw\in J\}.
~~~

The map $w\mapsto pw\bmod J$ is onto already on $O$, so $`\Gamma_J`$ is an $O$-module of index $f$ in $\Lambda$. The following bounds hold also at $J=O$.

There is a basis of a sublattice of $`\Gamma_J`$ whose centered fundamental parallelepiped lies in $`\theta_f K`$ with

~~~math
                        \theta_f=Cd^2(f/(pV))^{1/d}.                \tag{6}
~~~

Indeed take the embedding box of radii

~~~math
              \frac{|P'(z)|}d r\min(1,|z|^{-(m+d)}).
~~~

Its multiples by $1,\beta,\ldots,\beta^{d-1}$ all lie in $K$ by interpolation. Writing $`\Delta=|\mathop{\rm disc}P|`$ and $`r_2`$ for the number of complex pairs, the product of the radii is $\Delta V e^{-dH}/d^d$ and $`\det\Lambda=2^{-r_2}\sqrt\Delta/p`$. The box therefore has volume at least $(Cd)^{-d}pV\det\Lambda$. In particular $`A_*\ge(Cd)^{-d}pV`$. A dilation by $Cd(f/(pV))^{1/d}$ contains a nonzero point of $`\Gamma_J`$ by volume pigeonholing with half the radii. Its first $d$ multiples by powers of $\beta$ are independent and give (6).

Tiling each coset of that sublattice and using convexity yields, for every translate $v+\tau K$ with $`\tau>\theta_f`$,

~~~math
    (\tau-\theta_f)^d A_*/f\ \le
       |\Gamma_J\cap(v+\tau K)|\ \le\ (\tau+\theta_f)^d A_*/f.       \tag{7}
~~~

The upper bound also holds for $`\tau\le\theta_f`$, by the same covering argument. In particular $(8/T)K$ contains at most $`(8/T+\theta_1)^d A_*`$ points of $\Lambda$. With $`A^\times=A\setminus\{0\}`$, (1) gives

~~~math
                   (p-1)\delta_T\le |A^\times|(8/T+\theta_1)^d A_* .         \tag{8}
~~~

We prove a matching lower count at radius $r$ up to a factor exponential in $d$.

## Sieving in the order

Reduction is injective on binary readings here, since $pV\ge1$ implies $`m^d e^{mH}<p`$. Identify $A^\times$ with its nonzero native readings. Use the quantity

~~~math
             S=e^{mH}\prod_z\min(m,1/u_z)
~~~

with $1/0=+\infty$. The [binary lower bound (6)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff) implies $`|A^\times|\ge S(Cd)^{-Cd}`$, as $mH\gg m/(\ln(2d))^3$ absorbs deleting zero. We need this coarser estimate solely to control how often large prime ideals divide a denominator.

For any finite-index ideal $J$ we have

~~~math
                         |A^\times\cap J|\le C^d S/[O:J].           \tag{9}
~~~

Indeed each embedding radius is at most $`C B_z\min(m,1/u_z)`$ and every nonzero element of $J$ has absolute norm at least $[O:J]$. Use [norm packing (5)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#a-bound-uniform-in-the-lifted-degree), absorbing the additive one when the set is nonempty.

### The reciprocal sum over large prime divisors

For each maximal ideal $\mathfrak q$ write $`f_{\mathfrak q}=|O/\mathfrak q|`$. Distinct maximal ideals are comaximal. The number of maximal ideals of any given prime-power index is at most $d$, by factoring $P$ modulo the underlying prime. Take $`Y=C_1 d^4`$ with a sufficiently large absolute $`C_1`$. At least half of the denominators satisfy

~~~math
           \sum_{\mathfrak q\ni b,\ f_{\mathfrak q}>Y}
                              \frac1{f_{\mathfrak q}}\le1/8 .         \tag{10}
~~~

To see this put $`s=C_2 d\ln(2d)`$ with $`C_2`$ sufficiently large, choosing $`C_1`$ afterwards. Sum the exponential of $s$ times the left side over all denominators. Expand the product using the terms $`e^{s/f_{\mathfrak q}}-1`$ and apply (9) to each intersection of maximal ideals. The Chinese remainder theorem bounds the sum by

~~~math
 C^d S\prod_{f_{\mathfrak q}>Y}
           \left(1+\frac{e^{s/f_{\mathfrak q}}-1}{f_{\mathfrak q}}\right)
              \le C^d S\exp(O(sd/Y)).
~~~

Here $s/Y\le1$ and $`\sum_{f_{\mathfrak q}>Y}f_{\mathfrak q}^{-2}\ll d/Y`$. The contribution to the count above the threshold in (10) is at most this last bound times $e^{-s/8}$, which proves (10) by the binary lower bound.

### Uniform counts in small translates

Fix any $`\tau=c_1 d^{-4}`$ with $`c_1>0`$ a sufficiently small absolute constant. We show that **every** translate $v+\tau K$ contained in $K$ and missing zero contains at least

~~~math
                     e^{-Cd}\tau^d A_*                             \tag{11}
~~~

numerators $w\in\Lambda$ with $bO+(pw)O=O$, for each denominator in (10).

First sieve only the maximal ideals containing $b$ with $`f_{\mathfrak q}\le Y`$. Write $\mathcal Q$ for this list and $`\gamma=\prod_{\mathfrak q\in\mathcal Q}(1-1/f_{\mathfrak q})`$. We have

~~~math
               \sum_{\mathfrak q\in\mathcal Q}1/f_{\mathfrak q}
                        \le Cd,\qquad \gamma\ge e^{-Cd}.              \tag{12}
~~~

For a rational prime $\ell\le d$ the number of maximal ideals of index $\ell^j$ is at most $\ell^j/j$ since each irreducible factor of degree $j$ has $j$ distinct roots in the field of that size. Thus primes up to $\sqrt d$ contribute $O(\sqrt d\ln Y)$ and those between $\sqrt d$ and $d$ contribute $O(d)$ since $j$ is bounded there. The larger primes contribute at most $`d\sum_{d<\ell\le Y,\ \ell\ {\rm prime}}1/\ell=O(d)`$, by summing the elementary bound $O(u/\ln u)$ for the prime count in $(u,2u]$ over dyadic intervals. This last bound follows from the central binomial coefficient. This is where the presentation $O=\mathbb Z[\beta]$ is useful.

We claim that the count remaining after this first sieve equals

~~~math
                  (1+\varepsilon)\,\gamma\tau^d A_*/f_0,\qquad
                                  |\varepsilon|\le1/10                 \tag{13}
~~~

both without an additional restriction ($`f_0=1`$), and with $pw$ required to belong to one additional maximal ideal over $b$ of index $`Y<f_0\le(pV)^{3/4}`$. All indices used here are coprime to $p$, since $`0<|Nb|<p`$.

Use upper and lower inclusion-exclusion through two successive orders at least $`C_3 d`$, for $`C_3`$ sufficiently large. For the ideal intersections the indices are $`f=f_0\prod_{\mathfrak q\in I} f_{\mathfrak q}`$ with $I\subseteq\mathcal Q$. Each product apart from $`f_0`$ is at most $`Y^{C_3d+2}`$ at these orders, so (6) gives

~~~math
           d\theta_f/\tau\le (Cd)^C(pV)^{-1/(4d)}
                           \le (Cd)^C n^{-9/40}.
~~~

The last step uses $pV\ge n^{9d/10}$. This bounds the relative error in replacing the count (7) by $`\tau^d A_*/f`$, up to an absolute factor. The sum of absolute main terms is at most $`e^{Cd}\tau^d A_*/f_0`$ by (12). The lattice errors are therefore at most $`\gamma\tau^d A_*/(40f_0)`$ for small enough $c$ in the degree bound. The missing tail of the main-term expansion relative to $`\tau^d A_*/f_0`$ is bounded by

~~~math
                    \sum_{j\ge C_3d}\frac{(Cd)^j}{j!}\le\gamma/40
~~~

by increasing $`C_3`$ first. This proves (13).

Sum (13) over the additional ideals using (10). This removes at most $`1.1\gamma\tau^d A_*/8`$ points. Finally for an ideal of index $`f>(pV)^{3/4}`$ over $b$, every nonzero point of $`\Gamma_{\mathfrak q}`$ has absolute norm at least $f/p$ by $`wO\subseteq\Gamma_{\mathfrak q}`$. The [product bound (3)](long-progressions-of-covered-frequencies.md#a-product-estimate-with-no-root-separation) and packing in $`\|\cdot\|_*`$ bound the number of such nonzero points in $K$ by $(C\sqrt d)^d pV/f$. Again a nonempty count absorbs the additive one. There are at most $O(n)$ maximal ideals containing $b$, since their indices multiply to at most $`|Nb|<p`$ by the Chinese remainder theorem. The total removed in this last step, divided by $`\gamma\tau^d A_*`$, is at most

~~~math
                n(Cd)^{Cd}(pV)^{-3/4}=o(1).
~~~

Indeed $pV\ge n^{9d/10}$ and $d\ge2$ with $d\le2c\ln n$. This proves (11).

## Controlling the units using the numerator distribution

A large common ideal factor can no longer occur in the pairs counted by (11). We also need a bound on the number of unit multiples representing the same frequency. Take a uniform point $w$ of $K$ in real volume and define

~~~math
                 a_z=\mathbb E|w_z|,\qquad
                 B'_z=\max_{w\in K}|w_z|.
~~~

For each conjugate we have

~~~math
           \Pr(|w_z|\le u a_z)\le C u\quad (u>0),
                    \qquad B'_z\le Cd\,a_z .                         \tag{14}
~~~

For the first estimate use the real or imaginary part with mean absolute value at least $`a_z/2`$. Its density is even and log-concave by Brunn–Minkowski on the parallel sections of the centrally symmetric convex body. If the maximum density is $M$, the density at $1/M$ is at most $M/2$ by integration on the centered interval. Beyond that point it is bounded by $`M\,2^{-Mt}`$ at distance $t$ by log-concavity. Hence the mean absolute value is $O(1/M)$, giving $`M\ll1/a_z`$ and proving the first estimate. For the second choose a real projection of this coordinate attaining $`B'_z`$ at a point $`w^*`$. The map $`w\mapsto(1-1/d)w+w^*/d`$ takes the nonnegative half into points with that projection at least $`B'_z/d`$. The image has volume at least a constant times the volume of $K$.

It follows that $`\mathbb E|\ln(|w_z|/a_z)|\ll1`$ by integrating the tails from (14) and Markov's inequality. Thus a subset of at least half the volume of $K$ satisfies

~~~math
        \sum_z |\ln(|w_z|/a_z)|\le Cd,\qquad
          |w_z|\ge c_2 a_z/d\quad\text{for every }z,                 \tag{15}
~~~

by taking $C$ large and $`c_2`$ small and using the union bound. Apply (11) with centers $v=(1-\tau)w$ for all such $w$. The translates are contained in $K$. By (14) and the choice of $\tau$ the perturbation in coordinate $z$ is at most $`2\tau B'_z\le |w_z|/2`$. Thus the translates miss zero and satisfy the first inequality in (15) with an increased constant. The centers have volume $\gg\mathop{\rm vol}(K)$ and each lattice point belongs to translates over at most $\tau^d\mathop{\rm vol}(K)$ of this volume. Integrating (11) proves that for each denominator satisfying (10) there are at least $`e^{-Cd} A_*`$ coprime nonzero numerators in $K$ satisfying the logarithmic bound. None has $\pi(w)=0$, since on $O$ the first $d$ integer pairings of absolute value at most $r$ force zero.

Send each pair to $\pi(w)/\bar b$. Equality for two pairs forces $b'w=bw'$ by the same norm argument used in (1) with $k=t=1$. Coprimality in $O$ after multiplying by $p$ gives $b\mid b'$ and $b'\mid b$ by Bézout. Hence $w'/w=b'/b$ is a unit $\varepsilon$ of $O$. By the bound on both numerators,

~~~math
                       \sum_z|\ln|\varepsilon_z||\le Cd.
~~~

There are at most $e^{Cd}$ such units. Indeed the integer parts of the logarithms have sum of absolute values at most $(C+1)d$, so there are only $e^{Cd}$ choices of the list by counting weak compositions and signs. In one list the product of the upper embedding radii is at most $e^d$ by the unit norm. Norm packing gives the bound in that box. A fixed first pair and a unit determine the second pair.

Consequently

~~~math
                      (p-1)\mu\ge e^{-Cd}|A^\times| A_* .           \tag{16}
~~~

Under the hypothesis of (2) we have $`\theta_1\le 1/T`$ by (6). Combining (8) and (16) proves (2). The same upper count as (8) at radius $r$ gives the reverse comparison in (16), up to an exponential factor in $d$.

The proof of (16) only required $pV\ge n^{9d/10}$ in addition to the degree and measure assumptions. It used no progression condition. If $pV/T^d\ge n^d$, apply that proof with $r/T$ in place of $r$. The volume ratio $`A_*`$ decreases by $T^d$. The numerator and denominator estimates for an exact equality of two ratios continue to hold at the smaller radius. Thus $`(p-1)\delta_T\ge e^{-Cd}|A^\times|A_*/T^d`$ by the first inclusion in (1). This proves the claimed lower relative bound.

## A consequence without the final volume requirement

For any fixed $`\eta>0`$ and all sufficiently large $n$ depending on $L,\eta$, take $1\le s\le2$, $`8n\le T<p`$ and $T\ge n^s$. At every eligible input,

~~~math
              \delta_T\le\mu^{1+s/(2+\eta)}
                                    +\exp(-c(\ln n)^2).               \tag{17}
~~~

When $`\mu>\exp(-c(\ln n)^2)`$ the additive error can be dropped. In this case if at least $\gamma d$ of the lifted roots have $`u_z\le 1/m`$, with $0\le\gamma\le1$, the denominator $2+\eta$ in the exponent can be replaced by $2-\gamma+\eta$.

To prove this, the low density case follows by $`D_T\subseteq U(64n)`$. In the other case assume $`D_T`$ nonempty. Then $(pV)^{1/d}\ge T/(C\sqrt d)$ as above. Equations (6), (8), (16) and the lower bounds on $`A_*`$ and the binary count give

~~~math
        \delta_T\le (Cd)^{Cd}\mu T^{-d},\qquad
        \mu\ge (Cd)^{-Cd}r^d m^{\gamma d}.
~~~

Here $`\min(m,1/u_z)\ge1`$ for all roots since $`u_z\le H<1`$. It follows that

~~~math
    \delta_T/\mu^{1+s/(2-\gamma+\eta)}
       \le \exp\left(O_L(d\ln(2d))-
                         \frac{\eta s d\ln n}{2-\gamma+\eta}\right)\le1
~~~

eventually, since $d\le2c\ln n$. This gives (17) with a smaller additive error than in the [original progression estimate](long-progressions-of-covered-frequencies.md#the-uniform-bound) at the cost of the fixed $\eta$ in the exponent. The need for a stronger estimate at $T=8n$ remains.
