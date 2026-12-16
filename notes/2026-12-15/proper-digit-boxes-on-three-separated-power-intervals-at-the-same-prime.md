# Proper digit boxes on three separated power intervals at the same prime

Let $\theta>1$ be the real root of $T^3-T-1$. Fix any nontorsion algebraic unit $\alpha$ of degree $d$ with $H=\log M(\alpha)<\log\theta$. Its native binary rate is $s=\inf_{j\ge1}j^{-1}\log Y_j(\alpha)$, where $Y_j$ counts the sums of subsets of the first $j$ powers. One has $s\le H$ by the embedding-box upper bound. Put $n=\lceil\log_2p\rceil$ at an odd prime $p$.

Prescribe positive integers $h,B,U$, depending on $n$, such that $h=o(n)$, $U\ge n$, and

~~~math
                       (2B+1)^{3h}U^3\le 2^n/n^5.                     \tag{1}
~~~

On a set of primes of relative density one, simultaneously for **every** scalar reduction $x$ of $\alpha$, there is a generator $y$ of the same subgroup at the same prime with the following properties.

* On every union of three disjoint intervals of $h$ consecutive indices whose starting indices differ by at most $U$, **all** $(B+1)^{3h}$ assignments of digits from $0$ to $B$ give distinct sums of powers of $y$. All intervals and digit choices are tested at the same $y$.
* The original rates satisfy $n^{-1}\log Y_n(y)=s+o(1)$ and $n^{-1}\log Y_n(x)=s+o(1)$.

For example, take $U=\max(n,\lfloor 2^{\kappa n}\rfloor)$ for any fixed $0\le\kappa<1/3$ and take the largest $B$ allowed by (1). Each three-interval box then gives at least $p^{1-3\kappa-o(1)}$ residues. Indeed maximality gives $(2B+3)^{3h}U^3>2^n/n^5$ and $3(B+1)\ge2B+3$. Thus the digit height may grow with $n$, and the intervals may have polynomially large gaps. Earlier results supplied a nearly full proper digit box on one interval, or binary injectivity on separated intervals of lengths controlled by the rate. [One interval](preserving-the-binary-rate-inside-a-nearly-full-proper-digit-box.md) · [Separated binary intervals](dissociated-unions-of-short-blocks-at-polynomially-long-strides.md)

There is a linear-width version. Given any fixed $\epsilon>0$ small enough that $s+\epsilon<\log2$, there is $\delta_0(\alpha,\epsilon)>0$ such that one may instead take $h=\lfloor\delta n\rfloor$ for any fixed $0<\delta<\delta_0$ satisfying (1). The ordinary rate at $y$ then lies between $s-o(1)$ and $s+\epsilon$. For fixed $B$ and $0\le\kappa<1/3$, (1) holds, for example, when $3\delta\log_2(2B+1)+3\kappa<1$. A proper binary interval of width $\delta n$ itself forces a binary rate of at least $\delta\log2$, so fixing that fraction independently of the starting rate would already give a positive exponent.

## Three ordinary powers are rationally independent

Smyth's bound implies that $\alpha$ is reciprocal. The inverse $\alpha^{-1}$ is therefore a conjugate. A nonzero binomial cannot vanish at $\alpha$, since a rational power value $\alpha^a\in\mathbb Q$ for $a>0$ would be a rational unit and would force torsion. Suppose $A+B\alpha^a+C\alpha^b=0$ with $0<a<b$ and nonzero rational coefficients. Apply conjugation to obtain the inverse relation. Multiplying the two expressions for $C\alpha^{\pm b}$ gives

~~~math
                 C^2=A^2+B^2+AB(\alpha^a+\alpha^{-a}).
~~~

Thus $K_0=\mathbb Q(\alpha^a)$ has degree at most two. In $K=\mathbb Q(\alpha)$ take $\gamma=N_{K/K_0}(\alpha)$. It is a unit. Above a given embedding of $K_0$, all images of $\alpha$ have the same modulus, since their $a$-th powers agree. Consequently the product over the embeddings of $K_0$ of $\max(1,|\sigma\gamma|)$ is exactly $M(\alpha)>1$. The unit $\gamma$ cannot be rational, so it generates $K_0$ and $M(\gamma)=M(\alpha)$. Every quadratic nontorsion unit has measure at least $(1+\sqrt5)/2$, from its integral trace and norm $\pm1$. This contradicts $M(\alpha)<\theta$. Hence any three distinct powers of $\alpha$ are linearly independent over $\mathbb Q$, without any constraint on the coefficients. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

## A radical whose interval digits occupy different exponent classes

On a dyad $X<p<2X$ with $X$ a power of two put $L=\max(h,\lceil\sqrt n\rceil)$. Consider all primes $m\in[L,2L]$. For this fixed source the polynomial $P(T^m)$, where $P$ is the minimal polynomial of $\alpha$, is irreducible for all sufficiently large such $m$. Indeed an $m$-th root already in $K$ would have bounded degree and height tending to zero, impossible for nontorsion units by Northcott finiteness. Capelli's criterion then applies for odd prime $m$. The product of all the primes in $[L,2L]$ is $\exp((1+o(1))L)$ by the prime number theorem. If every candidate divides $p-1$, this product divides $p-1$, costing at most $O(X\exp(-(1+o(1))L)+1)$ primes in the dyad. At every other prime some candidate is coprime to $p-1$. Choose such an $m$ after the remaining sieves below. The unique solution of $y^m=x$ then generates the same subgroup. [Capelli's binomial criterion, Theorem 8.1](https://arxiv.org/pdf/0904.3057#page=27)

At a root $\beta$ with $\beta^m=\alpha$, the first $m$ powers are independent over $K$. A polynomial supported on three disjoint intervals of length $h\le m$ splits as $\sum_{j<m}\beta^jW_j(\alpha)$ after substituting $T=\beta$. Whatever the gaps, each $W_j$ has at most three terms, because an interval uses each residue class at most once. At least one $W_j$ is nonzero when the original polynomial is nonzero, since disjoint sites never coalesce within a residue class. The preceding rational independence proves that the original polynomial cannot vanish at $\beta$.

After subtracting the least starting index the nonzero differences of admissible digit assignments are contained in a family of $O(U^2(2B+1)^{3h})$ integer polynomials $F$ of degree at most $U+h$ and coefficient one-norm at most $3hB$. The factor $U^2$ chooses two starts relative to the first. For every candidate $m$ and $F$, the nonzero norm has

~~~math
               \log|N(F(\beta))|\le dm\log(3hB)+(U+h)H.
~~~

Here $M(P(T^m))=M(P)$. Since $m=O(n)$, $\log B=O(n)$ and $U\ge n$, the number of its prime divisors in the dyad is $O_\alpha(U)$. Summing over $O(n)$ candidates and applying (1) excludes $O_\alpha(X/n^4)$ primes. At all remaining primes the native distinctions survive simultaneously for every marked root. Translating all indices back multiplies the entire word by one invertible scalar.

## Ordinary binary entropy after taking the radical

Write $K_N=Y_N(\alpha)$. For a candidate $m$, let $J_m=Y_n(\beta)$. Splitting the full word into residue classes gives

~~~math
             J_m=\prod_{j=0}^{m-1}K_{\,1+\lfloor(n-1-j)/m\rfloor}
~~~

for $m\le n$, as is the case here after shrinking $\delta_0$. Subadditivity of $\log K_N$ gives $N^{-1}\log K_N\to s$. If $h=o(n)$, all these lengths go to infinity uniformly, so $n^{-1}\log J_m=s+o(1)$. In the linear case, choose a fixed $N_0$ such that $\log K_N/N\le s+\epsilon$ for every $N\ge N_0$, and take $\delta_0<1/(4N_0)$. Every block length is then at least $N_0$, giving $s\le n^{-1}\log J_m\le s+\epsilon$. In both cases $J_m\le X^{1-c_\alpha}$ with a fixed positive exponent saving (depending also on $\epsilon$ in the linear case).

For each candidate choose one representative word for every native binary endpoint. If their $J_m$ distinct labels occupy fewer than $J_m/2$ residues at some marked root, at least $J_m/2$ unordered pairs coalesce. Every pair difference has nonzero norm with log absolute value $O_\alpha(n\log n)$, from the same norm bound at degree $dm=O_\alpha(n)$. Across the dyad the total number of primes with such a loss is $O_\alpha(J_m\log n)$ per candidate. Even after summing over all candidates this is $o(X/\log X)$. Thus $J_m/2\le Y_n(y)\le J_m$. At $x$ native and reduced binary equality partitions agree for all sufficiently large $p$, since $d\log n+(n-1)H<\log p$. Summing the dyadic exceptions gives the claimed density-one set. For large such $p$ the order of $x$ is at least $n$, since a nonzero norm of $\alpha^j-1$ with $1\le j<n$ is at most $2^d e^{(n-1)H}<p$.

For the finite cyclic growth problem one may therefore impose (1) and require all these three-interval boxes to be proper. A uniform positive binary exponent on that restricted class, on a density-one set of primes, would prove the unrestricted positive gap. Otherwise take a fixed nontorsion unit of arbitrarily small positive $H$, and intersect the two density-one sets with the positive-density primes splitting its normal closure. The resulting generators have the restricted property and binary rate at most $H+o(1)$. This sufficiency statement uses the sublinear-width version, whose $h,B,U$ are prescribed before the source is chosen.

## A growing number of intervals at small observed rates

Fix any positive integer widths $h(n)=o(n)$. For $g=n^{-1}\log Y_n(y)$ sufficiently small put $V=\log(1/g)$ and

~~~math
        t(g)=\left\lfloor\frac1{10}(V/\log V)^{1/5}\right\rfloor,
        B(g)=\left\lfloor\exp(\sqrt V/2)\right\rfloor .
~~~

It suffices to prove a uniform positive exponent on a density-one set of primes for the following smaller class. For **each** $1\le t\le t(g)$ require properness of the $B(g)$-digit box on every union of $t$ disjoint intervals of length $h(n)$ with starting separation at most $p^{1/(2t)}$. Both the number of intervals and the digit height may thus tend to infinity as the observed rate tends to zero.

Suppose units of arbitrarily small positive log measure $H$ exist. One may start with a unit whose distinct conjugates have nontorsion quotients and the same measure. Indeed, partition the conjugates by their root-of-unity quotients. The class products form a transitive orbit of distinct conjugates with nontorsion quotients, and the product of their exterior moduli equals the original measure. Every positive power of this new unit has the same degree. [Class-product reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Write $V_0=\log(1/H)$ and choose $t_0=\lceil(V_0/\log V_0)^{1/5}/2\rceil$, $B_0=\lceil e^{\sqrt{V_0}}\rceil$. The sparse-multiple power sieve bounds the number of possible normalized minimal relations by

~~~math
              A=t_0(2B_0)^{t_0}(8t_0)^{12t_0^5}.
~~~

It supplies a positive exponent $u\ll 1+A\log(2+\log(B_0\sqrt{t_0})/H)$ such that the $u$-th power satisfies no nonzero relation with at most $t_0$ terms and coefficient magnitudes at most $B_0$, at any span. The bound follows by comparing the least common multiple of candidate exponents with the product of the gcds of the supports of the minimal relations. Here $\log A=(3/40+o(1))V_0<V_0/4$ as $H\to0$. The new log measure $H'=uH$ lies between $H$ and $O(H^{3/4}V_0)$ and still tends to zero. [Sparse relation count and least-common-multiple bound](a-finite-sparse-multiple-test-for-the-determinant-degree-series.md#moving-to-the-kept-list-without-changing-the-degree)

Use this powered unit as the fixed source in the construction above. For each fixed $t\le t_0$, replace the three intervals by $t$ intervals, take $B=B_0$, and use $U=\lceil 2^{n/(2t)}\rceil$. Every exponent class sees at most $t$ sites. Its native independence for coefficients up to $B_0$ follows from the filter. The corresponding norm sieve costs $O_\alpha(n(2B_0+1)^{th} U^t)=X^{1/2+o(1)}$ primes on a dyad. All $t\le t_0$ can be imposed on the same candidate radicals since $t_0,B_0$ are fixed while $p\to\infty$. The ordinary binary rate converges to the native rate $s'$ of the powered unit. The finite-width native largest-atom estimate and the embedding upper bound give

~~~math
                  (1-e^{-2H'})/2\le s'\le H'.
~~~

Thus $g\ge H/3$ at every sufficiently large witnessing prime, while $g$ can be made arbitrarily small by the initial choice of $H$. In particular $V\le V_0+\log3$ implies $t(g)\le t_0$ and $B(g)\le B_0$. As before, intersect the surviving primes with the positive-density splitting primes for this fixed source. These marks establish the claimed sufficiency by contradiction. [Native atom estimate](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#the-relation-lattice-at-a-fixed-scale)

## Combining growing grids with few distinct differences

For a mask $J\subseteq\{0,\ldots,n-1\}$ let $D(J)=\{|i-j|:i,j\in J,\ i\ne j\}$. Prescribe a family $\mathcal F_n$ of masks and a probability law $\mu_n$ on masks. Write $D_n=\bigcup_{J\in\mathcal F_n}D(J)$ and $v_n=|D_n|+\mathbb E_{\mu_n}|D(J)|$. If $v_n=o(n)$, then on a density-one set of primes **every** scalar reduction $x$ of the fixed source $\alpha$ in this note admits a generator $y$ of the same subgroup such that
~~~math
 \frac{\ln Y_n(y)}n=s+o(1),\qquad
 Y(J;y)=2^{|J|}\quad(J\in\mathcal F_n),\qquad
 \Pr_{J\sim\mu_n}\{Y(J;y)=2^{|J|}\}=1-o(1).
~~~
Here $Y(J;y)$ counts the ordinary subset sums on precisely those sites. A collection of cubes or grids may itself be used as one mask by taking its union first. Every translate that fits in the original word has the same differences. For boxes with side lengths $L_{j,1},\dots,L_{j,k_j}$ the sum $\sum_j\prod_i(2L_{j,i}-1)=o(n)$ suffices to test every translate of every box. In particular $A_n$ prescribed cube shapes of dimension $k_n$ suffice under $A_n3^{k_n}=o(n)$. A fixed-rank grid may have $n/\omega(n)$ sites for any $\omega(n)\to\infty$. For the probabilistic assertion only the expected number of differences in one sampled mask is charged, allowing arbitrarily many candidate shapes.

**Radical degrees and primes.** Put $K=\mathbb Q(\alpha)$. Let $B$ be a multiple of $2$, of the number of roots of unity in $K$, and of all primes $q$ for which $\alpha$ is a $q$th power in $K$. There are finitely many such primes by Northcott, since the roots have bounded degree and heights $h(\alpha)/q>0$. For every $m$ coprime to $B$, any $\beta^m=\alpha$ has degree $m$ over $K$. Indeed if its degree is $e<m$, its relative norm $u$ satisfies $u^m=\alpha^e$. For $h=\gcd(m,e)$ we get $u^{m/h}=\zeta\alpha^{e/h}$ for a root of unity $\zeta\in K$. For any prime $q\mid m/h$, $\zeta$ is a $q$th power in $K$ and $q\nmid e/h$. Thus $\alpha$ is a $q$th power in $K$, a contradiction. The same $B$ works for any fixed finite list of sources by taking a common multiple.

On $X=2^{n-1}<p<2X$ take $\delta n\le m\le2\delta n$ with $0<\delta<1/4$. Write $B_z=\operatorname{lcm}(B,\prod_{q\le z}q)$ with primes $q$, and $\lambda_z=\varphi(B_z)/B_z$. Before testing $p$, there are $\lambda_z\delta n+O(B_z)$ integers $m$ coprime to $B_z$. With $\Pi_X$ the total number of dyadic primes, Brun–Titchmarsh and the prime number theorem give at most $6\Pi_X/(q-1)$ dyadic primes congruent to one modulo each prime $q\le n$ for large $X$. Thus the number of pairs $(p,m)$ still sharing a prime factor of $m$ and $p-1$ is at most
~~~math
  6\Pi_X\sum_{z<q\le n}\frac{\delta n/q+1}{q-1}
       \le 6\Pi_X\left(\frac{\delta n}{\lfloor z\rfloor}+1+\ln(2n)\right).
~~~
Consequently, when $O(B_z)=o(\lambda_z\delta n)$, a fraction at most $24/(\lambda_z\lfloor z\rfloor)+24(1+\ln(2n))/(\lambda_z\delta n)$ of dyadic primes lose more than $\lambda_z\delta n/4$ choices. Every remaining prime has at least $\lambda_z\delta n/2$ eligible $m$. [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

For a given positive $d<n$ at most $1/\delta$ degrees in the interval divide $d$, by counting the quotients $d/m$. Removing all degrees dividing an element of $D_n$ therefore costs at most $|D_n|/\delta$. Among the remaining degrees there is one for which the $\mu_n$-probability of dividing some member of $D(J)$ is at most
~~~math
       \frac{\mathbb E_{\mu_n}|D(J)|}
            {\lambda_z\delta^2 n/2-|D_n|},
~~~
whenever this denominator is positive, by summing over degrees before averaging over masks. For $v_n=o(n)$ take $\delta\downarrow0$ and $z\to\infty$ sufficiently slowly that $v_n/(\lambda_z\delta^2 n)\to0$, $B_z+\ln(2n)=o(\lambda_z\delta n)$ and $\lambda_z z\to\infty$. Such choices follow by holding $z$ and $\delta$ fixed on successive stages; $\lambda_z\gg_B z^{-1/2}$ follows from the product over all odd integers $3,5,\ldots,\lfloor z\rfloor$ in place of only odd primes. This gives the asserted density and mask probability.

**Transfer of every mask at the chosen degree.** At an eligible $m$ the unique $y^m=x$ in $\mathbb F_p^\times$ has the same order as $x$, and $P(T^m)$ is the minimal polynomial of $\beta$ over $\mathbb Q$. Any nonzero signed pattern using each residue modulo $m$ at most once has nonzero value at $\beta$, by independence of $1,\ldots,\beta^{m-1}$ over $K$. In the original window there are at most $(1+2\lceil n/m\rceil)^m$ such patterns, since at each residue one chooses no site or one signed site. Their nonzero norms have logarithms at most $dm\ln n+nH$. Simultaneously over all $m$ and the finite source list, deleting their dyadic prime divisors costs $o(\Pi_X)$ whenever
~~~math
               2\delta\ln(1+2\lceil1/\delta\rceil)<\ln2
~~~
with a fixed strict margin. In fact there are only $O(n)$ degrees and the remaining factors in the prime count are polynomial in $n$. This uniform sieve protects every mask whose differences avoid multiples of the selected degree. For $\delta\to0$ all radical lane lengths tend to infinity, so the product formula above gives $\ln J_m/n=s+o(1)$. The preceding pair-count sieve also applies to these $O(n)$ composite degrees since $J_m\le\exp((s+o(1))n)$ and $s<\ln2$. This proves the rate at $y$.

**A positive difference-density threshold.** Suppose a fixed finite source list of native rates below $\eta$ has a scalar reduction satisfying a desired multiplicative order condition on at least a proportion $\rho>0$ of primes in every sufficiently large dyad. Choose $N_0$ so each source satisfies $\ln Y_j(\alpha)/j<\eta$ for all $j\ge N_0$. Take fixed $\delta<1/(4N_0)$ satisfying the strict norm-sieve inequality above, and then an integer $z$ with $24/(\lambda_z z)<\rho/4$. With
~~~math
                         c=\lambda_z\delta^2/8,
~~~
every prescribed family with $|D_n|\le cn$ is completely dissociated at a mark with $\ln Y_n(y)<\eta n$ and the same order condition on at least a proportion $\rho/2$ of dyadic primes eventually. Indeed all lane lengths are at least $N_0$, and the degree and norm sieves together discard less than $\rho/2$ of all primes. In fact at least $3\lambda_z\delta n/8$ eligible degrees survive at each retained prime. If the starting order exceeds $n$, these give that many distinct generators of the same exact order, all passing the whole family: equality of the two roots would make that order divide the difference of their degrees. This comparison is valid for any witnessing set, including a set of primes splitting in a prescribed fixed field. In the single-source case complete splitting in its normal closure gives a positive density; imposing order greater than $p^a$ for fixed $a<1/2$ discards only $o(\Pi_X)$ primes there by the norms of $\alpha^i-1$ for $i\le(2X)^a$.

If the uniform gap fails, the finite-list theorem supplies such lists with arbitrarily small rates on a positive proportion of primes with order greater than $p^{1-\xi/2}$ for any fixed $0<\xi<1$. Start with log measures below $\eta/4$ and square each source and its reduction. This gives native rates below $\eta$ and yields square marks whose order is greater than $\max(\sqrt p,p^{1-\xi})$ and at most $(p-1)/2$ for sufficiently large $p$. The same-order radical still generates that square subgroup. Thus the difference threshold applies even in this order interval to the original $Y_n$; its constant depends on the chosen rate, source list and prime proportion. [High-order finite lists and prescribed splitting fields](../2026-12-09/testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#a-direct-proof-with-a-finite-list-also-at-completely-split-primes)
