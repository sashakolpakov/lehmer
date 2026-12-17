# Modular products at several primes and the first drop

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$. Write $d=\deg P$ and $H=\log M(P)$, with natural logarithms. At a rational prime $\ell$, reduce its roots and lift the residues to their unique roots of unity of order prime to $\ell$ at a chosen place over $\ell$. Keep multiplicities. For each exact order $t$ that occurs, let $d_{\ell,t}$ be its total multiplicity. Let $I_{\ell,t}$ be the number of distinct multisets obtained by raising all the lifted roots of that order to powers coprime to $t$. It is the degree over $\mathbb Q$ of the coefficient field of this order's monic polynomial. For fixed $D\ge1$ put

~~~math
 W_D(P)=\frac1d\sum_{\ell}\log\ell\!
               \sum_{t:\,I_{\ell,t}\le D}\frac{d_{\ell,t}}{I_{\ell,t}} .
~~~

This is a finite sum. Suppose every positive power of $\alpha$ has degree $d$. Uniformly as $d\to\infty$ for fixed $D$,

~~~math
 H\ \ge\ \left(\frac4{27}-o_D(1)\right)\frac{W_D(P)}{\log d}
                      -O\!\left(\frac{\log\log d}{\log d}\right).       \tag{1}
~~~

Every winner in the unrestricted score generating function satisfies the degree hypothesis. Thus $W_D(P)\ge\delta\log d$ for some fixed $D,\delta>0$ enforces a positive gap in this class. If the *whole* lifted polynomial has rational coefficients at primes whose product is at least $d^{1.1}$, then for every sufficiently large such winner $H>\log(1.1763)$. This excludes it at the first loss of the degree-ten benchmark. Indeed each of these primes contributes its full $\log\ell$ to $W_1$, and $4(1.1)/27>\log(1.1763)$. More generally any lower limit for $W_D(P)/\log d$ strictly greater than $(27/4)\log M(P_{10})$ suffices along a sequence of prospective first-drop winners, where $P_{10}$ is the benchmark. [Degree of powers of winners](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree) · [The winning-degree generating function](the-partition-product-of-the-least-winning-degrees.md)

For the positive gap it suffices to obtain the weight bound along one unbounded sequence of widths. Indeed write $G_n$ for the least unrestricted score $2^{\deg P}\|P^{[n]}\|_1$, with $P^{[n]}$ the monic polynomial of the $n$th powers of its roots. For any winner $P_n$,
~~~math
 \inf_P\log M(P)\ \le\ \log M(P_n)\ \le\ n^{-1}\log G_n
              \ \longrightarrow\ \inf_P\log M(P).
~~~
The limit follows by testing each fixed competitor. A bounded-degree subsequence already gives a positive infimum by finiteness at bounded degree and bounded measure. Otherwise, $d_n=\deg P_n$ tends to infinity, and a positive $\limsup W_D(P_n)/\log d_n$ gives a positive infimum by (1). One may use only dyadic widths in this argument. The availability of that much weight on actual winners remains unproved.

## The modular generating functions that enter the estimate

The normalized product attached to the lifted multiset at $\ell$ is
~~~math
 E_{P,\ell}(q)=\prod_{n\ge1}\prod_{\omega}(1-\omega q^n).
~~~
Its coefficients generate exactly the field of the lifted multiset. In fact the coefficient of degree $j$ of the first Euler factor occurs in the coefficient of $q^j$ of the product with coefficient one. Every other term uses only coefficients of smaller degrees. The same argument works on each order separately. If $P$ is reciprocal, the lifts come in inverse pairs. For $q=e^{2\pi iz}$ the product times $q^{d/24}$ is, up to a nonzero constant, a product of Siegel functions of torsion characteristic and eta factors. At $\omega=-1$ one may use $q^{1/24}\prod_{n\ge1}(1+q^n)=\eta(2z)/\eta(z)$. These products are modular with a multiplier on a congruence subgroup. Reduction modulo the chosen place gives the same series as the product built from the original roots. Every prospective first-drop winner is reciprocal by Smyth's lower bound for nonreciprocal polynomials. At two, the source with roots raised to $2^j$ agrees with this modular series modulo $2^{j+1}$ coefficient by coefficient. Inequality (1) combines the congruences in several characteristics before comparing with complex absolute values. [Euler product and dyadic precision](three-eta-factors-that-exclude-a-first-drop.md#how-the-modular-product-enters) · [Smyth on nonreciprocal polynomials](https://arxiv.org/abs/math/0701397) · [Siegel functions and their product expansions](https://www.numdam.org/article/CM_1983__49_1_121_0.pdf#page=5)

To see finiteness of $W_D$, take one root of an occurring order $t$. Its orbit under the multiplicity stabilizer has $\varphi(t)/I_{\ell,t}$ elements, since a primitive $t$th root has trivial stabilizer in $(\mathbb Z/t)^\times$. Thus $\varphi(t)\le Dd$ on the indicated terms. This leaves finitely many $t$, for example by $\varphi(t)\ge\sqrt{t/2}$. Each contributing $\ell$ divides the nonzero integer $\operatorname{Res}(P,T^t-1)$. In particular the total in (1) may include *all* the qualifying primes at once.

## Adding the local contributions on one Vandermonde determinant

Put $L=\log d/\log\log d$ and fix $c>1$. Use all primes $k\le c\log d$ as power indices. By the prime number theorem and partial summation their number $s$ and their sum satisfy
~~~math
 s=(c+o(1))L,\qquad
 \sum k=(c^2/2+o(1)) L\log d .
~~~
Uniformly for $\varphi(t)\le Dd$, at most $(1+o_D(1))L$ primes divide $t$. Indeed the number $v$ of its distinct prime divisors satisfies $v!\le\varphi(t)$, by taking the product of those primes minus one, and Stirling's bound gives the assertion.

At a fixed $(\ell,t)$ in the sum, retain the $k$ prime to $t$. There are at least $(c-1-o_D(1))L$. Distribute them in the $I=I_{\ell,t}$ cosets of the multiplicity stabilizer. If $m$ survive, at least $m^2/(2I)-m/2$ unordered pairs of different indices lie in the same coset. Consequently there are at least $(c-1-o_D(1))^2 L^2/(2I)$ such pairs, after absorbing the $O(s)$ term uniformly for $I\le D$.

Each such pair $k,k'$ contributes at least $d_{\ell,t}$ to the $\ell$-adic valuation of its cross-resultant. To see this, group the factors of $P\bmod\ell$ by exact residual order. Frobenius preserves order, so the resulting groups are monic over $\mathbb F_\ell$ and pairwise coprime. Hensel lifting factors $P$ accordingly over $\mathbb Z_\ell$, including repeated residual roots within a group. Raising the roots of the order-$t$ factor to $k$ and $k'$ gives two monic integral polynomials congruent modulo $\ell$ on the good pair. The determinant of multiplication by one modulo the other is divisible by $\ell^{d_{\ell,t}}$. Resultant multiplicativity adds the valuations from distinct order blocks and leaves all other terms nonnegative. The estimates for different $\ell$ apply to the same nonzero rational integer.

In fact the $ds$ nodes consisting of all conjugates of $\alpha^k$ are distinct. This holds inside each block by the degree assumption. Across blocks it follows from their different positive absolute logarithmic heights $kH/d$. Their absolute Vandermonde determinant is the product of the absolute cross-resultants and the internal absolute Vandermondes. Each internal factor is at least one by the nonzero integral discriminant. Hadamard's row bound on powers through $ds-1$ therefore gives
~~~math
 \frac d2(c-1-o_D(1))^2 L^2 W_D(P)
 \ \le\ \frac{ds}{2}\log(ds)+(ds-1)H\sum k .
~~~
It follows that the coefficient of $W_D(P)/\log d$ is at least $(c-1)^2/c^3-o_D(1)$, with an additive loss $O_c(1/L)$. Choosing $c=3$ gives (1). The estimate at a single fixed residue characteristic uses a different choice of powers to give a positive lower bound even when $W_D(P)$ stays bounded. [Single-characteristic estimate](the-modular-coefficient-field-and-small-measure.md)

## A version for every nontorsion unit

For any $P$, let $w_D(P)$ be the sum of $\log\ell$ over primes where the coefficient field of the *whole* lifted polynomial has degree at most $D$. This gives $W_D(P)\ge w_D(P)/D$. Without any assumption on degrees of powers,
~~~math
 H\ \ge\ \left(\frac9{64}-o_D(1)\right)\frac{w_D(P)}{D\log d}
                    -O\!\left(\frac{\log\log d}{\log d}\right).       \tag{2}
~~~
It suffices to treat $w_D(P)>0$. Take $c=10/3$ and discard from the prime widths those $k$ for which $\alpha^k$ loses degree. Write their number as $bL$. At a prime $\ell$ counted in $w_D(P)$ every residual order satisfies $\varphi(t)\le Dd$. For any discarded $k\ne\ell$, the complex conjugates partition into equal fibers of size at least two under $k$th powering. Their ratios in a fiber are distinct $k$th roots of unity relative to any chosen member and remain distinct on reduction at $\ell$. At most one member of a fiber has residual order coprime to $k$. Its other prime divisibility indicators are constant across the fiber. For a uniformly chosen conjugate the conditional probability of $k\mid t$, given the indicators of divisibility at any of the other discarded primes, is therefore at least one half. Applying this successively gives a conjugate whose residual order is divisible by *all* the discarded primes except possibly $\ell$. The factorial bound on the number of divisors above gives $b\le1+o_D(1)$.

At every prime counted in $w_D(P)$ a random conjugate now has, on average, at least $(bL-1)/2$ of the discarded primes dividing its order. Since each order admits at most $(1+o_D(1))L$ prime divisors altogether, the average number of **retained** primes coprime to it is at least $(c-1-b/2-o_D(1))L$. Squaring this lower bound by Jensen's inequality, and using the coset pair estimate at each order, yields at least $d(c-1-b/2-o_D(1))^2 L^2/(2D)$ total valuation for each such $\ell$.

The retained widths number $(c-b+o(1))L$. Their sum is largest if the smallest $bL$ prime widths were removed. The prime number theorem then bounds the sum by $((c^2-b^2)/2+o(1))L\log d$. This is uniform for bounded $b$, by passing to convergent subsequences, including $b\to0$. Repeating Hadamard's inequality gives the coefficient
~~~math
 \frac{(c-1-b/2)^2}{(c-b)^2(c+b)}-o_D(1)
~~~
for $w_D(P)/(D\log d)$. At $c=10/3$ this is at least $9/64-o_D(1)$. Clearing positive denominators with $u=3b$ shows that the difference of the main terms has the sign of $(u-2)^2(34-3u)$. This proves (2).

In particular along any sequence with $H\to0$, for every fixed $D$ the product of *all* primes counted by $w_D$ is $d^{o(1)}$. Given $0<a<b$, the fraction of primes in $[a\log d,b\log d]$ having such a coefficient field goes to zero, by the prime number theorem. Conversely a fixed positive fraction with bounded coefficient-field degree in this window would already give a positive gap. A lower bound of this sort for every remaining score winner is open.

## Overlap of residual multiplicity layers

Assume the degree of every positive power is $d$. Let $\eta=\eta(d)>0$ tend to zero with $\eta L\to\infty$, where $L=\log d/\log\log d$. Fix $\ell\nmid t$ and put $m=\varphi(t)$. For a primitive $t$th root $z$ over $\overline{\mathbb F}_\ell$ let $u_z$ be its multiplicity in $P\bmod\ell$, including value zero. Define $s_j=\#\{z:u_z\ge j\}$ for integers $j\ge1$. Put
~~~math
 W_{\rm mult}=\frac1d\sum_{t}\frac1m
         \sum_{\ell\nmid t}\log\ell\sum_{j:\,s_j\ge\eta m}s_j^2 .
~~~
Then (1) holds with $W_{\rm mult}$ in place of $W_D(P)$ and with $o(1)$ for the prescribed $\eta(d)$. Even a partially filled layer of primitive roots can contribute. For each fixed $D$ this sum dominates $W_D(P)$ eventually, since at index $I\le D$ each nonempty layer is a union of orbits of size $m/I$.

Indeed $s_1\le d$, so only $m\le d/\eta$ contributes. Every contributing prime divides the nonzero integer $\operatorname{Res}(P,\Phi_t)$, where $\Phi_t$ is the $t$th cyclotomic polynomial. Since $\log(d/\eta)=(1+o(1))\log d$, the factorial argument above still excludes at most $(1+o(1))L$ prime widths dividing $t$. Let $q_t$ be the number of widths coprime to $t$. These widths permute the $m$ primitive roots. Write $A_j=\{z:u_z\ge j\}$. For every primitive $w$, count how many of the $q_t$ images $A_j^{[k]}=\{z^k:z\in A_j\}$ contain $w$. These counts sum to $q_t s_j$. Summing the number of pairs at each $w$ and applying Cauchy–Schwarz shows that the sum of pairwise intersections of the images is at least
~~~math
    \frac12\left(\frac{q_t^2s_j^2}{m}-q_t s_j\right).                 \tag{3}
~~~
The sum over $j$ of the intersection sizes for one pair is the degree of the gcd of the two order-$t$ reductions after powering. The nullity over $\mathbb F_\ell$ of multiplication by one monic polynomial modulo the other equals this degree, so the integral resultant has valuation at least that large. Apply this to the Hensel factors at the original order $t$ and multiply their cross-resultants as above. At $c=3$, $q_t\ge(2-o(1))L$ uniformly. On the retained layers the second term in (3) is a fraction at most $1/(q_t\eta)=o(1)$ of the first. Inserting the resulting valuation sum into the same Vandermonde bound proves the claim.

## All Smith layers at primitive roots of unity

There is a second estimate which retains arbitrarily deep local congruences. For $\ell\nmid t$ and each primitive $t$th root of unity $\zeta$ in $\overline{\mathbb Q}_\ell$, put $b_\zeta=v_\ell(P(\zeta))$, normalized by $v_\ell(\ell)=1$. These are finite nonnegative integers because $P$ has no torsion root and $\mathbb Q_\ell(\mu_t)$ is unramified. Now write $s_j=\#\{\zeta:b_\zeta\ge j\}$. Define $W_{\rm Smith}$ by the formula for $W_{\rm mult}$ with these new $s_j$. Again $s_1\le d$ since the primitive lifts have distinct reductions. One has
~~~math
    H\ \ge\ \left(\frac4{27}-o(1)\right)
          \frac{\max(W_{\rm mult},W_{\rm Smith})}{\log d}
          -O\!\left(\frac{\log\log d}{\log d}\right).                 \tag{4}
~~~
The two quantities measure different features of a repeated residual root. In a ramified splitting field several conjugates reducing to $\zeta$ can each have a fractional distance valuation and their valuations can sum to less than their number. The following argument bounds the same determinant independently for each quantity.

For each $\zeta$, sum $v_\ell(\alpha_i-\zeta)$ over roots reducing to $\zeta$. The sum equals $b_\zeta$ by the factorization of $P$. Suppose two widths $k,k'$ coprime to $t$ give $\zeta^k=\xi^{k'}$. For such a pair of clusters the valuation of $\alpha_i^k-\alpha_h^{k'}$ is at least the minimum of $v_\ell(\alpha_i-\zeta)$ and $v_\ell(\alpha_h-\xi)$, by divisibility of a difference of powers. For nonnegative lists $(a_i),(a'_h)$ the sum of $\min(a_i,a'_h)$ over pairs dominates $\min(\sum_i a_i,\sum_h a'_h)$. Indeed, if the first sum is smaller, summing over $h$ already gives at least $a_i$ for each $i$. Thus the clusters contribute at least $\min(b_\zeta,b_\xi)$, the number of their shared valuation layers. For fixed $k,k'$ every charged pair of roots has unique original lifts $\zeta,\xi$ and unique order $t$. Summation over layers, targets, orders and primes therefore gives (3) for the deep layers. The preceding estimates give (4). One can also choose the larger contribution separately at every $(\ell,t)$ before summing, since both layer estimates at that pair bound the valuation of the same product of order-$t$ cross-resultants.

Both the cutoff and these deep layers have an integer formula. For each $t$ let $a_1\mid\cdots\mid a_m$ be the positive Smith invariants of multiplication by $P$ on $\mathbb Z[T]/(\Phi_t)$. Write $a_i^{(t)}$ for the largest divisor of $a_i$ coprime to $t$, and $h_t=\lceil\eta m\rceil$. Then, for $0<\eta\le1$,
~~~math
 d W_{\rm Smith}
  =\sum_{t:\,m\le d/\eta}\frac1m
       \left[h_t^2\log a_{m-h_t+1}^{(t)}
       +\sum_{j=h_t+1}^{m}(2j-1)\log a_{m-j+1}^{(t)}\right].           \tag{5}
~~~
Indeed after unramified scalar extension at $\ell\nmid t$ the cyclotomic algebra splits by evaluation at all $\zeta$. Its multiplication matrix is diagonal with entries $P(\zeta)$. Its Smith valuations therefore form the very list of $b_\zeta$ in increasing order. In particular $\#\{v\ge1:s_v\ge j\}=v_\ell(a_{m-j+1})$. Expand $s_v^2$ from $h_t^2$ by successive odd differences on each selected layer and sum. Removing primes dividing $t$ can be done by repeated gcds with $t$.

There is also an exact finite certificate without asymptotic errors. Choose any finite set of distinct positive widths, of size $s\ge2$, at each of which the powered root has degree $d$. Put $K$ equal to their sum. As before $q_t$ counts those coprime to $t$. Define $F_t(j)=\tfrac12\max(0,q_t^2j^2/m-q_tj)$ for $0\le j\le m$, and put
~~~math
 B=\sum_{t:\,m<sd}\sum_{j=1}^{m}
                (F_t(j)-F_t(j-1))\log a_{m-j+1}^{(t)}.
 \qquad
 H\ \ge\ \frac{B-\tfrac12 ds\log(ds)}{(ds-1)K}.                    \tag{6}
~~~
Each intersection sum is nonnegative, so (3) gives $F_t(s_v)$ on each layer. A positive contribution requires $m<q_t s_v\le sd$. Expanding by successive differences proves the formula for $B$, and the same characteristic-zero Vandermonde gives (6). All input to the certificate consists of integer matrices, widths and gcds. Since $\varphi(t)\ge\sqrt{t/2}$ the displayed sum has an explicit finite range. To exclude a candidate of degree $d\ge20$ from the first drop, it suffices that $B\ge\tfrac12 ds\log(ds)+(ds-1)K\log M(P_{10})$. Then the benchmark of degree ten excludes it by the strict half-degree comparison at every width. Rational exponents can be cleared in this comparison and $M(P_{10})$ is a specified real algebraic number. In particular a positive uniform lower bound for (5) divided by $d\log d$ would force a positive gap for those candidates, and a lower limit strictly greater than $(27/4)\log M(P_{10})$ would exclude all sufficiently large candidates in the class from the first drop. Whether every remaining winner supplies the required Smith mass is open.
