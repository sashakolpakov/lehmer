# The summable price of replacing a prime entropy test by exact vanishing

At each prime stride look at the sum on the multiples of the stride, given the value of the whole binary sum. We allow positive conditional entropy and let the multiplier choose which primes pass. The product of the passing primes has to be at least a prescribed size. We compare the price of this test with the stronger demand that **every** binary collision split exactly at **every** prescribed prime.

The difference of the two log prices is summable with a power of the log of the scale index in the denominator. The common main term is a moving sum of the decreases of the height minimum. On the scale where this main term tests uniform growth, the comparison has absolutely summable error, including abrupt drops. The common term itself is still uncontrolled.

## Two finite tests

Let $n=2^j$. Take primes $p$ of $n$ bits and residues $y$ of order at least $n$. Denote by $S_n(y)$ the log number of ordinary binary sums, and set

~~~math
             S=\min_{p,y} S_n(y),\qquad \rho=S/n .
~~~

For independent fair bits $B_i$ put

~~~math
       Y=\sum_{0\le i\lt n} B_i y^i,\qquad
       Y_{q,b}=\sum_{\substack{0\le i\lt n\\ i\equiv b\bmod q}} B_i y^i.
~~~

Use Shannon entropy $\mathcal H$ in nats. Fix $0<\theta<1$, $r=r_j=\lfloor j^\theta\rfloor$ and $c=10^{-6}$. Write $\mathcal L_j$ for the initial list of successive primes starting at two and stopping when their product first reaches $2^r$. Eventually all these primes are at most $j$ by [the elementary prime count](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides).

* The relaxed test requires

~~~math
         \prod_{\substack{\ell\le j,\ \ell\ {\rm prime}
               \\ \mathcal H(Y_{\ell,0}\mid Y)\le c S/\ell}}\ell
                         \ \ge\ 2^r.                                  \tag{1}
~~~

* The exact test requires that for every $\ell\in\mathcal L_j$ and **every** word $`a_i\in\{-1,0,1\}`$,

~~~math
      \sum_{0\le i\lt n}a_i y^i=0
        \quad\Longrightarrow\quad
       \sum_{\substack{0\le i\lt n\\i\equiv b\bmod\ell}} a_i y^i=0
                      \quad(0\le b<\ell).                              \tag{2}
~~~

The second test implies the first, since a difference of two binary words is a signed word. Define $P_j^-,P_j^+$ respectively as the minima in the tests of

~~~math
                           \ln\frac{S_n(y)}S .
~~~

Fix a sufficiently small absolute $\rho_0>0$ and put $I_j=\mathbf1_{\rho<\rho_0}$. Set both prices to zero if $I_j=0$, or if the exact test has no eligible pair. The latter exception is absent for all sufficiently large $j$.

**Theorem.** For every $\epsilon>0$,

~~~math
         \boxed{\displaystyle
             \sum_{j\ge2}\frac{P_j^+-P_j^-}{(\ln j)^{3+\epsilon}}
                               <\infty .}                              \tag{3}
~~~

The following comparison is unconditional as well. Let $h_i$ be the least positive log Mahler measure of an algebraic unit of degree at most $2^i$. For either price, starting sufficiently late,

~~~math
       \boxed{\displaystyle
         \sum_j\frac{1}{(\ln j)^{3+\epsilon}}
             \left|P_j^\pm-I_j\ln\frac{h_{j-r_j}}{h_j}\right|<\infty .}   \tag{4}
~~~

In particular either series $\sum_j P_j^\pm/r_j$ converges if and only if the ordinary exponential growth rate is uniformly positive. More precisely, for $\delta_i=\ln(h_{i-1}/h_i)$ and any sufficiently large fixed starting index $j_0$, the difference

~~~math
            \sum_{j\ge j_0}\frac{P_j^\pm}{r_j}z^j
                    -\sum_{i\ge j_0}\delta_i z^i                      \tag{5}
~~~

has a finite limit as $z\uparrow1$, even if both series diverge. Thus the entire contribution from replacing conditional entropy by exact vanishing is controlled on this scale.

One can impose the **same** initial list $\mathcal L_j$ in the relaxed test. One can instead require, for each passing $\ell$, at most $\exp(cS/\ell)$ possible readings on its multiples among all signed zero sums. Indeed in any fiber of $Y$ subtract a fixed binary word. The number of possible marked readings bounds the exponential of the conditional entropy. Both changes give prices between the two in (3).

## How the entropy test passes to products

For a set $A$ of positions let $f(A)$ be the entropy of the binary reading on $A$. For any $q\ge1$ let $\mathcal P_q$ partition the positions into classes modulo $q$. Write

~~~math
            D_q(A)=\sum_{C\in\mathcal P_q} f(A\cap C)-f(A).
~~~

This is the conditional entropy of the vector of partial readings given their sum, by independence. It is nonnegative and increasing in $A$. In fact the increment of $f$ from adding a fresh position is the mutual information between the fresh bit and the new sum. Adding more independent summands to that sum can only decrease the mutual information. Thus $f$ is submodular, and on adjoining a position the increment in its class is at least that in $A$.

Write $D_q$ for the value on all positions. If $\gcd(u,v)=1$ then

~~~math
         D_{uv}=D_u+\sum_{C\in\mathcal P_u}D_v(C)
                               \le D_u+u D_v .                         \tag{6}
~~~

A single passing prime in (1) satisfies $D_\ell\le2c S$ eventually. To check this, the conditional entropy of any one class $b$ given $Y$ is at most that of class zero plus $O(\ell)$. Translate the interval of positions to $[b,n+b)$ and mark class $b$ there. This gives exactly the original conditional entropy for class zero by rescaling. Passing back to $[0,n)$ changes at most $2\ell$ positions. Each changes the joint entropy of the marked and total readings, and the entropy of the total, by at most $\ln2$ by independence. Now sum the bounds on the single conditional entropies and use $\ell^2\le j^2=o(S)$, by the [all-prime lower bound (1)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and $h_j\gg j^{-3}$.

Consequently, if we multiply distinct passing primes one by one until the product first reaches $T>1$, the product $q$ at that step satisfies

~~~math
                            D_q\le4c T S.                              \tag{7}
~~~

Indeed the multipliers in the iteration of (6) are the successive prefix products before the last step, and sum to at most $2T$.

## A uniform trial for exact vanishing

The [degree estimates and root construction](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#choosing-a-degree-below-the-bit-length) give $h_i\gg i^{-3}$ and $h_i\downarrow0$ if uniform growth fails. Conversely, under uniform growth the limit is positive, by the [ordinary comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). We will use the absolute upper bound $h_i\le\ln((1+\sqrt5)/2)<\ln2$ from the golden ratio.

For either $R=1$ or $R=\prod_{\ell\in\mathcal L_j}\ell$, use $b=0$ or $b=r$ respectively. Let $t=\lceil 30\log_2 j\rceil$. Take a least-degree unit $\alpha$ attaining $h_{j-b-t}$ and a root $\xi^R=\alpha$. As in [the proof of (5) for that construction](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#choosing-a-degree-below-the-bit-length),

~~~math
      d=\deg\xi=R\deg\alpha\le n j^{-29},\qquad
                       \ln M(\xi)=h_{j-b-t} .
~~~

Indeed $R\le j2^b$. If a root had relative degree $e<R$, the product of its $e$ conjugates over $\mathbb Q(\alpha)$ would be a unit in that field with absolute logarithmic height $e/R$ times that of $\alpha$, contradicting the minimum. This also gives the measure equality by summation over embeddings.

The [prime-count argument (7)–(8)](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) for the field $\mathbb Q(\xi)$ with trivial extension and modulus one gives a degree-one reduction at some $n$-bit prime. Its hypothesis holds since the log discriminant plus $d\ln d$ is $O(d\ln(2d))=o(n)$ by the power basis bound there. The reduction $y$ has order at least $n$ and preserves the whole binary partition. Indeed the log absolute norm of any nonzero binary difference at $\xi$ is at most

~~~math
                d\ln n+n h_{j-b-t}< (n-1)\ln2
~~~

eventually. This includes the tests $\xi^i-1$ for $1\le i<n$. Independence of the first $R$ powers over $\mathbb Q(\alpha)$ splits every signed zero sum by classes modulo $R$, and hence modulo each prime dividing $R$. Embedding boxes give $S_n(y)\le n h_{j-b-t}+O(d\ln n)$.

Consequently the exact test is feasible, and whenever the rate cutoff is active, meaning $I_j=1$, we have

~~~math
 \begin{aligned}
             h_j\le\rho&\le h_{j-t}+O(j^{-28}),
         \\ \rho\exp(P_j^+)&\le h_{j-r-t}+O(j^{-28}).
 \end{aligned} \tag{8}
~~~

The first lower bound uses the all-prime estimate since $\rho_0<10^{-14}/144$. The two upper estimates on trial rates hold without any rate cutoff.

## An obstruction to many missing primes

Call $j$ regular if $h_{j-t}\le(3/2)h_j$. At every sufficiently large regular $j$ we have $S\le2nh_j$. We prove a statement for **any** pair at these indices with $S_n(y)/n<2\rho_0$, whether or not it minimizes a price.

Apply the [weighted lift (1)](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with parameter $\lceil n(\ln2)/S_n(y)\rceil-1$. This gives a nontorsion unit $\beta$ with degree $d<n$, log measure at most $S_n(y)/n$ and

~~~math
             S_J(\beta)\le S_J(y)+10^{-5}|J|                              \tag{9}
~~~

for every mask of the original word, uniformly, by taking $\rho_0$ sufficiently small in the lift. Here $S_J$ denotes log support on the mask. Let $a$ be the exponent gcd of its minimal polynomial. For the passing primes of (1) we claim

~~~math
         \boxed{\displaystyle
         \sum_{\substack{\ell\ {\rm passing}\\\ell\nmid a}}\ln\ell
                            = O((\ln j)^2).}                           \tag{10}
~~~

This applies even when the chosen pair is far from minimal in relative terms. The [neighborhood argument (3)–(5)](a-uniform-neighborhood-of-the-minimum-with-no-small-prime-readings.md#the-price-of-the-exceptional-primes) handles small ordinary counts at one prime under a height comparison at the pair. For (10) we combine the entropy tests before using a height bound.

Group the primes from five onwards in intervals $[2^i,2^{i+1})$. In one interval suppose the product of the passing primes not dividing $a$ is at least $T=1/h_j$. Multiply them until reaching $T$ for the first time, obtaining $q\le jT\ll j^4$. Then $q$ is squarefree, $\gcd(q,a)=1$ and $\gcd(q,\varphi(q))=1$. For the last assertion no two distinct odd primes in the same interval can have the smaller dividing the larger minus one.

It follows that

~~~math
                     \ln M(\beta^q)\ge qh_j\ge1.                     \tag{11}
~~~

Indeed in the [stride factorization (3)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) we have $q=uv$ with $`u\mid2\varphi(\mathop{\mathrm{rad}}(v))`$, and $\ln M(\beta^q)\ge v h_j$. The coprimality and oddness force $u=1$.

On each class $C$ modulo $q$ the native log count is at least $|C|(\ln2)/68$ by (11) and the [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power), since scaling by a nonzero power of $\beta$ preserves counts. By (9) and the [largest atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $96 f(C)\ge S_C(y)\ge |C|((\ln2)/68-10^{-5})$. Summing gives

~~~math
         \frac{(\ln2)/68-10^{-5}}{96}
            \le \frac{\mathcal H(Y)+D_q}{n}
            \le \frac{S_n(y)}n+8c ,
~~~

where (7) and $S\le2nh_j$ give the last inequality. This contradicts $c=10^{-6}$ when $\rho_0<10^{-6}$. Thus each interval costs at most $\ln T=O(\ln j)$ in (10), proving the claim.

If infinitely many indices are active, (8) implies $\lim_i h_i\le\rho_0$. The upper trial rate then ensures that on sufficiently late active indices a relaxed minimizer has rate below $2\rho_0$. At such a minimizer we obtain $\ln a\ge r\ln2-O((\ln j)^2)$. By polynomial substitution the unit $\beta^a$ has degree $d/a$ and the same log measure as $\beta$. In particular there is an absolute constant $C$ such that

~~~math
                     \rho\exp(P_j^-)
                  \ge h_{j-r+\lceil C(\ln j)^2\rceil}                 \tag{12}
~~~

at all sufficiently large active regular indices. This is a degree bound on the underlying unit even when a large drop occurs between the two widths.

When $S_n(y)/n\to0$ there is a consequence for ordinary counts on the full width. All passing primes except those in (10) satisfy

~~~math
                            S_n(y^\ell)\lt S_n(y).                        \tag{13}
~~~

Indeed apply the [descent at every divisor (7)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#the-exponents-giving-a-smaller-count). To spell out why its descent works here without a near-minimality requirement, let $H_0$ be the log measure of the full gcd in the weighted lift and $X=S_n(y)-nH_0$. The lift gives $d=o(X)$, $S_n(\beta)=S_n(y)+o(X)$ and the same minimizing lattice at threshold $\ln\sqrt2$. For $\ell\mid a$ split the native kernel into its $\ell$ orthogonal classes. With $v=\lceil n/\ell\rceil$, the full gcd for $\beta^\ell$ at $v$ has the same log measure $H_0$ by the direct sum and substitution proof in the cited descent. Thus $\ell S_v(\beta^\ell)=S_n(y)+o(X)$ and $\ell(S_v(\beta^\ell)-vH_0)=X+o(X)$, since rounding costs $O(\ell)=o(X)$. The rate at $v$ tends to zero. Pairing consecutive blocks and applying the [native two-block decrement (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) now saves an absolute fraction of $X$ at length $\ell v\ge n$. Reduce to the prime to obtain (13).

In particular if uniform growth fails, the trials show that both constrained rates tend to zero and all sufficiently large indices are active. At a relaxed minimizer on the regular indices the product of the primes giving (13) is therefore at least $2^{r-O((\ln j)^2)}$. No simultaneous tests on products of primes were required.

## Summing the errors

Recall $\delta_i=\ln(h_{i-1}/h_i)\ge0$. The degree bound gives $\sum_{i\le J}\delta_i=O(\ln J)$, starting at $i=2$. Work on the blocks $A\le\ln j<2A$ with $A$ increasing through powers of two. The sum of the $\delta_i$ through $e^{2A}+1$ is $O(A)$. The intervals from $j-t$ through $j$ have overlap $O(A)$, so at most $O(A^2)$ indices in the block are irregular. Indeed irregularity requires a log change of at least $\ln(3/2)$.

The intervals of radius $O(A^2)$ about $j-r_j$ have overlap $O(A^2)$ as well. For large arguments the derivative of $x-x^\theta$ is at least $1/2$, and rounding changes its value by less than one. It follows that the sum of the log changes on all such intervals is $O(A^3)$.

Inactive indices have zero error in (4). At active regular indices (8) and (12) bound the absolute error in (4) by the log changes on these two families of intervals plus $O(j^{-25})$, using $h_j\gg j^{-3}$ in (8). At each irregular index the error is at most $O(A)$, by (8) and the degree bound. Thus the total absolute error on the block is $O(A^3)$. This proves (4) by summing $O(A^{-\epsilon})$ over dyadic $A$.

### The coefficient in the Abel sum

Write $M_j=\sum_{j-r_j<i\le j}\delta_i$. A fixed sufficiently large index $i$ occurs with total normalized weight

~~~math
      a_i=\sum_{j:\ j-r_j\lt i\le j}\frac1{r_j}
                =1+O_\theta(i^{\theta-1}+i^{-\theta}).               \tag{14}
~~~

Indeed every contributing $j$ satisfies $i\le j\le i+O(i^\theta)$. In this interval $r_j=i^\theta+O_\theta(1+i^{2\theta-1})$. All $j$ from $i$ up to $i+r_i-1$ qualify by monotonicity, so the same estimate holds for the number of contributing indices. This proves (14) and $\sum_i\delta_i|a_i-1|<\infty$ by the log growth bound on partial sums.

By (4), $\sum_j |P_j^\pm-I_j M_j|/r_j<\infty$. If uniform growth fails, the indicator is eventually one. Otherwise $\sum_i\delta_i<\infty$, so $\sum_j M_j/r_j<\infty$ by (14). In both cases we have

~~~math
                     \sum_j\frac{|P_j^\pm-M_j|}{r_j}<\infty .
~~~

In the Abel series of $M_j/r_j$, replacing $z^j$ by $z^i$ on the part coming from $\delta_i$ costs at most $O_\theta((1-z)\sum_i\delta_i i^\theta z^i)$ plus a term tending to zero from finitely many small indices. This tends to zero by partial summation or by splitting the sum into intervals of length $\lceil1/(1-z)\rceil$ and using $\sum_{i\le J}\delta_i=O(\ln J)$. Together with (14) this proves (5) and the claimed equivalence.

For example, the unconditional upper bound

~~~math
       \sum_{j\ge3}
            \frac{P_j^+}{r_j\ln j\,(\ln\ln j)^{1+\epsilon}}<\infty
~~~

follows by (14) and partial summation against the same log growth bound. Removing the logarithmic weight would give uniform growth. In that remaining series the error from the adaptive choice of primes, the allowance for positive conditional entropy and the use of the original prime bit length has already been summed absolutely.

## Ordinary counts alone at the prime strides

There is also a version using just the ordinary counts from the [single shorter count test (5)](a-uniform-neighborhood-of-the-minimum-with-no-small-prime-readings.md#the-price-of-the-exceptional-primes). Here we charge at most $1/10$ on the log scale at each index, even if no multiplier qualifies. This cap is fixed independently of the growth rate.

At active indices minimize $\ln(S_n(y)/S)$, capped at $1/10$, subject to

~~~math
      \prod_{\substack{\ell\le j,\ \ell\ {\rm prime}
              \\ S_{v_\ell}(y^\ell)\le(3/2)\rho v_\ell}}\ell\ge2^{r_j},
                       \qquad v_\ell=\lceil n/\ell\rceil .            \tag{15}
~~~

One may instead demand the shorter count inequalities on the entire fixed list $\mathcal L_j$, and may also require $S_n(y^\ell)\le3S/2$ for every prime being used. Denote any of these prices by $C_j$ and set $C_j=0$ at inactive indices. Then

~~~math
  \boxed{\displaystyle
      \sum_{j\ge j_0}
       \frac{|C_j-I_j\min(1/10,M_j)|}{(\ln j)^{3+\epsilon}}<\infty,
       \qquad
      \sum_{j\ge j_0}\frac{C_j}{r_j}<\infty
              \quad\Longleftrightarrow\quad
                        \text{uniform growth}.}                       \tag{16}
~~~

For the lower bound suppose an active regular index has price strictly below the cap. Use the lift of an attaining pair as in (9). Since $S_n(y)/n\le e^{1/10}\rho$, we can use error at most $\rho|J|/10$ in (9) by the exponentially small error in the weighted lift and the small absolute cutoff. At any prime $\ell\ge5$ not dividing $a$ the [norm estimate (12)](a-uniform-neighborhood-of-the-minimum-with-no-small-prime-readings.md#a-restriction-on-every-possible-violation) gives $\ln M(\beta^\ell)\ge\ell h_j\ge(5/2)\rho$. The native lower bound and the lift on the class zero then contradict the short count inequality. Hence $a\ge 2^{r_j}/6$, giving (12) for the rate of this pair.

For the upper bound take the exact trial of (8). For any $\ell\in\mathcal L_j$, $\xi^\ell$ has the same log measure as $\xi$ by substitution, and degree $d/\ell$. Thus the embedding estimate, first at $v_\ell$ and then at $n$, bounds both rates by $h_{j-r_j-t}+O(j^{-28})$. Write $b$ for this last bound, enlarged to bound the trial rate in (8) as well. If $b\le(3/2)\rho$ the trial qualifies on the fixed list for both tests. Otherwise $\ln(b/\rho)>1/10$. Hence in both cases $C_j\le\min(1/10,\ln(b/\rho))$. These comparisons give the first conclusion in (16) by the same block sum as for (4), since truncation is increasing and $1$-Lipschitz.

For the second conclusion it remains to show that capping the moving sums does not destroy divergence. If $\sum_i\delta_i=\infty$, then $I_j$ is eventually one. Partition the sufficiently late indices into successive intervals, starting one at $i$ and giving it length $\lfloor r_i/4\rfloor$. The next interval has comparable length, and the union of the two has length less than $r_i$ eventually. Every moving sum on the next interval therefore includes the whole mass of $\delta$ in the first interval. The sum of $1/r_j$ on the next interval is bounded below by an absolute constant. The interval masses have divergent sum, which stays divergent on capping each at $1/10$. Thus the clipped series diverges as well. In the convergent case use (14) directly.

This proves an upper bound for the total extra price of insisting on the whole prescribed prime list and also testing the full length, compared with allowing only the adaptive shorter tests in (15). The difference is summable even with denominator $(\ln j)^{3+\epsilon}$. The obstruction left by (16) is the common price on intervals of dyadic indices of length about $j^\theta$.
