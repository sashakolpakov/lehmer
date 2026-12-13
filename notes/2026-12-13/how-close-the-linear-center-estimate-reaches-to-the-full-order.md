# How close the linear center estimate reaches to the full order

## Counts at orders approaching the prime

Put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, take $\sqrt a\le Q=o(a)$, and put $t=a/Q$. Use any nonempty set of prime steps in $[Q,2Q]$. For an exact order $R>\sqrt p$ coprime to the steps, count the elements $y$ of order $R$ that have an incoming step $z^q=y$ of the same order and for which both $z$ and $y$ have weighted rank below $\delta a$, with $0<\delta<0.67$ fixed. The weighted rank is the largest number of original positions whose nonempty subset sums satisfy the weight cap. Count each such $y$ once. Its monic irreducible collision polynomial $f_y$ is defined by lifting all signed relations at these sites. Let $j_y$ be the gcd of the positive exponents with nonzero coefficients in $f_y$. Equivalently, $j_y$ is the largest integer such that $f_y(T)=g(T^{j_y})$ in $\mathbb Z[T]$. Call the polynomial primitive when $j_y=1$. [Prime-step graph, degree and measure of a center](prime-power-steps-split-the-failing-multipliers-into-stars.md)

Consider the prime mean on $X=2^{n-1}<p<2^n=2X$. Let the integer $k=k(t)\to\infty$ satisfy $k^4\ln\ln(3t)=o(\ln t)$. Simultaneously at all tested orders
```math
                     \sqrt p\lt R\le p^{1-2/k},
```
the following bounds hold outside a single exceptional set. In fact the upper order cutoff can be increased to $p^{k/(k+1)}\exp(-A_\delta k t/\ln(2t))$ for some fixed $A_\delta>0$. They also hold for the prime mean of the maximum over those orders, with zero for an empty maximum.

* All centers together number at most $t^{1+o(1)}$ at each order.
* Centers with $j_y\le J$ number at most $Jt^{o(1)}$ at each order, uniformly in $J\ge1$. In particular primitive centers number at most $t^{o(1)}$.
* Centers for which every positive power of the lift has degree at least $D$ number at most $t^{1+o(1)}/D$ at each order, uniformly for $1\le D\le t$.

The order exponent tends to one. For example one can take $k=\lfloor(\ln t)^{1/5}\rfloor$ for sufficiently large $t$. If at least $ct$ centers occur at one of these orders on a nonexceptional prime, for fixed $c,\eta>0$ all but $O(t^{1-\eta+o(1)})$ of them have $j_y>t^{1-\eta}$. Their polynomials are $g(T^{j_y})$ with $\deg g<\delta t^{\eta}$. At orders $R\le p^\nu$ for fixed $\nu<1$, the mean maximum counting $j_y=o(t)$ is $o(t)$ for any such cutoff. For unrestricted orders there is also a criterion involving just powers on one primitive line below. [Fixed-rank mean bound](a-linear-mean-bound-for-centers-at-orders-below-a-fixed-power-of-the-prime.md)

## Short relations as the number of generators increases

A center has degree at most $B=\lfloor\delta t\rfloor$ and logarithmic Mahler measure $H<U=U_\delta$. Its label belongs to a catalogue of size $N=\exp(O_\delta(t/\ln(2t)))$, including the conjugate choices. A nonempty count requires $B\ge1$. The exceptional set below works for every integer $5\le k\le\lfloor t\rfloor$ simultaneously. Its contribution to the mean of the unrestricted maximum, counting all centers on those primes, is at most $X^{-1/(2t)}$ for sufficiently large dyads.

For each such $k$ put $T=\lceil(2X)^{(1-2/k)/k}\rceil$. For every ordered $k$-tuple of label polynomials and nonzero integer vector $u$ in $[-T,T]^k$, form the product of $\prod_i\alpha_i^{u_i}-1$ over the conjugate tuples for which the factor is nonzero. This is a nonzero rational integer, since the roots are units and Galois permutes the factors. Its log absolute value is at most $B^k\ln2+kTB^{k-1}U$. This follows by taking the product of the separate archimedean majorants, including at the omitted tuples. Discard the prime divisors in the dyad. At a common place above any other prime, a relation within the box on reduced roots holds for every corresponding choice of actual conjugate lifts. The proportion discarded, multiplied by the maximum catalogue charge $N$, is at most
```math
       C\,N^{k+1}(2T+1)^k (B^k\ln2+kTB^{k-1}U)/X
        \le \exp(O_\delta(kt))\,X^{-1/k-2/k^2}.
```
Here $C$ from the dyadic prime count is absolute, and rounding $T$ costs at most a constant to the power $k+1$. Summing through $k\le t$ gives the asserted $X^{-1/(2t)}$ since $t\le\sqrt a$ and $\ln X\asymp2^a$.

For the larger order cutoff, use instead $T=\lceil(2X)^{1/(k+1)}\exp(-A_\delta t/\ln(2t))\rceil$. This tends to infinity uniformly through $k\le t$. Before the factor $T^{k+1}/X$, the logarithm of the previous exceptional charge is $O_\delta((k+1)t/\ln(2t)+k\ln(2t))$, retaining the catalogue estimate as stated. For sufficiently large $t$ this is at most $C_\delta(k+1)t/\ln(2t)$, also allowing the rounding factors. Choosing $A_\delta>C_\delta+2$ and summing the geometric upper bounds over $k$ leaves a total exceptional contribution $O_\delta(\exp(-t/\ln(2t)))$. This proof of the larger cutoff works also at fixed $k\ge2$.

At an exact order in the applicable range the box $[0,\lfloor R^{1/k}\rfloor]^k$ gives more than $R$ monomials in any $k$ centers. Two have the same value in the subgroup of order $R$. The resulting nonzero relation lifts at the common place. Therefore the combined rank of the chosen lifts modulo roots of unity is at most $k-1$. The exceptional set is independent of $R$. The same normalized estimates apply in arbitrary dyads $(X,2X]$, by intersecting them with at most two consecutive power-of-two dyads and using the local $t$.

## Counting with explicit rank dependence

Let $\beta$ be a unit lift and $s=\min_{m\ge1}[\mathbb Q(\beta^m):\mathbb Q]$. Use a power attaining this degree and killing all torsion ratios between conjugates, so $F=\mathbb Q(\beta^m)$ is unchanged on replacing $m$ by any multiple. Set $e=[\mathbb Q(\beta):F]$ and $\eta=N_{\mathbb Q(\beta)/F}(\beta)$. Every positive power of $\eta$ generates $F$, $h(\eta)=H(\beta)/s$ for absolute logarithmic height, and $\beta^e/\eta$ is a root of unity. With $l=[F(\mu_\infty,\beta):F(\mu_\infty)]$, the cyclotomic normalization gives $l\mid e$, $\gamma=\beta^l\in F(\mu_\infty)$ and $[\mathbb Q(\beta):\mathbb Q(\gamma)]=l$. Thus $f_\beta(T)=f_\gamma(T^l)$, so $l\le j_\beta$. Write $D_{\rm ab}=[\mathbb Q^{\rm ab}(\gamma):\mathbb Q^{\rm ab}]\le s$. The one-variable relative height inequality is absolute and gives
```math
   \frac{e}{j_\beta}\le\frac{e}{l}
   \le\frac{[\mathbb Q(\gamma):\mathbb Q]}{D_{\rm ab}}
   \le C H(\beta)(\ln(2s))^4.                                      \tag{1}
```
Indeed $H(\gamma)=H(\beta)$ and $D_{\rm ab}h(\gamma)\ge c/(\ln(2D_{\rm ab}))^4$. The constants here carry no dependence on $k$. [Cyclotomic normalization and the torsion phase count](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field) · [Amoroso and Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

In a band $d\le s<2d$ choose a maximal independent list of the $\eta$ classes of length $v\le k-1$. An empty band contributes nothing. All these units lie in the compositum of the $v$ fields of the chosen units. Indeed a positive power of any one is a product of powers of the frame after killing a torsion factor, and that power generates its field. The compositum has degree $D_K\le (2d)^v$. In its rank-$`v`$ lattice of unit logarithms in the frame span, every $\eta$ has height at most $U/d$. The successive minima $\lambda_i$ of the height unit ball satisfy
```math
              \prod_{i=1}^v\lambda_i
        \ge D_K^{-1}(1050v^5\ln(3D_K))^{-v^2(v+1)^2}.
```
This is the explicit product inequality applied to independent units attaining the successive minima. The number of lattice points in the radius-$`U/d`$ ball is at most $(v+1)v!2^v(U/d)^v/\prod_i\lambda_i$. Triangulate the hull with all its lattice points as vertices. Each full-dimensional simplex has normalized volume at least $1/v!$, each has $v+1$ vertices, and the ball's volume divided by the determinant is at most $2^v(U/d)^v/\prod_i\lambda_i$ by Minkowski's second theorem. The independent frame ensures the hull has full dimension. Since $D_K\le(2d)^v$, this counts the classes of $\eta$ by
```math
    (v+1)v!(4U)^v \big(Cv^6\ln(3d)\big)^{v^2(v+1)^2}.
```
[Amoroso and Viada, Corollary 1.6](https://ems.press/content/serial-article-files/43285#page=5)

For a fixed class, there are at most $C_U(\ln(3d))^{12}$ actual values of $\beta^e$. Indeed their ratios to one representative $\eta_0$ lie among roots of unity in $\mathbb Q(\gamma)$, since $\eta_0$ and $\eta$ generate the same power-stable field. The cyclotomic intersection has degree bounded by the right side of (1), using its middle degree ratio. The phase orders $n$ thus satisfy $\varphi(n)\le C_U(\ln(3d))^4$. The inequality $\varphi(n)\ge\sqrt{n/2}$ gives the stated count. At fixed order $R$, the number of residues across *all* possible $1\le e\le E$ above a fixed value of $\beta^e$ is at most $E$. If that value has order $b$, then $(e,R)=R/b=h$. For $e=hu$ the $`u`$th power map is invertible on the subgroup of order $b$ and there are at most $h$ preimages per $u\le E/h$.

We can take $E=B/d$. Under $j_\beta\le J$, (1) permits $E=C_U J(\ln(3d))^4$. Put $b_k=k^2(k+1)^2+16$. The band contributes at most
```math
        \min(B/d,J)\,\big(C_U(2k)^6\ln(3d)\big)^{b_k},              \tag{2}
```
taking $J=+\infty$ if that restriction is omitted and enlarging $C_U$ to absorb the factorial and fixed factors. For $d=1,2,4,\ldots$, sum (2) using $B/d$ and $\big(\ln(3d)\big)^{b_k}\le d^{1/2}(C b_k)^{b_k}$, obtained by maximizing $s^{b_k}e^{-s/2}$. This gives $B\exp(O_U(k^4\ln(2k)))$. For bands beginning at $D$ use $\ln(3d)\le\ln(3B)$ and sum $B/d$ to get $(B/D)\exp(O_U(k^4\ln(2k\ln(3B))))$. Summing (2) with $J$ over at most $1+\log_2 B$ bands gives $J\exp(O_U(k^4\ln(2k\ln(3B))))$. These estimates imply the three claims, including the exceptional mean. For fixed $k$, the first summation restricted to $s\ge D$ gives $O_{k,U}(B/\sqrt D)$, while the finitely many bands below $D$ contribute $O_{k,U,D}(J)$. Letting $D$ increase proves the stated $o(t)$ bound when $J=o(t)$ at fixed order exponent.

## A test on primitive centers at unrestricted orders

When $x$ and $x^m$ both have center labels, (1) controls their forward step. At all sufficiently large primes and every positive integer $m\le c_\delta\ln(p)/t$ the endpoint equations lift. Indeed the resultant of the degree-$`\le B`$ polynomials $f_x(T)$ and $f_{x^m}(T^m)$ is divisible by $p$ and, if nonzero, has log absolute value at most $B^2\ln 2+B U+mBU<\ln p$ for a sufficiently small fixed $c_\delta>0$. For native lifts $\alpha$ and $\beta=\alpha^m$ thus chosen, letting $s$ be the minimum power degree of $\alpha$ gives
```math
   m=\frac{\deg\alpha}{\deg\beta}\frac{H(\beta)}{H(\alpha)}
       \le C U j_\alpha(\ln(2s))^4.                                  \tag{3}
```
The degree ratio is at most $e$. In particular a sequence of successive squarings starting at a primitive center can stay in the centers for at most $4\log_2\ln(3t)+O_\delta(1)$ vertices at any exact order. If distinct conjugates of the first lift have no torsion ratio, all its powers generate its field. Then $m=H(\beta)/H(\alpha)$ and Voutier's bound on $H(\alpha)$ gives $m\ll_\delta(\ln(3t)/\ln\ln(9t))^3$. [Voutier, main theorem](https://arxiv.org/pdf/1211.3110#page=2)

A constant bound for these runs on a set of primes of relative density one, at some fixed positive marking fraction, would prove the uniform fraction. In fact one may count only odd squarefree orders above $\sqrt p$ and only runs of **complete** centers all of whose labels have no distinct conjugates in torsion ratio.

To verify this implication, if the uniform fraction fails, normalized nontorsion units with arbitrarily small positive $H$ exist. Normalizing by the product of the conjugates in one torsion-ratio class preserves $H$ and removes all distinct torsion ratios. Fix any desired number $M$ of squarings and choose a normalized $\alpha$ with $2^M H(\alpha)<\delta\ln(3/2)/2$. All $M+1$ units $\alpha^{2^i}$ for $0\le i\le M$ retain the same degree, have measure below this cap, and have no distinct conjugates in torsion ratio. In particular their polynomials are primitive. Each has a fixed block of width $L_i$ with weighted rank strictly below $\delta L_i$, since the total number of endpoints is bounded by $(6L_i)^{\deg\alpha}\exp((L_i-1)H(\alpha^{2^i}))$, whereas a passing mask of size $b$ requires at least $(3/2)^b-1$ endpoints. [Small-measure reduction and endpoint count](counting-independent-primitive-centers-in-the-prime-step-graph.md#what-each-fixed-tuple-contributes-on-reduction)

A positive proportion of primes in each sufficiently large dyad have a scalar reduction $x$ of $\alpha$ of odd squarefree order $R>\sqrt p$ coprime to all the prime steps. This is the positive-proportion inverse-index theorem applied to the fixed failing block, prescribing the prime steps, whose reciprocals have bounded sum. Each $x^{2^i}$ has order exactly $R$. The fixed native block collisions persist there and identify its label for large $p$ by the signed transfer for a fixed unit. Partition its full width into $L_i$-blocks. For each inverse prime-step neighbor do the same separately in classes modulo that step. At most $2Q L_i=o(a)$ end sites are left and the strict block margin gives failure at every vertex in each star. The $M+1$ centers are distinct since $2^M<R$. Thus arbitrarily long fixed runs of primitive complete centers would occur on a positive dyadic proportion under failure. The proportion may depend on $M$. Equation (3) still allows every fixed run length as $t$ tends to infinity. [Positive-proportion inverse-index theorem](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices)

An ordinary sumset test also detects arbitrarily long fixed runs using only the even and odd positions in a binary word. [Five-fourths sumset test and its quantitative converse](a-five-fourths-sumset-test-on-a-squaring-cycle.md)
