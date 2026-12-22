# Loss on iterating several strides

Use the [ordinary deletion experiment](an-abel-series-for-deleting-residue-classes-in-the-original-word.md). In particular the width $n=2^j$ is the bit length of the prime. Write $`S=S_j`$, $s=S/n$, and

~~~math
 D(k)=S L_j(k)=S-\ln|Y_{\lceil n/k\rceil}(x^k)|,\qquad D(1)=0,
~~~

where $`Y_w(u)`$ is the set of binary sums on the first $w$ powers, starting at one. All the following losses use the **same** multiplier. Let $`h_n`$ be the least positive log Mahler measure of an algebraic unit of degree at most $n$.

## Combining losses on one word

Suppose $x$ minimizes the original count among multipliers of order at least $n$ at its prime and $`s\sim h_n\to0`$. Let $z$ be its full-width lift, $P$ its minimal polynomial, $d=\deg P$, $H=\ln M(P)$ and $X=S-nH$, as justified below.

For each fixed $K$ the fields $\mathbb Q(z^k)$ equal $\mathbb Q(z)$ simultaneously for **all** $1\le k\le K$ eventually. For $a>1$ let $`R_a`$ be the product of the monic rotations of $P$ through the primitive $a$-th roots of unity and let $`r_a=\ln|\mathop{\mathrm{Res}}(P,R_a)|`$. For $a\le K$ these are nonnegative real numbers for all sufficiently late inputs.

There are numbers $`b_a\ge r_a/2`$ such that, simultaneously,

~~~math
 \boxed{\displaystyle D(k)=\sum_{a\mid k,\ a>1} b_a+o_K(X)
                    \qquad (1\le k\le K).}                         \tag{1}
~~~

In particular for pairwise coprime fixed $`k_i>1`$ with product $k$,

~~~math
 \boxed{\displaystyle
 D(k)\ge \sum_iD(k_i)
    +\tfrac12\sum_{\substack{a\mid k,\ a>1\\ a\nmid k_i\ \text{for all }i}}
        r_a-o_k(X).}                                                  \tag{2}
~~~

For example, passing from multiples of three to multiples of six costs at least the loss at two plus $`r_6/2-o(X)`$. For arbitrary fixed $u,v$ one gets
$`D(\mathop{\mathrm{lcm}}(u,v))+D(\gcd(u,v))\ge D(u)+D(v)-o_{u,v}(X)`$.
The result can equivalently be read as a lower bound $`r_a/2-o_a(X)`$ for each Möbius difference $`\sum_{k\mid a}\mu(a/k)D(k)`$, including differences between successive prime powers.

For the minima over **all** eligible pairs at the stated bit length, if uniform growth fails then

~~~math
 \boxed{\displaystyle
 \sum_{2\le j\le T}\max_{2\le k\le K}\max_{\rm ties} L_j(k)
       \ll_K \ln^2(2+T)}                                             \tag{3}
~~~

for every fixed $K$. The same bound holds for the Abel series with $T=1/(1-z')$ and weights $(z')^j$, $`0<z'<1`$. This includes strides such as four and six that the prime-divisor condition of the earlier experiment leaves out. There is no claim of uniformity as $K$ grows. The lower bound (2) does not yet force the left side of (3) above the logarithmic square.

## The lift and the cost of reduction

The [full-width estimate (1)–(2)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with parameter $\lfloor(\ln 2)/(2s)\rfloor$ gives $z$ reducing to $x$. Its polynomial divides the gcd $F$ of the greatest-rank minimizing relation lattice at threshold $\ln\sqrt 2$, the same at $x$ and $z$. As $`\ln M(F)\le s<2h_n`$, necessarily $F=PC$ with $C$ cyclotomic, repetitions allowed. Thus $H\sim s$, $X=o(S)$, $\deg F=o(X)$, and $`\ln|Y_n(z)|=S+o(X)`$. In particular $X\to\infty$. The [substitution descent (6)](the-log-count-on-a-repeated-pattern-at-prime-periods.md#no-substitution-at-an-actual-minimum) excludes every proper substitution in $P$.

For monic $A$ put $`E_A(w)`$ equal to the log volume of the first $w$ coefficient shifts minus $w\ln M(A)$, and write $`V_w(A)`$ for log volume of the centered unit cube mapped to remainders in the power basis. Put

~~~math
 U_w(A)=\frac12\sum_{A(y)=0}\ln^+
        \frac{\min(w,1/|\ln|y||)}{\deg A},
~~~

with $1/0=\infty$. The [full gcd bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [cyclotomic comparison (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) give $`E_F(n)\ll X`$ and $`E_P(n)\ll X`$. In particular $`V_{n+d}(P)=o(n)`$ by the [volume estimates (3)–(4)](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#volumes-and-a-first-collision). Here and below $`E_A`$ is nondecreasing and subadditive.

We need an error on the scale $d$ even when the excess at another power is much smaller than $X$. For the reduction ideal $I$ of index $p$ in $\mathbb Z[z]$ the [Gaussian estimate just before (1) is concluded](../2026-12-21/the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#a-single-scale-for-all-sublattices-of-the-ideal) gives

~~~math
 \ln |(Y_n(z)-Y_n(z))\cap I|
       \le (V_{n+d}(P)-\ln p)_+ + O(d)=O(d).
~~~

Indeed the Lewis log determinant there is bounded above by $`V_{n+d}(P)`$. Subtract a point of any fiber. We have proved, simultaneously on every mask inside the word, that passing from native to modular log counts costs at most $O(d)$. In particular

~~~math
                       \ln|Y_n(z)|= S+O(d).                           \tag{4}
~~~

This does not require $d\ln d=o(n)$.

## Fixed powers at this prime

We adapt the [powered-field proof](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#volumes-and-a-first-collision). There are two uses of minimization in that argument. We supply both locally, the second by a rotation resultant.

Suppose a fixed first collision $q$ occurs along a subsequence. Thus two different conjugates of $z$ have equal $q$-th powers and every proper divisor preserves the degree. Write $g=z^q$, $E=\mathbb Q(g)$ and $r=[\mathbb Q(z):E]$. At every integer $v$ the degree drop $`e_v=[\mathbb Q(z):\mathbb Q(z^v)]`$ divides $v$ and $`2\varphi(\mathop{\mathrm{rad}}(v/e_v))`$ by the [degree formula (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum), since $`H<2h_n`$ and there is no substitution. The indices of the $q$-th roots in a single occupied fiber differ by units modulo $q$. Thus $r$ is at most the least prime divisor of $q$ and, as $r>1$ divides $q$, it equals that prime. Also $q>r$ by exclusion of substitution.

Let $G$ be the minimal polynomial of $g$, $f=d/r$, $m=\lfloor n/q\rfloor$, $`Y=E_G(m)`$. As in [estimate (5)](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#volumes-and-a-first-collision),

~~~math
                 d=o(Y),\qquad Y\ll_q X=o(S).
~~~

The first follows from the fourth-root estimate with $m/f\to\infty$ and $\ln M(G)=qH/r\to0$, the second by [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) and $`E_P(2qn)\le2q E_P(n)`$.

We verify the input for [accuracy of a single class (6)](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#accuracy-for-one-class). We have $`\ln|Y_m(g)|\le m\ln M(G)+O_q(Y)`$ by the volume estimates. Its full minimizing gcd at the same threshold is $G C'$ with
$\deg(G C')=o(Y)$, $`E_{G C'}(m)=O_q(Y)`$ and $`m\ln M(C')=O_q(Y)`$ by the full gcd bound. Therefore $C'$ has no nontorsion factor, since such a factor would have degree at most $n$ and log measure $`O_q(Y/n)=o(h_n)`$. This replaces the first global minimum comparison.

For clarity the remaining inputs of that calculation are available here. For any fixed list of large primes $l$ in $[M,2M]$, $M>q$, the divisibilities for $`e_v`$ at $v=q\prod l$ imply $`e_v\mid q`$. Indeed no such $l$ divides another listed prime minus one or any prime divisor of $q$ minus one. If taking $l$-th powers identifies two conjugates of $g$, removing $l$ from this product decreases the relative degree by a factor at least two, even after removing any other listed primes. The ratio of those two conjugates has order $l$. Thus at most $`\log_2 q`$ primes need to be discarded. At every remaining prime $G^{[l]}$, obtained by powering its roots, is irreducible, and these polynomials are pairwise coprime by absolute heights. Their excesses at $m$ are at most $`Y+o_l(Y)`$ by interleaving and [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Also $`E_{C'}(m)=O_q(Y)`$ by the cyclotomic comparison. These are precisely the inputs in the cited proof of (6), giving $`\ln|Y_m(g)|=V_m(G)+o_q(Y)`$.

The [kernel calculation (7)–(8)](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#passing-the-accuracy-through-the-sum-of-classes) now applies. Its dimension comparison uses $`V_m(G)\sim S/r`$ and $`V_{qm}(P)\sim S`$, by the volume estimates and $`E_P(n)=o(S)`$. Thus it gives the lower bound in the [strict decrease calculation](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#the-strict-decrease). With $`\eta=N_{\mathbb Q(z)/E}(z)`$ and $B$ its minimal polynomial, that calculation and the [single-density estimate (1)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison) give

~~~math
 \begin{aligned}
  \ln|Y_n(\eta)|&\le \ln|Y_n(z)|-\tfrac{r-1}{4}Y+o_q(Y),
  \\ E_B(n)&\le E_P(n)+O_q(d),\qquad \ln M(B)=H .
 \end{aligned}                                                       \tag{5}
~~~

In particular the error is on the scale $Y$ even if $`E_P(n)/Y`$ is unbounded. The upper bound for the competitor uses [the ambient polynomial estimate (9)](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#a-competing-unit-in-the-smaller-field) in that proof.

## The competing unit reduces into the original prime field

Put $t=q/r$. Multiplying the phases in the fiber, which cover all residues modulo $r$ once, gives $\eta^t=(-1)^{r-1}g$. In particular $\eta$ generates $E$, and raising to the $t$-th power does not identify any two of its conjugates.

Extend the reduction $z\mapsto x$ to the integers of a number field containing $z$ and all $t$-th roots of unity, using a prime over its kernel. Write $\bar\eta$ for the reduced value. Since $`\bar\eta^t\in\mathbb F_p^\times`$, either $`\bar\eta\in\mathbb F_p`$ or $\bar\eta^p/\bar\eta$ is a nonidentity $t$-th root of unity. In the latter case it lifts to a nonidentity $t$-th root $\zeta$, since $p>t$. The reductions of $B$ and its monic rotation $B^\zeta$ then share the root $\bar\eta^p$.

But $`\mathop{\mathrm{Res}}(B,B^\zeta)`$ is a nonzero algebraic integer of $\mathbb Q(\zeta)$. In every embedding the log of its absolute value is at most

~~~math
           2\big(fH+E_B(f)\big)=o(n).
~~~

Indeed the Sylvester determinant uses $f$ shifts of each polynomial, and rotation preserves their Gram volumes. The bound follows by (5) and $`E_P(n)=O(X)`$. Its absolute norm is therefore less than $p$ eventually, as the field degree is at most $t$, while a common reduced root forces divisibility by $p$. This proves $`\bar\eta\in\mathbb F_p^\times`$.

The order there is at least $n$. Otherwise for some $`1\le u<n`$ the nonzero norm of $\eta^u-1$ would be divisible by $p$ with log absolute value at most $f\ln2+uH=o(n)$. By (4)–(5) and $d=o(Y)$ we now have $`\ln|Y_n(\bar\eta)|<S`$, contradicting minimality **at this prime**. This rules out every fixed first collision. The finite list through $K$ follows by passing to a subsequence if needed.

## The extra loss at a product

Fix $k\le K$ and let $`P_k`$ be the minimal polynomial of $z^k$. For $w=\lceil n/k\rceil$ we have
$`\deg P_k=d`$, $`\ln M(P_k)=kH`$, and $`d=o(E_{P_k}(w))`$ with $`E_{P_k}(w)=O_k(X)`$ as before. The same single-class calculation applies with $`G=P_k`$ and $m=w$. Indeed a nontorsion extra factor would again have log measure $`O_k(X/n)=o(h_n)`$, and for any prescribed finite list of auxiliary primes $l$ the powered roots of $`P_k`$ are all distinct by the result just proved at $kl$. Thus $`\ln|Y_w(z^k)|=V_w(P_k)+o_k(X)`$, including $k=1$.

The radial sums satisfy $`U_w(P_k)=U_n(P)+O_k(d)`$ by comparing each summand. The width comparison gives $`E_{P_k}(w-d)=E_{P_k}(n)+o_k(X)`$. In the ordinary volume formula the error $`O_k(d(1+\ln(1+O_k(X)/d)))`$ is $`o_k(X)`$ since $d=o(X)$. The mask estimate (4) now gives

~~~math
       X=E_P(n)+U_n(P)+o(X),\qquad
       D(k)=E_P(n)-E_{P_k}(n)+o_k(X).                                \tag{6}
~~~

Use the [circle vectors (10)–(12)](../2026-12-19/the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess) at scale $X$, and put

~~~math
       c_a=-\tfrac12\langle v_P,v_{R_a}\rangle .
~~~

The hypotheses are degree $o(X)$, bounded log measure and excess $`O_K(X)`$ for each polynomial. These hold also for products of a bounded number of rotations by the signed combination estimate cited there. As in [grouping by exact rotation order (10)](../2026-12-21/a-single-square-root-for-all-coprime-strides.md#grouping-the-losses-by-the-exact-order-of-a-rotation), the pushforward taking Fourier coefficient $i$ from coefficient $ki$, followed by its adjoint, sums the translations by all $k$-th roots of unity. Using (6) yields

~~~math
                 D(k)=\sum_{a\mid k,\ a>1}c_a+o_K(X).
~~~

Keep the resultant in the proof of the scalar product inequality (12). In detail, $`R_a`$ is integral by Galois invariance and coprime to $P$. At common width $2n$, the sum of the lattices of fitting multiples of $P$ and $`R_a`$ has index $`|\mathop{\mathrm{Res}}(P,R_a)|`$. This follows from the Sylvester matrix through degree $`\deg P+\deg R_a-1`$, followed by monic shifts with consecutive higher leading positions. Equivalently, the quotient is $`\mathbb Z[T]/(P,R_a)`$. Indeed dividing the multiplier of $P$ by $`R_a`$ reduces it below $`\deg R_a`$, and the remaining multiple of $`R_a`$ then fits the same width. Monic division by $P$ also supplies a representative of every ring element in the width. The intersection consists of the fitting multiples of $`P R_a`$. The covolume inequality for intersection and sum, subtracting the linear terms and applying the width comparison, gives

~~~math
 E_{P R_a}(n)+r_a\le E_P(n)+E_{R_a}(n)+o_K(X).
~~~

Hence $`c_a\ge r_a/2-o_K(X)`$ by the vector identities. Use $`b_a=\max(c_a,r_a/2)`$ to prove (1), and split the divisors of $k$ to obtain (2).

The arithmetic part can also be read in terms of the change of order. Write $`I_k=\ln[\mathbb Z[z]:\mathbb Z[z^k]]`$. Factoring all differences of $k$-th powers of conjugates gives
$`\sum_{a\mid k,\ a>1}r_a=2I_k+d\ln k`$.
Indeed the off-diagonal terms give the log ratio of the two absolute polynomial discriminants and the diagonal terms give $d\ln k$ since $z$ is a unit. Thus the extra term in (2) is exactly $`I_k-\sum_i I_{k_i}`$.

More generally fix a finite list $\mathcal A$ of strides and nonnegative weights $`u_a`$ such that
$`\sum_{a\in\mathcal A,\ b\mid a}u_a\le1`$ for each $b>1$. Take $k$ any common multiple. Then (1) gives the aggregate lower bound

~~~math
 D(k)\ge \sum_{a\in\mathcal A}u_a D(a)
    +\tfrac12\sum_{b\mid k,\ b>1}
       \left(1-\sum_{a\in\mathcal A,\ b\mid a}u_a\right)r_b
    -o_{k,\mathcal A}(X).                                            \tag{7}
~~~

Here strides are at least two, so the weights are individually at most one. All of these inequalities concern the original binary support, irrespective of the multiplicity of representations.

## Summing over the bit lengths

Under failure, put $`H_j=h_{2^j}`$. The [comparison (5)](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime) gives $`H_j\le s_j\to0`$ eventually at the global minima. We claim the maximum in (3) is $`O_K((s_j-H_j)/s_j)`$. If this fails there is a sequence of unbounded ratios. Since the losses are at most one, along that sequence $`s_j\sim H_j`$. We may apply the result above, giving $`0<X\le n(s_j-H_j)`$ and $`D(k)\le X+o_K(X)`$ by (6). This contradicts the unbounded ratios, also excluding any zero denominator eventually.

The [weighted telescoping argument (4)](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#summing-across-degrees) now proves (3), including the Abel bound. It also gives the two weighted bounds there for this larger fixed list. The earlier moving range of prime strides and allowed composites can be retained in the same maximum. Uniform growth would give losses at least one half eventually at every sufficiently large fixed stride by the number of remaining sites. Consequently one may test divergence above the logarithmic square at **any one fixed integer stride**, including a product of several prescribed steps. The sufficient inequality uses an existential choice of the stride.
