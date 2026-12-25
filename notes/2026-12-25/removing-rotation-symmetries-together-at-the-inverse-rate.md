# Removing rotation symmetries together at the inverse rate

## Integer strides at the scale of the log count

Take the data and [fourth root hypothesis (1)](how-often-masked-strides-give-almost-all-binary-sums.md#the-proportion-of-strides) from the stride count. Thus $N=\lceil\log_2 p\rceil$ for an odd prime, $x$ has order at least $N$ modulo $p$, and the first $m$ powers have distinct readings with digits $0,\ldots,m^4$. For $t=N/m\to\infty$ suppose

~~~math
   S=\ln\left|\sum_{j=0}^{N-1}\{0,x^j\}\right|
        \le K m t^{1/4}\ln^{3/4}(2t),\qquad
          s=S/N,\quad L=\ln(1/s),\quad W=\ln L .
~~~

All implicit constants may depend on $K$. In particular $s\asymp(\ln(2t)/t)^{3/4}$ and $\ln\ln(10N)\ll L$.

**Theorem.** There is one $1\le a\ll m$ and a set $\mathcal E$ of primes with $\sum_{l\in\mathcal E}\ln l\ll L^2$ such that the following holds for every integer $1\le q\le s^{-2}$ having no prime divisor in $\mathcal E$. Choose one class $u_i\bmod q$ for each $0\le i<a$, and any subset $I$ of the positions $i+a j$ in $[0,N)$ with $j\equiv u_i\bmod q$. Put

~~~math
       h=c_K\min\{L s^{-1/3},q s\}.
~~~

Then the [masked stride bounds (3)](binary-growth-on-masked-strides-with-one-exceptional-integer.md#a-bound-in-the-original-prime-field) hold with this $h$, with **no loss in the number of prime factors**. In particular

~~~math
     \ln\left|\sum_{i\in I}\{0,x^i\}\right|
                \gg_K |I|\min(1,q s) .                                \tag{1}
~~~

Uniformly for $1/s\le Q\le 1/(2s^2)$, at least $c'_K Q/W$ integers $q\in[Q,2Q]$ obey this conclusion. Thus at $Q=1/s$ there are $\gg_K 1/(s\ln\ln(1/s))$ strides giving a constant positive rate for every such selection. One can choose at least $N/q$ positions by taking largest residue classes. At $Q=1/s$ this is at least $S/2$. The theorem still allows $S=o(N)$.

The main point is to filter all the rotations by a single orthogonal projection. It gives signed rational multiplicities on the roots. We keep the denominator throughout the determinant argument.

## The common polynomial

Use the construction through [equation (5) of the masked stride proof](binary-growth-on-masked-strides-with-one-exceptional-integer.md#keeping-all-short-relations-of-small-determinant). Its parameter $b$ is bounded, so its $G$ is purely nontorsion. For this note let $P$ be the minimal polynomial of the reduced unit $\beta$, and let $d=\deg P$ denote the reduced degree. Write $D_F$ for degree, $H_F=\ln M(F)$ and $t_v(F)$ for log Euclidean volume of the first $v-D_F$ fitting shifts. Put

~~~math
         n=\lceil N/a\rceil,\qquad Y=S/a,\qquad
         Y/n\asymp s,\qquad Y/(dL)\asymp s^{-1/3}.
~~~

Here $P$ has no pure substitution, $P\mid G$ and

~~~math
    D_G\ll d,\qquad t_n(G)\ll Y,\qquad H_G\ll s.                         \tag{2}
~~~

It suffices to find a divisor of $G$ of log measure $\gg s$ whose distinct roots have distinct $q$-th powers. Indeed the [last step of the masked stride proof](binary-growth-on-masked-strides-with-one-exceptional-integer.md#passing-to-every-selection-of-positions) then gives the asserted bounds, since the powered divisor has log measure $\gg q s$ and the common price is $Ls^{-1/3}$.

## A bound independent of the denominator

We first prove that for any integer $M\ge1$ and monic polynomial $A$ satisfying

~~~math
       P^{\lceil M/2\rceil}\mid A\mid G^M,\qquad
                         t_{Mn}(A)\le C M^2 Y
~~~

over the integers, we have

~~~math
                          H_A\gg_{C,K} M s .                           \tag{3}
~~~

Suppose instead $H_A=o(Ms)$ along a sequence. For every fixed $B\ge1$,

~~~math
                          t_{\lceil BMn\rceil}(A)\ll_{C,K} M^2Y       \tag{4}
~~~

eventually with the implied constant independent of $B$. Indeed $D_A\ll Md$, $\ln(n/d)\asymp L$, so the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) multiplies the bound on the excess by a bounded factor for each fixed $B$, and the linear part is $o_B(M^2Y)$.

Choose a fixed large $B_0$ and put

~~~math
   j=\lceil B_0 Y/(d L)\rceil,\qquad J=j^2,\qquad
   Q_0=10 J\ln J,\qquad V=4J M D_G .
~~~

Take $J$ primes $l$ in $[Q_0,2Q_0]$, possible by the prime number theorem. For each fixed $B_0$, $\ln l\asymp L$ with absolute constants eventually. We have $V=o(Mn)$ and $2Q_0 V\ll_{K,B_0} Mn$ since $j\asymp_{K,B_0}s^{-1/3}$ and $d/n\asymp s^{4/3}/L$.

Let $R_l$ be the [sorted powered polynomial](../2026-12-23/sorting-the-powered-layers-through-all-cyclotomic-orders.md#iterating-the-sorting-operation) of $A$ at $l$, sorting until all the roots occupy one column. This construction preserves degree, multiplies absolute logarithmic heights by $l$ and commutes with taking multiplicity thresholds. Its action on sublists is monotone when the same rotations are used. Write $\langle\cdot\rangle$ for the mean over embeddings of a common Galois field. By (4),

~~~math
               \langle t_V(R_l)\rangle\le t_{lV}(A)\ll M^2Y .
~~~

Take $`U=\mathop{\mathrm{lcm}}_l R_l`$ and $I_0=\gcd(A^j,U)$. All intermediate lcms fit in width $V$. The [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) and the [power estimate (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) give

~~~math
  \left\langle\ln|\mathop{\mathrm{Res}}(A^j/I_0,U/I_0)|\right\rangle
             \le t_V(A^j)+\sum_l\langle t_V(R_l)\rangle
             \ll J M^2Y.                                               \tag{5}
~~~

For the power estimate one can use $Mn-D_A$ shifts of $A$ since $V\le Mn$. The constants are independent of $B_0$ by (4).

For each $l$ the squarefree input $P$ gives a list of $d$ distinct outputs, each with multiplicity at least $M/2$ in $R_l$. Indeed the threshold at $\lceil M/2\rceil$ contains $P$, and zeros and ones stay zeros and ones under sorting. The output lists are disjoint across primes since their heights are $l h(\beta)$, with $h(\beta)=H_P/d>0$. At each place over $l$ use the [valuation matching (3)](../2026-12-23/the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#a-matching-at-every-place-above-the-prime) between the $d$ roots of $P$ and those $d$ outputs. This is a nonnegative matrix with row and column sums one and entries at most the corresponding valuations of differences, normalized by $v(l)=1$.

At the input, the total multiplicity of $U$ on the roots of $P$ is at most $D_A$. Indeed for each $l$ only inputs in $A$ of height $h(\beta)/l$ can contribute, and these heights are distinct. Discard roots of $P$ having more than $jM/4$ copies in $U$. They number $O(d/j)$. At the output, discard any of the selected outputs having more than $M/4$ copies in $A^j$. By disjointness at most $4jD_A/M=O(jd)$ are discarded over all primes together. Thus the total surviving matching mass, summing over primes with a normalized average at the places of each, is at least

~~~math
                   Jd-O(Jd/j+jd)\gg Jd .
~~~

On each retained pair $A^j/I_0$ has at least $jM/4$ copies at the input and $U/I_0$ at least $M/4$ at the output. Consequently the product formula for the nonzero integral resultant gives a lower bound $\gg j M^2 J d L$ in (5). This implies $j\ll_{C,K}Y/(dL)$, a contradiction for sufficiently large fixed $B_0$. This proves (3). The two multiplicity factors in the last step account for the entire squared denominator.

## Projecting away rotations

First exclude all primes up to $L^2$ and all primes $l$ with $\mu_l\subset\mathbb Q(\beta)$. The latter set costs $O(L)$ in the sum of log primes by [the abelian field estimate (6)](binary-growth-on-masked-strides-with-one-exceptional-integer.md#removing-full-fibers-at-several-primes). For a remaining stride $q\le s^{-2}$ put

~~~math
       M=\prod_{l\mid q,\ l\ {\rm prime}} l,\qquad k=\omega(q),\qquad R=2^k .
~~~

Then $k\le L/\ln L$, $R=e^{o(L)}$ and $\sum_{l\mid q,\ l\ {\rm prime}}1/l=o(1)$. On root measures let $P_l$ denote averaging over rotations through $\mu_l$, and put $\Pi=\prod_{l\mid q,\ l\ {\rm prime}}(1-P_l)$. Each factor is a projection retaining the Fourier modes whose indices are not multiples of $l$. The product contracts the logarithmic energy norm and has sup norm operator bound $R$.

Apply $M\Pi$ to the root multiplicities of $G$. Write its positive and negative parts as the roots with multiplicities of $C_+$ and $C_-$. The multiplicities are integers and Galois invariant. All roots are algebraic units, so these are coprime monic integral polynomials with unit constant terms. We have

~~~math
       D_{C_\pm}\le MR D_G,\qquad H_{C_\pm}\le MR H_G .
~~~

The [field observation](binary-growth-on-masked-strides-with-one-exceptional-integer.md#removing-full-fibers-at-several-primes) gives $d$ distinct $q$-th powers of the conjugates of $\beta$. The total multiplicity in each corresponding fiber of $G$ is at most $D_G/d\ll1$. Thus at each marked root the difference between its multiplicity in $G$ and its signed multiplicity after applying $\Pi$ is at most

~~~math
        (D_G/d)\sum_{v\mid M,\ v>1}\frac1v=o(1).
~~~

Here $\Pi$ expands as a signed sum of rotation averages over the divisors of $M$. Consequently

~~~math
          A=\gcd(C_+,G^M)\qquad\text{satisfies}\qquad
             P^{\lceil M/2\rceil}\mid A\mid G^M.                       \tag{6}
~~~

### The cost of the positive part

Let $u=\lfloor n/(8R)\rfloor$. We prove $t_{Mu}(C_+)\ll M^2Y$. Use the [circle densities (6)–(7)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) with kernel $V_0(x)=-\ln|1-e^{2\pi i x}|$ and pairing $`\mathcal B(\mu,\nu)=\int (V_0*\mu)\,d\nu`$. Write $`\|\nu\|^2=\mathcal B(\nu,\nu)`$. Let $\mu_F$ be the folded root measure, the sum of the Poisson probabilities of the roots folded into the closed unit disk. This operation commutes with rotations. Write $\mu_\pm=\mu_{C_\pm}/M$, so $\mu_+-\mu_-=\Pi\mu_G$.

At $Mu$ shifts take the maximizing density for $C_+$ divided by $M$, calling it $\nu$, and divide the corresponding potential error by $M$, calling it $\delta$. Then

~~~math
 \begin{gathered}
   0\le\nu\le u+D_{C_+}/M,\qquad
   V_0*(\mu_+-\nu)\ge-\delta,\qquad
   J_0=\mathcal B(\mu_+,\nu)-\tfrac12\|\nu\|^2
                =u\delta+\tfrac12\|\nu\|^2,
                      \\ E_{C_+}(Mu)\le M^2J_0 ,
 \end{gathered}
~~~

where $E_F(w)=t_{w+D_F}(F)-wH_F$. For $G$ use $n$ shifts, with density $\nu_G$ and error $\delta_G$. By (2), subadditivity and the density formula,

~~~math
   \|\nu_G\|^2+n\delta_G\ll Y,\qquad
   \|V_0*(\mu_G-\nu_G)\|_{L^1}\le 2\delta_G .
~~~

The last bound uses the zero mean of the potential and its lower bound $-\delta_G$. All density formulas apply since $R^2 D_G=o(n)$. Self-adjointness, $`\|\Pi\nu\|\le\|\nu\|`$ in energy and $`\|\Pi\nu\|_\infty\le R(u+R D_G)\ll n`$ give

~~~math
        \mathcal B(\Pi\mu_G,\nu)
             =\mathcal B(\mu_G,\Pi\nu)
             \ll \sqrt{Y J_0}+Y .
~~~

For the other term, positivity of $\mu_-$ and the folded resultant bound give

~~~math
 \begin{aligned}
   \mathcal B(\mu_-,\nu)
      &\le\mathcal B(\mu_-,\mu_+)+(D_{C_-}/M)\delta
      \\ &\le 2R^2D_G H_G+R D_G J_0/u .
 \end{aligned}
~~~

Here $`|\mathop{\mathrm{Res}}(C_+,C_-)|\ge1`$. The cross pairing is finite even for roots on the circle, since the two lists have no common boundary root. By $R^2 D_G/n=o(1)$, summing the last two estimates gives $J_0\ll Y$. Also $Mu H_{C_+}\ll M^2Y$, proving the claim.

The power estimate gives $t_{Mu}(G^M)\ll M^2Y$. The lcm of $G^M,C_+$ fits in $Mu$, so the gcd estimate gives $t_{Mu}(A)\ll M^2Y$. Now $D_A\le M D_G$ and $H_A\le M H_G$. The width comparison extends the bound to $t_{Mn}(A)\ll M^2Y$ since $\ln(n/u)=o(L)$ and $\ln(Mu/D_A)\gg L$. By (3) and (6),

~~~math
                              H_A\gg M s .                            \tag{7}
~~~

### Which roots can survive

A rotation of another factor could in principle place weight on a root removed from its own factor. We check this explicitly. Suppose $z$ is a root of $G$ whose minimal polynomial is full at $l\mid q$, meaning it is a polynomial in $T^l$. Suppose also $\mu_l\not\subset\mathbb Q(z)$. In the splitting field of $T^l-z^l$ over $\mathbb Q(z^l)$ the affine action on $z\mu_l$ is transitive. Indeed all the rotations are conjugate over $\mathbb Q(z^l)$. Thus the group contains the translations since its order is divisible by $l$. Its linear part is nontrivial by the assumption on $\mu_l$. Commuting a translation with an element of nontrivial linear part gives a nonidentity translation of order $l$.

Lift the two elements to the compositum with $\mathbb Q(\mu_M)$ over $\mathbb Q(z^l)$ and take their commutator. It fixes $\mu_M$ since its restriction to that cyclotomic field is a commutator in an abelian group. Consequently for every $\xi\in\mu_M$ the multiplicity of $\xi z$ in $G$ is constant on $\xi z\mu_l$. Thus $\Pi$ gives signed multiplicity zero at $z$. This proves that $A$ has no such root.

Finally let $M_l$ be the sum of log measures with multiplicities of factors of $G$ whose root fields contain $\mu_l$. As in the [weighted prime estimate](binary-growth-on-masked-strides-with-one-exceptional-integer.md#a-lower-bound-for-the-surviving-measure), $\sum_{l\ge3} M_l\ln l\ll s L$. Also exclude all primes with $M_l\ge c_0 s/L$ for sufficiently small fixed $c_0$. All the exclusions together cost $O(L^2)$ in log primes. Deleting from $A$ the factors with $\mu_l$ in their root fields for any $l\mid q$ costs at most $M k c_0 s/L=o(Ms)$, by $A\mid G^M$. The remaining factors occur in $G$, and taken with their original multiplicities there have total log measure $\gg s$ by (7). By the field observation their distinct roots have distinct $q$-th powers. This proves (1).

## Counting strides at the inverse rate

Put $y=L^4$. The number of integers in $[Q,2Q]$ divisible by an excluded prime above $y$ is $O(Q L^2/y)=o(Q/W)$. We show directly that $\gg Q/W$ integers in the interval avoid all primes up to $y$.

Write $P_y=\prod_{l\le y}l$ over primes. Then $\prod_{l\le y}(1-1/l)\gg1/\ln y$. Indeed compare its reciprocal with the Euler product for $\zeta(1+1/\ln y)\ll\ln y$. The log ratio is $O(1)$ by $\sum_{l\le y}\ln l/l\ll\ln y$ from the [elementary prime estimate](how-often-masked-strides-give-almost-all-binary-sums.md#distribution-of-the-removed-part). In particular $B=\sum_{l\le y}1/l\le\ln\ln y+O(1)$.

Truncate inclusion-exclusion on divisors of $P_y$ after an odd number $J$ of factors with $10\ln W\le J\le10\ln W+2$. This gives a lower bound. Replacing the count of multiples of $d$ by $Q/d$ costs $O(y^{J+1})=o(Q/W)$ in total since $\ln Q\ge L$. The omitted tail of the product in absolute value is at most $\sum_{j>J}B^j/j!=o(1/W)$ by $j!\ge(j/e)^j$. Thus at least a constant times $Q/\ln y$ integers remain, as required.
