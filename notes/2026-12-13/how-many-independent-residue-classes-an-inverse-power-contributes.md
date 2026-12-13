# How many independent residue classes an inverse power contributes

Let $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, $m=\lfloor a/2\rfloor$, and let $\Sigma_B(z)$ be the ordinary subset sums of the first $B$ powers starting with one. Fix $w=2^J$ for a positive integer $J$. Call $y$ a paired failure when $y,y^w$ each have order at least $n$ and both fail
```math
                        |\Sigma_{2m}(z)|^4>|\Sigma_m(z^2)|^5.
```
At a paired failure the compatible characteristic-zero lifts at the two endpoints are $\alpha,\alpha^w$, and $H(\alpha)=\ln M(\alpha)<\ln(19/5)/w$. Write $s=\deg\alpha\le a$. The estimates below are uniform at all sufficiently large primes for each fixed $w$. [Endpoint lifts and the bound for their measure](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-endpoints-suffice)

## Reading the independent residue classes from the subset sums

For a list $1,z,\ldots,z^{B-1}$ with a binary collision, consider its signed zero subwords with coefficients in $`\{-1,0,1\}`$. A nonempty zero subword is minimal when none of its nonempty proper subwords, with the same signs, has sum zero. Let $g_B(z)$ be the gcd of all absolute differences between positions in the support of the same minimal zero subword, over all such subwords. Every minimal support has at least two sites, so $1\le g_B(z)<B$.

For an integer $t\ge1$ split the positions into residue classes modulo $t$. Write $L_r$ for the set of actual subset sums on the class $r$ including its factor $z^r$. Then
```math
                      |\Sigma_B(z)|=\prod_{r=0}^{t-1}|L_r|
                             \quad\Longleftrightarrow\quad t\mid g_B(z).  \tag{1}
```
Indeed equality means the map adding the class subtotals is injective. If a minimal zero subword crosses two classes, each of its occupied class subtotals is nonzero by minimality. The binary sums on its positive and negative parts then coincide with different class subtotals. Conversely any signed zero subword decomposes, by successively removing minimal zero subwords, into disjoint pieces with the original signs. If every piece is supported in one class, every total collision has equal subtotals in all classes. This proves (1). Thus $g_B$ can also be computed by comparing cardinalities for $1\le t<B$. Both descriptions use only the additive data of the list.

## One compression gives a list with no further independent split

Let $D_B(z)$ be the greatest number of positions with distinct subset sums. For any colliding list set $g=g_B(z)$ and $L=\lceil B/g\rceil$. Then
```math
                    g_L(z^g)=1,\qquad D_L(z^g)=\lceil D_B(z)/g\rceil.   \tag{4}
```
In fact every minimal return is in one of the $g$ classes. After translation and division of its indices by $g$, it is a minimal return at $z^g$ through width $L$. Conversely every minimal return through width $L$ occurs in the class of zero, the longest class, and stays minimal in the original list. Hence the gcd of all its spacings is $g/g=1$. By independence of the classes in (1), optimal dissociated selections can be combined across all classes, and every dissociated selection restricts to one in each class. Thus $D_B$ is the sum of their individual ranks. Each class has length $L$ or $L-1$, their ranks differ by at most one, and at least one attains $D_L$. This proves the ceiling identity.

In particular $g\le D_B$ by taking one site per class. We obtain $L\ge B/D_B$ and $D_L(z^g)/L\le 2D_B/B$. On any sequence with $D_B/B\to0$, this single operation therefore gives lists of unbounded length, still of vanishing relative rank, with $g_L=1$. If the input had order $R>\sqrt p$ and $B\le a$, its compressed multiplier has order at least $R/g>\sqrt p/a$. The compressed width is $L$, which may be shorter than the prescribed width $a(p)$.

## A bound at every inverse index

Suppose $z^j=y$ for a paired failure $y$, where $z$ is eligible and $1\le j\le\ln p/(a\ln(2a))$. If the first $a$ powers of $z$ have a collision, then
```math
    \frac{j}{\gcd(j,g_a(z))}
       \le C H(\alpha)\frac{(\ln(2s))^4}{(\ln\ln(5s))^3}
       \le \frac{C'}{w}\frac{(\ln(2a))^4}{(\ln\ln(5a))^3}.              \tag{2}
```
The constants are absolute. For example, if $j$ is prime and exceeds the last bound, all $j$ classes are independent. Across all indices for a given $y$, at most the displayed upper bound many colliding indices can have $g_a(z)=1$, even allowing different orders for the inverse powers. A collision-free inverse already has all $2^a$ subset sums distinct.

To prove this, the signed lift gives $\beta$ at $z$ preserving the entire width-$`a`$ binary partition. The short resultant for the inverse power permits $\beta^j=\alpha$. Take $F=\mathbb Q(\alpha)$ and $E=F(\zeta_j)$ for a primitive $`j`$th root of unity. The extension $E(\beta)/E$ is Galois. The map $\sigma\mapsto\sigma(\beta)/\beta$ embeds its Galois group into $\mu_j$. Its image therefore has order $b\mid j$, and $\gamma=\beta^b$ belongs to $E$. The $b$ conjugates over $E$ remain distinct over $\mathbb Q(\gamma)$, while $\beta$ satisfies $T^b-\gamma=0$. Hence its degree over $\mathbb Q(\gamma)$ is exactly $b$. Class sums at $\beta$ modulo $b$ are independent by the power basis. Transfer gives $b\mid g_a(z)$ by (1). [Resultant for the inverse power](a-five-fourths-sumset-test-on-a-squaring-cycle.md#linearly-many-failures-at-one-exact-order)

Write $h$ for absolute logarithmic height. Since $\gamma$ belongs to a cyclotomic extension of $F$ and has infinite multiplicative order, Amoroso and Zannier give $h(\gamma)\ge c(\ln\ln(5s))^3/[s(\ln(2s))^4]$ with an absolute $c>0$. On the other hand $h(\gamma)=bH(\alpha)/(js)$. This bounds $j/b$ by the first right side of (2). The logarithmic factor is eventually increasing and bounded away from zero at integral $s\ge1$, which gives the second inequality after adjusting the constant. [Amoroso and Zannier, Proposition 5.2](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=13)

## Recovering the common element from each inverse power

Assume there is a nontorsion unit with $H\le\ln(7/5)/(2w)$. Among nontorsion units of at most its degree choose one of minimum $H$ and, among these, choose $\alpha$ of minimum degree. Such a minimum exists by the coefficient bound at bounded degree and measure. Every positive power of $\alpha$ generates $F=\mathbb Q(\alpha)$, since the class-product normalization would otherwise produce a smaller degree with equal $H$. The class of $\alpha$ modulo roots of unity is primitive in the unit group of $F$. Indeed $\alpha=\zeta\theta^v$ for a unit $\theta\in F$ and $v>1$ gives $H(\theta)\le H(\alpha)/v$, contrary to minimality. [Normalization preserving the measure](a-degree-cutoff-from-the-confluent-vandermonde-determinant.md#the-arithmetic-lower-bound)

More generally, a fixed unit $\eta$ whose positive powers all generate its field and which has $0<2H(\eta)\le\ln(7/5)$ satisfies $g_B(\eta)=1$ for every sufficiently large $B$. Write $G(\xi)=\lim B^{-1}\ln|\Sigma_B(\xi)|$, which exists by subadditivity. The lattice bound gives $G(\eta)\le H(\eta)<\ln2$, so a finite collision exists. For every fixed prime $q$ the entropy lower bound gives
```math
              G(\eta^q)\ge I(qH(\eta))\ge I(2H(\eta))>H(\eta).
```
If the $q$ classes were independent at every width, (1) and the sizes of the $q$ classes would give $G(\eta)=G(\eta^q)$, a contradiction. Take a width with any minimal return. Only the finitely many prime divisors of the gcd of that return's differences can still divide $g_B$ at larger widths. For each such prime take a finite return crossing its classes. Once all these returns are present, the gcd is one for that and every greater width. [Entropy function and its estimate through $\ln(7/5)$](a-five-fourths-sumset-test-on-a-squaring-cycle.md#numerical-constants-and-a-test-that-passes-at-the-original-multiplier)

There are $c,\lambda>0$ such that at a proportion at least $\lambda$ of primes in every sufficiently large dyad there is an element $y$ of odd squarefree order $R>\sqrt p$ with the following property. For **every odd** $j\le ca$ coprime to $R$, the unique $z_j\in\langle y\rangle$ with $z_j^j=y$ is a paired failure and
```math
                             g_a(z_j)=j,\qquad z_j^{g_a(z_j)}=y.           \tag{3}
```
Indeed the positive-proportion inverse-index theorem applies to the chosen $\alpha$. Primitivity of its unit class gives degree $j$ over $F$ for any $`j`$th root $\beta$, by the norm identity $j\mid [F(\beta):F]$ and the binomial equation. For odd $j$, the exact lane formulas and two endpoint estimates give the paired failures and uniform transfer for all the indicated $j$. Independence of the $j$ classes gives $j\mid g_a(z_j)$. In the class of zero modulo $j$, the list is an initial segment of the powers of $y$ of length $\lceil a/j\rceil$. Choose $c$ small enough that this segment contains the fixed minimal signed returns of $\alpha$ whose spacings have gcd one. They remain minimal by transfer, including after their positions are multiplied by $j$ on the full list. Hence $g_a(z_j)\mid j$, proving (3). The positive-proportion theorem can ensure that at least three quarters of the indices up to $ca$ are coprime to $R$, so (3) gives at least a constant times $a$ distinct preimages of $y$. [Inverse powers, exact products and finite transfer](a-five-fourths-sumset-test-on-a-squaring-cycle.md#linearly-many-failures-at-one-exact-order) · [Positive-proportion prime sieve](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices)

In particular the same prime family can be chosen with $3\nmid R$ by prescribing the prime three in the sieve. Every inverse power $z_{3^k}$ for $3^k\le ca$ then gives a paired failure with $g_a=3^k$, and cubing one such element gives the preceding one. One can test just two exponents on this chain. For example choose $j(a)=3^{\lfloor(\log_3 a)/2\rfloor}$. If every sufficiently large prime in a relative-density-one set, and every $z$ of odd squarefree order $R>\sqrt p$ coprime to three with $g_a(z)=j(a)$, gives a success at one of $z,z^w,z^{j(a)},z^{w j(a)}$, then every nontorsion unit has $H>\ln(7/5)/(2w)$. It suffices that this hold at one fixed $w$. The example uses one prescribed index growing like $\sqrt a$.

## A count using only lists with no independent split

Let $P_w(p)$ count paired failures $x$ of any eligible order for which $g_a(x)=1$. If its dyadic prime mean has finite lower limit $C$ for one fixed $w$, then every nontorsion unit satisfies
```math
                          H>\frac{\ln(7/5)}{2w(\lfloor C\rfloor+1)} .
```
For $K=\lfloor C\rfloor+1$, a unit at or below this threshold would supply a fixed power-stable unit $\alpha$ of the same measure by normalization. The $K$ units $\alpha^i$, $1\le i\le K$, have distinct minimal polynomials and are paired failures at all sufficiently large widths in each scalar reduction. Their degree-one reductions contribute dyadic mean $K$ by Chebotarev and the orbit-counting formula, with eligibility and distinctness as in the total-count theorem. The height inequality above makes $g_a=1$ on each of these reductions eventually, so all $K$ contributions survive the restriction. The sought bounded mean for a fixed $w$ remains open. [Total-count argument and conversion to a uniform retained fraction](a-five-fourths-sumset-test-on-a-squaring-cycle.md#a-bounded-mean-number-of-failures-suffices)
