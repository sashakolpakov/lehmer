# Which binary supports force a Mahler gap for every signing?

Let $a=3^b$ for $b\ge0$, and let $N\le a$ be any power of two. On each of the three intervals

```math
 [0,N),\qquad [a,a+N),\qquad [2a,2a+N)
```

assign each coefficient either sign, independently, and put zero elsewhere. Every nontorsion irreducible factor $g$ of the resulting polynomial satisfies

```math
 \log M(g)\ \ge\ \frac{5\log5-6\log2}{20}
           =0.1944\ldots .                                             \tag{1}
```

The bound holds simultaneously for every block length, separation and signing. For $N\ge2$, assigning positive signs at the two endpoints and negative signs at all other sites gives a reciprocal example with a real root greater than one, by the signs at $1$ and at positive infinity. Both the number of terms and the primitive exponent span can grow.

There is a general bound in terms of the actual support polynomial over $\mathbb F_2$. Remove its initial monomial, and let $\mathcal Q$ be the set of multiplicative orders of its distinct roots in $\overline{\mathbb F}_2$. Set $`f_q=\mathop{\mathrm{ord}}_q(2)`$ for $q>1$, $f_1=1$, and

```math
 m=|\mathcal Q|,\qquad T=\sum_{q\in\mathcal Q}\frac q{f_q}.
```

For any nonempty support admitting a nontorsion unit factor $g$, every such signing and factor satisfy

```math
           \log M(g)\ \ge\ \frac{3\log2}{80 T\log(8m)}.              \tag{2}
```

Multiplicity in the support polynomial can be arbitrarily large. An application to complete sets of primitive roots appears below.

## How much of a factor can have one residue order?

Write $d=\deg g$ and $\tau=\log M(g)>0$. Normalize $g$ to be monic. For an order $q$ occurring in $\bar g$ let $\delta d$ be the degree, including multiplicity, of its factors of exact order $q$. Their irreducible degrees over $\mathbb F_2$ all equal $f_q$. If $e$ is their largest multiplicity, then $e f_q\le\delta d$. Put $t=q2^{\lceil\log_2e\rceil}$. In characteristic two $X^t-1$ contains this entire part, and $t<2q\delta d/f_q$. The determinant of multiplication by $1-X^{tj}$ on $\mathbb Z[X]/g$ is therefore divisible by $2^{\delta d}$ for every positive $j$. Indeed the kernel modulo two has dimension at least $\delta d$, and each such dimension contributes an even Smith invariant.

For $J\ge2$ take $V_J(X)=\prod_{j=1}^{J-1}(1-X^j)^{J-j}$. Its degree is $J(J-1)(J+1)/6$ and its circle supremum is at most $J^{J/2}$ by the Vandermonde determinant at the points $1,X,\ldots,X^{J-1}$. Its resultant at $X^t$ with $g$ is nonzero, since $g$ has no torsion root. Its lower bound from the even invariants and its upper bound from the maximum principle give

```math
 \delta\log2\ \le\ \frac{\log J}{J-1}
          +\frac{J+1}{3}\frac{t\tau}{d}
 \ \le\ \frac{\log J}{J-1}
          +\frac{2(J+1)}{3}\frac q{f_q}\delta\tau .                   \tag{3}
```

Using the order present in the support determines the time in (3). Grouping instead by residue degree $j$ gives the general time bound with odd part $2^j-1$. [Degree-grouped bound](the-degrees-of-the-factors-modulo-two-at-a-delayed-binary-collision.md) · [Local Vandermonde estimate](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#the-finite-inequality)

For $L=\log(4/\delta)$ choose $J=\lceil8L/\delta\rceil$. Then $J-1\ge7L/\delta$, $J+1\le10L/\delta$ and $\log J\le2L$. For the last inequality use $J\le9L/\delta$ and $9L/4\le e^L$ for $L\ge\log4$. Thus the first term of (3) is at most $2\delta/7<(\delta\log2)/2$. It follows that

```math
          \tau\ \ge\ \frac{3\log2}{40}\,
                      \frac{f_q\delta}{q\log(4/\delta)}.              \tag{4}
```

Give unused orders in $\mathcal Q$ degree share zero. The shares sum to one. Those at least $1/(2m)$ carry at least half the mass. Since their $q/f_q$ sum is at most $T$, one of them also has $\delta\ge(q/f_q)/(2T)$. Substitution in (4) proves (2).

## The three-block constant

The binary support in (1) is

```math
 (1+X+\cdots+X^{N-1})(1+X^a+X^{2a})
       =(X+1)^{N-1}\Phi_{3a}(X)\quad\text{in }\mathbb F_2[X].
```

The second factor is irreducible of degree $2a$. Indeed $2$ has order $2\cdot3^b$ modulo $3^{b+1}$, since $v_3(4^{3^j}-1)=j+1$ by induction from $4=1+3$. All of $\Phi_{3a}$ occurs to multiplicity one.

We use the following auxiliary polynomial estimate with partial congruence. Suppose in a direct summand of the finite free algebra $(\mathbb Z_2[X]/g)$ of rank $u$ the image $x=X^t$ equals one modulo two. Then

```math
          20t\tau\ \ge\ 5d\log5-18(d-u)\log2.                       \tag{5}
```

For $W(Z)=(Z^2-1)^8(Z^2+1)^2$, the element $W(x)$ is divisible there by $2^{18}$, since $x=1+2z$ implies $x^2-1\in4R$ and $x^2+1\in2R$ in that summand $R$. The complementary determinant is integral. Thus $`|\mathop{\mathrm{Res}}(g,W(X^t))|`$ is a positive integer divisible by $2^{18u}$. On $Z=e^{i\theta}$,

```math
 |W(Z)|=2^{10}\sin^8\theta\cos^2\theta\le 2^{18}/5^5,
```

by maximizing $v^4(1-v)$ on $[0,1]$. The maximum principle bounds the resultant by $(2^{18}/5^5)^d M(g)^{20t}$, giving (5). This uses the usual auxiliary polynomial at two on the indicated summand. [Full-congruence estimate and auxiliary-polynomial reference](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#a-numerical-gap-when-a-power-returns-modulo-two-everywhere)

If the reduction of $g$ contains $\Phi_{3a}$, Hensel factorization at the coprime primary factors splits off a summand of rank $u=2a$. Its reduction is the field of order $2^{2a}$, where $X^{3a}=1$. Use $t=3a$ in (5). The degree of the host gives $d\le2a+N-1<3a$. Since $18\log2>5\log5$, inserting this upper bound for $d$ proves (1). Otherwise $\bar g=(X+1)^d$. In the whole algebra $X^t=1$ modulo two for $t=2^{\lceil\log_2d\rceil}<2d$. Taking $u=d$ in (5) gives $\tau>(\log5)/8$, which exceeds (1).

For instance, every positive-length binary collision at a degree-one reduction whose signed zero relations lift to a source below (1) must avoid these exact three-block supports, including their translates. The conclusion concerns the selected sites of the difference of the two binary words.

## A bound using only a binary factor count

Suppose that whenever the support polynomial vanishes at one primitive $q$-th root it vanishes at all of them. This holds for a full-support signed word of every length, since modulo two its polynomial is $(X^n-1)/(X-1)$. It also holds for masks whose binary polynomial is a product of reductions of cyclotomic polynomials. Write $k$ for the number of distinct monic irreducible factors of the binary support polynomial. Then

```math
 \log M(g)\ \gg\ \frac1{k\log(2k)\log\log(4k)}
```

with an absolute implied constant. In particular a uniformly bounded binary factor count in this class suffices for a uniform gap, even if the support width and odd residue orders both grow.

Indeed $k=\sum_{q\in\mathcal Q}\varphi(q)/f_q$ and $m\le k$. For odd $q>1$ with $v$ distinct prime divisors, the unit group modulo $q$ has $2^v$ square classes. The subgroup generated by two hits at most two of them, so $2^{v-1}\le\varphi(q)/f_q\le k$. The product $q/\varphi(q)$ is at most the reciprocal Euler product through the $v$-th odd prime. The prime number theorem and Mertens' product estimate bound this by $O(\log(2v))$, hence by $O(\log\log(4k))$. Summing $q/f_q=(q/\varphi(q))(\varphi(q)/f_q)$ and applying (2) proves the assertion. [Rosser and Schoenfeld, estimates for primes and Euler products](https://doi.org/10.1215/ijm/1255631807)

There is a limitation if the forbidden supports are used only as edges in a binary cube. For any fixed bound $T_0$, choose $j$ with $(2^j-1)/j>T_0$ and a generator $\zeta$ of $\mathbb F_{2^j}^\times$. Color each binary word $w$ by $\sum_i w_i\zeta^i$. Every difference of two words whose support has $T\le T_0$ joins distinct colors: a vanishing difference would put $q=2^j-1$ into $\mathcal Q$, with $f_q=j$. This gives at most $2^j$ colors at every width. An exponential binary growth proof therefore needs additional restrictions beyond all support exclusions with bounded $T$.
