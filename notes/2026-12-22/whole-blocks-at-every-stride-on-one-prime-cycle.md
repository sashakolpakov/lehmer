# Whole blocks at every stride on one prime cycle

Use $p,n,x,g,d,s,T,\alpha,F$ and the constants of the [ordinary row theorem](arithmetic-progressions-of-residue-classes-at-every-slow-multiplier.md). In particular $g$ is small and $s$ is the gcd of the positive exponents in $F$. Put $m=\lceil n/s\rceil$.

## Removing the exceptional strides

Group positions as $i=r+sj$ with $`0\le r<s`$. For every integer $(\ln m)^8\le q\le m$, sample $k$ independent uniform residues $`a_i\bmod q`$. For primes the lower cutoff can be reduced to $(\ln m)^4$. Use the image $A$ of the box $`\{0,\ldots,D\}^k`$ under $e\mapsto e\cdot a\bmod q$.

**Theorem.** Fix $k$. For integral $D$ and suitable $`\gamma_k,C_k>0`$ and

~~~math
      D,v\ge1,\qquad D+v\le q^{\gamma_k},\qquad v\le T ,
~~~

outside probability at most $`(2+D+v)^{C_k}/q`$, that map is injective and

~~~math
           \boxed{\displaystyle
             \ln B_I\le C e^{-v}|I|,\qquad
             \ln |Y_I|\ge(\ln2-C e^{-v})|I|.}                        \tag{1}
~~~

This holds simultaneously for all choices of translates $`u_r`$ and all nonempty masks $I\subseteq[0,n)$ such that

~~~math
       r+sj\in I\quad\Longrightarrow\quad
                            j\bmod q\in u_r+A .
~~~

In particular taking a common translate selects whole blocks of $s$ consecutive positions, including any available part of the last block. There are no exceptional strides in this range. With $e^v>\sqrt n$ all these binary sums are distinct on each mask.

Write $F(X)=G(X^s)$ and $\beta=\alpha^s$. Then $G$ is irreducible, has exponent gcd one, has degree $d/s\le m$ and is the minimal polynomial of $\beta$. Also $\ln M(\beta)=\ln M(\alpha)$. The powers $1,\ldots,\alpha^{s-1}$ form a basis over $\mathbb Q(\beta)$, so the integral kernel at $\alpha$ splits as an orthogonal direct sum of the kernels at $\beta$ on the $s$ separate lists of block indices.

By [the divisor estimate (2)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md), writing $`h_m`$ for the least positive log measure of an algebraic unit of degree at most $m$,

~~~math
           b=\ln M(\beta^q)\ge \sqrt{q/2}\,h_m .
~~~

For primes we have $`b\ge qh_m`$ by the norm argument in the [two cases](arithmetic-progressions-of-residue-classes-at-every-slow-multiplier.md#one-lift-and-the-two-cases), since the exponent gcd is one. The [degree bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) now gives $b\ge q^{1/8}$ at both cutoffs for large $m$. A bounded range of $m$ can be absorbed by increasing $`C_k`$ so the probability bound there is at least one.

Apply the [bounded-exceptions theorem](a-bounded-number-of-exceptions-at-polynomial-powered-measure.md) at $\delta=1/16,\rho=1,V=(1+D)^k v$ to $G$. As in the ordinary row theorem, the [deterministic reduction](near-full-entropy-on-a-fixed-number-of-random-residue-classes.md#from-a-relation-lattice-to-one-polynomial) gives log determinant at least $v$ times rank in each component on **all** such lists, with the same exceptional set for all $r$. The same inequality holds for any lattice in the direct sum. Indeed project to the first component and take the kernel of that projection. The product of their covolumes is at most the original covolume by contraction of the orthogonal quotient, and induction handles the kernel. Consequently the zero lattice minimizes the cost at $v$ at $\alpha$. Transfer the minimum back to $x$ and use [the projected count](arithmetic-progressions-of-residue-classes-at-every-slow-multiplier.md#counting-after-orthogonal-projection). This proves (1).

## Single positions at every minimizing multiplier

At the **given prime** choose any multiplier of order at least $n$ minimizing the following normalized cost at $u=\ln\sqrt2$,

~~~math
 \frac{P_n(x)}{n},\qquad
 P_l(z)=\min_{L\subseteq\Lambda_{[0,l)}(z)}
        \{(l-\mathop{\mathrm{rank}}L)u+\ln\det L\}.
~~~

The minimum rate lies between half the minimum ordinary growth rate and $48$ times that rate by [the lattice comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). If this minimum cost per bit is sufficiently small, every such minimizing multiplier has $s=1$. Thus **ordinary individual positions** satisfy (1) at every integer stride in the stated range on one multiplier.

To prove this, suppose $s>1$. Then $y=x^s$ still has order at least $n$. Otherwise $\beta^l-1$ for some $`1\le l<n`$ has nonzero integral norm divisible by $p$, whereas

~~~math
        \ln |N_{\mathbb Q(\beta)/\mathbb Q}(\beta^l-1)|
        \le (d/s)\ln2+l\ln M(\beta)<\ln p
~~~

by the degree and measure estimates for the lift. If $`m_r`$ is the number of positions in class $r\bmod s$, the splitting above gives

~~~math
                        P_n(x)=\sum_{r=0}^{s-1}P_{m_r}(y).
~~~

Indeed the cost of an orthogonal direct sum is additive by the same projection inequality and the trial sum of the minimizers. Transfer at $u$ on the whole word and on each separate mask gives the equality in the prime cycle.

Now $`P_0(y)=0`$, $`P_1(y)=u`$ and the increments of $`P_l(y)`$ decrease weakly by [submodularity](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) applied to two consecutive translates by one position. Thus $`P_n(y)/n`$ is at most the weighted average of $`P_{m_r}(y)/m_r`$, which equals $`P_n(x)/n<u`$. In fact every shorter positive prefix has strictly larger rate than $`P_n(y)/n`$. Equality would force all $n$ increments to equal the first one. As $`1\le m_r<n`$, the weighted average strictly exceeds $`P_n(y)/n`$, contradicting minimality at the same prime.
