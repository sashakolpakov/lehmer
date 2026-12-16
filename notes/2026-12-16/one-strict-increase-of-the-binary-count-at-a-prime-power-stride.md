# One strict increase of the binary count at a prime stride

Let $S_m(x)$ be the set of sums of subsets of $1,x,\ldots,x^{m-1}$ in the additive group of $\mathbb F_p$, including zero. Write $Y_m(x)=|S_m(x)|$. The notation $L S_n(x)$ means the sum of $L$ copies of the set, equivalently the values of all words with digits in $[0,L]\cap\mathbb Z$. Fix a prime stride $\ell$ and put $n=\lceil\log_2 p\rceil$. Take $n\ge8$, an integer $2\le m\le n$, and set
~~~math
 L=\left\lceil64m^\ell\sqrt{\ln(2n)}\right\rceil,\qquad
 y=x^\ell,\qquad \operatorname{ord}_p(y)>2n^2.
~~~
At **any one prime** the following two observations together produce a nontorsion algebraic unit $\gamma$, with $d=[\mathbb Q(\gamma):\mathbb Q]$, satisfying
~~~math
 Y_m(y)>Y_m(x),\quad L S_n(y)\ne\mathbb F_p
 \quad\Longrightarrow\quad
 \ln M(\gamma)<\frac{\ln p}{n\ell}-\frac{d\ln m}{n}
                  <\frac{\ln 2}{\ell}.                                      \tag{1}
~~~
Here $M$ is Mahler measure. At full binary width $m=n$ the order hypothesis can be weakened to $\operatorname{ord}_p(x)\ge n$, including equality. There is no bound on $Y_m(x)$ in the hypotheses.

**Converse.** For each fixed prime $\ell$, if any nontorsion unit has measure below $2^{1/\ell}$, then for $m=n$ the two observations occur on a positive proportion of primes in every sufficiently large binary dyad. They can be realized with $\sqrt p<\operatorname{ord}_p(x)\le(p-1)/2$. In fact the logarithm of the ratio $Y_n(y)/Y_n(x)$ then grows at least linearly in $n$. Thus a gain of a single binary endpoint is sufficient in (1), and exponentially large gains occur whenever the threshold can be beaten.

In particular a positive measure gap is equivalent to the existence of **one fixed prime stride** at which the finite implication
~~~math
              L S_n(x^\ell)\ne\mathbb F_p
              \quad\Longrightarrow\quad Y_n(x^\ell)\le Y_n(x)               \tag{2}
~~~
holds at all the indicated primes and orders, with $m=n$. One may in particular take the integer cap $4n^{\ell+1}$ and the sole order restriction $\operatorname{ord}_p(x)\ge n$. The same equivalence holds if (2) is required only on a density-one set of primes. The strides admitting a violation anywhere form an initial segment of the primes, possibly infinite. At stride three the degree-ten Salem unit supplies violations since its measure is less than $2^{1/3}$. At stride five even one violation would give a unit of measure below $2^{1/5}=1.14869835\ldots$, below the degree-ten benchmark. Deciding (2) at five, or at any larger fixed prime, remains open.

## What a missing residue gives at full width

Take $w=\ln(L/(10\sqrt{\ln(2n)}))$. We use the finite prefix-lattice argument for digit coverage. If the cap-$L$ word misses a residue at $y$, there is a primitive irreducible $Q$ vanishing at $y$ modulo $p$, of degree $d\le k<n/2$, such that with $H=\ln M(Q)$,
~~~math
                  (n-2k)H+wk<\ln p.                                        \tag{3}
~~~
For clarity, the evaluation lattice at every prefix has determinant $p$. If all its filtration slopes are at most $w$, the convex-body covering theorem applied to the coefficient cube gives signed representatives with maximum coefficient at most $e^w\sqrt{(4e/\pi)\ln(2n)}$. Translation of that cube fits in $[0,L]$ and yields every residue. Otherwise the number of dimensions with slope above $w$ at each prefix is positive and at most $\lfloor\ln p/w\rfloor<n/2$. Here $w\ge\ell\ln m+\ln(6.4)>2\ln p/n$. At the last adjacent pair of equal positive codimensions $k$, the low subspace consists of polynomial multiples of a common primitive marked polynomial. Its determinant is at least $M(Q)^{n-2k}$ for a marked irreducible factor $Q$, and the high quotient has determinant strictly above $e^{wk}$. Their product gives (3). These inequalities apply at the stated finite widths. [Proof with the last adjacent pair](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter) · [The digit cube version](../../research/lehmer-mahler-measure/which-multipliers-miss-residues-at-logarithmic-width.md#full-coverage-at-the-original-digit-allowance) · [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Equation (3) and $w>2\ln p/n$ give $H<\ln p/n<\ln2$. Thus $Q$ may be taken monic with constant term of absolute value one. The nonzero mark excludes the factor $T$. A cyclotomic factor would have degree at least $\varphi(\operatorname{ord}_p y)>n$, using $\varphi(r)\ge\sqrt{r/2}$. Since $w-2H>\ell\ln m$, we obtain the strict inequality
~~~math
                     nH+\ell d\ln m<\ln p.                                 \tag{4}
~~~

At $m=n$ it suffices that $x$ has order at least $n$. Indeed (3) also bounds $d\le k<\ln p/w<n\ln2/(\ell\ln n)$ without first excluding cyclotomic factors. Thus $n/\ell>\ln n/\ln2\ge3$. Write $r=\operatorname{ord}_p(y)\ge n/\ell$. Ordering the distinct primes dividing $r$ gives $r/\varphi(r)\le\prod_{i=1}^{\omega(r)}(i+1)/i=1+\omega(r)\le1+\log_2 r$. Since $t/\ln(2t)$ increases at $t\ge2$ and $\ell\ge2$,
~~~math
   \varphi(r)\ge\frac{(n/\ell)\ln2}{\ln(2n/\ell)}
                \ge\frac{n\ln2}{\ell\ln n}>d .
~~~
This again rules out a cyclotomic marked factor. The integer cap $4nm^\ell$ also suffices throughout (1), including at finite widths. Use $w=\ln(4m^\ell)$ and the classical Euclidean inequality $\mu(\Lambda)\lambda_1(\Lambda^*)\le t/2$ in dimension $t$. A full low prefix has $\lambda_1(\Lambda^*)\ge e^{-w}$, so every evaluation coset has an integral representative with maximum coordinate magnitude at most $te^w/2$. Translation gives the required coverage with cap $ne^w$. Everything from (3) onward applies with this $w$. [Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125)

Choose a monic irreducible factor $P$ of $Q(T^\ell)$ that vanishes at $x$ modulo $p$. Let $\alpha$ be a root of $P$, and put $\beta=\alpha^\ell$. Then $Q$ is the minimal polynomial of $\beta$, $\deg P\le\ell d$ and $M(P)\le M(Q)$ by multiplicativity and invariance of measure under $T\mapsto T^\ell$. A signed binary difference $F$ of width $m$ nonzero at $\alpha$ satisfies
~~~math
      \ln |N_{\mathbb Q(\alpha)/\mathbb Q} F(\alpha)|
              \le(\deg P)\ln m+(m-1)\ln M(P)<\ln p
~~~
by (4). Vanishing at $x$ modulo $p$ would make the nonzero integer norm divisible by $p$. Thus the entire binary partition at $x$ agrees with that at $\alpha$. At $y$ reduction gives $Y_m(y)\le Y_m(\beta)$.

## Why gaining one endpoint forces division in the smaller field

Let $E=\mathbb Q(\beta)$, $K=\mathbb Q(\alpha)$ and $e=[K:E]\le\ell$. If $e=\ell$, the powers $1,\alpha,\ldots,\alpha^{\ell-1}$ are independent over $E$. Grouping positions by their residue modulo $\ell$ gives the exact product
~~~math
 Y_m(\alpha)=Y_h(\beta)^{\ell-a}Y_{h+1}(\beta)^a,\qquad
 m=\ell h+a,\quad 0\le a<\ell,\quad Y_0=1.                               \tag{5}
~~~
Concatenating ordinary words at $\beta$ in consecutive blocks of the same lengths gives $Y_m(\beta)$ at most the right side. Hence $e=\ell$ contradicts strict growth at the prime-field mark.

When $e<\ell$, primality gives integers $u,v$ with $eu+\ell v=1$. For $b=N_{K/E}(\alpha)$ we have $b^\ell=\beta^e$. The unit $\gamma=b^u\beta^v\in E$ satisfies $\gamma^\ell=\beta$. In particular $\mathbb Q(\gamma)=E$ and $\gamma$ is nontorsion. Its log measure is exactly $H/\ell$, by taking all $d$ embeddings of $E$. This proves (1), including the dimension term. In a violation the strict increase also forces a collision at $x$, since $Y_m(y)\le2^m$. It transfers to $\alpha$, giving $d\le\deg P<m$. The construction needs only the marked factors, the field norm and an integer Bézout identity.

## Recovering observations from a smaller measure

Start with a nontorsion unit below $2^{1/\ell}$. Take the norm to a field generated by a power of least degree. The resulting unit $z$ has no larger measure and every positive power of $z$ generates that same field. Indeed, if the power is $z_0^j$ of the starting unit and the extension degree is $e_0$, the $j$th power of the norm is $(z_0^j)^{e_0}$, which still generates the minimal power field. The same is true after every further power. Write $h=\ln M(z)>0$, so $\ln M(z^\ell)=\ell h<\ln2$. [Norm descent to a field generated by every power](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero)

The native box bound gives $\ln Y_n(z)\le nh+O_z(\ln n)$. The ordinary binary lower bound at $z^\ell$ gives $\ln Y_n(z^\ell)\ge n(1-e^{-2\ell h})/2$. The latter slope is strictly greater than $h$. Indeed $(1-e^{-2u})/2-u/\ell$ is strictly concave from zero, and at $u=\ln2$ its value is $3/8-(\ln2)/\ell>0$ for every $\ell\ge2$. The same box bound with digits through $L$ at $z^\ell$ gives at most $(1+2nL)^d e^{(n-1)\ell h}<p$ values eventually, since $\ln L=O_\ell(\ln n)$ at full width. Both ordinary binary partitions transfer at every sufficiently large scalar reduction, as the norm of each nonzero signed difference is at most $n^d e^{(n-1)\ell h}<p$. [Ordinary support lower bound](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero) · [Native box bound](which-finite-list-governs-a-digit-sumset-at-exponential-alphabet-size.md#reading-the-phase-of-a-fixed-source)

Take primes splitting the fixed normal closure of the field of a square root of $z$. These primes have positive density and the reductions are squares. The fixed-source order estimate removes a density-zero set so that the remaining reductions have order above $\sqrt p$. The order of their $\ell$th powers is at least $\sqrt p/\ell>2n^2$ eventually. This proves the converse. [Order estimate in every large dyad](../2026-12-16/a-partition-coefficient-at-the-square-of-the-binary-width.md#many-near-equalities-at-one-exact-order)

## An unconditional range and its exact binary count

The finite bound (1) also gives information at prime strides that grow with the width. Write $D=\ln p/(\ell\ln m)$, an upper bound for $d$. Whenever (2) fails with comparison width $m$, Voutier's effective lower bound applied to $\gamma$ gives
~~~math
       \frac{\ln2}{\ell}>\ln M(\gamma)>
       \frac14\left(\frac{\ln\ln d}{\ln d}\right)^3
       \qquad(d\ge3).
~~~
Bounded degrees have a fixed gap by finiteness of their monic polynomials of measure below two. Louboutin improves the asymptotic constant $1/4$ in the degree bound to $9/4-o(1)$. Consequently for any fixed $\epsilon>0$, throughout
~~~math
       \ell\ \ge\ (4\ln2/9+\epsilon)
                   \left(\frac{\ln n}{\ln\ln n}\right)^3
~~~
and at all sufficiently large primes, a hole at $y$ forces the full-degree case $e=\ell$. This follows because any $e<\ell$ constructs the same small unit even without a strict binary gain. The argument applies also when $D$ stays bounded. In the case $e=\ell$, (5) holds exactly with $x,y$ in place of $\alpha,\beta$. Indeed (4) transfers the partition through width $m$ at $\beta$ as well. Thus the cyclic counts satisfy (2) unconditionally in this range, with an exact formula for $Y_m(x)$ in terms of the two shorter counts at $y$. For the monotonicity (2) alone the cutoff may use $m$ in place of $n$ as $m$ grows, since a putative violation also has $d<m$. Fixed strides, beginning with five, are the outstanding issue. [Louboutin's asymptotic constant](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-optimal-tail-coefficient-in-the-measured-collision-degree) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)
