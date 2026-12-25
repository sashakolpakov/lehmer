# Adding several binary classes through successive parities

## Independent choices at the original prime

Use an odd prime $p$ of bit length $n$ and $x$ of multiplicative order at least $n$. Let $D$ be the least length $l$ where two different strings of digits $0,\ldots,l^4$ give the same reading on $1,x,\ldots,x^{l-1}$. Put

~~~math
 m=\lfloor8D/9\rfloor,\qquad Y_I=\sum_{i\in I}\{0,x^i\},\qquad
 s_*=\min_{\varnothing\ne I\subseteq[0,n)} |I|^{-1}\ln|Y_I| .
~~~

Use the [parity prescriptions at several periods](simultaneous-parity-counts-at-a-growing-list-of-periods.md#a-finite-test-with-no-prescribed-pairing). Fix $K\ge1$. For each $1\le j\le t$ choose an interval in $[0,n)$ of length $L_j\le KD$ and a list $Q_j$ of periods satisfying

~~~math
 \sum_{q\in Q_j}\sqrt{(q/D)\ln(2+D/q)}\le K,\qquad
 G_j=\mathop{\rm lcm}_{q\in Q_j}(T^q-1)\quad\text{in }\mathbb F_2[T],
 \qquad L_j=m+\deg G_j .
~~~

One can take the empty list, with $G_j=1$. In local coordinates prescribe the parity of the number of selected positions in every residue class at every period in the list. Use any consistent prescription. There are $2^m$ supports in this class.

On each support choose signs arbitrarily and add an even correction $2\sum_{i\in J_j}c_i x^i$, where $J_j\subseteq[0,n)$ is fixed with $|J_j|\le KD$ and $`c_i\in\{-1,0,1\}`$. Each choice can depend on the entire support in its own interval. Write $A_j$ for the resulting set of readings. Use the full Cartesian product of the choices across intervals, and write $Z=A_1+\cdots+A_t$. The intervals and the correction sets may overlap.

Define

~~~math
 \rho_1=1,\qquad \rho_2=3/2,\qquad
 \rho_{j+1}=\rho_j+\max_{r\ge1,\ r\in\mathbb Z}\frac{r-\rho_j}{2^r-1}
                       \quad(j\ge2).
~~~

**Theorem.** On every sequence with $`s_*\to0`$, uniformly in the prescriptions and choices above,

~~~math
   \boxed{\log_2|Z|\ \ge\ (1-o_K(1))m\rho_t,\qquad
           \rho_t\ge\log_2\big(2+(t-1)(\ln2)/2\big).}               \tag{1}
~~~

This holds for $`1\le t\le\exp(c\ln(1/s_*)/s_*)`$ with a sufficiently small absolute $c>0$. In particular two independent choices give at least $3m/2-o_K(D)$ bits, even when each support has its own signs and correction. For fixed $t$ and $\epsilon>0$, a single example with $\log_2|Z|\le(\rho_t-\epsilon)m$ forces $`s_*\ge c_{K,t,\epsilon}>0`$ uniformly over all such examples.

The earlier [surplus for separated power bases](../2026-12-17/a-shannon-entropy-surplus-for-many-separated-power-bases.md) concerns Shannon entropy for fair ordinary digits. Here the quantity is support size. The local signs and corrections can make each individual reading an arbitrary nonlinear function of its free binary digits subject to its prescribed parity.

## A growth bound using each bit of a sumset

Let $O$ be a free abelian group of finite rank. All sets below are finite and nonempty. Suppose the elements of $B\subseteq O$ are pairwise distinct modulo $2O$. Put $b=\log_2|B|>0$. For any $X\subseteq O$ let $U$ be uniform on $X$ and put

~~~math
 a=\log_2|X|,\quad \Delta=\log_2(|X+B|/|X|),\quad
 h_k=H_2(U\bmod 2^{k+1}O\mid U\bmod 2^kO) \quad(k\ge0),
~~~

where $H_2$ is Shannon entropy in bits. Then

~~~math
   \boxed{h_k\ge b-2^k\Delta,\qquad
           \Delta\ge\frac{r b-a}{2^r-1}\quad(r=1,2,\ldots).}         \tag{2}
~~~

If $X$ also has distinct residues modulo $2O$ then $h_1=0$ and

~~~math
                       |X+B|\ge |X|\sqrt{|B|}.                       \tag{3}
~~~

For the proof use the following elementary form of the Plünnecke inequality. For a nonempty set $V$ choose a nonempty $W\subseteq V$ minimizing $R=|W+B|/|W|$. Then $|W+jB|\le R^j|W|$ for every positive integer $j$, where $jB$ denotes the sumset of $j$ copies. Indeed, adjoin the translates of $W$ by elements of any finite set $C$ one by one. If $W'+c$ is the overlap of $W+c$ with the previous union, the corresponding new contribution to $W+B+C$ is at most $|W+B|-|W'+B|\le R(|W|-|W'|)$. Summing gives $|W+B+C|\le R|W+C|$. Induction gives the claim.

Fix $k\ge0$. For $x\in X$ let $I(x)$ be minus the base-two logarithm of the conditional probability of its residue modulo $2^{k+1}O$ given its residue modulo $2^kO$. Its expectation is $h_k$. Take $N$ independent copies and let $V\subseteq X^N$ consist of the tuples with $\sum_i I(x_i)\le N(h_k+\epsilon)$ for fixed $\epsilon>0$. Then $|V|=(1-o(1))|X|^N$ by the law of large numbers. Within each residue class modulo $2^kO^N$ at most $2^{N(h_k+\epsilon)}$ different residues modulo $2^{k+1}O^N$ occur in $V$, by summing their conditional probabilities.

For every nonempty $W\subseteq V$ the map

~~~math
                 W\times B^N\longrightarrow O^N,\qquad
                      (w,v)\longmapsto w+2^k v
~~~

has multiplicity at most $2^{N(h_k+\epsilon)}$. The output fixes $w$ modulo $2^kO^N$. Each possible next residue of $w$ determines $v$ modulo $2O^N$, hence determines $v$ and then $w$ exactly. Apply the preceding sumset inequality to $V,B^N$ with $j=2^k$ and use $2^k v\in j(B^N)$. This gives

~~~math
       2^{N(b-h_k-\epsilon)}
                   \le\left(\frac{|V+B^N|}{|V|}\right)^{2^k}
                   \le\big((1+o(1))2^{N\Delta}\big)^{2^k}.
~~~

Let $N\to\infty$ and then $\epsilon\downarrow0$. This proves the first part of (2). Summing over $0\le k<r$ gives the second part since the sum of the $h_k$ is at most $a$.

In particular for $b$ fixed, choosing an integer $r$ with $1\le r-a/b\le2$ in (2) gives $\Delta\ge(b/2)2^{-a/b}$ since $y2^{-y}\ge1/2$ on $[1,2]$. Thus

~~~math
                  |X+B|^{1/b}\ge |X|^{1/b}+(\ln2)/2.               \tag{4}
~~~

For $t$ summands each with distinct parities and cardinality at least $2^b$, (3) starts the induction after two summands. Each affine function $a\mapsto a+(rb-a)/(2^r-1)$ is nondecreasing, so (2) gives log cardinality at least $b\rho_t$. The same calculation as in (4) applies to the recursion for $\rho_t$, including the direct lower bound at $t=2$. This proves the numerical lower bound in (1).

## Lifting every block together

Take a sequence with $`s_*\to0`$. The [common lift and projection argument](signed-returns-on-two-copies-of-the-same-subset.md#two-readings-in-the-lift-suffice) gives a nontorsion algebraic unit $\alpha$ of degree $d$ reducing to $x$, with $`H=\ln M(\alpha)\le2s_*`$ eventually and parameter $`u\gg\ln(1/s_*)/s_*`$. Write $P$ for the minimal polynomial and $O=\mathbb Z[\alpha]$. Both $D$ and $d$ tend to infinity. The [simultaneous period estimate (6) and comparison (7)](simultaneous-parity-counts-at-a-growing-list-of-periods.md#a-sum-over-periods-and-primes) give

~~~math
                D\le(9/8+o(1))d,\qquad
     g_j=\deg\gcd(P\bmod2,G_j)=o_K(d)
~~~

uniformly in $j$. Indeed $w(y)=\sqrt{y\ln(2+1/y)}$ is increasing with $w(2y)\le\sqrt2 w(y)$, so the sums at scale $d$ are bounded by $\sqrt2 K$ eventually.

Evaluate the chosen signed and corrected words at $\alpha$ in place of $x$, giving sets $`B_j^*`$ in $O$. If the start of interval $j$ is $v_j$, the reductions of these readings modulo $2O$ are a fixed translate of the image of

~~~math
     W\longmapsto T^{v_j}G_j W\bmod(P\bmod2),\qquad
                          W\in\mathbb F_2[T],\quad\deg W\lt m .
~~~

Here the zero polynomial is allowed. Indeed signs agree modulo two, corrections vanish and the differences of supports in the parity class are exactly the multiples of $G_j$ of degree below $L_j$. The kernel is given by divisibility of $W$ by $(P\bmod2)/\gcd(P\bmod2,G_j)$ since $T$ is invertible. We may select $`B_j\subseteq B_j^*`$ with pairwise distinct residues modulo $2O$ and

~~~math
                 \log_2|B_j|=\min(m,d-g_j)\ge (1-o_K(1))m .
~~~

Set $b=\min_j\log_2|B_j|$. By (2) and (3) the sum of the $B_j$ has at least $b\rho_t$ bits.

To return to $x$, the total coefficient vector of any sum uses at most $2KtD$ fixed positions and has Euclidean norm at most $3t\sqrt{KD}$. In a fiber of the reading at $x$, subtract a fixed sum. The [Gaussian lattice count](../2026-12-19/the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting) applied to the projected differences, of rank at most $2KtD$ and radius at most $6t\sqrt{KD}$, bounds the log number of lifted readings in that fiber by

~~~math
     O_K\!\left(t^2 D u e^{-2u}-tD\ln(1-e^{-2u})\right)=o_K(D)
~~~

when $t\le e^{u/2}$. The projection is off the span of the minimizing relation lattice in the common lift. Every projected sublattice of rank $a$ has covolume at least $e^{ua}$ by minimality, and equal projections have equal readings at $\alpha$. This proves (1) for the specified range of $t$. The fixed-$`t`$ conclusion follows by excluding a sequence of counterexamples with $`s_*\to0`$.

## Repeated translates and separation in one embedding

Suppose a single finite set $B\subseteq O$ has $2^b>1$ elements distinct modulo $2O$, and let $\gamma$ be a unit in $O$ with $\Lambda=|\sigma\gamma|>1$ for some embedding $\sigma$. Define

~~~math
       h=\lceil\ln2/\ln\Lambda\rceil,\qquad
       g=\min\{i\ge0:\Lambda^i>1/(\Lambda-1)\}.
~~~

Then for every $1\le r\le t$,

~~~math
       \log_2\left|\sum_{j=0}^{t-1}\gamma^j B\right|
             \ge b\rho_r+\left\lceil\frac{(t-r-g)_+}{h}\right\rceil .  \tag{5}
~~~

Multiplication by the unit preserves distinctness modulo $2O$. Thus the first $r$ summands give the first term. Write $R$ for the diameter of $\sigma B$. The image of their sum has diameter at most $R(\Lambda^r-1)/(\Lambda-1)$. Choose a pair realizing $R$ and offer these two choices independently at each index $r+g,r+g+h,\ldots$ below $t$. Fix all other later choices. Two distinct later sums have images at distance at least $R\Lambda^{r+g}$, since for $z=\Lambda^h\ge2$ the largest differing index gives $z^a-\sum_{i<a}z^i\ge1$. Thus their translates of the first sumset are disjoint, giving (5).

For blocks obtained by translating the same signed and corrected words by steps $q>0$, take $\gamma=\alpha^q$ and the same selected representatives translated each time. An embedding as above exists with $\ln\Lambda\ge qH/d$ by the definition of Mahler measure. The projection estimate subtracts at most $o_K(D)$ bits from (5) in the stated range when all the translated positions fit the prime word.

The parity argument alone has a logarithmic limit in the number of summands. Taking every summand equal to $`\{0,1\}^d`$ in $\mathbb Z^d$ gives exactly $(t+1)^d$ sums. The further term in (5) can have a small coefficient when $H$ is small. The estimates leave open a uniform lower bound linear in the total number of positions for the powers in the prime cycle.
