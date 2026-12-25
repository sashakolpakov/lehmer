# Ordinary binary words on many separated blocks

## The cost of each gap

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ in its multiplicative group. Use the original powers with an independent binary choice at each selected position. Write

~~~math
  A_I=\sum_{i\in I}\{0,x^i\},\qquad
  S(I)=\ln|A_I|,\qquad
  R(I)=-\ln\max_y\Pr\left(\sum_{i\in I}\xi_i x^i=y\right),
~~~

where $`\xi_i`$ are independent fair bits. Use subscripts $v$ for $I=[0,v)$ and put $`S=S_n`$, $s=S/n$. Intervals contain only integers.

Take any ordered list of $r\ge1$ disjoint intervals in $[0,n)$ with lengths $`v_i\ge1`$ and gaps $`g_i\ge0`$ between successive intervals. Write $I$ for their union. There is no upper bound on $r$ other than fitting in the word. The map from the **distinct values** of the individual blocks to their sum is

~~~math
         (a_i)_{i=1}^r\longmapsto\sum_{i=1}^r x^{u_i}a_i,
              \qquad a_i\in A_{v_i},
~~~

where $`u_i`$ are the left endpoints. Write $F(I)$ for the logarithm of its largest fiber. This uses the specified subdivision of $I$ even when some gaps are zero.

First use the [retained indices and near-minimizers](long-progressions-in-many-directions-in-the-original-binary-sums.md#one-set-of-starting-points-for-every-step). Thus $n=2^j$, the minimum $`s_j`$ of $s$ tends to zero, $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, and $`s\le(1+O(1/j))s_j`$. Let $H$ be the log Mahler measure of the lifted unit and set $X=S-nH$, $W=Xs^{1/3}/\ln(1/s)$. Then

~~~math
       \boxed{\displaystyle
          F(I)\le \sum_{i\lt r}(X-g_i H)_++O((r-1)W).}                 \tag{1}
~~~

For either $D=S$ or $D=R$, always

~~~math
                     D(I)\ge \sum_i D_{v_i}-F(I).                   \tag{2}
~~~

For support, count tuples. For the largest atom, add at most $\exp(F(I))$ products of the individual block probabilities. This extends the [one-gap comparison](deleting-an-interval-from-the-ordinary-subset-sums.md#one-missing-interval) to an upper bound on every fiber through arbitrarily many cuts. Small blocks need no extra hypothesis in (1).

## The transition at the leading rate

Now assume only that

~~~math
           s\sim \frac94\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

This part applies at every input at that rate. Put

~~~math
      B=2S_n-S_{2n},\qquad \rho=(S_n-B)/n,\qquad
      \ell=\ln\ln n,\qquad \tau=(\ell/\ln\ell)^3 .
~~~

We have $B=n^{1+o(1)}$, $B=o(S)$ and $\rho\sim s$. For arbitrary blocks

~~~math
          F(I)\le\sum_{i\lt r}(B-g_i\rho)_++o((r-1)B),                 \tag{3}
~~~

where the error is zero if $r=1$. If **all** gaps satisfy $`g_i\rho\ge(1+\epsilon)B`$ for fixed $\epsilon>0$, then $F(I)=0$ for all sufficiently large inputs. All tuples give different sums.

If $`\min_i v_i/(B\tau)\to\infty`$, we have the matching estimates

~~~math
 \boxed{\begin{aligned}
       D(I)&=\rho\sum_{i=1}^r v_i+B
                         +\sum_{i\lt r}\min(B,g_i\rho)+o(rB)
                              &&(D=S,R),
       \\ F(I)&=\sum_{i\lt r}(B-g_i\rho)_++o(rB).
 \end{aligned}}                                                     \tag{4}
~~~

The gaps need not be equal. Neither the number of selected positions nor the number of intervals needs to be fixed before choosing the prime and multiplier. The earlier [periodic estimates](../2026-12-23/periodic-subset-sums-of-short-blocks-at-every-spacing.md#a-finite-theorem-at-the-same-primes) treat a different range of inputs with equal blocks and equal spacings.

In particular, take any $\omega\to\infty$ sufficiently slowly that $\omega s\tau\to0$. A union of equally spaced blocks of common length $\lceil\omega B\tau\rceil$ can be chosen with

~~~math
 \boxed{\displaystyle
         |I|\le (1+o(1))\omega S\tau=o(n),\qquad
         R(I)\sim S(I)\sim S,\qquad F(I)=0.}                         \tag{5}
~~~

This gives a lower bound of $\exp((1-o(1))S)$ for the number of distinct ordinary sums on that subset alone. The all-prime results (3)–(5) are conditional on the indicated asymptotic rate. They do not establish that such inputs exist.

## A finite estimate for the largest fiber

Here it suffices to have an algebraic unit $\alpha$ of degree $d\le n/2$ whose minimal polynomial vanishes at $x$ modulo $p$, with $H=\ln M(\alpha)$ satisfying

~~~math
                    3nH+d\ln(4n)<\ln p.                             \tag{6}
~~~

In the power basis of $O=\mathbb Z[\alpha]$ let $T$ be multiplication by $\alpha$, $`U_v`$ the matrix of the first $v$ power columns, and

~~~math
      C_v=\ln\mathop{\mathrm{vol}}_d(U_v[-1/2,1/2]^v),\qquad
      G_v=\tfrac12\ln\det(U_v U_v^{\mathsf T})\qquad(v\ge d).
~~~

Write $f(g)$ for the log largest fiber of $(a,b)\mapsto a+x^{n+g}b$ on $`A_n^2`$, for $0\le g\le n$. Then

~~~math
 \begin{aligned}
          F(I)&\le\sum_{i\lt r} f(g_i),
          \\ f(g)&\le(C_n-nH-gH)_++O\big(d(1+C_n/n)\big),
          \\ f(g)>0&\quad\Longrightarrow\quad
             gH\le C_{2n}-nH+\tfrac d2\ln(8n)-G_n .
 \end{aligned}                                                       \tag{7}
~~~

In fact the first line needs no algebraic lift. Prescribe the total and determine the block values in order. Given the preceding values, multiply the remaining equation by $`x^{n-v_i-u_i}`$. The current block now ends at $n$, and the later positions begin at $`n+g_i`$. The current value lies in $`A_n`$, and the later sum after removing $`x^{n+g_i}`$ lies in $`A_n`$ as well. Thus there are at most $`\exp(f(g_i))`$ choices for the current block value. The last is determined.

For the other two lines, (6) lifts every equality in this two-block map to $O$. Indeed any nonzero difference has absolute norm at most $e^{3nH}(4n)^d$, and reduction to zero would make its norm divisible by $p$. In particular distinct block values have distinct lifts and each has just one lift among the binary readings. Subtract one pair in a given fiber from every pair there. The right differences $z\in O$ are all distinct, and both $z$ and $T^{n+g}z$ are signed words on $n$ positions.

Use the [Lewis matrices and invariant span argument](the-affine-overlap-of-steps-from-the-growth-of-two-binary-words.md#counting-pairs-by-a-lattice-of-relations) in one power space. Denote by $`M_v`$ the Lewis matrix of $`U_v`$. We use $`\tfrac12\ln\det M_v\le C_v`$ and the fact that a signed reading of length $v$ has norm at most $2\sqrt d$ in the metric $`M_v^{-1}`$. Put

~~~math
              Q_v=M_v^{-1}+(T^{n+g})^{\mathsf T}M_v^{-1}T^{n+g}.
~~~

The log covolume of $O$ in this metric is at least

~~~math
                      -C_v+(n+g)H.                                 \tag{8}
~~~

Indeed the increase over the first metric is half the sum of $\ln(1+\sigma^2)$ over the singular values of $T^{n+g}$ in that metric. The product of the singular values exceeding one dominates the product of expanding eigenvalue moduli, by the spectral radius on an exterior power.

For clarity, in $`Q_n`$ the log norms of the exterior powers of $T$ are at most $`O((C_n+d)/n)`$. In $`M_n^{-1}`$ this follows from monotonicity of the Lewis matrix and concavity in the length of its log determinant, as in the linked argument. For $`Q_n`$ restrict the action on two copies to the invariant graph of $T^{n+g}$. Adding successive translates of a minimum log covolume sublattice and saturating therefore changes its log covolume upwards by at most $`O(d(C_n+d)/n)`$. The resulting span, being invariant, is zero or the whole space by irreducibility. Thus the minimum, including the zero sublattice, is bounded below by

~~~math
                   \min(0,-C_n+(n+g)H)-O(d(C_n+d)/n).
~~~

All the differences $z$ are in the $`Q_n`$ ball of radius $\sqrt{8d}$. By the [Gaussian bound (13)](deleting-an-interval-from-the-ordinary-subset-sums.md#from-invariant-subspaces-to-every-lattice) at threshold zero and fixed small width, their log count is at most the negative of this minimum plus $O(d)$. This proves the second line of (7).

If a nonzero difference $z$ occurs, all $n$ columns $T^i z$ for $`0\le i<n`$ have $`Q_{2n}`$ norm at most $\sqrt{8d}$, since their two readings now fit in $2n$ positions. In orthonormal coordinates the product of the $d$ singular values of the matrix of these columns is at most $(8n)^{d/2}$ by the arithmetic-geometric mean inequality. The same product equals $`\det_{Q_{2n}}(zO)\exp(G_n)`$, where the determinant denotes covolume. Indeed the columns are the image of $`U_n`$ under multiplication by $z$, whose power basis images form a basis of $zO$. Its index in $O$ is at least one, so (8) proves the last line of (7).

## Applying the finite estimate

At retained lengths the [uniform volume estimate (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) for the identity image gives $`C_n=S+O(W)`$, and $d\ll W$, $H\sim s$, $d\ln n=o(n)$. Thus (6) holds and (7) proves (1).

At the leading rate use the [degree and native count comparison](../2026-12-23/the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-native-count-fixes-the-logarithmic-size). This supplies a lift with $H\sim s$, $\ln d\sim\ln n$ and $d\ln n=o(n)$, so (6) holds. With $`B_*=(d/2)\ln n`$ the comparison gives

~~~math
       S_v=vH+B_*+o(B_*)\quad(v=n,2n),\qquad
       B\sim B_*,\quad B=o(S),\quad \rho=H+o(B/n).
~~~

For $v=n,2n$ we also have

~~~math
                  C_v=G_v+o(B)=vH+B+o(B).
~~~

Indeed the zonotope volume is the sum of the absolute maximal minors, while $`\exp(G_v)`$ is their Euclidean norm. The log difference is at most $\tfrac12\ln\binom vd=o(B)$. Also $`S_v\le C_v+d\ln2`$ by attaching unit cubes to the integral readings using the first $d$ columns. Finally $`G_v\le vH+(d/2)\ln v`$ by evaluating the columns at the conjugates of $\alpha$ and applying Hadamard. The evaluation matrix has absolute determinant at least one by integrality of the nonzero discriminant.

The second line of (7) now gives (3). Its last line gives $gH\le B+o(B)$ whenever $f(g)>0$, proving the injectivity assertion. In particular for the integer

~~~math
           g_* = 1+\left\lfloor
            \frac{C_{2n}-nH+(d/2)\ln(8n)-G_n}{H}\right\rfloor
                    \sim B/\rho
~~~

all gaps at least $`g_*`$ give injectivity for sufficiently large inputs.

By the [full leading excess (1)](the-full-leading-excess-at-the-cubic-threshold.md#binary-readings-at-bounded-powers), uniformly over all lengths $v$ between $`\min_i v_i`$ and $n$ under the hypothesis of (4),

~~~math
                        D_v=v\rho+B+o(B)\qquad(D=S,R).
~~~

Indeed $\ln v\sim\ln n$ as $B=n^{1+o(1)}$, and $v/(B\tau)\to\infty$. Use the theorem with one unit and multiplicity one. All individual binary partitions transfer exactly by (6).

Insert these estimates in (2) and (3) to get the lower bound in (4). For the matching upper bound, join successive blocks into one cluster whenever the intervening gap has $`g_i\rho\le B`$. The sumset in each cluster is contained in the ordinary word on its entire span, after translation of exponents. Add the corresponding log counts. Each cluster costs $B$ plus $\rho$ times its span and $o(B)$ error. This gives the stated upper bound for $S(I)$ and hence for $R(I)$. The largest fiber is at least the average, so its lower bound also follows.

To prove (5), use blocks of length $v=\lceil\omega B\tau\rceil$ and gaps $`g_*`$. Since $`v=o(g_*)`$ and $`g_*=o(n)`$, the number of whole blocks that fit is asymptotic to $n\rho/B\sim S/B$. Their values combine injectively and each contributes $B+o(B)$ to both log support and minus log largest probability. This proves all three assertions.

## Independent choices on adjacent blocks at every prime

Return to any eligible $p,x$. Put $`A_0=\{0\}`$ and write

~~~math
   Q=2S-S_{2n},\qquad L=\ln(1/s),\qquad
   E_w=\ln|4A_w|-S_w ,
~~~

where $4A_w$ means a sum of four copies. We permit a restriction on the available **values** of each block. The blocks can now cover all $n$ positions, with no gaps. We give two ways to make the choices, both simultaneously for every subdivision.

**A code for each length.** For every $1\le t\le n$ there is a set $\mathcal D_t\subseteq A_t$ such that each sum $c+x^t b$ with $c\in \mathcal D_t$, $b\in A_n$ determines both $c$ and $b$. Thus even if the next $n$ bits are arbitrary, the first block value can be recovered. For every sufficiently small $s$ the same sets satisfy

~~~math
      \boxed{\displaystyle
        ts-\frac{tQ}{n}-O(Q/L)\le\ln|\mathcal D_t|\le ts+O(Q/L).}              \tag{9}
~~~

Consequently in **every** subdivision of the whole interval into $r$ adjacent blocks we may use the same $\mathcal D_t$ on all blocks of length $t$. The logarithm of the number of distinct sums so obtained is at least

~~~math
                          S-Q-O(rQ/L).                               \tag{10}
~~~

In particular if $s\to0$ and $Q=o(S)$ this is $(1-o(1))S$ whenever $r=o(LS/Q)$. The estimate does not require the individual blocks to be long.

**A code for each length and remaining width.** Allow the choice $\mathcal D_{t,w}\subseteq A_t$ also to depend on the number $w$ of positions still to come. The sets can be nested, with $\mathcal D_{t,n}=\mathcal D_t$ and $\mathcal D_{t,w+1}\subseteq \mathcal D_{t,w}$. For every subdivision into $r$ adjacent blocks, the combined values are recoverable with log count at least

~~~math
                         S-O((r-1)S/L).                              \tag{11}
~~~

If the last block has length at least $Q/\sqrt s$, this improves to

~~~math
                         S-O((r-1)Q/L).                              \tag{12}
~~~

Thus (11) retains $(1-o(1))S$ for $r=o(L)$ at every input with $s\to0$, even when $Q$ is comparable to $S$. For instance (12) recovers $S-o(Q)$ with the same number of blocks if the last block occupies at least a $\sqrt s$ fraction of the interval.

### Maximal disjoint translates

Choose $\mathcal D_{t,n}$ inclusion-maximal with the disjointness property. For $w=n-1,\ldots,0$ enlarge the previous set to an inclusion-maximal one whose translates $c+x^t A_w$ are pairwise disjoint. This is possible by $A_w\subseteq A_{w+1}$. The choice at $w=0$ uses the full $A_t$.

For all $t,w$ in these ranges we have the finite inequalities

~~~math
           S_{w+t}-S_w-E_w\le \ln|\mathcal D_{t,w}|\le S_{w+t}-S_w.             \tag{13}
~~~

Indeed maximality implies $A_t\subseteq \mathcal D_{t,w}+x^t(A_w-A_w)$. Hence $A_{w+t}\subseteq \mathcal D_{t,w}+x^t(2A_w-A_w)$ and $-A_w$ is a translate of $A_w$. In fact the lower bound only needs $\ln|3A_w|-S_w$ in place of $E_w$. The upper bound counts the disjoint translates.

Read a concatenation from left to right. At each step the unprocessed suffix is an element of $A_w$ after removing the common power of $x$. Thus the sum determines the current block value and the remaining sum. This works for any list of adjacent blocks, using either choice above. It recovers one representative word per chosen value if these representatives have been fixed in advance.

For a subdivision with lengths $t_1,\ldots,t_r$ put $w_i=\sum_{j>i}t_j$. Adding the lower bounds in (13) telescopes to

~~~math
            \sum_{i=1}^r\ln|\mathcal D_{t_i,w_i}|\ge S-\sum_{i\lt r}E_{w_i}.       \tag{14}
~~~

Every loss in this formula concerns only the unused suffix.

### An elementary estimate at the common horizon

Here no smallness condition on $s$ is needed. Whenever $n\le a\le b\le 2n$ and $h\ge0$,

~~~math
              S_{b+h}-S_b\le S_{a+h}-S_a+2E_n .                      \tag{15}
~~~

Indeed Ruzsa's triangle inequality, using $x^h A_a$ as the intermediate set, gives

~~~math
              |A_{b+h}|\,|A_a|\le |A_{a+h}|\,|A_b-A_a|.
~~~

The first and last windows of length $n$ cover $[0,a)$, so $A_a\subseteq A_n+x^{a-n} A_n$. Adding either full window to $A_b$ increases its size by a factor of at most $e^{E_n}$. To see this, if $Y=Z+B$ where $B$ is a scaled copy of $A_n$, take a maximal disjoint family $z+B$ for $z$ in a subset $Z'\subseteq Z$. Then $Y+B\subseteq Z'+3B-B$ and $|Z'||B|\le |Y|$. Both full windows occur as summands of $A_b$ separately, so the second argument still applies after the first addition. Translating to account for the minus sign proves (15).

Write $f(j)=S_{n+j}-S_n$ for $0\le j\le n$. Place the $n$ successive increments of $f$ on a circle. Every $t$ consecutive increments sum to at most $f(t)+2E_n$. For a window without wrapping use (15) directly. A window that wraps and ends at $j<t$ has sum

~~~math
              f(n)-f(n-t+j)+f(j)\le f(t)+2E_n,
~~~

by (15) with $a=n+j$, $b=2n-t+j$, $h=t-j$. Each increment occurs exactly $t$ times. Averaging and using (13) proves

~~~math
            \boxed{\displaystyle
                \ln|\mathcal D_t|\ge \frac tn(S_{2n}-S_n)-3E_n .}             \tag{16}
~~~

This step gives the exact coefficient $t/n$ even when $t$ does not divide $n$.

### Controlling the cost of all suffixes

We give details because the shorter widths here can be far below $n/2$. For $1\le w\le n$ put $s_w=S_w/w$. For sufficiently small $s_w$ let $H_w$ be the log Mahler measure of the primitive gcd of the greatest-rank ordinary optimizer at width $w$ and price $u=\ln\sqrt2$. Write $X_w=S_w-wH_w$ and $B_u(w)$ for the minimum of log covolume plus $u$ times codimension on the relation lattice.

The [actual gcd comparison](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) and the [digit comparisons (3) and (4)](the-affine-and-digit-counts-at-every-slow-multiplier.md#the-volume-estimates-used-below) give

~~~math
        X_w\asymp B_u(w)-wH_w,\qquad
        E_w\ll \frac{X_w}{\ln(1/s_w)}.                               \tag{17}
~~~

Use the results at base width $w$, for which $p>2^{w-1}$ and the order is at least $w$. For the second inequality the weighted optimizer at price $u$ has codimension at most that of the ordinary optimizer, which is $O(X_w/\ln(1/s_w))$. Raising the price by $\ln4$ costs at most this codimension times $\ln4$. The same argument works for any fixed alphabet.

By the [full-width bound (4)](a-common-center-for-integer-combinations-in-the-overlap-at-every-prime.md#bounds-at-the-original-prime), $X_n\ll Q$, $H_n\le s$ and $B_u(w)\le wH_n+O(Q)$ for **all** $w\le n$. The [binary support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group) gives $S_w\le2B_u(w)$. Hence for $w\ge Q/\sqrt s$ we have $s_w\ll\sqrt s$. Nesting of the ordinary optimizers gives divisibility of the shorter gcd by the longer, so $H_w\ge H_n$. In (17) this gives $X_w\ll Q$ and $E_w\ll Q/L$. This proves (12) by (14).

For all $w$ one has $E_w\ll S/L$. Indeed for $w\ge n\sqrt s$ use $s_w\le S/w\le\sqrt s$ and $X_w\le S$ in (17). At shorter widths $`E_w\le w\ln5\le S\sqrt s\,\ln5`$. This proves (11).

Finally (16) proves the lower bound in (9). For the upper bound denote the weighted cost at price $a$ by $\mathcal C_a$. The same digit comparisons give

~~~math
  \begin{aligned}
      S_{n+t}
      &\le \mathcal C_{u+\ln2}(n+t)
       \le (1+t/n)\mathcal C_{u+\ln2}(n)
      \\ &\le (1+t/n)(S+O(Q/L)).
  \end{aligned}
~~~

The middle step uses [concavity in width](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel) from zero. Only the elementary upper bound is used beyond width $n$. Subtract $S$ and use (13) to finish (9). Summing the lower bound in (9) gives (10).

### What happens on very short blocks

There is a converse bound for a block followed by a limited number of positions. Put $\rho=(S_{2n}-S)/n$. For any integers $t,m\ge1$ with $mt\le n$, if $D\subseteq A_t$ allows recovery of both values in $D+x^t A_{(m-1)t}$, then

~~~math
                    \ln|D|\le t\rho+\frac{Q+O(Q/L)}m .
~~~

Indeed repeat $D$ on $m$ consecutive blocks, so $m\ln|D|\le S_{mt}$. For every $v\le n$, the chord of the concave cost $\mathcal C_{u+\ln2}$ from $n$ to $2n$ extended to the left bounds that cost from above. At $n$ its value is at most $S+O(Q/L)$ and at $2n$ it is at least $S_{2n}$. Thus $S_v\le v\rho+Q+O(Q/L)$, proving the claim.

In particular take any fixed $0<\theta<\ln2$, $t\le\theta/s$, and set

~~~math
     m=\left\lfloor\frac{Q(1+L^{-1/2})}{\ln2-t\rho}\right\rfloor+1 .
~~~

For sufficiently small $s$ this satisfies $mt\le n$. Indeed $Q=S-n\rho$, so $tQ/(n(\ln2-t\rho))\le ts/\ln2\le\theta/\ln2$, and $t/n=o(1)$ since $S\ge Q\gg L$. The upper bound on $\ln|D|$ is now strictly below $\ln2$. Thus no two values can be separated, which means

~~~math
                    A_t-A_t\subseteq x^t(A_{(m-1)t}-A_{(m-1)t}).
~~~

Otherwise the pair witnessing failure of containment would itself be a two-element code. Every signed word of length $t$ can therefore be matched by a signed word in the next $O_\theta(tQ)$ positions. This explains why one cannot freely subdivide into arbitrarily short blocks in (10).

## Shorter blocks at retained minima

Use the retained inputs of (1). In this section $H$ again belongs to the lifted unit of degree $d$, $X=S-nH$ and

~~~math
            Z=d+\sqrt{dXsL}+Xs\ll Xs^{1/3}/L .
~~~

For the **same** sets $\mathcal D_t$ as in (9), one has

~~~math
                    \boxed{\ln |\mathcal D_t|\ge tH-O(Z)}
                    \qquad(1\le t\le n).                             \tag{18}
~~~

In particular for any list of disjoint blocks inside $[0,n)$, with or without gaps, their chosen values have a direct sum of log size at least

~~~math
                        H\sum_i t_i-O(r Z).                          \tag{19}
~~~

Fix all intervening bits to zero and apply the same left-to-right argument. Every subdivision of the entire word with $r=o(S/Z)$ consequently gives $(1-o(1))S$ in log size. Since $X\ll Q\ll S/\ln n$ at the [retained inputs](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#which-minima-satisfy-the-test), this works in particular with

~~~math
              r=\left\lfloor (\ln n)L\,s^{-1/4}\right\rfloor .
~~~

### Proof of the lower bound at a retained input

Let $K_v$ be the image of $[-1/2,1/2]^v$ in the power basis as in (6)–(7), and put $`V_v=\ln\mathop{\mathrm{vol}}K_v`$. The [uniform volume comparison (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) gives

~~~math
            S_{n+t}=V_{n+t}+O(Z),\qquad
            \ln|3A_n|=V_n+d\ln3+O(Z).
~~~

Indeed $X=o(S)$ ensures the required minimum width. By (6) equalities for the binary words through $2n$ and the digits $0,1,2,3$ at width $n$ lift by the norm bound, so one can use the identity image. More explicitly any nonzero algebraic difference for these comparisons has log absolute norm at most $2nH+d\ln(4n)<\ln p$.

Let $T$ be multiplication by the unit. The body $K_{n+t}$ contains both $K_n$ and $T^tK_n$. Split the real space as the expanding invariant subspace and its invariant complement, with product volume in these coordinates. The first subspace has dimension $b$ and the determinant modulus of $T^t$ there is $e^{tH}$. Write $M$ for the maximal volume of a section of $K_n$ parallel to the complement and $B$ for the projection of $T^tK_n$ to the expanding subspace. Then $`M\mathop{\mathrm{vol}}(B)\ge e^{tH}\mathop{\mathrm{vol}}K_n`$ by Fubini.

For $0\le\lambda\le1$ take $(1-\lambda)$ times a maximizing section plus $\lambda T^tK_n$. This lies in $K_{n+t}$ by convexity. Its projection is a translate of $\lambda B$, and each fiber there contains a translate of the scaled section. Hence

~~~math
            \mathop{\mathrm{vol}}K_{n+t}
            \ge\lambda^b(1-\lambda)^{d-b}e^{tH}\mathop{\mathrm{vol}}K_n .
~~~

Taking $\lambda=1/2$ proves $V_{n+t}\ge V_n+tH-d\ln2$. Substitute in the sharper form of (13) with $w=n$ to get (18).

### Scope of the recovery result

For a given block length the attainable set $A_t$ can be much larger than $\mathcal D_t$. The estimates above achieve nearly the original log count across a full subdivision by restricting the choices within each block. When $s$ tends to zero this log count is still $o(n)$. A positive absolute lower bound per original binary position remains open.
