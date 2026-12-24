# Fourier bias and entropy on arcs of positions

## From one coefficient to every arc

For a nonzero element $x$ of a field, let $h(A)$ be the Shannon entropy in nats of the sum of the $x^i$ on a uniform random subset of a finite set $A$ of integer positions. Write $`h_v=h([0,v))`$. All intervals of positions are integral. Fix $n\ge2$, $I=[0,n)$ and any real $\lambda$ with

~~~math
       E(A)=h(A)-\lambda |A|\ge0\qquad (A\subseteq I).
~~~

For instance $`\lambda=h_n-h_{n-1}`$ always works. Define

~~~math
 B=2h_n-h_{2n},\qquad
 a_k(A)=\frac1n\left|\sum_{i\in A}\exp(2\pi\mathrm i k i/n)\right|,
 \qquad I_k(C)=\{i\in I:ki/n\bmod1\in C\}
~~~

for arcs $C$ in the circle, allowing any convention about endpoints. Then for **every** $k\not\equiv 0\bmod n$ and every arc,

~~~math
        \boxed{\displaystyle
             a_k(A)\, E(I_k(C))\le36(E(A)+B).}                      \tag{1}
~~~

The frequencies here act on the positions, even when the binary sums themselves are taken in a prime field of a different order. In particular a single expensive arc at $k$ bounds that coefficient simultaneously for every cheap mask.

To prove (1), the gain from adding a position equals the mutual information between its bit and the new sum. This can only decrease on adding independent summands. Thus $h$ and $E$ are submodular, and $h$ is nondecreasing and translation invariant. The increments of $`h_v`$ are nonincreasing. When revealing a set of positions in increasing order, each gain is at least the gain from adding the last position to the full preceding interval, hence at least $`h_n-h_{n-1}`$ for subsets of $I$.

For a cyclic translate $A+j\bmod n$, cut $A$ at the point of wrap into $`A_1,A_2`$. The loss $`h(A_1)+h(A_2)-h(A)`$ can only increase on enlarging the two disjoint sets within their respective intervals, by submodularity. If their ambient lengths are $v,n-v$, this bounds the loss by $`h_v+h_{n-v}-h_n\le B`$, using the same enlargement to adjacent blocks of lengths $n,n$. The rotated pieces cost at most the sum of their individual entropies. Hence

~~~math
                  E(A+j\bmod n)\le E(A)+B.                          \tag{2}
~~~

For any probability weights $`p_j`$ on the translates, put $`f=\sum_j p_j1_{A+j\bmod n}`$. Then

~~~math
                \int_0^1 E(\{i:f(i)\ge t\})\,dt\le E(A)+B .
~~~

Indeed order the sites by decreasing $f$ and let $`b_i`$ be the successive increments of $E$ on the resulting chain. The integral is $`\sum_i b_i f(i)`$, while $`\sum_{i\in U}b_i\le E(U)`$ for every set $U$ by submodularity and $E(\varnothing)=0$. Apply (2).

Assume $`a=a_k(A)>0`$. Choose

~~~math
              p_j=\frac{1+\cos(2\pi k j/n+\theta)}{n}
~~~

with the phase chosen so that $`f(i)=|A|/n+a\cos(2\pi k i/n)`$. The interval of levels $`(|A|/n,|A|/n+a/2)`$ belongs to $[0,1]$ since $f(0)\le1$. Nonnegativity gives one such level with cost at most $2(E(A)+B)/a$. In the cyclic image of size $b=n/\gcd(n,k)$ this level selects $l$ consecutive points centered at zero with $b/6\le l$ and $2l-1\le b$. Indeed it includes all points at distance at most $1/6$ and lies in the open arc of radius $1/4$.

Each translate of this level in the cyclic image comes from a cyclic translation of the positions, so applying (2) again gives cost at most $3(E(A)+B)/a$ for a translate. Every interval of $1\le c\le l$ image points is the intersection of two such translates displaced by $l-c$ places. There is no second component since $2l-1\le b$. Every interval of image points is a union of at most six of these shorter intervals. Both intersection and union cost at most the sum, by submodularity and nonnegativity. This proves (1).

## Bounds at the prime minima

Suppose uniform exponential growth fails. Take $n=2^j$ on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Let $p$ be an $n$-bit prime and $x$ of order at least $n$ modulo $p$, chosen together to minimize the log count $`S_n`$ of ordinary binary sums on the first $n$ positions. Use $`S_v`$ for the count in logarithms at other widths, with the same multiplier. Let $\alpha$ be the minimizing algebraic unit supplied there, of log measure $H=\ln M(\alpha)$ and degree $d$. Put

~~~math
         X=S_n-nH,\qquad
         \varepsilon=\frac{X}{nH}+\exp(-c_0/H),
~~~

with an absolute sufficiently small $`c_0>0`$. The [estimates at the minimizing prime](packing-near-minimal-masks-by-the-cost-of-gaps.md#at-the-minimizing-prime-cycle) and the [degree and volume estimates](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) give

~~~math
    H\sim S_n/n\to0,\qquad 0\lt X\ll nH^{1+33/100},\qquad
    d\ll X H^{1/3}/\ln(1/H),\qquad d\ln n=o(nH).                     \tag{3}
~~~

All binary partitions agree through width $2n$. In particular log counts and fair entropies there may be taken at $\alpha$.

The following estimates hold for **every** $A\subseteq I$ with $`h(A)\le S_{|A|}`$. They include masks whose ordinary support has at most the size of the interval support. Write $`\|u\|`$ for distance to the nearest integer.

* For each reduced fraction $r/t$ with $t\ge2$, set $`e_t=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]`$, $`b_t=\max(1,tH/e_t)`$ and $`D=n\|k/n-r/t\|`$. Then

~~~math
       \boxed{\displaystyle
          a_k(A)\ll \varepsilon b_t(1+b_t D).}             \tag{4}
~~~

  In particular throughout $2\le t\le 1/H$ we have $`a_k(A)\ll\varepsilon(1+D)`$, uniformly even if the degree drops.

* At the missing direction zero the following estimate holds with an absolute $\delta>0$ for $1\le k\le H^{-1/4}$,

~~~math
      \boxed{\displaystyle
        a_k(A)\ll k^{-\delta}\left(1+\frac{nH}{X}e^{-c_0/H}\right).} \tag{5}
~~~

  Thus in the range $`X\ge nH\exp(-c_0/H)`$, every frequency tending to infinity up to $H^{-1/4}$ has vanishing normalized bias. At smaller $X$ the correction in (5) may be large.

Here and below the nonzero frequency convention in (1) applies. For both bounds take $`\lambda=H(1-\exp(-c_0/H))`$. The [collision bound (1)](nearly-minimal-binary-sums-force-many-overlapping-translates.md#a-boundary-estimate-at-each-length) at $\alpha$ gives $`h(U)\ge\lambda |U|`$ for all subsets through $2n$, for sufficiently small $`c_0`$. The [earlier-width estimate (5)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md) gives $`S_v\le vH+O(X)`$ for every $v\le n$, since the full native gcd at $n$ has log measure $H$ on the retained bands. Consequently

~~~math
         E(A)+B\ll nH\varepsilon,\qquad
         E([0,v))\ll nH\varepsilon\quad(0\le v\le n).                \tag{6}
~~~

## Independent rows inside an arc

Write $`e=e_t`$, $`b=b_t`$ and $`H_t=\ln M(\alpha^t)=tH/e`$. By the [exponent gcd and index formula (7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted), $e\mid t$. Also $`e<t`$, since equality would make the minimal polynomial of $\alpha$ the minimal polynomial of $\alpha^t$ evaluated at $Z^t$, contradicting exponent gcd one. Hence $e/t\le1/2$.

Choose the positive inverse $u$ of $r$ modulo $t$ with $`1\le u<t`$. For **any** $e$ consecutive angular residues $q,\ldots,q+e-1$ modulo $t$, the powers of $\alpha$ corresponding to their inverse images under $i\mapsto ri\bmod t$ are linearly independent over $\mathbb Q(\alpha^t)$, one power per residue. Indeed they are, up to individual scalings by powers of $\alpha^t$, the list

~~~math
              \alpha^{uq}(1,\alpha^u,\ldots,\alpha^{(e-1)u}).
~~~

Since $\gcd(u,t)=1$, adjoining $\alpha^u$ to $\mathbb Q(\alpha^t)$ gives $\mathbb Q(\alpha)$. The displayed list is therefore a basis. For sites in these rows the output determines each row sum and their entropies add by independence. Each row is read at $\alpha^t$.

Use a fixed sufficiently small absolute $`h_0>0`$. At $`H_t\le h_0`$ the [collision bound](nearly-minimal-binary-sums-force-many-overlapping-translates.md#a-boundary-estimate-at-each-length) gives entropy at least $`0.9 H_t`$ per site within any row. At $`H_t>h_0`$ the entropy is at least an absolute $`c_1>0`$ per site. Indeed the [lattice comparison (1) and powered lower bound (5)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) give the native lower bound $`\min(\ln\sqrt2,H_t)/48`$. Directly, the covolume of any rank $l$ lattice of relations on the row is at least $`\exp(lH_t)`$ by putting an integral basis in increasing leading degrees and applying Jensen to each orthogonal residual, which retains a nonzero integer leading coefficient. This gives the stated comparison at the unit without any prime restriction.

Choose an absolute $\gamma>0$ sufficiently small compared with $`c_1`$ and put

~~~math
       z=\gamma/b,\qquad w=\left\lceil\frac{\gamma n}{1+bD}\right\rceil .
~~~

On $[0,w)$ the angles $ki/n$ differ from $ri/t$ by at most $z$ modulo one. Let $`C_q`$ be the closed arc from $q/t-z$ to $(q+e-1)/t+z$ in the positive direction. Put $`U_q=I_k(C_q)\cap[0,w)`$. This set contains all sites of the window in the indicated $e$ rows. For uniform $q$ modulo $t$ their expected number is exactly $we/t$. Also

~~~math
                       \mathbb E_q|U_q|\le w(e/t+2z),
~~~

since for a fixed angle the permissible $q/t$ lie in a closed arc of length $(e-1)/t+2z$. This averaging does not require even a single complete period in the window.

For $`H_t\le h_0`$ the preceding entropy bound gives $`\mathbb E_q h(U_q)\ge0.9 wH`$, whereas $`\lambda\mathbb E_q |U_q|\le (1/2+2\gamma)wH`$. For $`H_t>h_0`$ it gives $`\mathbb E_q h(U_q)\ge c_1 wH/H_t\ge c_1 wH/b`$. Now $`e/t=H/H_t\le H/(h_0 b)`$, so $`\lambda\mathbb E_q |U_q|\le (H/h_0+2\gamma)wH/b`$. In both cases

~~~math
                     \mathbb E_q E(U_q)\gg wH/b .
~~~

On the other hand $`E(U_q)\le E(I_k(C_q))+E([0,w))`$ by nonnegative submodularity. Multiply by $`a_k(A)`$ and apply (1) and (6). This proves (4).

## Entropy of separated intervals at low frequencies

We first prove, for every dyadic $v\in[nH^{1/4}/32,n]$, that

~~~math
              X_v=S_v-vH\gg (v/n)^{1-\delta}X                       \tag{7}
~~~

for some absolute $`0<\delta<1`$. On that range $`S_v/v\le H+O(X/v)=(1+o(1))H`$ by (3) and the earlier-width estimate.

Let $`F_v`$ be the primitive gcd of the greatest-rank minimizing lattice of integer relations at threshold $\ln\sqrt2$ in width $v$, taken at $\alpha$. Write $`H'_v=\ln M(F_v)`$. The [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give that $`F_v`$ has unit endpoints, is divisible by the minimal polynomial of $\alpha$, and

~~~math
             H\le H'_v\le S_v/v,\qquad
             \deg F_v+E_{F_v}(v)\ll S_v-vH'_v\ll X ,
~~~

where $`E_{F_v}(v)`$ is the log volume of the first $v$ coefficient shifts less $`v H'_v`$. Every nontorsion irreducible factor of $`F_v`$ has degree $D'\ll X H^{1/3}/\ln(1/H)$. Indeed apply the [factor argument (6)](../2026-12-19/long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) at $m=\lceil X/H\rceil\le v$. Monotonicity of $`E_{F_v}`$ bounds the log shift volume there by $O(X)$, and $m/D'\gg1/H$. Thus $X\gg (D')^{3/4}m^{1/4}(\ln(m/D'))^{3/4}$ as claimed.

In particular $D'\ln n=o(nH)$, using the retained-band bounds $`X/(nH)\ll z_j`$ and $`j z_j\ll H^{-1/4}`$ with $`z_j`$ as in the [choice of bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Every such factor has log measure greater than $H/2$, since otherwise its root would give log support at width $n$ at most $`nH/2+D'\ln(20n)<S_n`$ by the embedding box bound, violating native minimality. Consequently $`H'_v=H`$, since $`H'_v\le(1+o(1))H`$ and the original factor already contributes $H$.

The [two-block theorem (1)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) now gives $`2S_v-S_{2v}\ge c X_v`$ with an absolute $`0<c<1`$. Thus $`X_{2v}\le(2-c)X_v`$. Iterating down from $n$ proves (7) with $`\delta=1-\log_2(2-c)`$.

For $1\le k\le H^{-1/4}$ choose the arc $C=[1/4,1/2]$ in turns. Its preimage has precisely $k$ intervals, each of length $n/(4k)+O(1)$ with intervening gaps $3n/(4k)+O(1)$. Choose a dyadic $v$ with $`n/(16k)<v\le n/(8k)`$. This lies in the range of (7). Each interval $J$ contains a translate of $[0,v)$. At the unit $\alpha$ the entropy excess $`h_l-\lambda l`$ on intervals is nondecreasing in $l$. Indeed its increments are nonincreasing and the excess is nonnegative at every length by the collision bound at the unit, so a negative increment is impossible. By the [peak bound (1)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md) at $v$, decreasing $`c_0`$ if necessary,

~~~math
       E(J)\ge h_v-\lambda v\gg X_v\gg k^{-1+\delta} X .            \tag{8}
~~~

To add the costs, use the [finite fiber inequality (7)](ordinary-binary-words-on-many-separated-blocks.md#a-finite-estimate-for-the-largest-fiber). Its norm hypothesis $`3nH+d\ln(4n)<\ln p`$ follows from (3). The log volume $`C_n`$ there equals $`S_n+o(X)`$ by the [uniform estimate (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) for the identity image. Each gap $g$ satisfies $gH/X\to\infty$ by (3), so the log largest fiber from tuples of block values to their sum is $O(kd)$. The tuple entropy is the sum of the block entropies by independence, and its conditional entropy given the sum is bounded by this log fiber size. Thus

~~~math
        E(I_k(C))\ge\sum_J E(J)-O(kd)\gg k^\delta X ,
~~~

since $kd=o(X)$ by (3). Equations (1) and (6) now prove (5).

The estimates leave frequencies far from the tested rationals and above the low-frequency range. They furnish no uniform positive lower bound on $`S_n/n`$.
