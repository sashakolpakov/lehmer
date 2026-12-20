# A strict drop at every sparse crossing of disjoint equal sums

## The upper bound on the next size

Let $p$ be an $n$-bit prime and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. For disjoint $h$-element subsets $A,B$ of $[0,n)$ chosen uniformly among ordered pairs let

~~~math
      D_h=\Pr\left(\sum_{i\in A}x^i=\sum_{i\in B}x^i\bmod p\right).
~~~

We study any sequence with $n\to\infty$, $1\le h=o(n)$ and $D_h\ge 4^{-h}$. In particular this includes a sparse [first crossing](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#a-test-using-two-consecutive-integers). Set $k=2h$.

**Theorem.** There is an absolute $c>0$ such that eventually

~~~math
       \boxed{\displaystyle
            1-\frac{D_{h+1}}{D_h}
              \ \ge\ \frac1h\exp\left(c\left(\frac nh\right)^{1/3}
                                                   \ln\frac nh\right).} \tag{1}
~~~

More precisely there is a monic integer polynomial $G$ of degree $r$ with unit constant term and $G(x)=0\bmod p$ for which $r=O(k)$ and

~~~math
 \begin{aligned}
       1-\frac{D_{h+1}}{D_h}&\gg r/k,
       \\ \liminf\frac{k}{r}\left(1-\frac{D_{h+1}}{D_h}\right)
                                  &\ge\ln2\qquad\text{if }r=o(k).
 \end{aligned}                                                         \tag{2}
~~~

An irreducible factor of $G$ reducing to zero at $x$ defines a nontorsion algebraic unit of degree $d\le r$ and log Mahler measure $H\le(\ln2+o(1))k/n$.

We prove a strict decrease of the **fraction** of matches. The required fixed relative decrease at all sparse first crossings remains open when $r/k\to0$. The earlier [consecutive-size theorem](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle) shows why the scale of the decrease matters.

A projection at a suitably chosen lattice threshold makes the logarithm of the number of possible lifted values $o(r)$. Two independent torus characters then give a saving of order $r$ in the log count from $k$ to $2k$ signed sites. Finally we pass this saving to the single step from $k$ to $k+2$, keeping errors small relative to the deficit.

## Choosing the dimension before counting

Put $s=k/n$, $L=\ln(1/s)$, and let $S$ be the log number of ordinary subset sums on the $n$ positions. The [early crossing estimates (5)–(6)](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#what-an-early-crossing-implies-at-its-own-prime) give $k\to\infty$ and $S\ll kL$. Indeed revealing all but the last position gives $D_h\le1/(n-2h+1)$, the exponential moment at $s$ forces the dissociated rank to be $O(k)$, and shattering gives the support bound.

Write $\Lambda_m$ for the lattice of integer polynomials of degree less than $m$ vanishing at $x$ modulo $p$. Let

~~~math
      B_m(t)=\min_{M\subseteq\Lambda_m}
                ((m-\mathop{\mathrm{rank}}M)t+\ln\det M)
~~~

with determinant in the real span, and write $b_m(t)$ for the codimension of the largest-rank minimizer. It is the right derivative of $B_m$. We use the [lattice profile estimates (1), (6) and (7)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). At $u=\ln\sqrt2$ they give

~~~math
     B_n(u)\le48S,\qquad b_m(u)\ll k\quad(m\ge n).
~~~

In fact with $b=B_n(u)/n\ll s L$ the bound on $b_m(u)$ is $4nb/\ln(1/b)$. Direct sums on two blocks and concavity now give $B_{2n}(4L)\le 2B_n(u)+O(kL)=o(n)$.

There is a $T\ge4L$ such that

~~~math
        B_{2n}(T)=o(n),\qquad b_{2n}(T)\ge n e^{-T/2}.                  \tag{3}
~~~

If the second condition fails at $4L$, take the first subsequent point where it holds. The right derivative is a step function with finitely many downward jumps. Up to this point the total increase is bounded by $`\int_{4L}^\infty n e^{-v/2}\,dv=o(n)`$. Such a point must exist because eventually $B_{2n}=\ln p$. This proves (3).

At $T$ the codimensions decrease weakly with the width on $[n,2n]$, are at most $O(k)$ and are positive. Thus for some $n\le m<2n$ two successive codimensions agree at $r$. The [equal-codimension argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives a primitive integer polynomial $G$ of degree $r$ with nonzero constant term. Its consecutive shifts span the minimizing lattice $M$ at $m$, since $B_m(T)\le B_{2n}(T)<\ln p$. In particular $G(x)=0\bmod p$.

The minimizing lattice at $(n,u)$ embeds in $M$ by the same profile argument, so its polynomials vanish modulo $G$ over the integers. Consequently the binary support in the additive group $\mathbb Z[X]/(G)$ at width $n$ has log size at most $2B_n(u)=o(n)$ by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). A binary collision there makes $G$ a divisor of a nonzero signed polynomial. Comparing both extreme nonzero coefficients gives the asserted unit coefficients after normalizing the sign.

Take any irreducible factor vanishing at $x$ and let $\alpha$ be a root. It is a nontorsion unit. Indeed the same binary support bound holds at $\alpha$, while a torsion order would be at least $n$ and would give a [positive rate on an initial fraction of the word](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md). Also $H\le B_n(u)/n=o(1)$ by the [relation lattice bound (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). In particular $r\ge d\to\infty$.

Project $\Lambda_m$ orthogonally off the span of $M$ to a lattice $J$. Lifting and adjoining any sublattice to $M$ shows that all sublattices of $e^{-T}J$ have covolume at least one. Modular returns with coefficients in $`\{0,\pm1\}`$, padded to length $m$, have projected norm at most $\sqrt m$. Two with the same projection have the same reading modulo $G$ by primitivity of $M$ in the kernel. Thus the [stable Gaussian count (5)](the-sharp-lower-side-for-all-masked-differences-at-full-prime-width.md#counting-all-possible-algebraic-readings-of-a-modular-return) bounds the number $N$ of possible readings modulo $G$ of all such modular returns by

~~~math
                     \ln N\ll n e^{-T}=o(r),                          \tag{4}
~~~

since $r\ge b_{2n}(T)\ge n e^{-T/2}$. The choice of $T$ allows this estimate even if $r$ is very small compared with $n$.

For clarity the sharper height estimate uses (4) once. At $t=s$, the mean of $\prod_{i<n}(1+t\cos(2\pi a x^i/p))$ over $a$ has log at least $(1-\ln2)k-o(k)$ by the contribution of balanced weight $k$. Each reading at $\alpha$ contributes at most the zero coefficient of the corresponding torus product, by positivity. Its log is bounded by the log moment of the exponential of $s$ times the sum of the real parts of the characters. This is at most $n(s-H)_++o(k)$ by the [limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), convexity up to $H$, and the slope bound $n$ thereafter. There are at most $N$ readings. Hence $nH\le(\ln2+o(1))k$, as claimed. The [angular energy estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) now gives

~~~math
                 \ln r\ge\ln d\gg (n/k)^{1/3}\ln(n/k).                 \tag{5}
~~~

## An elementary symmetric polynomial at adjacent degrees

For real $c_i\in[-1,1]$ put

~~~math
       F_j=\binom nj^{-1}\sum_{|I|=j}\prod_{i\in I}c_i,\qquad
       v=\left|\frac1n\sum_i c_i\right|,\qquad w=1-v .
~~~

Fix $\gamma=e^{-12}$. Uniformly for $k\le j\le2k$,

~~~math
 \begin{aligned}
     v<\gamma&\quad\Longrightarrow\quad |F_j|\le e^{-9j},
     \\ v\ge\gamma&\quad\Longrightarrow\quad
          F_j>0,\qquad
          1-F_{j+1}/F_j=(1+O_\gamma(s))w,
 \end{aligned} \tag{6}
~~~

where in the second line we orient the whole list by a common sign to have nonnegative mean. This preserves all even degrees. That line holds also for $0\le j<k$.

For the first line bound $\prod_i(1+z c_i)$ on the circle of radius $R=j/(\gamma n)$. Its modulus is at most $\exp(n\gamma R+nR^2/2)$ by squaring the individual factors. Cauchy's coefficient formula and $\binom nj\ge(n/j)^j$ give $|F_j|\le(\gamma\exp(1+o(1)))^j$.

For the second line write $F_j^A$ for the normalized expression on any remaining pool $A$ of $m'$ sites. We first show by induction that $F_{j+1}^A/F_j^A\ge\gamma/2$ whenever $j+1+n-m'\le2k+1$. Every allowed pool has mean at least $\gamma-O(s)$. The claim at $j=0$ follows. At $j\ge1$ the induction hypothesis on each one-site deletion gives

~~~math
        \frac{F_j^A}{F_j^{A\setminus\{i\}}}
         =1-\frac j{m'}+\frac j{m'} c_i
                         \frac{F_{j-1}^{A\setminus\{i\}}}{F_j^{A\setminus\{i\}}}
         =1+O_\gamma(s).
~~~

Both $F_j^A$ and each denominator are positive by induction. Average $`c_i F_j^{A\setminus\{i\}}`$ over $i\in A$ to get $F_{j+1}^A$. This proves the induction claim. Since averaging $`F_j^{A\setminus\{i\}}`$ gives $F_j^A$, the exact identity

~~~math
      1-\frac{F_{j+1}^A}{F_j^A}
           =\frac1{m'}\sum_{i\in A}(1-c_i)
                       \frac{F_j^{A\setminus\{i\}}}{F_j^A}
~~~

gives (6) for the full pool. The error is proportional to $w$, which is crucial when the degree is small compared with $k$.

In particular if $w\le1/4$ and $j\le2k$ is even then

~~~math
               \ln F_j=-jw+O(jw(w+s)).                              \tag{7}
~~~

For every $v\ge\gamma$, still at even degrees,

~~~math
                      F_{2k}\le F_k\exp(-kw/2).                       \tag{8}
~~~

## Two character integrals

Let $R_G=\mathbb Z[X]/(G)$ and write $\xi=X\bmod G$. The character torus of $R_G$ has dimension $r$. Adjoin an independent circle for the balance condition. With $Y=(y,\phi)$ on the product torus use the list

~~~math
                c_i(Y)=\cos(2\pi(y(\xi^i)+\phi)).
~~~

In the prime version take $y(\xi^i)=a x^i/p$ with uniform $a\bmod p$ and retain the independent uniform $\phi$. Write $q_j^G,q_j$ for the respective means of $F_j$ at even $j$. Each counts, as a probability, a uniform $j$-set with independent fair signs that sum to zero and give a zero reading. Indeed integration in $\phi$ imposes balance and integration in $y$ imposes the reading. In particular

~~~math
         q_k=\beta_kD_h\ge\exp(-k\ln2-o(k)),\qquad
         \beta_j=2^{-j}\binom j{j/2}.
~~~

By (4) and (6), at $j=k,2k$,

~~~math
                    q_j^G\le q_j\le N(q_j^G+2e^{-9j}).               \tag{9}
~~~

The first inequality uses reduction. For the second, the probability of each possible reading on the torus with balance imposed is a Fourier coefficient of $F_j$. Its modulus is at most the mean of $|F_j|$, which exceeds the constant coefficient by at most $2e^{-9j}$. Hence $q_k^G\ge\exp(-k\ln2-o(k))$ by $r=O(k)$.

## Saving dimension by adding and subtracting two characters

Write $`E_\delta=\{Y:w(Y)\le\delta\}`$ on the augmented torus. The map

~~~math
               (Y,Z)\longmapsto(Y+Z,Y-Z)
~~~

is onto with kernel $`\{(V,V):2V=0\}`$ of size $2^{r+1}$. For small $\delta>0$ each fiber has at most

~~~math
                    8\exp(r\,\mathcal H(8\delta))                       \tag{10}
~~~

points in $E_\delta^2$, where $\mathcal H(t)=-t\ln t-(1-t)\ln(1-t)$.

To see this fix one such point. The list of cosines for any other first component is given by multiplying the first list by the signs of $V$. Orient both lists to have positive mean. At every site where the oriented signs disagree the two costs $1-c_i$ sum to two. Thus the signs of $V$ agree with some constant sign except at most $\delta n$ times. Partition into disjoint consecutive blocks of $r$ sites and discard the remainder. The blocks cover at least half the sites, so at least half the blocks have at most $8\delta r$ errors. In any one block the $r$ powers are an integral basis of $R_G$, since $G$ is monic with unit constant term. Given the two-torsion balance coordinate, the $r$ signs determine the two-torsion character. Allow the two possible constant signs and average the count over blocks. This gives at most $8\sum_{i\le 8\delta r}\binom ri$ points, proving (10) by the binary entropy bound. No factor depending on the number of blocks is lost.

On $E_\delta^2$ we have

~~~math
            w(Y+Z)+w(Y-Z)\le2(w(Y)+w(Z)).
~~~

Indeed orient the two input lists and use the product of the two orientations at both outputs. The cosine addition formula reduces the assertion to $1-ab\le(1-a)+(1-b)$ for $a,b\le1$. Consequently (7) gives

~~~math
     F_{2k}(Y)F_{2k}(Z)\le
         \exp\big(O(k\delta(\delta+s))\big) F_k(Y+Z)F_k(Y-Z)
~~~

for $\delta\le1/16$. Haar measure disintegrates uniformly on the fibers, by translation invariance under the kernel. Integrate, use (10) and take the square root. The mean of $|F_k|$ on the torus is $q_k^G+O(e^{-9k})$. On the rest of the torus use (8) and the small absolute error in (6). Altogether

~~~math
 \frac{q_{2k}^G}{q_k^G}\le
      \exp\left(-\frac{r\ln2}{2}+\frac r2\mathcal H(8\delta)
                          +O(1+k\delta(\delta+s))\right)
             +e^{-k\delta/2}+O(e^{-7k}).                              \tag{11}
~~~

If $r=o(k)$ choose $`\delta=(r/k)\min\{(k/r)^{1/3},s^{-1/2}\}`$. Then $\delta\to0$, $k\delta/r\to\infty$ and $k\delta(\delta+s)=o(r)$. If $r/k$ is bounded below, use a sufficiently small fixed $\delta$ depending on this lower bound. Applying (9) with $\ln N=o(r)$ in both cases gives

~~~math
  -\ln\frac{q_{2k}}{q_k}\ \ge
        \ \begin{cases}
           (\frac12\ln2-o(1))r & r=o(k),
            \\ c_0 k & \liminf r/k>0,
        \end{cases}                                                   \tag{12}
~~~

where $c_0>0$ in the second line may depend on that lower bound. We use $-\ln0=+\infty$.

## Passing the saving to one step

Work now on the prime with the auxiliary phase. Restrict to $v\ge\gamma$ and give it probability $\mu$ proportional to $F_k$ there. Its normalizing integral differs from $q_k$ by at most $e^{-9k}$. Write $a=\mathbb E_\mu w$. By two successive applications of (6),

~~~math
  1-\frac{q_{k+2}}{q_k}
              =\mathbb E_\mu\big[(2-w+O(s))w\big]+O(e^{-7k}).         \tag{13}
~~~

If $a$ is bounded below this gives a fixed drop. Suppose $a\to0$ and put $\eta=\sqrt a+1/\sqrt k$. The $\mu$-probability $P$ of $w\le\eta$ tends to one. On that region, multiplying (6) from $k$ through $2k-1$ gives

~~~math
            F_{2k}/F_k\ge \exp(-(1+o(1))kw).
~~~

Keeping only this region and using Jensen's inequality conditionally gives

~~~math
       \frac{q_{2k}}{q_k}+O(e^{-7k})\ge
           P\exp\left(-\frac{(1+o(1))k}{P}
                                \mathbb E_\mu[w{\bf1}_{w\le\eta}]\right).
~~~

The right hand side is $\exp(-o(k))$. Thus (12) forces $r=o(k)$, and then

~~~math
          k\mathbb E_\mu[w{\bf1}_{w\le\eta}]
                                      \ge(\tfrac12\ln2-o(1))r.
~~~

In (13) this part alone gives $1-q_{k+2}/q_k\ge(\ln2-o(1))r/k$. Finally

~~~math
              \frac{D_{h+1}}{D_h}=\frac{k+2}{k+1}\frac{q_{k+2}}{q_k}.
~~~

Since $r\to\infty$ the extra $O(1/k)$ is negligible. Taking subsequences on which $a$ and $r/k$ have limits proves both assertions in (2). Indeed any sequence with the deficit divided by $r/k$ tending to zero would have $a\to0$, contradicting the bound just proved. Equation (5) gives (1) after decreasing the absolute constant.
