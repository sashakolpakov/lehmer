# The same exponent for near-maximal frequencies and the entire digit support

The [additive error estimate](the-full-binary-entropy-on-a-short-prefix-and-the-cost-of-its-digits.md#reading-the-frequency-count-with-uniform-digits) can lose a constant fraction of the exponent. Here the relative error tends to zero. The two endpoints on the combinatorial side are the **largest fiber** and the **number of distinct sums**. The result is pointwise, with the multiplier and even the mask unchanged.

## The finite comparison

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Choose any $w\le n$ and any $`I\subseteq\{0,\ldots,w-1\}`$ of size $m\ge w^\delta$ for fixed $0<\delta\le1$. Set $q=\lceil\sqrt m\rceil$. Write

~~~math
 \begin{aligned}
 C_I&=\#\left\{\xi\in\mathbb F_p:
           \left|\sum_{i\in I}e^{2\pi i\xi x^i/p}\right|\ge m-1\right\},
 \\ K_I(y)&=\#\left\{a\in\{0,\ldots,q-1\}^I:
                             \sum_{i\in I}a_i x^i=y\bmod p\right\},
 \\ D_I&=\ln(p/C_I),\qquad
 P_I=\ln\frac{q^m}{\max_y K_I(y)},\qquad
 S_I=\ln\#\{y:K_I(y)>0\}.
 \end{aligned}
~~~

Let $\Lambda\subseteq\mathbb Z^I$ be the lattice of integer relations on the indicated powers. Use covolumes in the real spans, $\det 0=1$, and set

~~~math
      B_v=\min_{M\subseteq\Lambda}
             ((m-\mathop{\mathrm{rank}}M)v+\ln\det M),
                          \qquad B=B_{\frac12\ln m}.
~~~

**Theorem.** As $w\to\infty$, uniformly in the choices above,

~~~math
   \boxed{\displaystyle
       \max_{Z\in\{D_I,P_I,S_I\}} |Z-B|
                  \ll_\delta B\,\frac{\ln\ln m}{\ln m}.}               \tag{1}
~~~

In particular at $w=m=\lfloor\log_2 n\rfloor$ the [original near-maximal frequency problem](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md) has the same supremum of uniform exponents as the following question about ordinary sums. Is there an absolute $c>0$ such that for every sufficiently large prime and every eligible $x$,

~~~math
   \left|\underbrace{A+\cdots+A}_{q-1\ \mathrm{copies}}\right|
                   \ge e^{cm},\qquad
   A=\left\{\sum_{i=0}^{m-1} b_i x^i:b_i\in\{0,1\}\right\}\ ?
                                                                         \tag{2}
~~~

Indeed the repeated sumset has log size exactly $S_I$. The same supremum results on replacing this lower bound by $\max_y K_I(y)\le q^m e^{-cm}$. These assertions follow by taking any strictly smaller exponent in the transfer and then taking suprema. The relative estimate also compares decay rates tending to zero. It does not establish positivity.

## A lower bound needed for the error terms

We need only

~~~math
                            B\gg_\delta m/(\ln m)^3.                  \tag{3}
~~~

If $w\ge n^{1/3}$, the [arbitrary mask estimate (1)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#statements-for-a-prime-cycle) gives log binary support $\gg m/(\ln n)^3$, using the degree bound on log measure from [the proof of (7)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md). The [binary support estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds that log support by $2B$. Here $\ln n\le (3/\delta)\ln m$.

Suppose $w<n^{1/3}$. Let $M$ attain $B$, of rank $a$. For $a<m/2$ the codimension term proves (3). Otherwise take a basis matrix and left multiply by the adjugate of a nonsingular $a$-column minor. This gives $a$ independent integer relations with every entry at most $\det M\le m^{m/2}$ in absolute value, by the minors formula. Regard them as polynomials of degree below $w$ using the original exponents.

An irreducible primitive factor $P$ of the first polynomial vanishes at $x$ modulo $p$, since the coefficients are smaller than $p$. It divides every transformed polynomial over the integers. Indeed its log measure is $O(w\ln w)$ by the coefficient norm bound on the first polynomial and multiplicativity. For each other polynomial $G$, the resultant is divisible by $p$ and its log absolute value, if nonzero, is at most

~~~math
       (\deg P)\ln\|G\|_1+(\deg G)\ln M(P)
                                \ll w^2\ln w=o(\ln p).
~~~

Thus it vanishes, and Gauss's lemma gives divisibility. The factor cannot be $X$ or cyclotomic. A cyclotomic factor of conductor $b$ would give $b\ge n$ and degree $\varphi(b)\ge b/(1+\log_2 b)>w$ for large $n$. The totient inequality follows by ordering the distinct prime divisors and bounding the $`j`$th one below by $j+1$.

Consequently $\ln M(P)\gg1/(\ln w)^3$ by the same degree estimate for algebraic units, or by the leading or constant coefficient for nonunits. All original basis rows also vanish at a root of $P$ by rational invertibility. Padding with zeros preserves volume, so the [outer factor argument](a-discrete-stam-inequality-for-one-bit-prediction.md#entropy-of-the-polynomial-reading) gives $\ln\det M\ge a\ln M(P)$. This proves (3).

## A Gaussian upper bound on the dual lattice

Put $v=\frac12\ln m$, $b=v-6\ln\ln m$, $T=\sqrt m/(\ln m)^5$. Work at sufficiently large $m$ so $b>0$. The nonnegative intercepts in the lattice minimum give

~~~math
              (b/v)B\le B_b\le B .
~~~

Let $M$ attain $B_b$ and let $k$ be its codimension. Then $k\le B/b$. Write $\Gamma=\Lambda^\vee$ for the dual lattice and $`\rho_a(L)=\sum_{y\in L}\exp(-\pi\|y\|^2/a^2)`$. We claim

~~~math
            \ln\left(\frac{\rho_{1/T}(\Gamma)}p\right)
                             \le -B_b+O(k+1).                         \tag{4}
~~~

The argument uses the [two orthogonal lattices and Gaussian estimates (8)–(10)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md#a-gaussian-estimate-using-the-intermediate-codimension). In fact $\det\Lambda=p$. Put $G=\Gamma\cap M^\perp$ and let $J$ be the projection of $\Lambda$ off $M$. Primitivity of the minimizer in $\Lambda$ gives

~~~math
        G=J^\vee,\qquad \det G=\det M/p,\qquad
        \mathop{\mathrm{proj}}_{\mathop{\mathrm{span}}M}\Gamma=M^\vee .
~~~

By minimization, every sublattice of $e^{-b}J$ or of $e^b M^\vee$ has covolume at least one. Use the Gaussian quotient inequality and $1/T\le e^{-b}$ to obtain

~~~math
       \rho_{1/T}(\Gamma)\le \rho_{e^{-b}}(G)\rho_{1/T}(M^\vee).
~~~

Poisson summation on $G$ gives

~~~math
        \rho_{e^{-b}}(G)=p e^{-B_b}\rho_{e^b}(J)\le p e^{-B_b+Ck}.
~~~

For the other factor the same stable Gaussian estimate gives

~~~math
    \ln\rho_{1/T}(M^\vee)
              \le -m\ln(1-e^{-c T^2 e^{-2b}})=o(1)
~~~

since $T e^{-b}=\ln m$. This proves (4). The proof applies unchanged to any nonzero list in the prime cycle, using the same $b,T$ on fewer than $m$ sites.

## A sharp cutoff with a free common phase

For the lower bound on $D_I$ choose, at each counted frequency, a unit complex number in the direction of the sum. The squared distances of the phases from it sum to at most two. Some index $j$ has squared distance at most $2/m$. The squared distances from that indexed phase therefore sum to at most eight. Writing $`\|\cdot\|_{\mathbb R/\mathbb Z}`$ for distance to an integer gives

~~~math
            \sum_{i\in I\setminus\{j\}}
               \|\xi (x^i-x^j)/p\|_{\mathbb R/\mathbb Z}^2\le1/2
~~~

since $`|1-e^{2\pi i t}|\ge4\|t\|_{\mathbb R/\mathbb Z}`$. The differences are nonzero by the order condition. For each fixed $j$ the dual lattice for this shorter list is the union of integer translates of its frequency vectors, with distinct frequencies giving distinct cosets. Hence each counted vector for that anchor contributes at least $e^{-\pi T^2/2}$ to its dual Gaussian sum.

The minimum at $b$ on the shorter list is at least $B_b-b-\tfrac12\ln m$. Indeed lift each relation by inserting at $j$ the negative sum of its entries. This raises the codimension by one and increases any volume by at most $\sqrt m$, since all but one singular value of this map are one and the remaining one is $\sqrt m$. Write its minimum as $B'$ and use codimension at most $B'/b$ directly in (4). The resulting upper bound on the log Gaussian sum divided by $p$ is $-(1-O(1/b))B'+O(1)$, so the lower bound on $B'$ suffices. Taking the union over $m$ anchors yields

~~~math
          D_I\ge B_b-O(B/b+\ln m+T^2)
               \ge B-O_\delta(B\ln\ln m/\ln m)                        \tag{5}
~~~

by (3).

For the reverse bound use a minimizer $M$ at $v$ of codimension $k\le B/v$. The lattice $G=\Gamma\cap M^\perp$ has determinant $\det M/p$. In its span a translate of the ball of radius $1/(8\pi)$ contains at least its volume divided by $\det G$ lattice points by averaging over a cell. Subtract one of those points from all of them. The differences represent distinct frequencies because they are in a ball of diameter less than one. Each contributes to $C_I$ by $1-\cos(2\pi t)\le2\pi^2 t^2$. The inscribed cube gives

~~~math
          D_I\le\ln\det M+\tfrac k2\ln k+O(k)\le B+O(B/v).
~~~

For $k=0$ use the zero frequency directly. This proves the frequency part of (1).

## The largest fiber by enlarging the digit box

Let $W$ have independent integer coordinates with probabilities proportional to $\exp(-\pi a^2/T^2)$ for $a\in\mathbb Z$. For the reading map $\phi(z)=\sum z_i x^i\bmod p$, the Gaussian translate bound and Poisson summation give

~~~math
         \max_y\Pr(\phi(W)=y)
            \le\frac{\rho_T(\Lambda)}{\rho_T(\mathbb Z^m)}
            =\frac{\rho_{1/T}(\Gamma)}{p\,\rho_{1/T}(\mathbb Z^m)}
            \le e^{-B_b+O(B/b+1)}                                    \tag{6}
~~~

by (4). We compare this return probability to the largest **uniform** digit fiber, keeping almost all of the exponent.

Put $a=\lceil T\ln m\rceil$. With probability at least $1/2$ we have $`\|W\|_\infty\le a`$. Indeed each tail is bounded by $e^{-\pi a^2/(2T^2)}\rho_{\sqrt2 T}(\mathbb Z)/\rho_T(\mathbb Z)$ by removing half the exponent, and the ratio is bounded by Poisson summation. For a fixed $y$, count each word $z$ in its fiber after adding $W$ when this event occurs. The resulting word lies in the box $[-a,q-1+a]^I$. For each potential resulting word $b'$ the total probability contributed by all those $z$ is at most $\Pr(\phi(W)=\phi(b')-y)$, since the differences $b'-z$ are distinct. Thus

~~~math
          \tfrac12 K_I(y)\le (q+2a)^m\max_t\Pr(\phi(W)=t).
~~~

The cost of the enlargement is $m\ln(1+2a/q)\ll m/(\ln m)^4\ll_\delta B/\ln m$ by (3). Apply (6) and $B_b\ge(b/v)B$. We conclude

~~~math
                     P_I\ge B-O_\delta(B\ln\ln m/\ln m).              \tag{7}
~~~

## Counting the entire support

Take an optimizer $M$ at $v$ of codimension $k\le B/v$ and let $M_0$ be its saturation in $\mathbb Z^m$. Project orthogonally off $M$ by $\pi$. The lattice of projected integer vectors has covolume $1/\det M_0$, and above each projected point there are at most $[M_0:M]$ labels. For $k>0$ let $Z=\sum_i [0,\pi e_i]$ be the projected unit cube. By the [zonotope and coset argument](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube),

~~~math
       e^{S_I}\le \det M\, q^k\mathop{\mathrm{vol}}_k Z
                   \le \det M\, q^k\sqrt{\binom mk}.
~~~

Indeed the digit images lie in $(q-1)Z$, and a fundamental parallelepiped for any independent $k$ projected coordinate vectors lies in $Z$. Count separately in the cosets of the lattice they generate, using that adding the parallelepiped puts the translates in $qZ$. The volume is the sum of the absolute maximal minors of the projection matrix with orthonormal rows. Their squares sum to one. When $k=0$ there are at most $\det M$ labels.

Since $\ln q=v+O(1)$, this gives

~~~math
               S_I\le B+O(k(1+\ln(m/k)))
                         \le B+O_\delta(B\ln\ln m/\ln m).
~~~

For the last inequality increase $k$ to $B/v\le m$ in the nondecreasing error function, then use (3). Since $P_I\le S_I$, this and (7) finish (1).
