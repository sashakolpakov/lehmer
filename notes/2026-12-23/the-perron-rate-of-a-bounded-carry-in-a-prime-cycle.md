# The Perron rate of a bounded carry in a prime cycle

There is a finite matrix test for [sparse binary representations of all prefixes](one-sparse-binary-word-for-all-prefixes-in-a-prime-cycle.md). Its exponential rate identifies a local arithmetic minimum to within $n^{-3+o(1)}$ at **every** eligible multiplier. The upper estimate also applies to products of different matrices along prescribed outputs. This gives an obstruction for independent inputs on several axes, even when the locations of the permitted bits are arbitrary.

## The matrix and its rate

Let $p$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and let $x$ have order at least $n$ in $`\mathbb F_p^\times`$. Take

~~~math
 w=\lceil\log_2\log_2(4n)\rceil,\qquad
 C=\left\{\sum_{i=0}^{w-1}c_i x^i:\ c_i\in\mathbb Z,\ |c_i|\le n^3\right\}.
~~~

For an integer $R\ge1$ put $\theta=\pi/(2R+3)$ and take independent $U,U'$ with the same law

~~~math
 \Pr(U=j)=\frac{\cos(\theta(j-1/2))\cos(\theta(j+1/2))}{Z}
                                  \qquad(-R\le j\le R),
~~~

where $Z$ normalizes the sum. Write $D=U-U'$. For $b=0,1$ put

~~~math
      T_b(y,z)=\Pr(D-b=y-xz\bmod p)\qquad(y,z\in C),\qquad T=T_0 .
~~~

These are substochastic matrices with real algebraic entries. Given a starting state and the digits, the path is unique until it leaves $C$. Let $\rho$ be the spectral radius of $T$. It is positive because of the loop at zero. Define the local minimum

~~~math
 h=\min\left(\{\ln2\}\cup
   \{\ln M(P): P\in\mathbb Z[X]\text{ monic irreducible},
      \ P(0)=\pm1,\ \deg P\le w,\ P(x)=0\bmod p,\ M(P)>1\}\right).
~~~

Here $M(P)$ is Mahler measure. Only polynomials of measure at most two need be tested, so the coefficient bound $2^{w+1}$ makes this a finite minimum.

**Theorem.** At $R=\lfloor n^{3/2}\rfloor$, uniformly in the prime and multiplier,

~~~math
  \boxed{\displaystyle
          \min\{\ln2,-\ln\rho\}=h+O\left(n^{-3}\exp(O(w\ln(2w)))\right).}       \tag{1}
~~~

If $`h<\ln2`$, the minimum on the left can be dropped. For every $m\ge1$ and every prescribed sequence $`b_0,\ldots,b_{m-1}`$, the maximum row sum satisfies

~~~math
       \|T_{b_0}\cdots T_{b_{m-1}}\|_\infty
                \le |C|\exp\big(-m(h-O(9^w/R^2))\big).                \tag{2}
~~~

In (2) one can take any $3^w\le R\le n^3$ for sufficiently large $n$. In particular at the radius of (1), the clipped negative log rate of $`\|T^m\|_\infty`$ per step has error at most the error in (1) plus $`\ln|C|/m`$, since $`\|T^m\|_\infty\ge\rho^m`$. No diagonalizability or estimate on the size of a Jordan block is required.

Uniform exponential growth of binary sums of length $n$ is **equivalent** to an absolute upper bound $\rho\le1-c$ with $`c>0`$ at all sufficiently large eligible inputs. The forward implication also follows directly from (4) below. For the converse, under [failure of growth](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums) there are fixed nontorsion units with arbitrarily small positive log measure. Each such unit of log measure less than $\ln2$ has reductions of order at least $n$ at arbitrarily large primes by the [prime construction](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input). Its degree is eventually at most $w$, so (1) gives the converse. An absolute gap for these matrices remains open.

## Larger widths and every product

Allow any positive integer width $w=O(\ln n/\ln\ln n)$ in the definition of $C$ and $h$. Set

~~~math
         B_w=2^w w^{(w+1)/2},\qquad
         E=\frac{9^w}{R^2}+\frac{w B_w^2 R^2}{n^6}.
~~~

For $`3^w\le R\le n^3/(4B_w)`$, every product $`Q=T_{b_0}\cdots T_{b_{m-1}}`$ satisfies

~~~math
 \boxed{\begin{aligned}
       \min\{\ln2,-m^{-1}\ln\rho(Q)\}&=h+O(E),
       \\ \min\{\ln2,-m^{-1}\ln\|Q\|_\infty\}
                              &=h+O(E+\ln|C|/m).
 \end{aligned}}                                                     \tag{2a}
~~~

One can omit the two minima if $`h<\ln2`$. The estimates are uniform in the length, the bits, and the choice of prime and multiplier. The radius in (1) gives error tending to zero in the first line for

~~~math
                  w\le (3-\epsilon)\frac{\ln n}{\ln\ln n}.
~~~

Balancing the two terms gives a larger range. With $R$ the integer part of $`n^{3/2}3^{w/2}/(w^{1/4}\sqrt{B_w})`$, the error is $`O(3^w\sqrt{w} B_w/n^3)`$, tending to zero for

~~~math
                  w\le (6-\epsilon)\frac{\ln n}{\ln\ln n}.
~~~

Here $`\epsilon>0`$ is fixed, and the displayed ranges follow from $`\ln B_w=(w/2)\ln w+O(w)`$.

## The probability of following the same bits on several axes

Take $R=\lfloor n/2\rfloor$, so $D$ takes values in $[-n,n]$. Give each of the $a$ coordinate directions on $[0,n)^a\cap\mathbb Z^a$ its own input at each site, all independent with law $D$. Permit a single shared binary array supported on a prescribed set of $k$ sites. Along each line require

~~~math
             D_j-b_j=y_j-xy_{j+1}\pmod p,\qquad y_j\in C,
~~~

with both endpoints free. The probability of a representation is at most

~~~math
     \boxed{\displaystyle
       \exp\left(k\ln2-a n^a\left(h-O\left(\frac{w\ln n}{n}\right)\right)\right).}   \tag{3}
~~~

Indeed for fixed bits on a line, (2) bounds the probability after choosing a starting state. Sum over $`|C|`$ starting states and use $`\ln|C|\le w\ln(2n^3+1)`$. Multiply over the $a n^{a-1}$ independent input lines and sum over $2^k$ choices of the bits.

For the sites with coordinate sum in one fixed class modulo $q$, we have $k\le n^{a-1}\lceil n/q\rceil$. Thus universal representation of the integer inputs forces

~~~math
                  h\le\frac{\ln2}{aq}+O(w\ln n/n).
~~~

The error is absolute. In particular this test supplies a polynomial of degree at most $w$ at the original multiplier whenever the right side is strictly below $\ln2$.

For the original $w$ and $`h<\ln2`$, the expected number of feasible binary arrays on that set of $k$ sites is

~~~math
       \exp\left(k\ln2-a n^a\left(h+O\left(\frac{w\ln n}{n}\right)\right)\right).
~~~

Indeed the probability for each prescribed line of bits lies between the largest row sum and $`|C|`$ times that sum. Apply both sides of (2a) and use linearity of expectation. The probability that any such array exists need not be comparable to this expectation.

## A sharp shift comparison on the digit interval

Let $`\gamma_0,\ldots,\gamma_{m-1}`$ belong to $`\mathbb F_p`$ or $\mathbb C$. Let $A$ be the set of their distinct binary subset sums and $`D_i`$ independent copies of $D$. Then

~~~math
             \max_z\Pr\left(\sum_i D_i\gamma_i=z\right)
                            \le\frac{(\sec\theta)^m}{|A|}.             \tag{4}
~~~

For example, taking $`\gamma_i=x^i`$, a path between two given states fixes this sum up to the known translation by the output bits. This proves $`\rho^m\le |C|(\sec\theta)^m/|A|`$ directly.

To prove (4) take the probability $g(s)$ proportional to $\cos^2(\theta s)$ on the half-integers from $-R-1/2$ to $R+1/2$. Then

~~~math
       \sqrt{g(j-1/2)g(j+1/2)}=\cos\theta\,\Pr(U=j).
~~~

Indeed $\sqrt g$ is the positive unit eigenvector of half the adjacency matrix of the path on $2R+2$ vertices, with eigenvalue $\cos\theta$. This follows by addition of cosines, using zero just beyond the two ends. The sum of these geometric means is its Rayleigh quotient. In particular the coefficient is best possible among all pairs of probability laws on these two intervals satisfying such a pointwise lower bound, by the largest eigenvalue of the path.

Choose one binary representative $u$ for each element of $A$. In the event defining an atom at $z$, shift the $`U_i`$ by $`+(u_i-1/2)`$ or by $`-(u_i-1/2)`$, with a common choice of sign and with $`U_i'`$ unchanged. Use the law $g$ for the shifted inputs. For each original pair of words the average of the two shifted weights is at least their geometric mean, which is $(\cos\theta)^m$ times the original weight. For either fixed sign the new atom locations are distinct as $u$ ranges over representatives, and the translation of words for each representative is injective. Summing the two probability bounds proves (4).

We also need the following variant. For $1\le b\le R$ an integer, let $`A_b`$ be the set of sums with digits from $[-b,b]$. Then

~~~math
         \max_z\Pr\left(\sum_i D_i\gamma_i=z\right)
                           \le \exp(O(mb^2/R^2))/|A_b| .             \tag{5}
~~~

Use shifts $`\pm u_i`$ by a representative of each sum in $`A_b`$ and common unnormalized weights

~~~math
           G(k)=\cos^2(\theta k)+b^2\theta^2\qquad (|k|\le R+b).
~~~

For $`|j|\le R`$, $`|u|\le b`$,

~~~math
 \begin{aligned}
     \sqrt{G(j+u)G(j-u)}
       &\ge|\cos(\theta(j+u))\cos(\theta(j-u))|+b^2\theta^2
       \\ &\ge\cos^2(\theta j)
        \ge\cos(\theta(j-1/2))\cos(\theta(j+1/2)).
 \end{aligned}
~~~

Here the product of cosines in the first line equals $\cos^2(\theta j)-\sin^2(\theta u)$. The normalizing sum of $G$ is $Z+O(b^2/R)$, since $Z\asymp R$, the interior change per site is $O(b^2/R^2)$, and the $2b$ new sites have that same bound on their weights. The preceding two-translation argument proves (5).

## One common algebraic evaluation for every edge

Choose representatives $`c_y(X)`$ with degree less than $w$ and coefficients bounded by $n^3$ for all $y\in C$. For every positive entry of either matrix with input digit $D=j$, form

~~~math
                   c_y(X)-X c_z(X)-j+b .
~~~

It vanishes at $x$ modulo $p$. Each such polynomial has degree at most $w$ and coefficients $O(n^3)$. If all vanish identically take $\alpha=2$. Otherwise take a primitive irreducible factor $P$ of a nonzero one that reduces to zero at $x$, and use a root $\alpha$ of $P$. Such a factor exists since the content is smaller than $p$. All the edge polynomials vanish at $\alpha$. In fact $P$ has coefficients $`O(2^w\sqrt{w+1}\,n^3)`$ by the coefficient bound from Mahler measure and the Euclidean norm bound on the measure of the original polynomial. Its resultant with each nonzero edge polynomial is divisible by $p$ but has modulus at most $`\exp(O(w^2+w\ln n))<p`$ by Hadamard's inequality. Thus it is zero.

The factor cannot be cyclotomic. An order $r$ with $\varphi(r)\le w$ has $r\le 2w^2$ by the prime product for $\varphi$, and its reduction would give $x^r=1$. Also $P=X$ is impossible.

On every path from $y$ to $z$ the fixed digit sum is now

~~~math
           \sum_{i\lt m} D_i\alpha^i
                 = c_y(\alpha)-\alpha^m c_z(\alpha)
                          +\sum_{i\lt m} b_i\alpha^i .
~~~

If all binary sums at $\alpha$ are distinct at every length, apply (4) to get (2), since $h\le\ln2$. Otherwise a nonzero relation with coefficients in $`\{-1,0,1\}`$ shows, after stripping initial zeros, that $P$ is a unit polynomial up to sign and every conjugate has modulus at most two. Thus $`\|P\|_1\le3^w`$. Write $H=\ln M(P)\ge h$.

We verify that $`|A_b|\ge \exp(mH)`$ at $`\gamma_i=\alpha^i`$ for $b=3^w$. Let $V$ be the real space of the contracting conjugates, keeping conjugate symmetry. Let $L$ multiply in these coordinates by the respective conjugates and let $v$ be the vector of ones. By Vandermonde the vectors $v,Lv,\ldots,L^{\dim V-1}v$ are a real basis. The compact set

~~~math
          K=\left\{\sum_{j\ge0} a_j L^jv:\ a_j\in[-b,b]\cap\mathbb Z\right\}
~~~

has positive volume. Indeed start with real coefficients $`r_j\in[-1/2,1/2]`$ on this basis, extended by zero beyond it. Choose $`z_j\in[-1/2,1/2]`$ successively so that $`a_j=r_j+\sum_{k=0}^{\deg P}P_k z_{j-k}`$ is integral, taking $`z_j=0`$ for negative indices. This is possible since $`P_0=\pm1`$, and $`|a_j|\le(1+\|P\|_1)/2\le b`$. The represented point does not change since $P(L)=0$ and the series converge absolutely. This puts a whole parallelepiped in $K$. Splitting off $m$ digits covers $K$ by at most $`|A_b|`$ translates of $L^m K$. Since $`|\det L|=e^{-H}`$ by the unit product formula, the claim follows. Apply (5) and sum over the possible terminal states to obtain (2).

## A single law for every prescribed output

Extend the probability mass function $f$ of $U$ by zero. Put

~~~math
          g(j)=\sqrt{f(j-1)f(j+1)},\qquad z=\sum_j g(j).
~~~

Then $g\le f$ by log concavity, and

~~~math
             z=1-\tfrac12\sum_j
                \left(\sqrt{f(j-1)}-\sqrt{f(j+1)}\right)^2
                         \ge 1-O(R^{-2}).                            \tag{6}
~~~

Indeed on $[-R,R]$ the square root of $Zf$ is the restriction of $\sqrt{\cos^2(\theta u)-\sin^2(\theta/2)}$. The derivative has modulus $O(\theta)$ there since $\cos(\theta u)\ge\sin(3\theta/2)\ge2\sin(\theta/2)$. Its two endpoint values are $O(\theta)$, so extending by zero costs the same bound on adjacent differences. Now use $Z\asymp R$.

Write $`p_D`$ for the mass function of $D$ on the integers. Use $V,V'$ independent with law $g/z$, and write $`p_0`$ for the mass function of their difference. For $b=0,1$ and every integer $v$,

~~~math
                \sqrt{p_D(v+b)p_D(-v+b)}\ge z^2 p_0(v).             \tag{7}
~~~

For $b=0$ use $g\le f$. For $b=1$ use symmetry of $`p_D`$ and apply Cauchy–Schwarz to the two sums over $i-j=v$ with summands $f(i+1)f(j)$ and $f(i-1)f(j)$. The resulting lower bound is $`\sum_{i-j=v}g(i)f(j)\ge z^2p_0(v)`$.

Consider any sign-symmetric set of integer words $`v=(v_i)_{i<m}`$ which, used as the increments $`y_i-xy_{i+1}`$, give paths in $C$ from zero back to zero. For a prescribed sequence of bits the probability of such paths is at least $z^{2m}$ times the probability of this set under independent $`p_0`$ increments. Indeed average the two probabilities for the words $v$ and $-v$, then apply (7) to their geometric mean. Distinct integer input words give disjoint events even if their reductions coincide.

## Keeping all intermediate carries in the state set

Suppose $`h<\ln2`$ and choose $P$ attaining it, with degree $d\le w$ and root $\alpha$. Take

~~~math
                           K=\frac{n^3}{4B_w R}\ge1 .
~~~

Let $`V_i`$ be independent copies of $V$. Use the [unconditional record bound at (8)](a-quadratic-error-bound-for-truncating-neutral-carry-states.md#arbitrary-bounded-inputs) for the real and imaginary parts of $`(\beta/|\beta|)^i`$ at all embeddings $\alpha\mapsto\beta$. Take one representative per complex pair and just the real part for a real embedding. These are $d$ real rows. That bound supplies a record $F$ of the word with entropy $O(dm/K^2)$. Whenever two such records agree, the difference word $`v_i=V_i-V_i'`$ satisfies

~~~math
       \max_{0\le j\le m}\left|\sum_{i\lt j}v_i(\beta/|\beta|)^i\right|
                                \le\sqrt 2 RK                          \tag{8}
~~~

at every embedding.

There are at most $`(C_1 Rm)^d e^{mh}`$ possible values of $`Y=\sum_{i<m}V_i\alpha^i`$ for an absolute constant $`C_1`$. Indeed each conjugate coordinate is bounded by $`Rm\max(1,|\beta|)^m`$. Two distinct values differ by an algebraic integer of nonzero norm, so one coordinate separates them by at least one. Pack the resulting box using one real coordinate per real embedding and a plane per complex pair. For two independent words, the chance that both the records and the totals agree is at least

~~~math
      \exp(-\mathsf H(F,Y))\ge
               (C_1 Rm)^{-d}\exp\left(-mh-O(dm/K^2)\right).          \tag{9}
~~~

The first inequality follows by Jensen and the second by subadditivity of Shannon entropy. Thus (9) also bounds below the probability under $`p_0`$ of the sign-symmetric set of words satisfying (8) and $`\sum_{i<m}v_i\alpha^i=0`$.

For each such word form the algebraic integers

~~~math
               y_j=\sum_{i=j}^{m-1}v_i\alpha^{i-j}
                     =-\sum_{i\lt j}v_i\alpha^{i-j}.
~~~

Both endpoints vanish, and $`y_j-\alpha y_{j+1}=v_j`$. At a conjugate $\beta$ use the suffix if $`|\beta|\le1`$ and the prefix otherwise. The moduli $`|\beta|^{i-j}`$ are monotone and at most one on the chosen interval. Every interval sum of the phase-weighted digits has modulus at most $2\sqrt2 RK$ by (8). By summation by parts each coordinate of $`y_j`$ has modulus at most $4RK$. This works without any separation from the unit circle.

The power basis coefficients of $`y_j`$ are integers by monicity. The Vandermonde matrix taking them to the conjugate values has determinant of modulus at least one by the discriminant. In each cofactor the row for $\beta$ has norm at most $`\sqrt d\max(1,|\beta|)^{d-1}`$. Hadamard and $`\prod_\beta\max(1,|\beta|)=e^h\le2`$ bound the maximum row sum of the inverse by

~~~math
                  d\,d^{(d-1)/2} 2^{d-1}\le B_w .
~~~

Thus every coefficient of every $`y_j`$ is bounded by $`4B_w RK=n^3`$. Reduction at $x$ gives a path in $C$ from zero to zero. Equations (6)–(9) yield, for every product $Q$ of length $m$,

~~~math
             Q(0,0)\ge(C_1 Rm)^{-d}
                    \exp\left(-mh-O(m/R^2+dm/K^2)\right).
~~~

Apply this inequality to $Q^j$ and take $`j`$th roots as $j$ tends to infinity, using $\rho(Q)^j\ge (Q^j)(0,0)$ by nonnegativity. Consequently

~~~math
             -m^{-1}\ln\rho(Q)\le h+O(E).
~~~

For the other direction apply (2) to $Q^j$ before taking roots. When $h=\ln2$ only the latter direction is needed because of the clipping. This proves (2a), hence (1). The estimates identify the exponential cost of the finite matrix. They leave open a uniform positive lower bound on that cost.
