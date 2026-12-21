# A quadratic gain for a binary subset sum average at every prime

## Two counts with ordinary binary digits

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Put $s=1/4$, $r=\lceil n^{2/3}\rceil$, and use $`\phi(y)=1-4\|y\|`$ in turns. Define

~~~math
   S(u)=\sum_{i=0}^{n-1}\phi(ux^i/p),\qquad
   f_\epsilon(x)=\sum_{j=0}^{r-1}\epsilon_j x^j,\quad
                        \epsilon\in\{0,1\}^r.
~~~

Take the two sets

~~~math
 \begin{aligned}
    \mathcal C&=\{u:S(u)\ge sn\},
    \\ \mathcal W&=\{u:2^{-r}\sum_{\epsilon} S(u f_\epsilon(x))\ge sn\}.
 \end{aligned}
~~~

Write $B=\ln(p/|\mathcal C|)$, $Z=\ln(p/|\mathcal W|)$. All tests are integer comparisons after clearing denominators. In the second test each binary word has the same weight, including when several give the same subset sum.

**Theorem.** For some absolute $c,\delta>0$, at every sufficiently large prime and every eligible multiplier,

~~~math
         \boxed{\qquad B\le\delta n
                 \quad\Longrightarrow\quad Z\ge B+c B^2/n .\qquad}   \tag{1}
~~~

In particular $|\mathcal W|\le|\mathcal C|(|\mathcal C|/p)^{cB/n}$. The same estimate holds for the number of $u$ passing the test for every binary word. There is no assumption on a precision count, the degree of any lift or the distribution of the order above $n$.

Replacing $cB/n$ by an absolute positive constant, for either count, is equivalent to uniform exponential growth of the binary subset sums of the first $n$ powers. We prove the equivalence below. The main step in (1) uses two different Gaussian widths on the **same selection of sites**. The gain from changing width pays for the degree error in passing to a unit.

## Gaussian mass at two widths

For $I\subseteq[0,n)$ with $m=|I|$ let $\Lambda_I$ be the integer kernel of evaluation on the powers indexed by $I$. Define

~~~math
   C_v(I)=\min_{M\subseteq\Lambda_I}
              \{\ln\det M+v(m-\mathop{\mathrm{rank}}M)\},
~~~

using covolumes in the span and $\det 0=1$. Write $D_v(I)$ for the codimension of a greatest-rank minimizer. For $T>1$ let

~~~math
        g_T(y)=\sum_{l\in\mathbb Z} e^{-\pi T^2(y-l)^2},\qquad
        R_T(I)=\mathbb E_{u\bmod p}\prod_{i\in I}g_T(ux^i/p).
~~~

With $T=n^{1/5}$ and $v=(4/25)\ln n$, for large $n$ we have

~~~math
  R_T(I)\le 2e^{-C_v(I)},\qquad
  R_U(I)\ge e^{-C_{\ln U}(I)}\quad(U>1).                              \tag{2}
~~~

For a lattice $M$ put $\rho_T(M)=\sum_{a\in M}\exp(-\pi|a|^2/T^2)$. Fourier expansion gives $R_T(I)=T^{-m}\rho_T(\Lambda_I)$. Retaining a sublattice and using Poisson summation on its span gives the lower bound, since $`\rho_U(M)\ge U^{\mathop{\mathrm{rank}}M}/\det M`$.

For the upper bound take $u_0=T/(4\sqrt{\ln(8n)})$ and the minimizer $M$ at $\ln u_0$, of codimension $k$. Let $J$ be the projection of $\Lambda_I$ perpendicular to $M$. Both $u_0 M^\vee$ and $J/u_0$ have all sublattice determinants at least one by the [minimizer property](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound). Using the centered Gaussian bound on fibers and Poisson summation gives

~~~math
        R_T(I)\le \frac{T^{-k}}{\det M}\,
                     \rho_{1/T}(M^\vee)\rho_T(J).
~~~

By the [stable Gaussian estimate (4)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound), the first mass is at most $(1-\exp(-T^2/(2\mathrm e u_0^2)))^{-n}\le2$ and the second at most $(1-\exp(-u_0^2/(2\mathrm e T^2)))^{-k}\le(C_0\ln(8n))^k$. Since $T/(C_0\ln(8n))\ge e^v$ eventually, this proves (2).

## Selecting disjoint intervals from the binary average

For some single set $I\subseteq[0,n)$ of size $m=sn-O(r)$ with $m\le sn$,

~~~math
                        Z\ge C_v(I)-O(n^{4/5}).                      \tag{3}
~~~

Use the positive cosine series of $\phi$ with weights $8/(\pi^2 k^2)$ over odd $k\ge1$. The weights sum to one and those beyond $n$ cost only $O(1)$ in the full sum. Averaging each harmonic over the independent digits factors the complex exponential. Thus for $u\in\mathcal W$ some $1\le k\le n$ satisfies

~~~math
          \sum_{i\lt n}\prod_{j\lt r}
               |\cos(\pi k u x^{i+j}/p)|\ge sn-O(1).
~~~

At least $sn-O(1)$ products are at least $1/n$. At each such start,

~~~math
                  \sum_{j\lt r}\|k u x^{i+j}/p\|^2\ll \ln(2n),
~~~

since $`|\cos(\pi y)|\le e^{-2\|y\|^2}`$. Discard the last $r-1$ possible starts. Greedily take the first remaining good start and delete all starts in its length-$`r`$ interval, repeating until none remain. Each step deletes at most $r$ starts. We can retain exactly $\lfloor sn/r\rfloor-2$ disjoint intervals for large $n$. Use their union for $I$.

There are $\exp(O((n/r)\ln(2n)))$ choices for $I$ and $k$ together. Fix one accounting for at least the reciprocal fraction of $\mathcal W$. Multiplication by $k$ is invertible. At these dilated residues the product defining $R_T(I)$ is at least $\exp(-O(T^2(n/r)\ln(2n)))$ by retaining the nearest term at each site. The error in negative log probability is $O(n^{11/15}\ln(2n))=O(n^{4/5})$. This proves (3) by (2).

## Releasing precision on exactly the same sites

For any such $I$ we have, with $U=n^{1/10}$,

~~~math
                   B\le C_{\ln U}(I)+O(n^{19/20}).                   \tag{4}
~~~

Write $y_i=ux^i/p$ and $\epsilon=n^{-1/20}$. Give uniform residues weights

~~~math
           w(u)=\prod_{i\in I}g_U(y_i)
                 \exp\left(\epsilon\sum_{i\notin I}\phi(y_i)\right),
~~~

where the complement is inside $[0,n)$. All factors have nonnegative Fourier coefficients. The log normalizing constant $L(\epsilon)=\ln\mathbb E_{\rm unif}w$ satisfies

~~~math
      L(\epsilon)\ge L(0)+(n-m)\ln(\sinh(\epsilon)/\epsilon),
           \qquad L(0)\ge-C_{\ln U}(I).
~~~

Indeed retain the continuous constant term at each of the new sites before averaging on the finite group. Thus the expected complementary score under the normalized weights is $L'(\epsilon)\ge c_1(n-m)\epsilon$ by convexity.

At any $i\in I$, vary just its Gaussian parameter to $a$. Multiplying the resulting normalizing constant by $a$ gives a nondecreasing function of $a$, since the Fourier coefficients of $a g_a$ are $\exp(-\pi l^2/a^2)$ and the other factors have nonnegative coefficients. Differentiating in the original variables at $a=U$ gives

~~~math
        2\pi U^2\,\mathbb E_w\|y_i\|^2\le1 .
~~~

Indeed the logarithmic derivative involves a weighted mean of $(y_i-l)^2$ over integers, bounded below by $`\|y_i\|^2`$. Hence the full expected score is at least $m-O(n/U)+c_1(n-m)\epsilon\ge sn+c_2 n\epsilon$. As the score is at most $n$, the weighted probability of $\mathcal C$ is at least $c_2\epsilon$. Finally $g_U(y)\le g_U(0)=1+O(e^{-\pi U^2})$ by its Fourier expansion, so $\max w\le e^{n\epsilon+o(1)}$. Returning to uniform proves (4).

With $D=D_v(I)$, evaluating the smaller cost at the larger minimizer now gives

~~~math
              Z-B\ge (v-\ln U)D-O(n^{19/20})
                        =\tfrac3{50}D\ln n-O(n^{19/20}).              \tag{5}
~~~

## The degree paid for by the change in width

Suppose $Z=o(n)$ along any sequence with $n\to\infty$. In particular $C_v(I)=o(n)$ by (3). We recall the [translation and common factor argument](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#translating-the-mask-before-lifting) at this value of $v$. By monotonicity and submodularity the cost on the first $w$ positions is at most $(w+n-1)C_v(I)/m$. Indeed intersect them with all translates of $I$ meeting them. Each position is covered $m$ times, so the sum of the costs is at least $m$ times the full cost by diminishing increments. Thus the costs at $n$ and $2n$ are $o(n)$.

The greatest-rank minimizing lattice at $n$ contains the one on $I$ after padding, and all its shifts by at most $n$ lie in the minimizing lattice at $2n$. The latter is saturated in the ambient integers since its determinant is less than $p$ and the kernel has index $p$. The shifted rows span the polynomial gcd over the rationals. Indeed after dividing by the gcd, reduce the Bézout multipliers modulo a row of greatest degree, then account for the remaining multiple of this row. This uses shifts by at most $n$. Thus the primitive gcd vanishes at $x$ and has a primitive irreducible factor with this property. See [the common factor proof](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection).

Write $d$ for the degree of this factor and $H$ for its log Mahler measure. Since every row of the minimizer on $I$ is divisible by the factor,

~~~math
         C_v(I)\ge (m-D)H+vD .                                       \tag{6}
~~~

Indeed, in echelon order each residual after orthogonalization against rows of smaller degree retains its leading coefficient and divisibility over the reals. The leading coefficient is an integer multiple of that of the factor. Parseval and Jensen give the norm lower bound $e^H$ on every residual. In particular $D\le C_v(I)/v=o(n)$ and $H=o(1)$. The extreme coefficients are units eventually, since $x\ne0$. A cyclotomic factor would have order at least $n$ and give log determinant at least $(m-D)(\ln2)/3$ by the [cycle bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). Hence the factor defines a nontorsion algebraic unit $\theta$ reducing to $x$.

The rational span of the powers $\theta^i$ for $i\in I$ has dimension at most $D$. In any interval of length $d$ those powers are linearly independent. Partition $[0,n)$ into $\lceil n/d\rceil$ such intervals, allowing a shorter last one. Since $d\le n$, this gives

~~~math
                 D\ge m/\lceil n/d\rceil\gg d .
~~~

Thus $L=d\ln(2n)=o(n)$. We use the [degree estimate of Dobrowolski](https://arxiv.org/pdf/1211.3110#page=2) only to ensure $H\gg(\ln(2n))^{-3}$, so every error $O(n^{19/20})$ above is $o(nH^2)$. Here $d\to\infty$ by finiteness at bounded degree.

Combining (3), (5) and (6) gives, with positive absolute constants,

~~~math
            Z\ge snH+c_3 L-o(nH^2),\qquad
            Z-B\ge c_4 L-o(nH^2).                                    \tag{7}
~~~

## Combining the two savings

Let $P_\phi$ be the pressure on the character torus of $\mathbb Z[\theta]$ and $I_\phi=\sup_{z\ge0}(sz-P_\phi(z))$. By the [single-prime estimate (4)–(5)](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count),

~~~math
        B=nI_\phi+O(L),\qquad
        J=n(sH-I_\phi)\gg nH^2.                                      \tag{8}
~~~

For $L$ below a sufficiently small constant times $nH$ this is exactly the estimate cited, which uses only the lift and this size condition. Otherwise the same error follows from $I_\phi\le sH$ and $B\le nH+O(L)$ by a near-zero box on the entire word. Rounding is valid since $nH+L=o(n)$.

Thus the first inequality of (7) gives $Z-B\ge J-O(L)-o(nH^2)$, and the second gives a positive multiple of $L$ up to the smaller error. Taking a sufficiently small fixed weight on the first of these two bounds and the remaining weight on the second gives

~~~math
                 Z-B\gg J+L\gg nH^2+L\gg B^2/n .                    \tag{9}
~~~

The last comparison uses $B\ll nH+L$ and $L=o(n)$. This proves (1). Indeed if no uniform constants existed, we could find $n\to\infty$, $B/n\to0$ and $Z<B+o(B^2/n)$, forcing $Z=o(n)$ and contradicting (9). The quantity $B$ is positive for large $n$, since the uniform mean of $S$ is $n/p^2<sn$.

## Passing every binary test simultaneously

Write $\mathcal W_{\rm all}$ for the set where $S(uf_\epsilon(x))\ge sn$ for every word, and $Z_{\rm all}=\ln(p/|\mathcal W_{\rm all}|)$. For the lift obtained when $Z=o(n)$ we have

~~~math
             Z\le Z_{\rm all}\le snH+O(L)+o(nH^2).                    \tag{10}
~~~

We give the details because passing one averaged test need not imply passing any prescribed fraction of the separate tests for an individual starting point.

First, for Haar $Y$ on the character torus and any $N\asymp n$, we claim

~~~math
   \Pr\left(\sum_{i\lt N}\phi(Y(\theta^i))<-n^{9/10}\right)
                       \le \exp(-c_5 n^{4/5}H/(\ln(2n))^2).           \tag{11}
~~~

There is a set $J_0\subseteq[0,N)$ with $|J_0|\gg NH/(\ln(2n))^2$ on which all binary readings at $\theta$ are distinct. Indeed the [logarithmic alphabet estimate](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) with scale $e^H$ and the echelon determinant bound give at least $e^{NH}$ readings on digits $0,\ldots,O(\ln(2n))$. Each is a sum of $O(\ln(2n))$ binary readings. A maximal selection with distinct binary readings represents every other power as a signed sum of the selected ones by maximality. Hence the full binary support is at most $(2N+1)^{|J_0|}$, proving the size bound.

On any translate of any subset of $J_0$ the log moment at $|\lambda|\le1/2$ of the sum of $\phi$ is at most the number of sites times $\lambda^2$. Use Jensen over the positive cosine weights. For each harmonic apply $e^a\le(1+a)e^{a^2}$ at $|a|\le1/2$, then expand the product. Each nonconstant term integrates to zero by distinctness of the binary readings and torsion-freeness in characteristic zero. Intersect the at most $2N$ relevant translates with $[0,N)$. Each site occurs $|J_0|$ times, so Hölder gives a log moment bound $2N^2\lambda^2/|J_0|$ for the entire interval whenever $2N|\lambda|/|J_0|\le1/2$. Optimizing the negative tilt proves (11).

For each word $f=f_\epsilon$ with $f(\theta)\ne0$, the character $Y$ precomposed with multiplication by $f(\theta)$ is still Haar, since this multiplication on the order has full rank. Thus (11) controls all such words simultaneously with probability $1-o(1)$ by a union bound, since $2^r=\exp(O(n^{2/3}))$ and $H\gg(\ln(2n))^{-3}$. A zero reading at the unit contributes only ones.

Suppose first $L\le c_6 nH$ with $c_6$ sufficiently small. Put $G=\lceil20L/H\rceil$ and

~~~math
                M=\lceil sn+C_7(G+r+n^{9/10})\rceil
~~~

with $C_7$ a sufficiently large absolute constant, so $n-M\asymp n$. For a word of $n+r$ positions take independent Haar pieces of lengths $M$ and $n+r-M$. On the first require the [near-zero embedding box](energy-at-a-prescribed-band-at-every-prime.md#a-translate-of-a-small-box-inside-the-band) of half-widths $1/(100n^3d\max(1,|\sigma\theta|^M))$. Its negative log probability is at most $MH+O(L)$. On the second use the simultaneous estimate for the $n-M$ starts there.

By the [two-piece coupling and rounding](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error), all individual phase errors outside the $G$ sites immediately before the join are $O(d n^{-5})$. Any binary reading starting at least $G+r$ sites before the join therefore contributes $1-O(n^{-2})$, and on the second piece the total perturbation for any word is $O(nrd n^{-5})$. Charging at most $G+r$ starts trivially, every word passes by the choice of $M$. Thus $Z_{\rm all}\le snH+O(L+Hn^{9/10})$. If $L>c_6 nH$ simply use the box on all $n+r$ positions, costing $O(L)$. This proves (10).

Combining the bounds yields the more precise comparison

~~~math
       \boxed{\quad Z-B\asymp Z_{\rm all}-B
                           \asymp d\ln(2n)+n(sH-I_\phi).\quad}        \tag{12}
~~~

In particular a fixed fraction is already saved whenever $d\ln(2n)$ is at least a fixed positive fraction of $Z$. The possible obstruction must have $d\ln(2n)=o(nH)$. In that regime $B\sim snH$ by the [critical pressure estimate](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count). Even insisting on every binary test then gives $Z_{\rm all}\sim B$.

## Why either fixed gain would suffice

Under uniform exponential growth the [dissociated cosine bound](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#a-test-using-two-fixed-bands) and truncation of the positive cosine series of $\phi$ give $B\gg n$, so a sufficiently small cutoff on $B/n$ works.

If uniform growth fails, take [nontorsion units of log measure tending to zero with arbitrarily large reducing primes](one-return-probability-determines-the-scale-of-every-band-energy.md#a-finite-statement) of order greater than $p^{1/3}$. Choose $n$ sufficiently large at each unit that $L=o(nH^2)$ along the sequence. Equations (8) and the upper bound proof of (10) apply directly to these units, since they use only the lift and size conditions. We get $B\sim snH$ and $Z\le Z_{\rm all}\le snH+o(nH)$. This defeats every fixed positive proportional gain. Conversely either fixed gain therefore suffices, even when tested only at these large orders.

The quadratic gain (1) uses the binary average alone. A proof that its exponent can be taken independent of $B/n$ is still missing.

## Recovering the gain from a single eigenvalue

In the range of the [first prefix](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-the-prefix-gives-enough-precision) alone, $\ln(p/V_1)=o(n)$, write $\lambda$ for the largest eigenvalue of the matrix with entries $\mathbf1_{\mathcal C}(u-v)$ indexed by $u,v\in\mathcal C$. Then

~~~math
 \boxed{\displaystyle
       Z_{\rm all}-B=Z-B+o(B^2/n),\qquad
       Z-B\asymp\ln(|\mathcal C|/\lambda).
 }                                                                    \tag{13}
~~~

Indeed the prefix supplies a unit with $H=o(1)$ and $d\ll n^{1/3}$. Apply (10) directly to that unit, giving $Z=o(n)$. We can use this same unit in (6). To see this, take the minimizing lattice $M$ on $I$ at $v$. In its span the dual minimum is at least $e^{-v}$ by the minimizer property used in (2). Hence the [covering estimate](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error) gives covering radius $O(n e^v)$. The lattice is spanned over the rationals by rows of length $O(n e^v)$, by taking a point just beyond the covering radius in a direction perpendicular to the span so far and rounding it to the lattice. For each such row the absolute norm of its reading at the prefix unit is at most $(O(n^2e^v))^d e^{nH}<p$. Vanishing modulo $p$ forces vanishing at this unit. Thus every row of $M$ is divisible by the prefix polynomial as required.

Now $L=o(nH^2)$. The first bound of (7) and (10) put both costs within $o(nH^2)$ of $snH$. Equations (8) and (12), together with the [pressure and graph comparison](a-pressure-lower-bound-for-the-cost-of-a-shifted-difference.md#one-scale-for-the-gain), prove (13). Thus to the accuracy of the proved gain one can pass between an average over binary words and a simultaneous constraint on every word. The spectral comparison is up to absolute factors.

## A comparison involving only two word lengths and additive quadruples

We can dispense with the prefix in a comparison up to constant factors by adding one shorter binary average. Put $r'=\lceil n^{1/20}\rceil$ and let $Z'$ be the cost defined exactly as $Z$ but using $r'$ binary digits. Keep all $n$ sites in $S$ in both definitions. Let $C=|\mathcal C|$ and write

~~~math
 \mathcal E=\#\{(u,v,w,y)\in\mathcal C^4:u+v=w+y\},\qquad
 R=\ln(C^3/\mathcal E),\qquad P=(Z-Z')_+ .
~~~

For every sufficiently large prime of the stated kind with $Z/n$ sufficiently small,

~~~math
 \boxed{\displaystyle
      B^2/n\ll Z-B\asymp R+P\asymp\ln(C/\lambda)+P .}                \tag{14}
~~~

There are no lift parameters in this comparison. In particular the missing fixed saving can be tested by the single inequality $R+P\ge\eta B$ for some absolute $\eta>0$ at sufficiently small $Z/n$. For necessity use uniform growth, which forces $B\gg n$, and take the cutoff small. For sufficiency, a sequence defeating the fixed gain has $Z\sim B=o(n)$ and would contradict (14) together with this inequality.

To prove (14) work as in (7) along $Z=o(n)$. First,

~~~math
          c_8 L-o(nH^2)\le Z-Z'\le O(L)+o(nH^2).                      \tag{15}
~~~

For the lower bound keep the set $I$ used in (3), and enlarge it in $[0,n)$ by $\lceil n^{19/20}\rceil$ adjacent sites. The number of components does not increase, so the enlarged set $I'$ contains at least $sn+\tfrac12n^{19/20}$ starts of entire length-$`r'`$ windows. Indeed $O(r+(n/r)r')$ sites suffice to account for the initial shortage and incomplete windows. This enlargement costs at most $O(n^{19/20}\ln n)$ at $\ln U$, by padding the old lattice with zeros. Under the normalized Gaussian weight on $I'$ at $U=n^{1/10}$ each such reading has expected distance $O(\sqrt{r'}/U)$ from zero by the [Gaussian projection estimate (7)](the-lattice-cost-of-a-binary-subset-sum-average.md#controlling-entire-binary-readings-with-one-gaussian). All other readings have nonnegative expected score by Fourier positivity. Since $\sqrt{r'}/U=o(n^{-1/20})$, the short binary average reaches the cutoff with weighted probability $\gg n^{-1/20}$. The lower Gaussian mass estimate and the supremum bound from (4) now give $Z'\le C_{\ln U}(I)+o(nH^2)$. Subtract this from (3) and use $D\gg d$.

For the upper bound in (15), repeat (2)–(3) for $r'$ with $T'=n^{1/100}$ and $v'=(\ln n)/200$. The Gaussian splitting works since $T'/\ln(8n)\gg e^{v'}$. The error is now $O((T')^2(n/r')\ln(2n))=o(nH^2)$. The selected sites lie in $[0,n)$ and number $sn-O(r')$. Their minimizing lattice at $v'$ lies in the full minimizing lattice on $[0,n)$ at $v$, by nesting in both the positions and the parameter. Hence all its rows are divisible by the very same factor used in (6), giving $Z'\ge snH-o(nH^2)$ since $v'\ge H$. Apply (10) to $Z$ to conclude (15).

We next claim

~~~math
             J\ll R+L,\qquad R\le4\ln(C/\lambda)\ll J+L .            \tag{16}
~~~

For the first assertion use the [posterior estimate through (10)](a-pressure-lower-bound-for-the-cost-of-a-shifted-difference.md#extracting-a-set-and-estimating-its-phases) with $D_0=1+R+L$. We detail why its input estimates apply here. We have $B=nI_\phi+O(L)$ by (8) and the maximizing tilt is asymptotic to $H$. The grid rounding error through $n$ sites is smaller than every inverse power of $n$ since $nH+L=o(n)$. Thus the comparisons for the constant and variable tilts in that estimate hold, including the upper cutoff $O(H\ln(2n))$ on the variable tilts. Its entropy and pressure inequalities through (10) give $J\ll1+R+L$, without needing to absorb $L$.

For the second assertion let $T_3$ be the sum of the entries of the adjacency matrix. Then $\lambda^2\le T_3\le\sqrt{C\mathcal E}$ by the second trace and Cauchy–Schwarz. To bound the graph cost above, take two independent copies of the construction of (10) and require both starts and their difference to pass the original test. A difference of two independent Haar suffixes is Haar. Thus by (11) and a union bound all three suffix tests pass the lower cutoff there with probability $1-o(1)$. On the two near-zero initial boxes their difference also has uniformly small phases, with at most twice the previous error. The join and grid errors add. As before one can instead use two full boxes if $L>c_6 nH$. This gives

~~~math
              -\ln(T_3/p^2)\le 2snH+O(L)+o(nH^2).
~~~

The constant-vector bound $\lambda\ge T_3/C$ and (8) give $\ln(C/\lambda)\le\ln(C^2/T_3)\ll J+L$. This proves (16).

By (15), $L\ll P+o(nH^2)$, while $P\ll L+o(nH^2)$. Combine with (16) and absorb the little-oh terms using $J\gg nH^2$. Thus $R+P$ and $\ln(C/\lambda)+P$ both have order $J+L$. This proves (14) by (9) and (12).
