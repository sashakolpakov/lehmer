# The sharp lower side for all masked differences at full prime width

Use an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$. For a nonnegative vector $\mathbf z$ with $n$ entries let

~~~math
    D(y;\mathbf z)=
       \sum_{\substack{A,B\subseteq[0,n)
                     \\ \sum_{i\in A}x^i-\sum_{i\in B}x^i=y}}
                      \prod_{i\in A\triangle B} z_i .
~~~

Allowing $z_i=0$ includes every mask, since deleting a site forced to agree only changes both counts by the same factor. Define

~~~math
      R(z)=\sup_{\substack{0\le z_i\le z\\ y\ne0}}
                              \frac{D(y;\mathbf z)}{D(0;\mathbf z)} .
~~~

Write $h_n$ for the minimum log measure among nontorsion algebraic units of degree at most $n$.

## The inverse bound at full width

Fix $\epsilon>0$. Along **any** sequence with $z\to0$ and $R(z)\ge\epsilon$ there is a nontorsion algebraic unit reducing to $x$ whose degree $d$ and log measure $H$ satisfy

~~~math
           \boxed{\displaystyle
              H\le(1+o(1))z,\qquad
              d\ll_\epsilon n z^{4/3}(\ln(1/z))^{1/3} .}              \tag{1}
~~~

The bit length is exactly the word length. No early relation, restriction to a subsequence of primes, or lower bound on the relative size of the mask is needed.

Consequently for any fixed $\delta>0$, uniformly at all eligible inputs,

~~~math
       z\to0,\quad z\le(1-\delta)h_n
            \quad\Longrightarrow\quad R(z)=o(1).                     \tag{2}
~~~

In particular, for some absolute $c>0$ the [first crossing of the subset counts](the-first-large-coefficient-among-all-masked-binary-differences.md#a-test-with-ordinary-subsets) satisfies

~~~math
            \tau_n\ge c\left(\frac{\ln\ln n}{\ln n}\right)^3           \tag{3}
~~~

for all sufficiently large $n$. Thus the [integer test](the-first-large-coefficient-among-all-masked-binary-differences.md#a-single-integer-weight) holds simultaneously for all integers $k\ge C(\ln n/\ln\ln n)^3$ with a sufficiently large absolute $C$. A single $k$ independent of $n$ remains open.

## Selecting one unit

Let $r$ be the maximal number of positions with distinct binary sums. The [translated dissociated set estimate and comparison (5)](the-first-large-coefficient-among-all-masked-binary-differences.md#the-finite-two-sided-bound) give $R(z)\ll zn/r$ for $z\le1/2$. Hence $r/n\ll_\epsilon z$. In particular $n\to\infty$. Write $S$ for the log size of the entire binary support. By retaining lexicographically first words and applying the [shattering bound](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth),

~~~math
                S\le r\ln(en/r)\ll_\epsilon nz\ln(1/z).               \tag{4}
~~~

Put $\Lambda_m$ equal to the integer relation lattice on the first $m$ powers modulo $p$, and

~~~math
  B_m(t)=\min_{M\subseteq\Lambda_m}
       \big((m-\mathop{\rm rank}M)t+\ln\det M\big),\qquad
            b=B_n(\ln\sqrt2)/n,\qquad T=\frac{\ln(1/b)}{256 b}.
~~~

Covolumes are taken in the real span. By the [binary comparison and common lift (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) we have $0<b\le48 S/n=o(1)$ and there is one nontorsion unit $\alpha$ reducing to $x$, with

~~~math
              H\le b,\qquad d\ll n b^{5/4}(\ln(1/b))^{-3/4}.
~~~

In particular $d/n\ll b$. The [degree-uniform fourth root estimate (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) applied at this unit, followed by the binary comparison and common lift, gives

~~~math
    \left(\frac dn\ln\frac nd\right)^{3/4}
                  \ll A_n(\alpha)/n\le 2 B_n(\alpha,\ln\sqrt2)/n=2b,
~~~

where $A_n(\alpha)$ is minus the log largest atom for independent fair bits. Hence $d\ll nb^{4/3}/\ln(1/b)$, proving the degree assertion of (1) using (4).

Moreover at $m=3n$ **every minimizer at $T$** is also a relation lattice at $\alpha$, since $3n\le\lfloor n/(256b)\rfloor$ eventually. Notice that $T\gg_\epsilon 1/z$. It is important that the auxiliary word can be longer than the original bit length.

## Counting all possible algebraic readings of a modular return

Choose a minimizer $M$ at $(m,T)$ as above. Write $V$ for its real span, $\pi$ for orthogonal projection off $V$ and $J=\pi\Lambda_m$. Every rank-$`l`$ sublattice of $J$ has covolume at least $\exp(Tl)$ by lifting its basis to $\Lambda_m$ and adjoining it to $M$. Also $M=V\cap\Lambda_m$ by minimality. Thus two modular returns in the same projected class have equal readings at $\alpha$.

Take $K=\lceil T\rceil$. All returns with integer digits of absolute value at most $K$ have projected norm at most $K\sqrt m$. The [stable Gaussian bound (4)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) applied to $e^{-T}J$ with parameter $e^{-T/4}$ gives

~~~math
 \begin{aligned}
   \ln\#\{v\in J:\|v\|_2\le K\sqrt m\}
      &\le\pi m K^2 e^{-3T/2}-m\ln(1-\exp(-e^{T/2}/(2e)))
      \\ &\ll m e^{-T}.
 \end{aligned}                                                       \tag{5}
~~~

This estimates the logarithm of the number of possible algebraic readings even when the individual modular returns are too long for a resultant bound.

## The pressure comparison at the selected unit

Write $P_m(t)$ for the log mean of $\exp(t\sum_{i<m}\cos(2\pi ax^i/p))$ over uniform $a$ modulo $p$. Let $P_m^\alpha(t)$ use the real parts of a Haar character on the first $m$ powers of $\alpha$ instead. For $0\le t\le1/2$,

~~~math
              0\le P_m(t)-P_m^\alpha(t)\ll m e^{-T}.                   \tag{6}
~~~

The lower bound follows by nonnegative Fourier expansion since every algebraic return is a modular return. For the upper bound replace each factor $e^{t\cos\theta}$ by

~~~math
                    \sum_{j=0}^K (t\cos\theta)^j/j!.
~~~

The relative error is at most $`e\,2^{-K-1}/(K+1)!=O(e^{-2T})`$, so these polynomials are positive for large $T$. Their Fourier coefficients are nonnegative and supported on the integers from $-K$ through $K$. The modular mean of the product sums the resulting weights of modular returns. Group them by their algebraic reading at $\alpha$. The weight of each group is at most the corresponding Fourier coefficient of the algebraic product, which is at most the constant coefficient since the product is nonnegative. By (5) the ratio of the two truncated means is at most $\exp(O(m e^{-T}))$. Restoring the two products costs $O(m e^{-2T})$ in the logs. This proves (6).

Suppose $H\ge(1+\eta)z$ along a subsequence for some fixed $\eta>0$. Since $H\le b\to0$, the [limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $P_m^\alpha(H)=o(mH)$ by supermultiplicativity at each unit. Since $T\gg_\epsilon 1/z$, (6) gives $P_m(H)=o(mH)$ as well. But the [comparison for all masks (5)](the-first-large-coefficient-among-all-masked-binary-differences.md#comparing-all-signed-differences-to-one-positive-exponential) gives, for every $v>0$,

~~~math
     R(z)\le\frac{P_{3n}(a(z)+v)}{2nv},\qquad
       a(z)=-2\ln\left(1-\frac{z}{1+\sqrt{1-z^2}}\right)=z+O(z^2).
~~~

Take $v=(H-a(z))/2\gg_\eta H$. The log mean is nondecreasing for nonnegative arguments by convexity and its derivative at zero. It follows that $R(z)=o(1)$, a contradiction. This proves (1).

Now $d\le n$ eventually, so $h_n\le H$ proves (2) by contradiction. The [angular energy bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $H^{-1/3}\ln(1/H)\ll\ln n$ along any sequence in (1). By monotonicity for small $H$ this forces $H\gg(\ln\ln n/\ln n)^3$. Apply (1) at $z=\tau_n$ with $\epsilon=1/2$ on any sequence where $\tau_n$ tends to zero to obtain (3). Choosing $C>1/c$ then puts $1/k$ strictly below the first crossing, as claimed.
