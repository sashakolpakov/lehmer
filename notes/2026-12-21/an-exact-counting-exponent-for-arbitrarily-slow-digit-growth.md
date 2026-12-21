# An exact counting exponent for arbitrarily slow digit growth

## A finite problem about a box with unique readings

For an integer $m\ge1$, a prime $p$, a nonzero $x$ modulo $p$, and an integer $b\ge2$, put

~~~math
      A_b=\left\{\sum_{i=0}^{m-1}a_i x^i:
                              a_i\in\{0,\ldots,b-1\}\right\}
                 \subseteq \mathbb Z/p\mathbb Z .
~~~

Equivalently $A_b$ is the sum of $b-1$ copies of the ordinary binary subset sums of the $m$ powers. At digit size $B=2^k$, $k\ge1$, use only inputs satisfying

~~~math
             \mathop{\mathrm{ord}}_p(x)\ge \max(3,m^3),\qquad
             |A_{4B^2}|=(4B^2)^m.                                    \tag{1}
~~~

Thus the larger digit box has unique readings. Define

~~~math
       D=A_B-A_B,\qquad W_r=\bigcap_{j=0}^r x^{-j}D .
~~~

The question is how many residues can stay in the smaller signed box under repeated multiplication by $x$.

**Uniform bound.** Write $`H_*`$ for the infimum of the natural logarithms of Mahler measures of nontorsion algebraic units. For an absolute $K$ and every input (1), at all integer times $r\ge0$,

~~~math
       \boxed{\displaystyle
       |W_r|\ \le\ K^m\max\{1,B^m e^{-rH_*}\}.}                       \tag{2}
~~~

There is no restriction on the size of the prime beyond (1). In particular the error in the logarithm is $O(m)$ even if $k$ grows arbitrarily slowly compared with $m$.

**Exact exponent.** For each $n$ take the finite list of primes of bit length $n^4$, $1\le m\le n$, and all $x$ of order at least $n^3$ obeying (1). Let $1\le k=k(n)\le n$ be any integers tending to infinity. For each real $c\ge0$,

~~~math
   \boxed{\displaystyle
     \lim_{n\to\infty}
       \frac{\log_2\max |W_{\lceil cnk\rceil}|}{nk}
             =\left(1-\frac{cH_*}{\ln2}\right)_+.}                   \tag{3}
~~~

Give an empty maximum value one. The same limit holds with $m$ restricted to $n-\lfloor\sqrt n\rfloor\le m\le n$. In particular at $c=1$ a single fixed saving from exponent one for arbitrarily large $n$ suffices for the original [exponential binary growth problem](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts).

**A boundedness criterion.** For each positive integer $c$ the following two statements are equivalent.

* $`H_*\ge(\ln 2)/c`$.
* There is a finite constant $K'$ such that at **all** $m,k,p,x$ satisfying (1),

~~~math
                     |W_{cmk}|\le (K')^m .                          \tag{4}
~~~

One can use the same absolute $K$ from (2) when this holds. If it fails, a **fixed dimension** $m$ gives exponential growth in $k$ of $|W_{cmk}|$ for suitable primes and multipliers. Thus a bound independent of the digit size in (4) for some integer $c$ would suffice. No such $c$ is proved here.

## A unique rational transition

Write words as polynomials of degree below $m$. A residue in $W_r$ gives unique words $g_j$ with coefficients of absolute value below $B$ representing its successive readings. Every move gives a polynomial

~~~math
                      Xg_j-g_{j+1}
~~~

of degree at most $m$ vanishing at $x$. The leading coefficient at degree $m$ has magnitude below $B$ and all other coefficients have magnitude below $2B$. If the degree is below $m$ the polynomial must be zero by (1). For any two moves eliminate the degree $m$ term by cross multiplication. The result has coefficients of magnitude below $4B^2$, so is zero as well. This holds across all starting residues.

We may assume $r\ge2m$ and $`W_r\ne\{0\}`$. Some move must then have a nonzero polynomial, since literal multiplication by $X$ cannot keep a nonzero word below degree $m$ for $m$ steps. All move polynomials are rational multiples of one primitive integral $Q$ of degree $m$. The content of the original nonzero polynomial was smaller than $p$ by (1), so $Q(x)=0$ modulo $p$. Its constant term is nonzero, since otherwise division by $X$ gives a forbidden short relation. Let $T$ be multiplication by $X$ on the rational space $\mathbb Q[X]/(Q)$ in the power basis. We have

~~~math
                   g_j=T^j g_0\in\mathbb Z^m ,
                       \qquad \|g_j\|_2\le B\sqrt m .                 \tag{5}
~~~

This deduction uses only consecutive moves, even for arbitrarily long runs.

Any irreducible primitive factor $P$ of $Q$ vanishing at $x$ has nonzero nontorsion roots. Indeed a cyclotomic index divisible by $p$ has totient at least $p-1>m$. Otherwise the index must equal the order of $x$. For $m\ge3$ the elementary bound $\varphi(t)\ge\sqrt{t/2}$ gives $\varphi(t)>m$ at $t\ge m^3$ (check the prime powers and multiply). For $m=1,2$ use that the only indices of totient at most two are $1,2,3,4,6$. The order bound excludes the relevant indices in each case.

## Counting by shortening two time intervals

Put $\ell=r-2m$ and $N=2m+1$. For $h=N,N-1,\ldots,m$ use the full lattice and Euclidean metric

~~~math
 \begin{aligned}
   L_h&=\{z\in\mathbb Z^m:T^j z,T^{\ell+j}z\in\mathbb Z^m
                                                \text{ for }0\le j\lt h\},
   \\ |z|_h^2&=\frac{1}{16 N B^2}
       \sum_{0\le j\lt h}\big(\|T^j z\|_2^2+\|T^{\ell+j}z\|_2^2\big).
 \end{aligned}                                                       \tag{6}
~~~

Full rank follows by clearing finitely many denominators. All starting words in (5) belong to $L_N$ with $`|z|_N^2\le m/8`$. Both the identity and $T$ send $L_h$ to $L_{h-1}$ contractively. Keeping the normalization fixed during shortening is important.

For each metric choose a sublattice $J_h$ of minimum covolume in its own span, of greatest possible rank among minimizers. Include the zero lattice with determinant one. Minima exist by discreteness of exterior powers and the sublattices are saturated. Write $\delta_h$ for the minimum. We have

~~~math
      J_h+T J_h\subseteq J_{h-1},\qquad \delta_h\ge\delta_{h-1}.
~~~

Indeed the projection of $L_{h-1}$ off $J_{h-1}$ has every nonzero sublattice of determinant strictly greater than one, by lifting it and adjoining $J_{h-1}$. Every orthogonal quotient of $J_h$ by a primitive sublattice has determinant at most one by testing the kernel. Project the image of a contraction off $J_{h-1}$. It factors through such a quotient by its kernel, so its image must be zero. The inequality for minima follows by the identity contraction.

There are $m+1$ transitions and only $m+1$ possible ranks. At a transition $h\to h-1$ with equal ranks, the common rational span $U$ is $T$-invariant. In particular it contains $J_N$. This uses the [invariant sublattice argument](a-lower-bound-for-sums-of-shifted-full-orbits.md#a-minimizing-sublattice-becomes-an-ideal) with time intervals in place of word lengths.

Here are the precise counting costs. A lattice is weakly stable if every sublattice has covolume at least one. By [Letwin, Reis and Rothvoss, Corollary 4.4, (4.6)](https://arxiv.org/pdf/2610.29238#page=19), the sum of $e^{-\pi|z|^2}$ over any weakly stable lattice in dimension $s$ is at most

~~~math
             (1-e^{-1/(2e)})^{-s}\le 7^s .
~~~

The projection of $L_N$ off $J_N$ and the dual of $J_N$ within its span are weakly stable. For the dual this follows by dualizing the orthogonal quotients just considered. Poisson summation bounds the Gaussian sum on every translate of $J_N$ in its span by $`7^{\mathop{\mathrm{rank}}J_N}/\delta_N`$. Sum over the projection and use the radius in (6). We obtain

~~~math
              |W_r|\le (7e^{\pi/8})^m/\delta_N .                     \tag{7}
~~~

If integer points of $U$ read zero modulo $p$, distinct residues give distinct points in the projection alone, so we can omit $1/\delta_N$ in (7).

## Paying for every expanding root and for denominators

The invariant rational space $U$ is an ideal in $\mathbb Q[X]/(Q)$, hence consists of multiples of a primitive divisor $F$ of $Q$. Its dimension is $s=m-\deg F$. The lattice $U_{\mathbb Z}=U\cap\mathbb Z^m$ consists of the integral multiples of $F$ of degree below $m$, by Gauss's lemma. If $F(x)=0$ we are done by the projection estimate. Otherwise $R=Q/F$ has a factor vanishing at $x$, so $`H_R=\ln M(R)\ge H_*`$. Here nonunits have log measure at least $\ln2$, and $`H_*<\ln2`$ by the golden ratio. Choose the sign of $R$ so that its leading coefficient $a$ is positive.

The characteristic polynomial on $U$ is $R/a$ by identifying $U$ with $\mathbb Q[X]/(R)$ via multiplication by $F$. Let $\lambda_i$ be its roots with multiplicity. The index satisfies

~~~math
                      [U_{\mathbb Z}:J_h]\ge a^{\ell+h-1} .                \tag{8}
~~~

In a basis of $U_{\mathbb Z}$ let $C$ have as columns a basis of $J_h$. Put $t=\ell+h-1$ and let $M$ represent $T^t|_U$. Both $C$ and $MC$ are integral by (6). Thus $\det(C)\det(YI-M)$ has integer coefficients. The polynomial

~~~math
        \mathop{\mathrm{Res}}_X(R(X),Y-X^t)
               = a^t\prod_i (Y-\lambda_i^t)
~~~

is primitive in $Y$. Indeed the same resultant up to sign is the product of $R$ evaluated at all $t$ roots of $X^t-Y$, with multiplicity. Modulo any prime, each of those roots is transcendental over the finite field, and $R$ remains a nonzero polynomial, so the product is nonzero. This proves (8).

To bound the metric volume on $U$, triangularize $T|_U$ in a complex orthonormal basis for the original coefficient norm. The stacked matrix in (6) has triangular blocks. For column $i$ the entries in row $i$ of the different blocks are unchanged by projection off the preceding columns. Consequently the volume multiplier is at least

~~~math
    \prod_{i=1}^s
      \left(\frac{\sum_{j\lt h}|\lambda_i|^{2j}(1+|\lambda_i|^{2\ell})}
                         {16 NB^2}\right)^{1/2}
            \ge (8B)^{-s}\exp\big(\ell(H_R-\ln a)\big)
                                     a^{-(h-1)/2}.
~~~

Indeed $h\ge m+1>N/2$, and the arithmetic-geometric mean inequality gives $\sum_{j<h}|\lambda_i|^{2j}\ge h|\lambda_i|^{h-1}$. The product of the moduli is $|R(0)|/a\ge 1/a$. Thus (8) pays for the possible contraction from averaging the early powers as well as the leading coefficient in the height.

The original covolume of $U_{\mathbb Z}$ is at least one since its basis has integer coordinates. Combining the estimates gives

~~~math
                 \delta_N\ge\delta_h\ge(8B)^{-s}\exp(\ell H_R).
~~~

Apply (7), use $s\le m$ and $`(r-2m)H_R\ge rH_*-2m\ln2`$. Together with the projection case this proves (2) with $K=512$. For $r<2m$ use $|W_r|\le(2B)^m$ directly.

## Lower bounds and the fixed dimension alternative

Fix a nontorsion unit $\beta$ with $\ln M(\beta)<0.35$. Such units suffice to approach $`H_*`$ by the real root of $X^3-X-1$. The [minimum absolute height construction](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#why-factorial-widths-suffice) supplies a fixed unit $\theta$ of degree $e$ and log measure $H\le\ln M(\beta)$ with the following property. For each positive $q$, a root $\alpha$ of $\alpha^q=\theta$ has degree $m=qe$ and log measure $H$.

For $m\le n$ and $k\le n$, choose a prime of bit length $n^4$ and reduction $x$ of $\alpha$ by the [degree-one prime estimate and order check](a-sharp-threshold-for-two-nonzero-differences-in-one-prime-cycle.md#a-simultaneous-converse). This works uniformly for large $n$ since $m\ln(2m)=o(n^4)$, and gives order at least $n^3$. A nonzero difference $f$ of enlarged words has degree below $m$ and coefficient magnitudes below $4B^2$. Thus

~~~math
          0<|N(f(\alpha))|\le(4mB^2)^m e^{mH}\lt p
~~~

eventually. This proves (1).

Use the [decomposition by indices modulo the root exponent](the-same-residues-at-every-time-through-a-quadratic-length.md#almost-the-full-exponent-with-smaller-digits) with $q$ positions, each now of exactly $e$ digits. For position $i$, $0\le i<q$, choose starting values in $\mathbb Z[\theta]$ whose first $\lfloor(i+r)/q\rfloor$ shifts and initial value all have representatives with $e$ signed digits. The [interpolation box (5) and count (6)](the-same-residues-at-every-time-through-a-quadratic-length.md#a-common-set-of-integral-starting-points) in that fixed degree give at least

~~~math
               \exp(e\ln B-\lfloor(i+r)/q\rfloor H-O_\beta(1))
~~~

such values. The positions rotate together without mixing, and different initial tuples have different readings by (1). Multiplication gives

~~~math
                  \ln|W_r|\ge m\ln B-rH-O_\beta(m)                     \tag{9}
~~~

since the exponents sum to $r$. This lower bound uses no intermediate time outside the required interval.

For (3) take $q=\lfloor n/e\rfloor$. Then $m=n-O_\beta(1)$, so (9) and the zero residue give the lower bound after division by $nk\ln2$ and passage to the infimum. The upper bound follows from (2) with error at most $9/k$ in the normalized base-two logarithm.

For (4) the forward implication is immediate from (2). If $`cH_*<\ln 2`$, fix $\beta$ so that $cH<\ln2$ and take $q=1$, $m=e$, $n=k$. Then at every sufficiently large $k$,

~~~math
                \ln |W_{cmk}|\ge mk(\ln2-cH)-O_\beta(m).
~~~

Here only the prime and multiplier need vary with the digit size. This proves the opposite implication.

## A generating function with a bounded boundary case

At each $k\ge2$ take just the finite list in (3) with $n=k$. Define the positive integers and series

~~~math
         a_c(k)=\max_{m,p,x}\left\lceil |W_{cmk}|^{1/m}\right\rceil,
            \qquad F_c(z)=\sum_{k\ge2}a_c(k)z^k
~~~

for each positive integer $c$, with empty maximum one. Note that here the time uses the actual dimension $m$ of the word. These coefficients can be computed by integer comparisons alone. Equations (2) and (9), the latter with fixed $m=e$, give

~~~math
        \lim_{k\to\infty}\frac{\ln a_c(k)}{k}=(\ln2-cH_*)_+,
         \qquad \mathop{\mathrm{rad}}(F_c)=\min(1,e^{cH_*}/2).          \tag{10}
~~~

The upper bound uses $\lceil u\rceil\le 2u$ for $u\ge1$. For the lower bound let the fixed seed approach the infimum after taking the limit inferior. The radius formula follows by the root test.

When the radius is one, **every** coefficient is at most $512$, even in the threshold case. When the radius is smaller, every sufficiently late coefficient exceeds $512$, and in fact grows exponentially. Thus for this particular series a bounded Abel mean

~~~math
          \limsup_{t\uparrow1}(1-t)F_c(t)<\infty
~~~

is equivalent to a uniform coefficient bound, with divergence of the nonnegative series interpreted as $+\infty$. This implication uses the arithmetic dichotomy, since bounded Abel means by themselves allow unbounded spikes.

To avoid evaluating a power series beyond its radius, one can instead use the always convergent transform on $0<t<1$,

~~~math
      \lim_{t\uparrow1}(1-t)^2
                 \sum_{k\ge2}(\ln a_c(k))t^k=(\ln2-cH_*)_+ .         \tag{11}
~~~

Indeed subtract the limit in (10) times $k$ from the log coefficient. The finite initial terms vanish after normalization and the tail is bounded by any prescribed multiple of $(1-t)^2\sum k t^k=t$ from a sufficiently late index. Vanishing in (11) for **one** integer $c$ would therefore give (4) and a positive gap. The unproved step is to obtain that vanishing, or equivalently radius one for some $F_c$, by an independent estimate.

## What happens at the boundary for just one series

One can fix $c=1$ throughout and work entirely at $z=1/2$. In fact all the following sums converge unconditionally:

~~~math
          D_j=\sum_{k\ge\max(2,j)}
                       \binom{k}{j}2^{-k}a_1(k),\qquad j\ge0 .
~~~

They are the Taylor coefficients at $t=1$ of $F_1(t/2)$ in the sense of derivatives from below divided by $j!$. They satisfy

~~~math
      \boxed{\displaystyle
        \lim_{j\to\infty}D_j^{1/j}=\frac1{e^{H_*}-1},\qquad
        D_j^{1/j}\ll\left(\frac{\ln j}{\ln\ln j}\right)^3 .}         \tag{12}
~~~

Use the value $+\infty$ if $`H_*=0`$. Thus a bound on $D_j^{1/j}$ by one constant even along an unbounded subsequence would suffice. Finiteness of every individual derivative gives no such bound.

Indeed in the proof of (2) the contributing irreducible factor has degree at most $m\le k$. Using the [degree dependent bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) in place of $`H_*`$ there gives for some absolute $b>0$ and all sufficiently large $k$

~~~math
                2^{-k}a_1(k)\ll
                    \exp\left(-bk(\ln\ln k/\ln k)^3\right).
~~~

For bounded degrees use finiteness at bounded measure, and for nonunits use $\ln 2$. This proves convergence of all the moments.

For $j\le k\le j^2$ the last exponential is at most $u_j^k$ with $u_j=\exp(-b(\ln\ln j/\ln j)^3/8)$. Use

~~~math
             \sum_{k\ge j}\binom{k}{j}u^k
                           =\frac{u^j}{(1-u)^{j+1}}\qquad(0\lt u<1).
~~~

For $k>j^2$ the estimate $\ln\binom{k}{j}\le j\ln k\le\sqrt k\ln k$ leaves a summable tail bounded by a constant times $\sum_{k>j^2}\exp(-\sqrt k)$. This proves the upper estimate in (12).

Finally by (10) the $`k`$th root of $2^{-k}a_1(k)$ tends to $`e^{-H_*}`$. Given $`0<u<e^{-H_*}`$, for every sufficiently large $j$ all terms with $k\ge j$ admit the lower comparison with $u^k$. The identity gives $\liminf D_j^{1/j}\ge u/(1-u)$. When $`H_*>0`$ use the upper comparison with any $`e^{-H_*}<u<1`$ as well. This proves the limit, including divergence in the zero gap case. In particular the entire sequence of roots must diverge if no positive gap exists.
