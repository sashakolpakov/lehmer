# The least rational denominator for counts of ordinary sumsets

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, let $u$ count its conjugates on the unit circle, and put $M=M(\alpha)$ and $h=[\mathbb Q(M):\mathbb Q]$. Let $A_n$ be the ordinary subset sums of the first $n$ powers of $\alpha$. Set $W_n=|nA_n|$ for $n\ge1$, where $nA_n$ is the sum of $n$ copies of this same set, and set $W_0=1$. Thus $W_n$ counts distinct words with digits $0,\ldots,n$ on the original $n$ positions.

Among all rational series over $\mathbb Q$ with nonnegative integer coefficients $c_n$ for which $c_n/W_n$ stays between two strictly positive constants at large widths, the **least reduced denominator degree** is exactly

~~~math
                    (d+u+1)\,[\mathbb Q(M):\mathbb Q].                  \tag{1}
~~~

No algebraicity assumption on the generating function of $W_n$ is required. More generally, if we allow an additional factor $n^b$ in either direction, for a fixed real $b\ge0$, the minimum becomes

~~~math
                 h\max\{1,\ 1+\lceil d+u-b\rceil\}.                    \tag{2}
~~~

In particular, a construction of comparable rational counts with denominator degree at most $Cd$ gives a uniform lower bound $\ln M\ge(\ln2)/(4C)$ on its entire range. On any range with $M<2$ there are only finitely many candidate values of $M$ under that condition. This criterion concerns the complexity of approximating a positive count on the original positions. Constructing approximations of this degree throughout the small-measure range remains open.

## The growth of the counted sets

For each fixed source one has

~~~math
                         W_n\asymp_\alpha n^{d+u}M^n .                  \tag{3}
~~~

Here are details of the factor $n^d$ from the growing digit alphabet. Let $V_n$ be the centered zonotope with generators the vectors of the first $n$ powers in the real Minkowski embedding of $O=\mathbb Z[\alpha]$, each generator having coefficient between $-1$ and $1$. For $n\ge d$ these generators contain an integral basis of $O$. The fixed-source volume estimate gives $\mathrm{vol}(V_n)\asymp_\alpha n^u M^n$. For its lower bound, the sum of squared maximal minors of the power columns is $\asymp_\alpha n^u M^{2n}$, and each minor is $O_\alpha(M^n)$. The sum of their absolute values therefore gives the asserted volume lower bound. The upper bound follows from the product of coordinate boxes, using geometric sums at off-circle places and length $O(n)$ at circle places. [Power-basis volume and proof of the minor estimates](../2026-12-09/when-one-binary-lane-fills-a-positive-fraction-of-its-embedding-box.md#a-bounded-digit-box-on-the-same-consecutive-positions)

For even digit cap $2K$, translating the digits by $K$ gives the signed cap $K$. Let $P$ be the monic minimal polynomial and $`B=\|P\|_1/2`$. Every point of $O$ in $(K-B)V_n$ has a digit representation with this cap. Indeed subtract its integral power-basis representative from a real word of cap $K-B$ representing it in the full embedding. The difference polynomial is divisible by $P$ over the reals. Rounding the coefficients of the quotient to integers changes the product with $P$ by at most $B$ per coefficient. The reconstructed word is integral, represents the same point, and has width at most $n$. Conversely every signed word represents an order point in $K V_n$.

The centered fundamental cell of the initial power basis lies in $V_n$. Translating that cell around the order points bounds their number in $tV_n$ between $(t-1)^d$ and $(t+1)^d$ times $\mathrm{vol}(V_n)/\mathrm{covol}(O)$ for $t>1$. For odd digit caps sandwich between the adjacent even caps. Taking the cap equal to $n$ proves (3). All constants here may depend on $\alpha$.

## A necessary pole and a rational function attaining the bound

The positive real number $M$ is an algebraic unit whose other conjugates have modulus strictly smaller than $M$. Indeed it is the product of the $k$ strictly exterior conjugates of $\alpha$, times a rational sign. Any Galois image uses another $k$-element subset. Among all such subsets only the exterior one maximizes absolute product, and the same subset gives exactly $M$, including its sign. Thus $`\mathop{\mathrm{Tr}}_{\mathbb Q(M)/\mathbb Q}(M^n)=M^n(1+o_\alpha(1))`$ and is an integer for every $n$.

Write $v=d+u$. For a rational series satisfying the comparisons in (2) the radius of convergence is $1/M$, by (3). It has a pole at the positive point $R=1/M$. Indeed if the rational function were analytic there, its Taylor expansion about $R$ would converge at $R+\delta$ for some $\delta>0$. The normalized derivatives at $R$ are the limits of the differentiated series from below by positivity. Expanding $(R+\delta)^n$ binomially and interchanging nonnegative sums would then give convergence of the original series at $R+\delta$, contradicting its radius. If $v-b>-1$, summing the coefficient lower bound as $z$ increases to $1/M$ gives growth at least a constant times $(1-Mz)^{-1-v+b}$. This follows already by retaining $n$ between $1/(1-Mz)$ and $2/(1-Mz)$. Its pole order is therefore at least $L=\max(1,1+\lceil v-b\rceil)$, including when $v-b\le-1$ by the positive-axis pole alone. The minimal polynomial $Q$ of $1/M$ divides the reduced denominator to this same multiplicity. This proves the required lower bound $hL$.

Choose $j=L-1$ and use the coefficients

~~~math
       c_n=\binom{n+j}{j}\mathop{\mathrm{Tr}}_{\mathbb Q(M)/\mathbb Q}(M^n).
~~~

They satisfy the two comparisons since $v-b\le j\le v$. Their generating function is the sum of $(1-\sigma(M)z)^{-j-1}$ over the $h$ embeddings. Each term alone supplies the pole at its own reciprocal root, so the reduced denominator is a scalar multiple of $Q^{j+1}$. Changing any finitely many initial terms to nonnegative integers adds a polynomial and preserves that denominator. This proves both (1) and (2).

A bound $\deg(\mathrm{denominator})\le Cd$ in (1) implies $h\le Cd/(d+u+1)<C$. The house of $M$ equals $M$, so Dimitrov's theorem gives $\ln M\ge(\ln2)/(4h)$. For $M<2$ the finite list can also be generated entirely by integer coefficients. The monic degree-$`h`$ polynomial of $M$ has constant term $\pm1$ and its coefficient of $X^{h-i}$ has modulus at most $\binom hi 2^i$, since every root has modulus below two. One can enumerate these polynomials and compare their real roots by exact isolation. For example $C=3$ forces $h\le2$. Degree one cannot give a positive nontorsion unit. A positive real quadratic unit larger than one whose other root has absolute value less than one is at least $(1+\sqrt5)/2$, by its integral trace and norm. The ordinary binary support at every prefix obeys $|A_t|\ge 2\exp((t-1)(1-M^{-2})/2)$, so each fixed $C$ gives a positive ordinary rate. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975) · [Ordinary binary support from the height](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero)

## Algebraic equations and finite prime-field tests

Write $F(z)=\sum_{n\ge0}W_nz^n$. If $F$ itself satisfies $\sum_{i=0}^\ell B_i(z)F(z)^i=0$, with $B_i\in\mathbb Q[z]$ and $B_\ell\ne0$, then $Q^{v+1}\mid B_\ell$. Indeed (3) gives $F(z)\asymp_\alpha(1-Mz)^{-v-1}$ on the real approach. Divide the identity by the highest power to see $|B_\ell(z)|=O_\alpha((1-Mz)^{v+1})$ there. The order of vanishing of a polynomial at $1/M$ is its multiplicity as a root, proving divisibility. Thus a comparable rational series offers the same bound on $h$ as an exact algebraic equation of the given degree in $z$.

A criterion using only finite counts in prime cycles follows. At a prime $p$ put $n_p=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n_p\rfloor$. For $x\in\mathbb F_p^\times$ of order at least $n_p$, form $A_j(x)$ in the prime field and compute $F_{p,x}(z)$ through $z^a$ using the counts $|jA_j(x)|$ modulo $p$. Define $d_{p,x}$ as the least positive degree $e$ of a monic integral polynomial $D$ with constant coefficient $\pm1$, all coefficients bounded by $2^{e+1}$, and $D(x)=0\bmod p$. This finite minimum exists, by $X^{p-1}-1$.

Fix $C>0$, a positive integer function $\ell(e)$, and a rate $\eta>0$. Suppose on a density-one set of primes every sufficiently large eligible input satisfying $|A_a(x)|<e^{\eta a}$ admits a nonzero polynomial identity

~~~math
       \sum_{i=0}^{\ell(d_{p,x})} B_i(z) F_{p,x}(z)^i
                   \equiv0\bmod (p,z^{a+1}),\qquad
                   \deg B_i\le \lfloor C d_{p,x}\rfloor.             \tag{4}
~~~

Then every nontorsion unit has $\ln M\ge\min(\eta,\ln2,(\ln2)/(4C))$. In (4) the coefficient vectors may change freely with the prime. Existence is a finite rank test over $\mathbb F_p$. Establishing (4) for some $C,\ell,\eta$ remains open.

To verify sufficiency take a fixed source with $H=\ln M<\min(\eta,\ln2)$. Its ordinary count satisfies $|A_a|\ll_\alpha a^u M^a<e^{\eta a}$ eventually by the embedding box and disjoint lattice cells. Its minimal polynomial meets the coefficient bound defining $d_{p,x}$ by expanding the roots. On completely splitting primes choose any marked reduction $x$ of $\alpha$. Every lower-degree polynomial in those finite lists has nonzero norm at $\alpha$, so eventually $d_{p,x}=d$. Removing primes with an ineligible reduction leaves positive density, by the norm bound on $\alpha^k-1$ summed through $O(\log p)$. For each $j\le a$ a difference between two cap-$`j`$ words has norm at most $(a^2)^d M^a$ in absolute value. For sufficiently large $p$ this is less than $p$. It follows that $F_{p,x}$ is the reduction of the characteristic-zero truncation at all these primes. [Splitting primes and eligible reductions](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#finite-calculation-at-a-fixed-stride)

Form the rational matrix with columns the coefficient sequences of $z^kF(z)^i$ at the bounded degrees in (4). If it has full column rank then a finite square minor is a nonzero integer. Its reduction stays nonzero at every sufficiently large prime and its rows occur below the increasing truncation length. This contradicts (4) along the positive-density family. Hence an identity holds over $\mathbb Q$, giving $h<C$ and the claimed bound on $H$. The short-width equality transfer for colliding inputs then gives a uniform positive ordinary binary exponent at every sufficiently large eligible prime. [Short-width transfer and the binary bound](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#transfer-and-optimality-in-the-prime-field)

## A rank test allowing multiplicative errors in every count

One can replace (4) by a finite choice of **approximate integer counts**, allowing even a factor growing as a power of the width. Fix $0\le\gamma<1$, $C>0$, and integer functions $K(e),L(e)\ge1$. Use the same slow inputs and write $e=d_{p,x}$. When $a\ge L(e)$, ask for nonnegative integers $c_j$ for $L(e)\le j\le a$ satisfying

~~~math
 \frac{|jA_j(x)|}{K(e)j^{\gamma e}}\ \le\ c_j\ \le
 \ K(e)j^{\gamma e}|jA_j(x)|,\qquad
 \mathop{\mathrm{rank}}_{\mathbb F_p}
       (c_{L(e)+i+k})_{0\le i,k\le\lfloor(a-L(e))/2\rfloor}
                    \le \lfloor Ce\rfloor .                            \tag{5}
~~~

If this holds on all sufficiently large eligible inputs with $|A_a(x)|<\exp(\eta a)$ on a density-one set of primes, every nontorsion unit has

~~~math
          \ln M\ \ge\ \min\{\eta,\ln2,(1-\gamma)(\ln2)/(4C)\}.          \tag{6}
~~~

Indeed return to the splitting primes for a fixed source of degree $d$ used above. For each fixed $j\ge L(d)$ the true count eventually equals its native integer value, so there are only finitely many possible $c_j$ independent of the prime. By successive extraction and a diagonal subsequence one may fix every prefix. Each fixed minor of size $\lfloor Cd\rfloor+1$ of the resulting infinite Hankel matrix is an integer divisible by arbitrarily large primes, hence zero. Its first $\lfloor Cd\rfloor+1$ columns are linearly dependent over $\mathbb Q$, yielding a constant-coefficient recurrence for the limiting sequence and a rational series of denominator degree at most $\lfloor Cd\rfloor$. Restoring the omitted initial terms preserves that degree. Formula (2) with $b=\gamma d$ forces $h\le Cd/(1+\lceil d+u-\gamma d\rceil)<C/(1-\gamma)$. Applying the house bound proves (6).

For each fixed source the minimum eventual Hankel rank permitted by such comparisons is precisely (2) when the fixed multiplicative constant is allowed to depend on the source. The trace sequence attains that rank after its finitely many initial adjustments. Thus even approximations within a factor $K(d)n^{\gamma d}$ suffice to give a fixed gap when their rank is linear in $d$. A rank construction with that guarantee for the slow prime inputs remains open.

## The unchanged binary alphabet at a small Salem number

For a fixed Salem number $1<\lambda<\sqrt2$ one already has $|A_n|\asymp_\lambda n^{d-2}\lambda^n$ at the binary cap. The upper bound counts the surrounding lattice box. The lower bound follows from the translated inner box of represented order points on the centered width; translating all positions preserves cardinality. Thus (1) for this ordinary count, with the cap fixed at one, becomes $d(d-1)$. For Lehmer's degree-ten root the smallest denominator degree is **90**, and for the counts $W_n$ it is **190**. Any polynomial equation for the ordinary count series has leading coefficient divisible by the Salem polynomial to power $d-1$. [Binary inner box below the square root of two](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md) · [Whole-hull upper count](../../research/lehmer-mahler-measure/how-much-of-the-salem-binary-zonotope-remains-unoccupied.md)

The same asymptotic measures how many midpoint states an exact binary collision computation must distinguish. Let $D_n=A_n-A_n$ and let $C_n=D_n\cap\lambda^{-n}D_n$. The map $A_n\times A_n\to A_{2n}$ given by $(s,t)\mapsto s+\lambda^n t$ has each fiber of size at most $|C_n|$ by subtracting two decompositions. Hence $|C_n|\ge |A_n|^2/|A_{2n}|\gg_\lambda n^{d-2}$. All its elements have bounded expanding and contracting real embeddings and unit-circle embeddings of size at most $n$, so disjoint lattice cells give the matching upper bound. Now form the zero-one matrix indexed by signed upper and lower half-words, with entry one when their concatenation vanishes. Its nonzero rows have exactly $|C_n|$ possible values, with disjoint nonempty supports for different values, one for each compatible carry. Its rank over every field and the number of distinct nonempty continuation sets both grow as $n^{d-2}$ up to fixed positive factors. This proves nonregularity for the language of **finite** signed zero words at each such Salem number. Each signed digit is also the difference of a pair of ordinary binary digits. The full labeled matrices transfer to marked reductions at the tested prime width by the same norm argument, even for $2a$ positions. [Midpoint carry bound in every signature](../2026-12-12/how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md#the-size-of-the-carry-set-at-a-fixed-source)
