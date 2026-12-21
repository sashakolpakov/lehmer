# The exact energy exponent of a fixed band from two pressures

## The finite sets and their limiting rates

Fix a nontorsion algebraic unit $\theta$ of degree $d$ with $H=\ln M(\theta)<\ln2$. Let $p$ run through primes at which its minimal polynomial has a root $x$, choosing any such root. Write $n=\lceil\log_2p\rceil$. Fix $0<s<\beta<1$ and let

~~~math
      T(u)=\sum_{i=0}^{n-1}\exp(2\pi\mathrm i u x^i/p),\qquad
      A=\{u\bmod p:s n\le |T(u)|\le\beta n\}.
~~~

One may replace the modulus by the real part, require both, or omit the upper cutoff. Write $\mathcal E(A)$ for the number of ordered additive quadruples $a+b=c+e$ with all four entries in $A$.

We obtain two functions $I_1,I_4$ of $s$ depending on the unit, given below by one-dimensional suprema. The same functions work for all these choices of band and for every reducing root. At the fixed unit,

~~~math
 \boxed{\begin{aligned}
    \lim_{p\to\infty}\frac1n\ln\frac p{|A|}&= I_1(s),
    \\ \lim_{p\to\infty}\frac1n\ln\frac{|A|^3}{\mathcal E(A)}
                      &= J(s)=I_4(s)-3I_1(s).
 \end{aligned}}                                                       \tag{1}
~~~

For every such unit and each fixed $0<s<1$ we have the inequalities in (2) below. The asymptotic equalities use a **second** limit through units with $H\to0$, after taking (1) at each fixed unit.

~~~math
 \boxed{\begin{aligned}
       I_1(s)&=(s+o(1))H,
        \\ c_s H^2&\le J(s)\le 3(sH-I_1(s))=o(H).
 \end{aligned}}                                                       \tag{2}
~~~

Here $c_s>0$ is independent of the degree. The lower bound works at the prescribed threshold, including the original band $s=1/4$, $\beta=1/3$. In particular $I_1(s)\le sH-c_sH^2/3$. For this band the single reading and the test [imposing the band at a growing number of multiples](the-energy-of-a-ball-inside-an-exponential-sum-band.md#the-whole-band-at-a-growing-number-of-multiples) have different logarithmic rates.

It would suffice to prove $J(1/4)\gg H$ for all sufficiently small positive $H$. The upper estimate in (2) would then exclude a sequence with $H\to0$. The available lower estimate is quadratic.

## Two scalar transforms

Let $X$ be the character torus of the additive group $O=\mathbb Z[\theta]$, with values written additively modulo one. Use Haar probability. Let $F$ be the torus automorphism given by $(Fy)(v)=y(\theta v)$. For $j=1$ take one Haar point $y_1$. For $j=4$ take three independent Haar points and $y_4=-y_1-y_2-y_3$. This gives Haar probability on the subtorus of tuples summing to zero. For either law put

~~~math
 \begin{aligned}
     Z_N(y)&=\frac1N\sum_{i=0}^{N-1}\exp(2\pi\mathrm i (F^i y)(1)),
     \\ X_{j,N}&=\frac1j\sum_{a=1}^j\Re Z_N(y_a),
     \\ P_j(t)&=\lim_{N\to\infty}\frac1N\ln\mathbb E e^{tN X_{j,N}}
                                                     \quad(t\ge0).
 \end{aligned}
~~~

We prove that the exponents in (1) are given by

~~~math
               I_j(s)=\sup_{t\ge0}\{ts-P_j(t)\}.                     \tag{3}
~~~

The transform for $j=4$ uses one real parameter despite the four separate band restrictions. Both transforms can be taken on the finite cycles, with the same limit.

## Joining independent orbit segments

In the real covering space of $X$ let $U$ be the sum of the expanding eigenspaces of $F$ in real coordinates. Let $V$ be the sum of the remaining ones, including the unit-circle directions. Irreducibility in characteristic zero gives diagonalizability over $\mathbb C$. With the same notation for the linear lift, there are $C<\infty$ and $0<\lambda<1$ depending on $\theta$ with

~~~math
         \|F^{-l}|_U\|\le C\lambda^l,\qquad
         \|F^l|_V\|\le C\qquad(l\ge0).
~~~

The image of $U$ in $X$ is dense. Indeed it is nonzero since $H>0$. If its closure were proper there would be a nonzero integer character vanishing on it, by Fourier expansion of Haar probability on the closure. The rational span of these annihilating characters is invariant under multiplication by $\theta$ and thus the full space by irreducibility. This would force $U=0$. The density and norm statements also hold for the product of three copies.

Fix a precision $\epsilon>0$. We claim that for any number of segments of positive lengths $m_i$ and starting times $a_1=0$, $a_{i+1}=a_i+m_i+G$ with a fixed gap $G=G(\theta,\epsilon)$, independent Haar starting points $Y_i$ can be coupled to a single Haar orbit following all of them, so that every complex summand in the segments differs by at most $\epsilon$. This includes the dependent fourth coordinate. Work in the torus of the free points.

For small $\delta>0$, every torus point $z$ can be written modulo periods as $u(z)+v(z)$ with $u\in U$, $v\in V$, $`\|u\|\le C_\delta`$ and $`\|v\|\le\delta`$. Indeed take a finite sufficiently fine net drawn from $U$, and split the small correction along $U,V$. Choose measurably by ordering the net and using a local lift of the correction. Set $\widetilde Y_1=Y_1$. Successively write

~~~math
   Y_{i+1}-F^{m_i+G}\widetilde Y_i=u_i+v_i,\qquad
   \widetilde Y_{i+1}=Y_{i+1}-v_i .
~~~

Each difference on the left is fresh Haar conditional on all starting points up to $i$. In particular the entire sequence of differences is independent of $Y_1$. Therefore

~~~math
                Y=Y_1+\sum_i F^{-a_{i+1}}u_i
~~~

is Haar. At time $a_i$ the terms from earlier joins give exactly $\widetilde Y_i$, by induction. Its discrepancy from $Y_i$ at subsequent times in that segment is at most $C\delta$ from $V$. Corrections from that and later joins contribute at most $C C_\delta\lambda^G/(1-\lambda)$ there. Choose $\delta$ small and then $G$ large. The fixed characters defining the summands, including the fourth one, are uniformly continuous. This proves the coupling without an error growing with the number of segments.

## From a scalar tail to all four readings

For $-1<s<1$ let $f_N(s)=-N^{-1}\ln\Pr(X_{j,N}\ge s)$ for the chosen $j$, and let $I_j(s)$ be its lower limit. It is nondecreasing, zero on $s<0$ and bounded above by $H$ for $j=1$, $3H$ for $j=4$. Indeed every individual sum has mean square $1/N$ by orthogonality since the powers are distinct. For the upper cost bound take each free point in a small box about zero, shrinking the side lengths at expanding eigenvalues $\lambda'$ by $|\lambda'|^{-N}$ in the corresponding real coordinates. The resulting volume is a constant times $e^{-NH}$ per point and all summands are uniformly close to one, as close as required for the given $s$.

For $s_1,s_2\in(-1,1)$ and $0\le u\le1$ we have, for $z<u s_1+(1-u)s_2$ in this interval,

~~~math
         \limsup_{N\to\infty} f_N(z)
                    \le u I_j(s_1)+(1-u)I_j(s_2).                   \tag{4}
~~~

Choose the coupling precision much smaller than the strict margin. Then choose two fixed lengths along subsequences attaining the lower limits, large enough that the gaps also cost less than this margin. Inside length $N$ repeat the first length with its gap $\lfloor uN/(m_1+G)\rfloor$ times and the second $\lfloor (1-u)N/(m_2+G)\rfloor$ times. The unused length is bounded for the fixed lengths. If each independent segment attains its own threshold, the coupled orbit attains $z$, even counting each gap summand as $-1$. Multiply probabilities, let $N$ grow and then take the two lengths arbitrarily large to prove (4).

With $s_1=z<s_2$ and $u\uparrow1$ this proves convergence at $z$. The same comparison at points strictly between $z$ and $u z+(1-u)s_2$ proves right continuity. To pass the convexity inequality to equality in the threshold of (4), increase both $s_i$ slightly and use right continuity. Hence $I_j$ is convex and continuous in the open interval.

In fact $I_1(s)>0$ for $s>0$. Choose an integer stride $l$ with $|\sigma\theta|^l>2$ at an expanding conjugate. In each stride class no nonempty signed sum vanishes, by domination of the leading power. For $0<t\le1/2$ the expectation of the exponential of $t$ times the sum of the real parts on such a class of length $m$ is at most $e^{mt^2}$, by $e^{tv}\le e^{t^2}(1+tv)$ for $|v|\le1$ and orthogonality. If the full mean is at least $s$, some class has mean at least $s$. Exponential Markov at $t=s/2$ gives the claim. Since the fourth coordinate is also uniform, a union bound gives $I_4(s)\ge I_1(s)$. Both functions are strictly increasing on $(0,1)$ by convexity and $I_j(0)=0$.

For $t\ge0$, restricting the integral to a tail gives $P_j(t)\ge ts-I_j(s)$ with the lower limit in place of the limit. Splitting $[0,1]$ at equally spaced points and bounding each interval by the tail at its left endpoint gives the opposite bound by $\sup_{0\le s<1}(ts-I_j(s))$ for the upper limit as the mesh tends to zero. The negative part contributes at most one. Thus the pressure exists. A supporting line to $I_j$ at $s\in(0,1)$ has nonnegative slope and proves (3).

We now impose the modulus threshold on **each** sum. A finite mesh of rotations with error $\epsilon$ gives projections all at least $s-\epsilon$ on some choice of the rotations. By [phase removal](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#two-inputs-to-the-count), the rotated exponential integral is at most the unrotated one on the free torus, by the same positive Fourier expansion. Use exponential Markov on the mean of those projections, (3), and then $\epsilon\downarrow0$. This gives cost at least $I_j(s)$.

For the matching lower count take a small $\epsilon>0$. The event

~~~math
                  s+3\epsilon\le X_{j,N}\lt s+4\epsilon
~~~

has cost tending to $I_j(s+3\epsilon)$ by strict increase, for $s+4\epsilon<1$. Partition the tuples of complex sums into finitely many cells of coordinate diameter at most $\epsilon/4$ and keep a most probable cell within this event. Its cost has the same limit. Use the coupling for a long sequence of independent segments, each of the same large fixed length, requiring in turn this restricted event under every permutation of coordinates and both simultaneous signs of the torus points. Each has the same probability by symmetry of the law. The two signs give conjugate complex sums. For any representative tuple from the cell the average over these choices in each coordinate is the same real number in $[s+3\epsilon,s+4\epsilon]$. The cell error, coupling error, gaps and final incomplete cycle of segments change this average by less than $2\epsilon$ for sufficiently small coupling error, sufficiently long segments and then sufficiently long total length. For $s+6\epsilon<\beta$ this gives all the desired real and modulus restrictions simultaneously. Let the segment length increase and then send $\epsilon$ to zero. This proves cost $I_j(s)$ for all the stated choices on the torus.

## Uniform coupling to the prime grid

Identify $X$ with the real embedding space modulo the trace dual $O^\vee$. Let $I$ be the reduction ideal. The uniform prime frequencies give the uniform grid $I^\vee/O^\vee$. Use the diagonal matrix $D$ of the [ball construction](the-energy-of-a-ball-inside-an-exponential-sum-band.md#a-ball-of-frequencies-with-a-prescribed-initial-segment) with width parameter $w=n$, so each factor is $n\max(1,|\sigma\theta|^n)$. Every translate of the lattice $D I^\vee$ meets the unit ball eventually. Indeed at $z=0$ the [Poisson estimate (2)–(3)](the-energy-of-a-ball-inside-an-exponential-sum-band.md#cancellation-after-the-initial-segment) applies with $w=n$ because $H<\ln2$. Translation only introduces unit phases in the nonconstant terms. Apply it to a fixed nonnegative smooth bump supported in the unit ball with positive integral.

Round a Haar point to the nearest grid point in the metric given by $D$, with ties of measure zero. Grid translations preserve Haar probability and this rule, so the result is uniform on the grid. The discrepancy in every one of the first $n$ phases is at most $d/n$ turns by the trace bound. Round the free points independently and form the dependent fourth point afterwards. The discrepancies in all complex averages are $O_\theta(1/n)$, so continuity and the preceding counts with fixed small margins transfer the rates. The log integrals divided by $n$ also have the same limits at each fixed parameter.

The four readings on the grid count $p^{-3}\mathcal E(A)$ since the sets considered are invariant under negation. The one reading counts $p^{-1}|A|$. Taking the quotient proves (1).

## Bounds as the measure decreases

First $I_1(s)\le sH$ by convexity, $I_1(0)=0$ and the box bound. At $t=H$ the [critical collision moment at a unit](../2026-12-19/the-critical-fractional-moment-bound-inside-every-set-of-powers.md#from-one-long-interval-to-arbitrary-positions) gives $P_1(H)=o(H)$ as $H\to0$. Indeed choose retention probability $2H$ and fair bits at moment one. The integrand is the product of $1-H+H\Re\exp(2\pi\mathrm i y(\theta^i))$. Its log differs from $-NH+HN\Re Z_N(y)$ by $O(NH^2)$, while the log of the integral is $N\ln(1-H)+o(NH)$. The result follows by taking lengths sufficiently large at each unit. Thus $I_1(s)\ge sH-o(H)$ by (3). Convexity and the three-box bound give $I_4(s)\le3sH$, proving the upper half of (2).

For later use $I_1(s)\gg_s H$ throughout $0<H<\ln2$. It remains to justify this for $H\ge H_0>0$ with fixed $H_0$. For every list of $N$ consecutive powers at the unit each rank-$`r`$ lattice of relations has determinant at least $e^{rH}$ by the echelon argument in the [digit count on a record class](the-energy-of-a-ball-inside-an-exponential-sum-band.md#counting-a-record-class). By the [alphabet bound (6)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-error-for-smaller-alphabets) with parameter $e^{H_0}$, some fixed digit alphabet $0,\ldots,Q-1$ gives log support at least $NH_0/2$. These readings are sums of $Q-1$ binary readings. Hence the binary log support is at least $NH_0/(2(Q-1))$. Its lexicographically first representatives shatter a set of at least $\delta N$ sites for some $\delta=\delta(H_0)>0$ by the Sauer bound. Indeed the sum of binomial coefficients up to $\delta N$ has arbitrarily small exponential rate as $\delta\downarrow0$. All binary readings on a shattered set must be distinct, since a lexicographically larger restriction in an equality could be replaced on those sites. The [cosine bound by averaging translates](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#a-test-using-two-fixed-bands) now gives $I_1(s)\gg_{s,H_0}1$ on the torus. The proof uses only character orthogonality and translation of the powers, and one takes the exponential parameter sufficiently small in terms of $s$.

To prove the lower bound for $J$, use the [energy inequality with errors in the slopes](an-energy-saving-linear-in-the-bit-length-at-a-selected-band.md#allowing-small-errors-in-the-slopes). The given $s$ already has both slopes in the limit. Put $g=I_1(s)$, so $g\asymp_s H$. Convexity with the origin gives $I_1(v)\ge g+(g/s)(v-s)$ for $s\le v<1$. For $0\le v<s$, the slope up to $s$ is at most $H/(1-s)$ by the upper bound at one. Thus one can use a sufficiently large constant $C$ depending only on $s$ on the left and, for example, $\rho=1/4$ on the right.

If the asserted uniform bound failed, take a sequence of units with $J(s)/H^2\to0$. At unit number $l$ choose a reduction with $n$ so large that $ng^2/\ln n>l$, that the normalized log inverse energy of the full modulus tail differs from $J(s)$ by at most $g^2/l$, and that the finite tail costs $f_n(v)$ differ from $I_1(v)$ by at most $g^2/l$ uniformly on $[0,(1+s)/2]$. Such reductions exist at arbitrarily large bit length for each fixed unit by the [reduction estimate](the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree). The uniform convergence follows from pointwise convergence, monotonicity and continuity on that compact interval. Above $(1+s)/2$ use monotonicity and the slope $g/s$ up to that midpoint. Thus the required lower bounds on $f_n(v)-f_n(s)$ hold everywhere with additive error $-2g^2/l$. Inequality (11) in the selected threshold proof contradicts the choice of sequence. This proves (2).

## A direct improvement on the straight line

For the scalar cost one can also identify a universal second-order term in an upper bound. Write $`I_0^{\rm Bes}(t)=\int_0^1\exp(t\cos(2\pi u))\,du`$. Fourier positivity gives the first bound below by keeping the constant coefficient in each factor. The box argument at $s\uparrow1$ gives the other,

~~~math
            P_1(t)\ge\max\{\ln I_0^{\rm Bes}(t),\,t-H\}.
~~~

The two expressions first agree at $t_H=H+H^2/4+O(H^3)$ for small $H$, since $\ln I_0^{\rm Bes}(t)=t^2/4+O(t^4)$ and its derivative is strictly less than one. For fixed $s>0$ that derivative is less than $s$ on $[0,t_H]$ eventually. Hence the upper bound on the supremum in (3) obtained using these two expressions is maximized at $t_H$. This gives

~~~math
            I_1(s)\le sH-(1-s)H^2/4+O_s(H^3).
~~~

The estimate concerns the single-frequency count. The joint pressure $P_4$ is also needed to compute its additive energy.
