# An Abel test one collision below the square

## Taking the rate in the short length

For $k\ge3$ and $N\ge1$ let $p$ range over the primes of bit length $kN$. Sum over the nonzero multipliers with $\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2$. Use independent fair binary polynomials starting at degree zero. Let $U$ be the probability of equality at $x$ at length $N$ and $W$ the probability of equality modulo $(T-x)^k$ at length $kN$. Include identical pairs.

For $0\le\epsilon\le1$ use the following finite average, rational at both endpoints.

~~~math
       A_{k,\epsilon}(N)
         =1+\mathbb E_p\sum_x\frac{U^{k^2-\epsilon}}{W},
       \qquad
       s_{k,\epsilon}=\lim_{N\to\infty}
                      \frac{\ln A_{k,\epsilon}(N)}{N}.
~~~

The logarithm is normalized by the **short** length. We prove existence of the limit below. It is the negative log radius of the series of $A_{k,\epsilon}(N)$ in the length variable. Set

~~~math
                      G_\epsilon(z)=\sum_{k\ge3}s_{k,\epsilon}z^k .
~~~

**Theorem.** Unconditionally $G_0$ and all its derivatives converge absolutely at one. Uniform exponential growth of ordinary subset sums is equivalent to

~~~math
                   \boxed{\displaystyle
                         \lim_{z\uparrow1} G_1(z)<\infty .}            \tag{1}
~~~

More precisely, under growth $G_1$ is a polynomial. Under failure of growth,

~~~math
 \begin{aligned}
    \liminf_{K\to\infty}
       \frac{\sum_{3\le k\le K}s_{k,1}}{\ln\ln K}
                      &\ge\frac{\pi^2}{16},
    \\ \liminf_{z\uparrow1}
       \frac{G_1(z)}{\ln\ln(1/(1-z))}
                      &\ge\frac{\pi^2}{16}.
 \end{aligned}                                                        \tag{2}
~~~

The change in (1) is the removal of **one** ordinary collision from the numerator at each order. Even a bound strictly below the second constant along a sequence approaching one would suffice. The boundedness in (1) remains open.

## The rate at a real exponent

For a monic irreducible integer polynomial $P$ with unit constant term and nontorsion roots, let $B_j(l;P)$ denote minus the logarithm of the probability that $P^j$ divides the difference of two independent length-$`l`$ binary polynomials. Then

~~~math
  s_{k,\epsilon}
    =\sup_{P,\,l\ge1}
       \frac{\big(B_k(kl;P)-(k^2-\epsilon)B_1(l;P)\big)_+}{l},    \tag{3}
~~~

where the supremum ranges over these polynomials and positive integer lengths.

This is the [two-length formula (6)](recovering-the-collision-radius-at-the-full-prime-width.md#an-ordinary-average-over-all-the-primes-and-multipliers) with ratio of lengths $k$, after multiplying the rate there by $k$. It applies to $r=k^2-\epsilon\ge2k$ even for real $\epsilon$. Indeed its upper bound uses the convexity inequality for a power $r\ge1$, $r\ge2$ for the distinct-label second moment estimate, $r\ge2k$ for identical words and $r-1\ge k$ for large-measure labels. The lower bound uses the logarithms of the two probabilities separately.

Unconditionally and uniformly for $0\le\epsilon\le1$,

~~~math
              0\le s_{k,\epsilon}
                 \le \frac{k\ln2}{k^2-\epsilon}\epsilon
                              +C e^{-c\sqrt k}.                       \tag{4}
~~~

Indeed positive contributions to (3) require $B_1(l;P)/l\le k(\ln2)/(k^2-\epsilon)$ by identical pairs. Apply the [signed comparison (2)](the-quadratic-collision-exponent-to-within-one-integer.md#a-signed-bound-for-all-short-lengths) to each such contribution. At zero this proves absolute convergence with every polynomial weight. Under growth $B_1(l;P)/l$ has a uniform positive lower bound by the [linear alternative](the-number-of-ordinary-collisions-needed-for-convergence.md#the-linear-alternative-and-the-rounding-error), so all these rates are zero beyond a common finite order.

## Under failure every small positive rate can be tested

Suppose growth fails. Then positive log measures of nontorsion units approach zero by the [ordinary growth criterion](the-number-of-ordinary-collisions-needed-for-convergence.md#why-one-fewer-collision-would-suffice). They are in fact dense on the positive half-line. To check this, take a nontorsion unit $\alpha$ of small positive log measure. If two distinct conjugates have ratio a root of unity of order $q$, its $`q`$th power can lose degree and its log measure may increase. We therefore choose the starting units as follows.

Among the units of degree at most $D$ minimize positive log measure, breaking ties by least degree. No quotient of distinct conjugates can be a root of unity. Indeed, group the conjugates by any common power and multiply within groups. A strict reduction in their number gives a Galois invariant list of lower-degree nontorsion units with total positive log modulus unchanged, since all members of a group have equal modulus. The log measure of any one of the products is at most this total, contradicting minimality. This is the [degree record argument](a-quantitative-test-for-binary-collisions-at-growing-orders.md). Consequently all positive powers retain the degree and multiply the log measure by the exponent. As the minima tend to zero, the union of these arithmetic progressions is dense.

Write $A=\pi^2/8$. For every $h>0$ sufficiently small, apply the [truncated bound (2)–(3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) to powers of polynomials $P$ with log measure $H$ approaching $h/k$. More explicitly, in the free ring modulo $P^k$ all the initial rank increases have charge $\Phi_{\pi^2}(\infty)$. Once a full power basis has appeared, each successive orthogonal length of a fitting shift of $P^k$ is at least $e^{kH}$ by Jensen. Hence $B_k(kl;P)/(kl)\ge\Phi_{\pi^2}(kH)$. For fixed $P$, [the ordinary entropy upper bound](the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#how-large-a-defect-can-persist-at-long-lengths) gives $\lim_{l\to\infty}B_1(l;P)/l\le H$.

First take the length limit at each available $H$, then use density and continuity to take $kH\to h$. Thus (3) gives

~~~math
         s_{k,\epsilon}\ge k\Phi_{\pi^2}(h)
                                -(k^2-\epsilon)h/k
                \ge \frac{\epsilon h}k-C k\sqrt h\,e^{-A/h}.          \tag{5}
~~~

For $0<\epsilon\le1$ put $J=\ln(k^2/\epsilon)$ and take $h=A/(J+2\ln J)$. The error relative to the main term is $O(J^{-3/2})$. Therefore under failure, uniformly in this entire range as $k\to\infty$,

~~~math
        \boxed{\displaystyle
         s_{k,\epsilon}\ge
             \left(\frac{\pi^2}{8}-o(1)\right)
                       \frac{\epsilon}{k\ln(k^2/\epsilon)} .}         \tag{6}
~~~

## The Abel limit

There is a direct Tauberian estimate here. Put $X=(1-z)^{-1}$, $K=\lfloor X\rfloor$. Uniformly for $0\le\epsilon\le1$,

~~~math
 \boxed{\displaystyle
      G_\epsilon(z)=\sum_{3\le k\le K}s_{k,\epsilon}
                           +O(\epsilon+1/K).}                         \tag{7}
~~~

Indeed (4) bounds the difference in absolute value by a constant times

~~~math
  \sum_{k\le K} \frac{k}{X}\left(\frac\epsilon k+e^{-c\sqrt k}\right)
       +\sum_{k>K}e^{-k/X}\left(\frac\epsilon k+e^{-c\sqrt k}\right).
~~~

Use $1-z^k\le k/X$ below the cutoff and $z^k\le e^{-k/X}$ above it. The first sum is $O(\epsilon+1/K)$ by the finite first moment of the exponential error. In the second use $1/k\le1/K$ and sum the geometric progression, bounding the remaining tail by the same first moment divided by $K$.

In particular the normalized lower limits in (2) are equal, and so are the corresponding upper limits. The estimate recovers the sharp cutoff from the Abel sum without a monotonicity hypothesis on the rates. Taking $\epsilon=1$ in (6) and comparing $\sum_{k\le K}1/(k\ln k)$ with its integral proves (2), hence (1).

One can move much less than one unit. For example set $\epsilon_k=\exp(-k^{1/3})$. Then

~~~math
             \sum_{k\ge3} k^{1/3}e^{k^{1/3}} s_{k,0}<\infty
~~~

unconditionally by (4). With the same weights and $s_{k,\epsilon_k}$ the partial sums under failure are at least $(\pi^2/8-o(1))\ln K$ by (6). The corresponding Abel sum divided by $\ln(1/(1-z))$ has lower limit at least $\pi^2/8$ by comparison with $\sum z^k/k$. Under growth it is a polynomial. Controlling the increase over this exponentially small change of exponent would suffice.
