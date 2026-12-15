# The exact minimum subset-sum series for units of Pisot measure

For a nontorsion algebraic unit `x`, let $Y_n(x)$ be the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$, with $Y_0=1$. Let $c_n$ be the minimum over all such units whose Mahler measure is a Pisot number. This allows arbitrarily large degrees, and the unit itself may have several conjugates outside the unit circle. Write $a_n=Y_n(\rho)$ for the real root $\rho>1$ of $X^3-X-1$ and let $A(z)=\sum_{n\ge0}a_nz^n$.

The entire minimum series has the following finite description.

~~~math
 \sum_{n\ge0}c_nz^n
     = A(z)-z^3-2z^4-4z^5-5z^6-5z^7-2z^8 .
~~~

The golden ratio gives the minimum at widths 3 through 8. The plastic number $\rho$ gives it at **every width from 9 onward**, uniquely up to sign, inversion and conjugacy. The same formula holds over the larger class $M(x)=\rho$ or $M(x)\ge69/50$. The known reduced denominator of $A$ has degree 27 and the radius of this minimum series is $1/\rho$. Thus polynomials of degrees two and three suffice to compute every coefficient in this class. [Rational function, numerator and denominator](the-exact-complex-poles-of-the-plastic-subset-count.md) · [Exact verifier](verify_pisot_measure_support_series.py)

For the unrestricted minimum $b_n$, the calculation also proves $b_n=a_n$ through width 56 starting at width 9. The eight new values from width 49 through 56 are

~~~math
 21843259,\ 28950244,\ 38367220,\ 50844706,\ 67376948,\ 89281006,\ 118301700,\ 156750645 .
~~~

At width 236 an explicit degree-ten unit already beats the plastic value. The first width $n\ge9$ at which $b_n<a_n$ therefore belongs to $[57,236]$. An unrestricted last degree remains open. [Widths through 48](binary-subset-sum-minima-through-width-48.md) · [Degree-ten comparison](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md)

## A uniform comparison and the finite checks it leaves

Write $P$ for the monic minimal polynomial of $x$, $d=\deg P$, and $\theta(u)=\sum_{j\in\mathbb Z}e^{-uj^2}$. For $d<n$, take the $n-d$ shifts of the coefficient row of $P$. Denote their successive squared Gram–Schmidt lengths by $R_0,\ldots,R_{n-d-1}$. Then

~~~math
 Y_n(x)\ \ge\ \frac{\theta(1)^n}{\prod_{i=0}^{n-d-1}\theta(R_i)},
 \qquad R_i\ge M(P)^2 .
~~~

For $d\ge n$ all $2^n$ values differ. To prove the displayed bound, Cauchy–Schwarz gives $1/Y_n$ as a lower bound for the collision probability of two independent fair words. Its Fourier integrand on the dual torus of $\mathbb Z[x]$ has one factor $\cos^2(\pi t)$ per site. Each is at most the Fourier transform at $t$ of the discrete Gaussian of mass $e^{-j^2}/\theta(1)$. Indeed $\cos^2(\pi t)\le e^{-\pi^2\lVert t\rVert^2}$, and the normalized periodized Gaussian dominates the latter by pairing translates about a nearest integer. Integration leaves precisely the Gaussian mass on the integer kernel. The shifts form its lattice basis by monic division. Summing over its coordinates in Gram–Schmidt order, each shifted one-dimensional theta sum is at most the centered sum by Poisson summation. The squared length $R_i$ minimizes $\lVert QP\rVert_2^2$ over real monic $Q$ of degree $i$. Parseval and the integral arithmetic-geometric mean give $\lVert QP\rVert_2\ge M(QP)\ge M(P)$. [Relation lattice and theta bound](../2026-12-09/two-meetings-of-affine-walks-at-a-geometric-time-and-at-the-original-width.md)

Set $m=69/50$ and $r=\theta(1)/\theta(m^2)$. Every $x$ with $M(x)\ge m$ has $Y_n(x)\ge r^n$ for all $n$. For $d\ge n$ this follows from $r<\theta(1)<2$. The plastic counts satisfy $a_{u+v}\le a_u a_v$ by concatenation. At each of the 105 widths $105\le j\le209$ the verifier checks $a_j<r^j$. Subtract 105 repeatedly until the width lies in that block. This proves the strict comparison for **every** $n\ge105$, without an unspecified constant in a remainder term.

At $49\le n\le104$ and $7\le d<n$, the stronger lower bound $\theta(1)^n/\theta(m^2)^{n-7}$ beats $a_n$ at each width. The collision-free value also beats $a_n$. At $d\le6$, for $M\ge8/5$ the bound with all $n$ denominator factors set to $\theta((8/5)^2)$ suffices. Below $8/5$ we use the exact list of polynomials in these degrees up to sign and inversion. For every representative except the plastic cubic the first sixteen $R_i$ and the lower bound $m^2$ for the remaining lengths prove the comparison, under the hypothesis $M\ge m$. The plastic cubic has measure below $m$. This completes the proof that every source with $M\ge m$ loses strictly to $\rho$ from width 49 on. [Finite polynomial enumeration and proof of completeness](binary-subset-sum-minima-through-width-48.md#enumerating-the-candidates-and-certifying-their-supports)

For reproducibility, the scalar products of shifted coefficient rows are $s_j=\sum_kP_kP_{k+j}$ with indices outside the polynomial set to zero. Starting with the minimizing monic polynomial $Q_0=1$, the prediction recursion forms $`Q_i=XQ_{i-1}+uQ_{i-1}^*`$, where the star reverses the coefficients in degree $i-1$. In the inner product with weight $|P|^2$ on the unit circle, the first summand is orthogonal to $X,\ldots,X^{i-1}$ and the reversed polynomial is orthogonal to the same list. The scalar $u$ makes the combination orthogonal to $1$. The two uncorrected vectors have squared norm $R_{i-1}$, and the inner product of $`Q_{i-1}^*`$ with $1$ is $R_{i-1}$ by reversal and monicity. Thus $u=-\langle XQ_{i-1},1\rangle/R_{i-1}$ and $R_i=(1-u^2)R_{i-1}$. All these operations use rational numbers. The theta comparisons use rational Taylor bounds rounded outward.

## All units of plastic measure

The least Pisot number is $\rho$, and the next is the real root greater than one of $X^4-X^3-1$. Substitution at $69/50$ places this second number above $m$. Every unit of measure $\rho$ is nonreciprocal by Dixon and Dubickas. Smyth's equality classification says that after a conjugation, a change of sign or inversion, a positive power $x^k$ equals $\rho$ or $-\rho$. Sign changes preserve each count by complementing digits at odd positions, and inversion preserves it by reversing the word. [Siegel on the two smallest Pisot numbers](https://doi.org/10.1215/S0012-7094-44-01152-X) · [Dixon and Dubickas on reciprocal measures](https://doi.org/10.1112/S0025579300015564) · [Dubickas on Smyth's equality cases, p. 696](https://cmuc.karlin.mff.cuni.cz/pdf/cmuc0404/dubickas.pdf)

Put $e=[\mathbb Q(x):\mathbb Q(x^k)]$. Multiplicativity of absolute logarithmic height under powers gives $M(x)^k=M(x^k)^e$. Both measures equal $\rho$, so $e=k$. The powers $1,x,\ldots,x^{k-1}$ are therefore independent over $\mathbb Q(x^k)$. At width $n=qk+t$ with $0\le t<k$, the $k$ exponent classes give the exact product

~~~math
              Y_n(x)=a_q^{k-t}a_{q+1}^t\ge a_n .
~~~

For $k>1$ and $n\ge4$ the inequality is strict. For any cut into positive lengths $u,v$ with $u+v\ge4$, a translate of $X^3-X-1$ fits inside the word and meets both sides of the cut. Take its first exponent to be $\max(0,u-3)$. The two resulting words give different left and right endpoint pairs, since each nonzero partial relation has degree span below three. Their full endpoints are equal. Thus $a_{u+v}<a_ua_v$. Group the nonempty exponent classes into two positive lengths and apply this strict inequality at the final concatenation. The earlier exact global comparisons through 48 and the two explicit sources now give the series identity.

## Unrestricted widths 49 through 56

The independent-sublist bound from the width-48 proof exceeds $a_n$ for every $10\le d<n$ at each of these eight widths. The theta estimate at $M\ge8/5$ again beats $a_n$. For all 216 representatives of degrees at most nine below this cap, the verifier uses the actual $R_i$ in every factor. Only four representatives survive this comparison at any of these widths. One is the plastic cubic. Two are $X^6-X^2-1$ and $X^6-X^4+1$. Squaring their roots gives a signed, inverted or conjugate plastic root. Their field degrees give two independent exponent classes, and the strict product inequality above excludes them.

The last polynomial is $F=X^5-X^4+X^2-X+1$. Evaluate the first 49 powers at 46 in $\mathbb Z/|F(46)|\mathbb Z$. Every distinct residue witnesses a different native endpoint. Starting with the singleton zero and adjoining one translated copy per site gives more than $a_{56}$ residues already at width 49. Monotonicity excludes $F$ at all eight widths. This proves uniqueness of the unrestricted minimizing class there.

To reproduce the certificates, compile the [candidate enumerator](verify_small_measure_support_candidates.cpp) as documented in its header, then pass its executable to the verifier from the repository root.

~~~sh
python3 notes/2026-12-15/verify_pisot_measure_support_series.py /path/to/candidates
~~~
