# The smallest Pisot norm on a shift-one transfer

Let $P$ be the monic minimal polynomial of a Pisot number $\theta$. Write $d=\deg P$, $q=|P(0)|$, $`\sigma=\mathop{\mathrm{sgn}}P(0)`$, $A=\sigma P$, $Q=z^dP(1/z)$ and $H=Q+zA$. Suppose $H$ has a noncyclotomic factor. Define the content of a nonzero integer polynomial as the positive gcd of its coefficients, and put

~~~math
g=\mathop{\mathrm{cont}}(Q+A),\qquad s=\frac{q+1}{g}.
~~~

The constant term of $Q+A$ is $q+1$. **The same noncyclotomic factor has a shift-one Pisot representation of norm $\max(1,s-1)$.** This is the smallest positive norm on the explicit family below. When $s\ge2$, the new pair has primitive sum. When $s=1$, the new seed is a unit and its two normalized polynomials agree modulo two, so the shift can also be raised. [Raising the shift](a-coefficient-congruence-that-raises-a-pisot-shift.md)

For every Salem root $\lambda$ of $H$, the quantity $s$ gives the effective bound

~~~math
2\log\lambda>\frac{1}{1000\lceil4\exp(8\pi s)\rceil^2}.
~~~

In particular, this bound is uniform for bounded $s$ even when the input norms tend to infinity. For a Salem number tending to one, $s$ must tend to infinity in **every** choice of the displayed representation. The value of $s$ can depend on the association chosen for a given Salem number. Boyd's representation theorem supplies shift-one associations for every Salem number, and the sign above is forced for outputs below the smallest Pisot number. [Boyd's Theorem 4.1 as stated by McKee and Smyth](https://arxiv.org/pdf/1008.0731#page=16) · [The exterior root for the other sign](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

## Descent and the inverse test

For a proposed positive norm $q'$ set $t=(q-q')/(q+1)$ and

~~~math
B=(1-z)Q+t z(Q+A),\qquad C=(1-z)A-t(Q+A).
~~~

Integrality of these two polynomials is equivalent to $s\mid q'+1$. They have degree $d+1$, $B(0)=1$, $C(0)=q'$, and the leading coefficient of $B$ is $-\sigma q'$. Reversal in degree $d+1$ gives $C=-\sigma z^{d+1}B(1/z)$. Two identities control the factors and the content,

~~~math
B+zC=(1-z)H,\qquad B+C=(1-t)(1-z)(Q+A).
~~~

For $1\le q'<q$ we have $0<t<1$. On $|z|=1$, write $B=(1-(1-t)z)Q+tzA$. The first summand dominates the second except possibly at $1$, since $|A|=|Q|$ and $|1-(1-t)z|\ge t$. Scaling the second summand by $0\le v<1$ and applying Rouché gives exactly one open-disk zero, counted with multiplicity. It is real and positive by continuation from the root $1/\theta$, since the constant term is one. In the limit $B$ has at most one interior zero and its only possible circle zero is $1$. The case $q'=q$ simply multiplies the input pair by $1-z$.

Divide both $B$ and $C$ by $(1-z)^l$, where $l$ is the multiplicity of $1$ in $B$, and write the results as $B_0,C_0$. The monic reversal $`P'=B_0^*`$ in the actual degree has nonzero constant term of absolute value $q'$ and $`C_0=(-1)^{l+1}\sigma P'=\mathop{\mathrm{sgn}}(P'(0))P'`$. If there were no exterior root of $P'$, all its roots would lie strictly inside the disk. Its nonzero integer constant term rules this out unless $P'=1$, which gives only cyclotomic factors in $B+zC$. Thus the unique positive exterior root exists and is simple. All its other conjugates are strictly inside the disk, and any additional monic factor would have nonzero integer constant term of absolute value smaller than one. Hence $P'$ is a Pisot minimal polynomial, with every original noncyclotomic factor preserved. Gauss' lemma and the second identity give $`\mathop{\mathrm{cont}}(B_0+C_0)=(1-t)g`$. The new denominator is therefore $s$. All permissible norms are at least $\max(1,s-1)$, and descent attains it.

There is also an exact test for the larger admissible integers $q'>q$ on this family. Now $t<0$. If $\sigma=+1$, the polynomial $B$ has two interior zeros and cannot give a Pisot seed. Indeed $1-(1-t)z$ now has one interior zero, the same Rouché argument gives two in total, and $B(1)=t(Q+A)(1)\ne0$ prevents a circle crossing. If $\sigma=-1$, put $S=(Q+A)/(1-z)$. The pair gives a Pisot seed after removing its factors at $1$ exactly when

~~~math
                       P(1)+t S(1)\le0.
~~~

In fact $B=(1-z)(Q+t z S)$, with the second factor having the displayed value at $1$. For the scaled polynomials used in Rouché, the value at $1$ is $t(1-v)P(1)>0$ when $v<1$. If $P(1)+tS(1)<0$, the simple root of $B$ at $1$ approaches from inside, because $B'(1)>0$. Exactly one interior zero remains, and it is positive since $Q+t z S$ changes sign between zero and one. If $P(1)+tS(1)>0$, that simple root approaches from outside, leaving both interior zeros. At equality, approach $t$ from above through parameters with strict negative endpoint value. The limit has at most one interior zero. After removal of all zeros at $1$, the reciprocal is monic with constant term of absolute value $q'>1$, so the exterior root survives. This argument at the limiting real parameter uses continuity of the roots; integrality is required only at the proposed $q'$.

## A primitive positive measure and its powers

It suffices to treat $1<\lambda<\rho$, the smallest Pisot number, since $\rho>1.3$ already exceeds the stated bound. Then $\theta>\lambda$. Put $G=Q/H=\sum_{j\ge0}m_jz^j$, so $m_0=1$ and $m_1=-q$. The positive measure $\nu$ on the traces of the roots of $H$, obtained from the signed weights of $2G-1$ by multiplying by $1-u/2$, has mass $K=q+1$ and positive mass at $\lambda+\lambda^{-1}$. Its other support lies in $[-2,2]$. For $j\ge1$ and $T_j(z+z^{-1})=z^j+z^{-j}$ it satisfies

~~~math
\int T_j(u)\,d\nu(u)=b_j=2m_j-m_{j-1}-m_{j+1}.
~~~

These formulas follow from the residues at the roots of $H$, including the cyclotomic factors. The positivity and integrality proof allows arbitrary cyclotomic padding. [Signed weights and the positive trace measure](../../research/lehmer-mahler-measure/pisot-association-level-and-the-integral-trace-interlacer.md#a-positive-measure-from-a-pisot-association)

The greatest common divisor of **all** power moments of $\nu$ is exactly $g$. Indeed $1,T_1,T_2,\ldots$ form a monic integral basis in successive degrees, and the generating series is

~~~math
K+\sum_{j\ge1}b_j z^j=\frac{(1-z)(Q+A)}{H}.
~~~

Since $H(0)=1$, divisibility of this series by an integer is equivalent to divisibility of its polynomial numerator. Its content is $g$. Thus $\nu/g$ has integral power moments and mass exactly $s$. Under the transfer, $B/(B+zC)=(1-t)G+t/(1-z)$. The moment series is multiplied by $1-t$, so the primitive measure itself is unchanged by uniqueness of compactly supported moment measures. Applying the integral moment estimate to $\nu/g$ proves the bound. T. A. Salem's bounded-level theorem starts with $K=1+|P(0)|$ for shift one. His interlacer representation also produces levels $kW$ by scaling an interlacer of weight $W$. The polynomial content above can be read directly from any given association, and the inverse test determines which larger levels that transfer realizes. [T. A. Salem, bounded levels and interlacer scaling](https://doi.org/10.5281/zenodo.24662700) · [Effective integral moment estimate](../../research/lehmer-mahler-measure/a-uniform-spectral-gap-for-positive-integral-moment-measures.md) · [Effective Fourier estimate](../../research/lehmer-mahler-measure/an-effective-fourier-gap-for-integral-axial-correlations.md)

For any positive integer $k$, define $g_k=\gcd(K,b_k,b_{2k},\ldots)$ and $s_k=K/g_k$. Push $\nu$ forward by $T_k$ and divide by $g_k$. The resulting positive measure has integral power moments because $T_j(T_k(u))=T_{jk}(u)$. Its exterior support is $\lambda^k+\lambda^{-k}$, so

~~~math
2k\log\lambda>\frac{1}{1000\lceil4\exp(8\pi s_k)\rceil^2}.
~~~

This test is finite. If $n=\deg H$, the denominator $\prod_{H(\zeta)=0}(1-\zeta^k z)$ has integer coefficients and constant term one, since the roots of $H$ are algebraic units and are taken with multiplicities. Each $b_{jk}$ for $j\ge1$ is a sum of powers of these roots with fixed weights, by the trace formula and reciprocal symmetry. Consequently the tail obeys the denominator's integral recurrence, so $g_k=\gcd(K,b_k,\ldots,b_{nk})$.

## An unbounded family with denominator three

Start with $P=z^4-4z^3-2$, which has three interior roots by strict Rouché on the unit circle and a real root above four. Its nonzero constant term and the strict disk condition exclude additional factors. Here $\sigma=-1$, $q=2$, and $S=3-z-z^2+3z^3$ has $S(1)=4$. The inverse test therefore gives Pisot polynomials of every norm $q'=2+3M$ for $M\ge0$,

~~~math
P_M=z^4-(4+3M)z^3+Mz^2+Mz-(2+3M).
~~~

All have $g=M+1$ and $s=3$. Their common shift-one polynomial, up to sign, is $(1-z)(z^4-z^3-z^2-z+1)$. The quartic is Salem: its trace polynomial $y^2-y-3$ has one root in $(-2,2)$ and one above two. Since these trace roots are conjugate, there is no cyclotomic factor; one exterior root then implies irreducibility. The input norms are unbounded even though descent always recovers the norm-two seed.

## A bounded square test with unbounded primitive mass

Keep the same quartic Salem number. Write $h=(1-z)(z^4-z^3-z^2-z+1)$ and $G_0=(1-4z-2z^4)/h$ for its norm-two association above. For odd $M\ge3$ use the rational function

~~~math
G_M=3M G_0
 +3(M+1)\frac{2-z}{1-z+z^2}
 +(M-1)\frac{2+z}{1+z+z^2}
 -\frac{11M+3}{1-z}.
~~~

This is a genuine shift-one association. To see this, use the signed kernel weights before multiplication by $1-u/2$. Their total remains one. The two quadratic terms add positive weights $6(M+1)$ and $2(M-1)$ at traces $+1$ and $-1$, respectively, split equally between each conjugate pair. The old weight at trace $2$ is $\lim_{z\to1}(1-z)G_0=5$, so the new weight there is $4M-3>0$. All other weights retain their original signs. In particular the exterior pair has negative weights and all circle poles have positive weights. The rational function has integer Taylor coefficients. The converse representation theorem for such signed kernels therefore gives a Pisot association. More explicitly the denominator $D=h(1+z^2+z^4)$ has degree nine, $Q_M=D G_M$ has constant term one and leading coefficient $1-15M$, and reversal gives $`D=Q_M-zQ_M^*`$. Thus the seed has degree eight and norm $15M-1$. [Converse in T. A. Salem's representation lemma](https://doi.org/10.5281/zenodo.24662700) · [The winding-number proof from the signed weights](../../research/lehmer-mahler-measure/pisot-association-level-and-the-integral-trace-interlacer.md#constructing-the-pisot-polynomial-at-the-first-trace-crossing)

The resulting positive measure is $3M\nu_0+3(M+1)\delta_1+3(M-1)\delta_{-1}$, of mass $15M$. Its even trace moments are all divisible by $3M$, since $T_{2j}(1)=T_{2j}(-1)$. The old moments $b_1,b_4$ equal $-1,3$, respectively, as follows by expanding $(1-z)(Q+A)/h$ for the norm-two seed. The new moments at those indices are $-3M+6$ and $3M$. The fourth gives $g_2=3M$. The first, together with the fourth, bounds $g_1$ by $3\gcd(M,2)=3$, and all moments are divisible by three. Consequently

~~~math
s_1=5M,\qquad s_2=5 .
~~~

Thus the square test gives a uniform numerical bound along a family in which the primitive mass of the original trace measure tends to infinity.
