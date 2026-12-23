# The state cost of surviving every binary mask

Let $F$ be a monic integer polynomial of degree $d\ge1$ with $F(0)=\pm1$. Write $H=\ln M(F)$ and let $J(L)$ be the log Euclidean covolume of the coefficient vectors of the first $L$ shifts of $F$, minus $LH$. Use $J(0)=0$. No separability or restriction on roots on the circle is needed.

Work in the ring $\mathbb Z[X]/(F)$, or in any image of this ring, writing $x$ for the image of $X$. In particular one can use a prime cycle with $F(x)=0$. On a finite set $C$ containing zero put

~~~math
       T_a(y,z)=\Pr(y-xz=a(B-B')),\qquad a\in\{0,1\},
~~~

where $B,B'$ are independent fair bits. The matrices are substochastic. For a nonempty string $w$ write $`T_w`$ for the product in reading order. Set

~~~math
 \delta(C)=-\ln\rho(T_1),\qquad
 \delta_*(C)=\sup_w\frac{-\ln\rho(T_w)}{|w|}.
~~~

The supremum allows arbitrary periodic on/off patterns. In particular $`\delta(C)\le\delta_*(C)\le\ln2`$ by the loop at zero.

## One set for all lengths and patterns

**Theorem.** For every $L\ge d$ there is a single $C$ for which

~~~math
 \boxed{\begin{aligned}
       \ln |C| &\le J(L)+O(d),
       \\ \delta_*(C)&\le H+\frac{J(L)+O(d)}{L}+O(e^{-cd}).
 \end{aligned}}                                                        \tag{1}
~~~

All constants are absolute. In fact every length-$`L`$ pattern has return probability at zero at least $\exp(-LH-J(L)-O(d)-O(Le^{-cd}))$ within $C$. One may restrict $C$ to the strongly connected component of zero for $`T_1`$. More generally, using integer amplitudes $`|a|\le D`$ for a fixed $D\ge1$ costs an extra $O(d\ln(2D))$ in the first line and $O(d\ln(2D)/L)$ in the second, with the component taken in the union of the graphs.

The determinant in the first line measures the terms left after subtracting the linear contribution $LH$. Counting the possible totals alone would retain that contribution. Compare [confinement in boxes](a-quadratic-error-bound-for-truncating-neutral-carry-states.md) for a bound in terms of the number of roots of each type.

## The intersection of two ellipsoids

Use the integral power basis of the ring before taking its image. Let $`v_j`$ represent $X^j$ for any integer $j$ and put

~~~math
             G_I=\sum_{j\in I}v_jv_j^{\mathsf T},
        \qquad \Phi(t)=\tfrac12\ln\det G_{[0,t)} .
~~~

All intervals denote sets of integers. Multiplication by $X$ is unimodular, so the determinant only depends on the interval length. For $t\ge d$,

~~~math
                        \Phi(t)=(t-d)H+J(t-d).                         \tag{2}
~~~

Indeed the matrix with columns $`v_0,\ldots,v_{t-1}`$ maps $\mathbb Z^t$ onto $\mathbb Z^d$. Its kernel has integral basis given by the fitting shifts of $F$. Appending the first $d$ coordinate vectors to these shifts gives a unimodular basis. After projecting off the kernel those last $d$ vectors have volume reciprocal to the kernel covolume and map to the unit basis. The volume multiplier on the orthogonal complement is $\exp\Phi(t)$. Also $J$ is nondecreasing. The distance of the next shift from the earlier span is the minimal coefficient norm of a monic multiple of $F$ of that degree over the reals. Every such norm is at least $e^H$ by Jensen and Parseval.

Use the positive definite matrices

~~~math
               G_-=G_{[-L,d)},\qquad G_+=G_{[0,L)} .
~~~

Take the integer vectors $u$ satisfying both $`\|G_\pm^{-1/2}u\|\le K D\sqrt d`$, with a sufficiently large absolute $K$, and use their images as states. Both matrices dominate the identity since their intervals contain $[0,d)$. The disjoint half-open unit cubes about these vectors are contained in the ellipsoid for $`G_-^{-1}+G_+^{-1}`$ of radius $2(KD+1)\sqrt d$. The volume of a Euclidean ball of radius $\sqrt d$ in dimension $d$ is at most $e^{O(d)}$, by integration against a Gaussian. Using

~~~math
 \det(G_-^{-1}+G_+^{-1})
       =\frac{\det(G_-+G_+)}{\det G_-\det G_+},\qquad
                      G_-+G_+\succeq G_{[-L,L)}
~~~

gives

~~~math
 \begin{aligned}
 \ln |C|&\le \Phi(L+d)+\Phi(L)-\Phi(2L)+O(d\ln(2D))
        \\ &=J(L)+J(L-d)-J(2L-d)+O(d\ln(2D))
        \\ &\le J(L)+O(d\ln(2D)).
 \end{aligned}                                                        \tag{3}
~~~

The common $d$ columns needed to fit a unit cube do not cost an extra term proportional to $LH$.

## A short record even for very long words

Fix the amplitudes $`a_j`$ on a length-$`L`$ block. For one word of independent fair bits record its total

~~~math
                     Y=\sum_{j=0}^{L-1} a_j B_j v_j\in\mathbb Z^d .
~~~

Its Shannon entropy in nats is at most $\Phi(L)+O(d\ln(2D))$. Indeed add independent uniform noise on the centered unit cube. The differential entropy of the sum is the discrete entropy of $Y$ by disjointness, and its covariance is at most $`(D^2/4+1/12)G_+`$. Apply the Gaussian entropy bound.

At each cut $0\le i\le L$ consider the two vectors

~~~math
 \begin{aligned}
   Z_i^-&=D^{-1}G_-^{-1/2}\sum_{j\lt i} a_j(B_j-1/2)v_{j-i},
   \\ Z_i^+&=D^{-1}G_+^{-1/2}\sum_{i\le j\lt L} a_j(B_j-1/2)v_{j-i}.
 \end{aligned}
~~~

For each such $Z$ and unit vector $u$, the squared coefficients in $u^{\mathsf T}Z$ sum to at most one by the interval inclusions. The bound $\cosh(t/2)\le e^{t^2/8}$ and a $1/2$-net of size at most $5^d$ on the unit sphere give

~~~math
                   \Pr(\|Z\|>t)\le 2\cdot 5^d e^{-t^2/2}.
~~~

A maximal $1/2$-separated family gives the net by volume comparison.

Use a null symbol when $`\|Z\|\le K\sqrt d/2`$. Otherwise record the vector of coordinatewise floors with a flag. Equal symbols imply that the vectors differ by at most $K\sqrt d$. The entropy of one symbol is $O(e^{-cd})$. In detail the exceptional probability $q$ and $`\mathbb E[\|Z\|^2\,1_{\rm exceptional}]`$ are $`O(e^{-c_0d})`$ for large enough $K$ by integration of the tail. The flag costs at most $q\ln(e/q)$. Comparing the conditional law of the integer vector to the probability proportional to $`e^{-\|k\|^2}`$ on $\mathbb Z^d$ bounds the remaining cost, multiplied by $q$, by $`O(dq)+2\mathbb E[\|Z\|^2\,1_{\rm exceptional}]`$. This proves the claim with a smaller $c$.

The joint record has entropy at most

~~~math
                   LH+J(L)+O(d\ln(2D))+O(Le^{-cd})                    \tag{4}
~~~

by subadditivity and (2). Two independent records coincide with probability at least the exponential of minus this entropy by Jensen. On coincidence the state at cut $i$ is the image of

~~~math
             -\sum_{j\lt i}a_j(B_j-B'_j)v_{j-i}
                  =\sum_{i\le j\lt L}a_j(B_j-B'_j)v_{j-i}.
~~~

Equality uses the recorded total and invertibility of $X$. Each representation gives one of the two required norm bounds. Both endpoints are zero, and consecutive states satisfy the specified transition. This proves the length-$`L`$ estimate inside the component of zero. Deterministic steps cause no problem for the binary masks, since each $`T_0`$ edge is also a $`T_1`$ edge.

For any pattern of length $r$, repeat it $L$ times and divide into $r$ consecutive blocks of length $L$. Requiring a return within each block gives a lower bound on the zero diagonal entry of $`T_w^L`$ by the product of the $r$ lower bounds. The spectral radius of a nonnegative matrix dominates each diagonal entry. Taking roots proves (1). Encoding exceptional vectors separately is what avoids a restriction on the size of $\ln L$ compared with $d$.

The [block boundary argument](recording-block-boundaries-for-every-binary-mask.md#the-increment-of-the-determinant) gives a stronger rate estimate. It replaces $H$ by the exact periodic collision rate of the chosen pattern and charges only an increment of $J$ over one doubling.

## Sharpness at a low rate

Use a nontorsion algebraic unit $\alpha$, or a reduction $x$ of it at a prime preserving the partition of binary words of length $m$ by equality of their readings. Write $`S_m`$ for log support at that length and

~~~math
       R_m=-\ln\Pr\left(\sum_{j\lt m}(B_j-B'_j)x^j=0\right)
~~~

for the collision entropy, using $x=\alpha$ in characteristic zero. Let $`s=S_m/m\to0`$. Use the polynomial $F$ fitted at this length in the [two-block estimates (3) and (18)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-full-coefficient-for-the-peak-and-shannon-entropy). Explicitly, in the integer kernel of evaluation at $\alpha$ in width $m$, minimize

~~~math
      \ln\det M+(m-\mathop{\mathrm{rank}}M)\ln\sqrt2
~~~

over sublattices, with covolume in their span. Take the primitive gcd of the rows of a greatest-rank minimizer, with positive leading coefficient. It is monic with unit constant term and divisible by the minimal polynomial of $\alpha$. Continue to use $d,H,J$ for this $F$, and put $E=J(m)$. The cited results give

~~~math
 \begin{gathered}
       0\lt H\le s,\qquad d=o(E),\qquad E\asymp S_m-mH,\qquad d=o(m),
       \\ mH+E-o(E)-O(mHe^{-c/H})\le R_m\le mH+E+o(E).
 \end{gathered}                                                        \tag{5}
~~~

Indeed collision entropy lies between negative log peak and Shannon entropy. The fitted polynomial may have extra factors. It is important to keep its full $H$ and $E$ together.

For any finite $C$ containing zero, every entry of $`T_1^m`$ is at most $`e^{-R_m}`$. Indeed the endpoints prescribe a difference of two independent readings, whose most likely value is zero by Cauchy–Schwarz. Taking maximum row sums gives

~~~math
                    R_m\le \ln |C|+m\delta(C).                        \tag{6}
~~~

Conversely one set, even in the component of zero, satisfies

~~~math
 \boxed{\begin{aligned}
       \ln |C| &\le E+o(E),
       \\ \delta(C)\le\delta_*(C)&\le H+
          O\left(\frac{E}{m}\exp(-\sqrt{\ln(m/d)})+e^{-cd}\right).
 \end{aligned}}                                                        \tag{7}
~~~

Indeed choose $L=\lceil m\exp(\sqrt{\ln(m/d)})\rceil$. The [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
  0\le J(L)-E\ll d+(E+d)\frac{1+\ln(L/m)}{\ln(m/d)}=o(E).
~~~

Apply (1). The same estimate holds for the larger family of amplitudes whenever $d\ln(2D)=o(E)$.

For clarity $H^{-1}=o(d)$ in this argument. This follows already from the [fixed cutoff theorem and its estimate (4)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input). The degree $d$ tends to infinity by finiteness at bounded degree and bounded measure. If $H\le 1/(\ln d)^5$ along a subsequence, use the nontorsion factor of degree at most $d$ and log measure at most $H$ at the first dyadic width $B\ge d^3$ and at stride $t=\lfloor(\ln d)^4\rfloor$. Then $tH+dt(t+1)\ln(8B)/(2B)=o(1)$ forces a pass, contradicting the upper bound $`T_{\log_2 B}\ll(\ln B/\ln\ln B)^3`$.

Thus if $mH e^{-c/H}=o(E)$ for the constant in (5), **every** set with $\delta(C)\le H+o(E/m)$ requires at least $\exp((1-o(1))E)$ states. The construction attains this size even for the worst periodic mask. Without that extra condition, (5)–(7) still give

~~~math
 \boxed{\displaystyle
 R_m\ \le\ \inf_C(\ln |C|+m\delta(C))
 \ \le\ \inf_C(\ln |C|+m\delta_*(C))
 \ \le\ R_m+o(E)+O(mH e^{-c/H})=(1+o(1))R_m .}                      \tag{8}
~~~

Here $c$ can be decreased if necessary. The two infima can both be taken over finite sets containing zero and strongly connected for $`T_1`$. The estimate compares one finite collision experiment with the cost of staying in one fixed set through arbitrarily long words. The [finite optimization and Abel test](a-finite-perron-minimum-and-its-abel-sum.md) use the first infimum. An absolute positive lower bound for the rate remains open.
