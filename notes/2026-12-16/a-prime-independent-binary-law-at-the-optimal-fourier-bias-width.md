# A prime-independent binary law at the optimal Fourier bias width

Let $P$ be the minimal polynomial of a fixed nontorsion algebraic unit $\alpha$, of degree $d$ and log Mahler measure $H$. Suppose that $P$ has at least one root of modulus one. Denote the number of these roots by $u$, counting each nonreal pair twice. At an odd prime $p$, take any root $x$ of $P$ modulo $p$. For a probability measure on binary words of width $w$ let $\nu$ be its endpoint law on $\mathbb F_p$, using the original powers $1,x,\ldots,x^{w-1}$. Its Fourier bias is
~~~math
                 B(\nu)=\max_{\xi\ne0}\left|\sum_{y\in\mathbb F_p}
                           \nu(y)e^{2\pi i\xi y/p}\right|.
~~~

There is a single explicit law on an infinite sequence of ordinary bits, depending only on the unit-circle roots of $P$, whose first $w$ sites have bias tending to zero whenever
~~~math
                   w-\frac{\ln p-u\ln\ln p}{H}\ \longrightarrow+\infty .
                                                                    \tag{1}
~~~
The result holds at every reducing prime and every choice of root. If that difference tends to $-\infty$, the bias tends to one for **every** law on ordinary binary words, including laws chosen after seeing $p,x,w$. For fixed $0<\delta<1$, the first width with bias at most $\delta$ for the explicit law, and the first such width attainable by any law, therefore both equal $(\ln p-u\ln\ln p)/H+O_{P,\delta}(1)$. At the degree-ten Salem benchmark the coefficient is eight. The conclusion is about the individual nonconstant Fourier coefficients; a bias bound at fixed tolerance alone does not give relative pointwise equidistribution.

## Correlating ordinary bits with the neutral angles

List the $u/2$ unit roots in the open upper half-plane as $e^{i\theta_l}$. Real unit roots would be $1$ or $-1$, excluded by irreducibility and the nontorsion hypothesis. Define $f(j)\in\mathbb R^u$ by using the pair $(\cos(j\theta_l),\sin(j\theta_l))$ for every $l$. Choose $U$ uniformly on the cube $[-1,1]^u$. Conditional on $U$, choose the bits independently with
~~~math
              \Pr(\epsilon_j=1\mid U)=b_j=\tfrac12+
                                          \frac{\langle U,f(j)\rangle}{4u}.
~~~
Thus $1/4\le b_j\le3/4$. The latent vector $U$ is sampled just once for the whole word. Its role is to test the coherent sum of a Fourier phase in each neutral direction.

For a frequency $\xi\ne0$ choose the lifts $t_j\in[-1/2,1/2]$ of $\xi x^j/p$ modulo one. If its coefficient has modulus at least $\delta$, then
~~~math
      \sum_{j<w}t_j^2\le C_\delta,\qquad
           \left|\sum_{j<w}t_je^{ij\theta_l}\right|\le C_{P,\delta}
                             \quad(1\le l\le u/2).                       \tag{2}
~~~
Indeed $|1-b+b e^{2\pi it}|^2=1-4b(1-b)\sin^2(\pi t)$ bounds the conditional modulus by $e^{-c\sum t_j^2}$ uniformly in $U$. For the second inequality write the conditional product as
~~~math
   e^{2\pi i\sum b_j t_j}G(U),\qquad
   G(U)=\prod_{j<w}(1-b_j+b_je^{2\pi it_j})e^{-2\pi i b_jt_j}.
~~~
Each factor has modulus at most one and each first derivative in $U$ has modulus $O(t_j^2)$: differentiating in $b_j$ cancels the linear terms of $e^{2\pi it_j}-1$ and $2\pi it_j(1-b_j+b_je^{2\pi it_j})$. Thus $|G|\le1$ and every first derivative of $G$ is $O_\delta(1)$. Integrate the exponential times $G$ by parts in any coordinate of the cube. Boundary terms are bounded and the linear phase has derivative $(2\pi/(4u))\sum t_j f(j)_i$. This bounds the absolute coefficient by $C_{P,\delta}/|\sum t_jf(j)_i|$ when the denominator is nonzero. Together with the observed lower bound $\delta$ this proves (2).

## Exact recurrence away from the two ends

There is an integer $L=L(P,C)$ such that **any** finite segment of phases satisfying the recurrence $P(S)t=0$ modulo one and $\sum_j\|t_j\|_{\mathbb R/\mathbb Z}^2\le C$ has all its centered lifts smaller in modulus than $1/(2\|P\|_1)$ at positions at distance at least $L$ from the ends. Here $S$ is the forward shift and the recurrence is required wherever its full stencil fits. This fact uses the neutral conjugate.

First consider a doubly infinite solution of that recurrence modulo one with centered real lifts $a=(a_j)_{j\in\mathbb Z}$ in $\ell^2$. Then $c=P(S)a$ is an integer sequence of finite support since $a_j\to0$ at both ends. Fourier transformation on the circle gives the Laurent polynomial $\widehat c=P(e^{\pm i\theta})\widehat a$, with $\widehat a$ square-integrable. The numerator $\widehat c$ vanishes at every circle root of the multiplier, since otherwise division there would give a non-square-integrable pole. One such root already forces divisibility of the integer Laurent polynomial by $P$ in the corresponding variable, by irreducibility and monicity (the reciprocal also has unit leading coefficient). The quotient is an integer Laurent polynomial. Fourier inversion shows that all $a_j$ are integers and hence the torus sequence is identically zero. This is the homoclinic obstruction in the Salem case and the same proof applies with any number of expanding pairs.

If no $L$ worked, translate violating sites of increasingly long segments to the origin, where their torus distance from zero is bounded below. Compactness and a diagonal subsequence give a doubly infinite torus solution. Fatou's inequality gives the square-sum bound on its centered lifts. This contradicts the preceding paragraph. The finite-segment assertion follows. On the trimmed middle interval every full stencil on the centered real lifts now has modulus below one and is an integer, hence equals zero **over the reals**. For the phases of (2) the recurrence modulo one is automatic from $P(x)=0\bmod p$. [Related Salem Fourier obstruction at fixed words](../2026-12-09/counting-decaying-fourier-coefficients-at-reductions-of-a-salem-number.md)

## Recovering the size of the linear functional

Trim $L$ sites at each end of the word and let $m=w-2L$. We may assume $m\ge d$. The exact middle segment is
~~~math
                 t_{L+j}=\sum_{P(z)=0} c_z z^j,\qquad 0\le j<m ,
~~~
with conjugation-compatible coefficients, since the roots of $P$ are simple. From the square-sum bound, the coefficients for $|z|<1$ are $O_{P,\delta}(1)$ and those for $|z|>1$ are $O_{P,\delta}(|z|^{-m})$. Indeed divide every evaluation row $(z^j)_{j<m}$ by its Euclidean length. The normalized row frame has least singular value bounded away from zero for fixed $P$; multiplying back gives these estimates on its expansion coefficients. [Uniform lower bound for the normalized evaluation matrix](uniform-covering-of-target-theta-cosets-at-growing-source-degree.md#a-uniform-bound-for-the-projection)

Removing the end sites changes the neutral Fourier sums in (2) by at most $L$ in modulus, after accounting for the initial phase. The nonneutral terms contribute $O_{P,\delta}(1)$ to each middle neutral sum by the coefficient bounds and geometric summation. The Gram matrix of the $u$ neutral rows has diagonal $m$ and bounded off-diagonal entries by distinctness and geometric summation. Both signs of the angles are available since $t_j$ are real. Inverting this matrix gives $|c_z|=O_{P,\delta}(1/m)$ for every neutral $z$.

Work in the real embedding space of the order $O=\mathbb Z[\alpha]$ and put $I=\ker(O\to\mathbb F_p,\alpha\mapsto x)$. In each expanding coordinate divide by $|z|^m$, in each neutral coordinate by $m$, and leave the contracting coordinates unchanged. Let $V_m=e^{mH}m^u$ be the product of the divisors, counting both complex coordinates. The real functional $F(v)=\sum_z c_z v_z$ has bounded norm $O_{P,\delta}(1)$ on these scaled coordinates by the three coefficient estimates. It is nonzero, and integral on the scaled image of $I$. Indeed its values on the first $d$ powers of $\alpha$ are the lifts of the evaluation character $\xi x^L/p$ on those powers. Since these powers form an integral basis of $O$, additivity gives the same character modulo one on the whole order.

The scaled ideal has determinant $c_P p/V_m$ and its nonzero vectors have length at least $(p/V_m)^{1/d}$ by the field norm. The latter is nonzero and divisible by $p$ for every nonzero ideal element. Minkowski's second theorem gives $d$ independent ideal vectors of length $O_P((p/V_m)^{1/d})$. A nonzero integral functional on this lattice therefore has norm at least $c'_P(V_m/p)^{1/d}$. Comparing with the bounded norm of $F$ proves that bias at least $\delta$ implies $e^{wH}w^u\le C_{P,\delta}p$. Here restoring the $2L$ sites changes the scale by a bounded factor. All index and norm arguments work also at ramified primes. [Minkowski's second theorem](https://cseweb.ucsd.edu/~daniele/papers/bookChap1.pdf#page=13)

## A common large Fourier coefficient for all binary laws before the threshold

Take the same coordinate scaling with $m=w$ and set $V_w=e^{wH}w^u$. The dual scaled ideal has determinant $c_P^{-1}V_w/p$, so Minkowski's first theorem gives a nonzero real functional $F$ integral on the ideal and of scaled norm $O_P((V_w/p)^{1/d})$. In unscaled coordinates this means that its coefficients in the embedding coordinates are at most a constant times $(V_w/p)^{1/d}$ divided by the corresponding coordinate divisor. Summing their absolute contributions over $j=0,\ldots,w-1$ gives
~~~math
                 \sum_{j<w}|F(\alpha^j)|\ll_P (V_w/p)^{1/d}.          \tag{3}
~~~
Each expanding and contracting geometric sum is bounded after its division, and the neutral sum has $w$ terms each scaled by $1/w$. Provided $w\ge d$ and $V_w/p$ is sufficiently small, $F$ cannot also be integral on $O$: it would vanish on all its first $d$ basis powers by (3). Its class is thus a nonzero character of $O/I\simeq\mathbb F_p$. If $w<d$, the same nonintegrality follows from the bound on the first $d$ powers with a constant depending on $P$, as these finitely many widths have bounded scaling.

Every binary word has phase at this same character within $O_P((V_w/p)^{1/d})$ of zero, regardless of its probability law. Taking real parts gives $B(\nu)\ge1-O_P((V_w/p)^{2/d})$. In particular the obstruction is uniform even over laws depending arbitrarily on the reducing prime. Finally $V_w/p$ crosses any fixed positive level at $w=(Q-u\ln Q)/H+O_P(1)$ with $Q=\ln p$. Its exponential factor grows by $e^H$ per added site. The lower obstruction at small $V_w/p$ and the explicit law at large $V_w/p$ give all the asserted thresholds.

## How many characters can retain large bias

For fixed $0<\eta<1$, count nonzero frequencies of modulus at least $\eta$ for the explicit law. Whenever $p/V_w\to\infty$, their number is
~~~math
                         \asymp_{P,\eta} p e^{-wH}w^{-u}.
~~~
The lower estimate holds simultaneously for **all** binary laws. Indeed solve the $d$-by-$d$ Vandermonde system for the conjugate coefficients of lifts of the first $d$ coordinates of each of the $p$ characters. These coefficients lie in a fixed bounded box. Partition it into $O_{P,\eta}(V_w)$ boxes, with side lengths a small fixed multiple of the reciprocals of the embedding divisors above. If two characters occupy one box, the difference of their recurrence extensions represents their difference character modulo one. Its sum of absolute values through width $w$ is small by the geometric sums in (3). At every binary endpoint the real part of that character is consequently at least $\eta$. Cauchy–Schwarz gives $\gg_{P,\eta}p^2/V_w$ ordered pairs sharing a box, with at most $p$ pairs per difference. Remove the zero difference. For $w<d$ one may still solve at the first $d$ powers and truncate.

For the upper estimate at $w>2L+d$, (2) attaches to each counted character a bounded vector in the dual of the scaled middle-interval ideal. Distinct characters give distinct vectors by their action on $O$. Their pairwise spacing is $\gg_{P,\eta}(V_w/p)^{1/d}$ by the independent short ideal vectors above. Ball packing bounds their number by $O_{P,\eta}(1+p/V_w)$. Bounded widths satisfy the same upper bound by increasing the constant. For comparison, independent fair bits give the larger count of order $p e^{-wH}w^{-u/2}$ in the common range $p/V_w\to\infty$. [Count for independent fair bits](../2026-12-12/counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)

## Full coverage by ordinary words with several expanding conjugates

Here is a sufficient criterion that uses all three residue classes of the exponent modulo three. Suppose $\mathbb Q(\alpha^3)=\mathbb Q(\alpha)$ and that the native ordinary support at $\beta=\alpha^3$ satisfies
~~~math
          |S_m(\beta)|\gg_P e^{3mH}m^u
                 \quad\text{for every sufficiently large }m .         \tag{4}
~~~
For example, if $r$ counts expanding conjugates of $\alpha$ with complex pairs counted twice, $9rH\le\ln2$ suffices for (4) under the displayed field equality. Indeed $\beta$ has the same $r,u$ and log measure $3H$, so apply the native volume theorem at $\beta$. The criterion also applies if the corresponding expanding attractor for $\beta$ has interior at some stride at least three. [Native binary volume and its sufficient conditions](../2026-12-12/binary-volume-with-several-expanding-and-neutral-conjugates.md)

Then, at **every** reducing prime and root, the first ordinary binary width hitting $1/2$ and the first ordinary binary width covering the whole field both satisfy
~~~math
              w_{1/2},\ w_{\mathrm{all}}
                         =\frac{\ln p-u\ln\ln p}{H}+O_P(1).           \tag{5}
~~~
The conclusion permits several expanding conjugates and requires $u>0$. Under (4) there is also a binary word law defined from $P,w$ before the prime or root is chosen which has relative pointwise error at most any prescribed $0<\delta<1$ by a sufficiently large constant shift in (5).

For necessity, a binary polynomial $F$ reaching $1/2$ gives a nonzero norm of $2F(\alpha)-1$ divisible by $p$. Geometric sums at the nonneutral places and the trivial $O(w)$ bound at each neutral place give $p\ll_P V_w$. For sufficiency take $w=3m$ and write $V=e^{3mH}m^u\asymp_P V_w$. On each of the first two lanes $3j$ and $3j+1$, assign equal probability to one binary representative per distinct native value in $S_m(\beta)$. Each image probability modulo $p$ is $O_P(1/p)$ when $V\ge p$. Indeed all values lie in an embedding box with coordinate radii of order $\max(1,|z|)^m$ for the nonneutral roots $z$ of $\beta$ and $m$ for neutral roots. Differences in a fixed residue fiber have nonzero norm divisible by $p$. After dividing by these radii the points are $\gg_P(p/V)^{1/d}$ apart. Thus each fiber contains $O_P(1+V/p)$ points, and (4) gives the probability bound. Scaling the second lane by the field unit $x$ just permutes its residues.

For the remaining lane $3j+2$, choose the correlated law above for $\beta$, independently of the other lanes. Its nontrivial Fourier coefficients have modulus at most any fixed $\eta>0$ when $V/p$ exceeds a sufficiently large constant depending on $P,\eta$. Multiplication by $x^2$ permutes its nonzero frequencies. For the first two endpoint laws $\mu_i$, Parseval gives $\sum_\xi |\widehat\mu_i(\xi)|^2=p\sum_y\mu_i(y)^2=O_P(1)$. By Cauchy–Schwarz the sum over nonzero frequencies of the absolute product of all three transforms is $O_P(\eta)$. Fourier inversion gives mass between $(1-\delta)/p$ and $(1+\delta)/p$ at every residue on taking $\eta$ sufficiently small. All digits used are ordinary bits at distinct original positions. Passing to a multiple of three costs at most two sites. This proves (5).

In fact every target has $\gg_{P,\epsilon}p(2-\epsilon)^{w/3}$ distinct binary representatives at this width after a fixed shift depending on $P,\epsilon$, for any $0<\epsilon<1$. In the third lane replace $1/(4u)$ in the definition of $b_j$ by a sufficiently small fixed positive constant so that each of the two conditional digit probabilities is at most $1/(2-\epsilon)$. The proof of (2) and its bias bound still works with changed constants. Each particular triple of words then has probability at most $|S_m(\beta)|^{-2}(2-\epsilon)^{-m}$, and each target has probability at least $1/(2p)$. Since $|S_m(\beta)|\gg_P V\gg_P p$ at the chosen width, the asserted multiplicity follows.
