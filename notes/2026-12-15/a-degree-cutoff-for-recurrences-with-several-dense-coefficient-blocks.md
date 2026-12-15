# A degree cutoff for recurrences with several dense coefficient blocks

Fix the number of block spacings $b\ge1$. Suppose $G=CP$ is a primitive integer polynomial whose coefficients occur only in the intervals $jN+[0,w]$, $0\le j\le b$, with $1\le w<N$. Here $C$ has integer coefficients, $P$ is a monic irreducible integer polynomial with a nonzero root which is not a root of unity, $\deg P>w$, and $e=\deg C$. Write $m=\log M$. For any fixed prime $p>2^b$ put $\gamma_b=\log(p/2^b)/(p+1)$. Along every such sequence with $N\to\infty$,

~~~math
 \frac{(w+e)\sqrt w\log(2N)}{N}\longrightarrow0
 \quad\Longrightarrow\quad \liminf m(P)\ge\gamma_b.                                      \tag{1}
~~~

Thus widths and cofactor degrees $o((N/\log N)^{2/3})$ suffice. The blocks can have arbitrary integer coefficients, repeated factors and different support patterns. For a genuinely separated support the degree qualification holds automatically once $N>w+e$, since any occupied block with $j>0$ gives $\deg P\ge N-e$. It excludes an arbitrary polynomial placed entirely in block zero. For any fixed $h<\gamma_b$, the proof gives a finite numerical test excluding $m(P)\le h$ from the specified parameters. If $P$ is reciprocal, its Gram determinant ratio at degree squared then exceeds $e^{2h}$. [Gram inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

The earlier multiblock comparison treated an irreducible section at width $o(\sqrt N)$. Its general error term can stay positive at square-root width when the section's own measure grows. Here we bound the error relative to the torus measure and also subtract a potentially noncyclotomic cofactor. [Earlier multiblock comparison](../../research/lehmer-mahler-measure/a-mahler-gap-for-growing-blocks-in-arbitrary-reciprocal-signatures.md) · [Square-root examples](../../research/lehmer-mahler-measure/sharpness-of-the-square-root-block-width-for-torus-sampling.md) · [Two isolated ends](../2026-12-14/mahler-measure-with-two-isolated-endpoints-and-a-growing-middle-block.md)

## Removing the common factor and bounding the cofactor

Write $G(X)=F(X,X^N)$, with $F(X,Y)=\sum_{j=0}^b A_j(X)Y^j$ and $\deg A_j\le w$ for every occupied block. A common primitive polynomial factor of the $A_j$ divides $C$ since $\deg P>w$. Cancel their common polynomial gcd from both sides. Primitivity and integrality remain valid, and $w,e$ are still upper bounds. The resulting $A_j$ have no common complex root. There are at least two occupied blocks since otherwise $P$ would be a monomial or have degree at most $w$.

Put $I=m(F)$ on the two-dimensional torus. Then $I\ge\gamma_b$. Indeed no nonconstant factor depending only on $X$ remains. Take an irreducible Laurent factor of $F$ whose section contains $P$. It has positive $Y$-width $a\le b$ and has no identically zero section since every factor has $X$-width at most $w<N$. The Frobenius resultant of this factor in $Y$ either gives measure at least $\log(p/2^a)/(p+1)$ or forces its section to have only roots of unity in $\mathbb C^\times$. The latter contradicts the choice of $P$. Other integral factors have nonnegative measure. [Frobenius resultant and its zero case](../../research/lehmer-mahler-measure/a-mahler-gap-for-growing-blocks-in-arbitrary-reciprocal-signatures.md#a-frobenius-resultant-in-the-variable-of-bounded-degree)

Let $`L=\|G\|_1=\sum_j\|A_j\|_1`$ and $K\le(b+1)(w+1)$ be the number of occupied sites. For each nonmonomial irreducible factor $Q$ of $C$, choose the largest $j$ with $Q\nmid A_j$. Reducing at a root of $Q$ shows that at least two blocks survive. Discard the higher blocks divisible by $Q$. The surviving upper block is separated from the lower prefix by an exponent gap of at least $N-w$. The product formula at the roots of $Q$ gives $(N-w)m(Q)\le(\deg Q)\log L$. Summing with multiplicities and applying the sparse coefficient-length inequality gives
~~~math
 m(C)\le \frac{e}{N-w}\log L,\qquad
 \log L\le(K-1)\log2+m(P)+m(C).                                        \tag{2}
~~~
The first estimate also permits $X$ as a factor since $m(X)=0$. In proving (1) we may take $m(P)\le1$ since $\gamma_b<1$. If $e\le(N-w)/2$, then $0\le I\le\log L\le I_0:=2[(b+1)(w+1)\log2+1]$. [Product-formula gap inequality](removing-noncyclotomic-cofactors-from-a-sparse-multiple.md#removing-a-product-of-substituted-factors) · [Akhtari–Vaaler, Theorem 1.1](https://arxiv.org/pdf/1810.12413#page=2)

## Squarefree linear combinations on a single circle

Each nonconstant $A_j$ has a partner $B=\sum_i u^i A_i$ with $1\le u\le bw+1$ and $\gcd(A_j,B)=1$. At each of at most $w$ roots of $A_j$, the equation in $u$ is a nonzero polynomial of degree at most $b$. The Wronskian $A_j'B-A_jB'$ is nonzero since $A_j/B$ is nonconstant. Any repeated root of $A_j+vB$ must be a zero of this Wronskian and determines $v$ uniquely, since $B$ cannot vanish there. At most $2w$ values of $v$ fail. Take two distinct good positive integers $v_1,v_2\le2w+2$. Then
~~~math
 A_j=\frac{v_2(A_j+v_1 B)-v_1(A_j+v_2 B)}{v_2-v_1}.
~~~
Keep both squarefree combinations $S$, and keep each nonzero constant packet unchanged. There are at most $2(b+1)$ combinations, each of degree at most $w$. Each is an integral linear combination of the packets with sum of absolute weights bounded by
~~~math
 D=(b+1)\big(1+(2w+2)(bw+1)^b\big).
~~~
On the unit circle $\log\max_i|A_i(x)|\le b\log2+m_Y(F(x,Y))$ by the elementary coefficient inequality on each fiber. Thus $`0\le m(S)\le H_*:=I+b\log2+\log D`$.

Fix $0<\epsilon\le1/4$, and put $\tau=\epsilon/[16N(b+1)w]$. Choose $1+\epsilon/N\le r\le1+2\epsilon/N$ at distance at least $2\tau$ from every root modulus of these squarefree combinations. The total deleted length is at most $8(b+1)w\tau=\epsilon/(2N)$. At every angle, each combination satisfies
~~~math
 m(S)-V\le\log|S(re^{i\theta})|\le m(S)+w\log r+V ,
 \qquad V=1+\sqrt{w\big(2H_*+2w\epsilon/N+\log(1/\tau)\big)\log(2w/\tau)}. \tag{3}
~~~
For details, fold the roots $\alpha_i/r$ into the disk by $z\mapsto z/\max(1,|z|)^2$, and denote the resulting points by $u_i$, including $u_i=0$ for a root at zero. The separation implies $1-|u_i|\ge\tau$, using $r+2\tau<2$. The nonzero integer discriminant bounds
~~~math
 \sum_{h\ge1}\frac{|\sum_i u_i^h|^2}{h}
 \le w\big(2m(S)+w\log r+\log(1/\tau)\big).
~~~
This estimate uses squarefreeness of $S$ and holds for reducible $S$ and arbitrary integral leading coefficient. Smooth the circle potential by replacing $u_i$ with $e^{-\tau/(2w)}u_i$. Its total change is at most $1/2$ by the separation. Fourier Cauchy–Schwarz bounds the smoothed potential by the square root in (3). Its mean before smoothing is zero, and the circle mean of $\log|S|$ lies between $m(S)$ and $m(S)+w\log r$. Constant $S$ satisfy (3) directly. [Discriminant proof and Fourier series](angular-distribution-and-the-order-of-a-coefficient-recurrence.md#a-circle-on-which-the-angular-potential-is-small)

Define $F_r(X,Y)=F(rX,r^N Y)=\sum_j B_j(X)Y^j$. The upper bound in (3), the linear identities recovering $A_j$, and Cauchy's coefficient formula give
~~~math
 \log\sum_j\|B_j\|_1\le U:=H_*+V+2(b+1)\epsilon+
                      \log\big((b+1)(w+1)(4w+5)\big).
~~~
Conversely any one retained $S$ has modulus at least $e^{-V}$ there and coefficient weights of sum at most $D$. This gives $\max_j |B_j(x)|\ge\kappa:=e^{-V}/D$ on $|x|=1$. Both estimates use the same radius.

## Recovering one packet from the derivatives

We prove a comparison with explicit constants for complex packets $B_j$ on the unit circle, assuming only $`\sum\|B_j\|_1\le e^U`$ and $\max_j|B_j(x)|\ge\kappa$ with $0<\kappa\le1$. Set
~~~math
 T_b=(10(b+2))^{8(b+1)},\quad N>T_bw,\quad
 l=\max\left(1,\left\lceil\frac{\log2+U-\log\kappa}{\log(N/(T_bw))}\right\rceil\right),
 \qquad k=b(2l-1).
~~~
To isolate block $j$, put $q_j(z)=\prod_{i\ne j}(z-i)/(j-i)$ for $0\le i\le b$, and
~~~math
 H_l(v)=v^l\sum_{a=0}^{l-1}\binom{l+a-1}{a}(1-v)^a.
~~~
The identity $H_l(v)+H_l(1-v)=1$ follows by matching the first $l$ Taylor coefficients at zero and one. The difference from one has both zeros of order $l$ and degree at most $2l-1$. The polynomial $h_j=H_l\circ q_j$ has degree $k$ and coefficient one-norm at most $T_b^l$. At $i+h$ with $0\le h\le w/N$ it differs from the indicator of $i=j$ by at most $(T_b w/N)^l$. For the constants, $`\|q_j\|_1\le(b+2)^{b+1}`$ and $|q_j'(z)|\le (b+2)^{3b+3}$ on $[0,b+1]$. Use $\binom{l+a-1}{a}\le4^l$, $l\le2^l$, and the formula for $H_l$ at the nearer endpoint, with the other factor of modulus at most two.

Let $g(\theta)=F_r(e^{i\theta},e^{iN\theta})$ and $\mathcal D=(-i/N)d/d\theta$. At each angle apply $h_j(\mathcal D)$ for a packet attaining the maximum there. On every occupied Fourier frequency its multiplier has the preceding approximation, so
~~~math
 |h_j(\mathcal D)g(\theta)|\ge\kappa-e^U(T_bw/N)^l\ge\kappa/2.
~~~
For some $0\le a\le k$, one of $\Re g,\Im g$ therefore has $`a`$th derivative of absolute value greater than $N^a\kappa/(4T_b^k)$ there. For each component and order, its derivative exceeds this threshold in absolute value on a union of at most $4(b+1)N+1$ arcs. Indeed the endpoints solve one of two trigonometric polynomial equations of degree at most $bN+w$. Constant derivatives give the full or empty set.

On an arc with a real derivative of order $a\ge1$ bounded in absolute value below by $J$, its sublevel of height $t$ has length at most $2a(t/J)^{1/a}$. Use $a+1$ quantiles of the sublevel set separated successively by its length divided by $a$. The divided-difference formula gives this inequality by the mean value theorem. For $t<\kappa/(4T_b^k)$ the order-zero arcs give no sublevel points. Summing over all arcs and orders and then using the trivial bound for larger $t$ gives
~~~math
 \Pr(|g|\le t)\le M(t/\kappa)^{1/k},\qquad M=100(b+1)T_b(k+1)^2.        \tag{4}
~~~
With the two angles independent, the bound is $8b(t/\kappa)^{1/b}$ for $0<t\le\kappa$. Indeed a fiber has multiplicative Mahler measure at least $\kappa/2^b$ by its largest coefficient. At small $t$, dividing each root distance by its modulus truncated below at one forces a root within normalized distance $2(t/\kappa)^{1/b}$. A circle arc within normalized distance $a\le1/2$ from a root has normalized length at most $2a$, since any such root has modulus at most two. The trivial bound covers larger $t$. Constant fibers have modulus at least $\kappa$.

The two sublevel probabilities differ by at most $\xi=\min(1,4(w+1)/N)$ at every $t$. Conditional on $e^{iN\theta}$, the first angle is on a rotated $N$-point grid. The inequality in this first angle is given by a real trigonometric polynomial of degree at most $w$ with at most $2w$ zeros unless constant. This bounds the grid discrepancy, including isolated points. Below $t=\kappa(\xi/M)^k$ use (4) for the difference, and above it use $\xi$ up to $e^U$. Integration against $dt/t$ yields
~~~math
 |m(F_r(X,X^N))-m(F_r)|\le E:=\xi\big[U-\log\kappa+k(1+\log(M/\xi))\big].  \tag{5}
~~~

## A numerical cutoff and its growth rate

Increasing the two coordinate radii from $(1,1)$ to $(r,r^N)$ increases the torus mean by a number in $[0,(w+bN)\log r]$, by one-variable Jensen in succession. The section mean also increases by at most $(w+bN)\log r$. Equations (2) and (5), with $\log L\le U$ since $r>1$, thus prove
~~~math
 m(P)\ge I-2(b+1)\epsilon-E-\frac{eU}{N-w}.                             \tag{6}
~~~
All error terms on the right are explicit nondecreasing functions of $I$. For $e\le(N-w)/2$ and a threshold $0<h<\gamma_b$, partition $[\gamma_b,I_0]$ at its positive integer points. In each interval use its lower endpoint for the leading $I$ and its upper endpoint for $U,E$. If every lower bound exceeds $h$, the parameters exclude $m(P)\le h$. The test only uses elementary real functions and integer ceilings, for which upper bounds may always be used.

Here is why it succeeds asymptotically throughout (1). Fix $\epsilon$. Eventually $w\le N^{2/3}$ and $e\le(N-w)/2$. Uniformly for $\gamma_b\le I\le I_0$,
~~~math
 U-\log\kappa\ll_{b,\epsilon}(1+I)\sqrt w\log(2N),\qquad
 k\ll_b 1+(U-\log\kappa)/\log N,\qquad \log M\ll_{b,\epsilon}\log(2N).
~~~
These follow from the displayed definitions, $I_0\ll_b w+1$, and $\log(N/(T_bw))\ge(\log N)/4$ eventually. The sum $E+eU/(N-w)$ is therefore $O_{b,\epsilon}((1+I)(w+e)\sqrt w\log(2N)/N)$. On each interval in the test, one plus the upper endpoint is at most a constant depending on $\gamma_b$ times the lower endpoint. Thus the testing loss is $o(I)$ uniformly. Choose $2(b+1)\epsilon<\gamma_b-h$ to obtain the finite-margin test eventually. Applying (6) for each fixed $\epsilon$ and then sending $\epsilon$ to zero proves (1). This gives an effective cutoff for prescribed width and cofactor bounds with a known rate in (1).

## An explicit cutoff for three blocks

For $b=2$, every $N\ge2^{1600}$ satisfies
~~~math
 \max(w,e)\le\left(\frac{N}{10^7\log N}\right)^{2/3}
 \quad\Longrightarrow\quad m(P)>\frac3{40}.                            \tag{7}
~~~
Thus on this width range, a search for exceptions with $m(P)\le3/40$ only needs spacings $N<2^{1600}$. For a reciprocal $P$, the Gram determinant ratio exceeds $\exp(3/20)$ throughout the excluded tail.

For clarity, take the class $w,\deg C\le\sqrt N$ and count each distinct eligible $P$ with $m(P)\le3/40$ once by its degree. Its ordinary counting series is a polynomial of degree less than $3\cdot2^{1600}$. Indeed (7) eliminates all $N\ge2^{1600}$ in this class, as verified below. At the remaining spacings $d\le2N+w<3\cdot2^{1600}$, and the coefficient bound $|[X^j]P|\le\binom dj e^{3/40}$ gives finite lists. For any listed $P,N,w$, impose vanishing of the coefficients of $CP$ outside the three intervals and solve the resulting homogeneous linear system for $C$ of degree at most $\lfloor\sqrt N\rfloor$. Any nonzero rational solution scales to a primitive integral solution. Thus unbounded cofactor coefficients introduce no further search. One may use an algebraic threshold below $e^{3/40}$, for example $43/40$, to perform all the measure comparisons by real algebraic arithmetic.

Use $p=11$, $\epsilon=1/1024$ and $X=\log N>1100$. We can take $m(P)\le1$. Then $w,e\le N^{2/3}$, $e\le(N-w)/2$, $I\le I_0\le11w$, and $\log T_2=24\log40<89$. In particular $\log(N/(T_2 w))\ge X/3-89\ge X/4$. We have $D\le111w^3$, $\log D\le3X$, $\log(1/\tau)=\log(49152Nw)\le2X$ and $\log(2w/\tau)\le3X$. Substitution into (3) gives
~~~math
 H_*\le I+4X,\qquad V\le7(1+I)\sqrt w\,X,\qquad
 U\le15(1+I)\sqrt w\,X,\qquad U-\log\kappa\le25(1+I)\sqrt w\,X .
~~~
For the second bound the expression in the first parentheses under the square root in (3) is at most $2I+11X$. For the third, $\log(3(w+1)(4w+5))\le\log(54w^2)\le2X$.

The ceiling in $l$ and the lower denominator $X/4$ give $k=4l-2\le420(1+I)\sqrt w$. Hence $k+1\le6000w^{3/2}\le6000N$. With $\xi=4(w+1)/N$, this yields $\log(M/\xi)\le\log300+89+2\log(6000N)+X\le4X$. From (5) and the bound for $U$,
~~~math
 E+\frac{eU}{N-w}
 \le (1+I)\,\frac{(17000w+30e)\sqrt w\,X}{N}
 \le \frac{1+I}{500}.
~~~
Indeed $\xi\le8w/N$, $1+4X\le5X$, and $17030/10^7<1/500$. Since $11/4>\exp(1)$ we have $I\ge\gamma_2>1/12$. Formula (6) now gives $m(P)>(499/500)/12-1/500-6/1024>3/40$. This proves (7) for every spacing beyond the displayed threshold.

In particular there is a uniform bound at **every** $N$ when $w,e\le\sqrt N$ under the same hypotheses.
~~~math
                     m(P)>\frac1{4\cdot160^3}>10^{-9}.
~~~
For $N\ge2^{1600}$, $N^{1/4}>10^7\log N$ holds at the endpoint and the ratio $N^{1/4}/\log N$ increases thereafter. Thus (7) applies. Below that endpoint $d=\deg P\le2N+w<3\cdot2^{1600}$, so $\log d<1112$. For $d\ge3$ the minimum of $(\log x)/x$ on $[\log3,1112]$ occurs at an endpoint, where both values exceed $1/160$. Voutier's main inequality gives $m(P)>(\log\log d/\log d)^3/4>1/(4\cdot160^3)$. For $d=2$ his Corollary 2 gives $m(P)>2/(\log6)^3$. These estimates settle the small spacings for this margin without enumerating any polynomials. [Voutier's theorem and Corollary 2](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=4)

The construction available for an arbitrary reciprocal $P$ of degree $d$ illustrates the remaining degree issue. Its monic section has the form $X^{2N}-X^N B_N(X)+1$ with a symmetric Laurent middle coefficient, at primes $N>d+1$. The cofactor then has degree exactly $2N-d>N$. Taking $N$ larger makes the middle block relatively narrower and increases the cofactor degree at the same time. Applying (7) to the unrestricted problem would require a different representation controlling both quantities or a bound for the specified factor with this larger cofactor. [Universal quadratic section and its complementary factor](../../research/lehmer-mahler-measure/every-reciprocal-unit-as-a-factor-of-a-separated-quadratic-section.md)
