# A third Taylor coefficient test for the Salem gap

Let $S$ be the minimal polynomial of a Salem number $\lambda$, and set $\eta=\lambda+\lambda^{-1}-2$. Restrict to $0<\eta<1$. Consider monic Pisot minimal polynomials $P$ with

~~~math
 zP-P^*=(z-1)S,\qquad P(0)=-q<0,\qquad
 -P/P^*=q+(q^2+4q+2)z+u_2z^2+O(z^3).
~~~

Write $K=q+1$ and $J=u_2-q^3-8q^2-13q-2$. Every such association satisfies

~~~math
   K\eta^2+\eta-\tfrac12\eta^3\lt J\le (4K-1)\eta+4 .
   \tag{1}
~~~

In particular $J$ is a positive integer. **The Salem gap is equivalent to a uniform linear lower bound $J\ge c(q+1)$, for one $c>0$, on this class.** One direction of (1) gives $\eta<\sqrt{J/K}$. The opposite direction gives $\eta\ge (J-4)/(4K-1)$. At a fixed $S$, the possible limiting ratios $J/K$ form an interval that can be computed from its conjugates. In trace degree at least three, every integer $J$ in the interior ranges specified below occurs at every sufficiently large prescribed $q$.

The two prescribed lower coefficients can be realized for every sufficiently large integer $q$ at every fixed $S$ in the stated range. This quantifier is essential when using the upper bound in (1). [Universal two-coefficient construction](every-small-salem-number-has-a-shift-one-seed-with-two-prescribed-initial-coefficients.md)

## The excess is a positive second moment

Write the conjugates of $t=\lambda+\lambda^{-1}$ as $t_1,\ldots,t_d=t$. The trace variables $w_i=2-t_i$ lie in $(0,4)$ at the compact places, and $w_d=-\eta$. For the association above, the positive trace weights $v_i$ satisfy

~~~math
  \sum_i v_i=K,\qquad \sum_i w_i v_i=1,\qquad
                   T=\sum_i v_i/w_i<1/2 .
   \tag{2}
~~~

For clarity, take the reciprocal kernel $`G=P^*/(P^*-zP)=\sum_{j\ge0}m_jz^j`$ and extend $m_{-j}=m_j$. The rational function $2G-1$ has equal signed weights on the two roots over each trace, positive at the circle poles and negative at the exterior pair, with total weight one. The crossing at $z=1$ is simple with positive weight. Indeed $P$ is nonreciprocal and $`P,P^*`$ have no common zero. The winding number of $`-zP/P^*`$ counts all circle preimages of $-1$ positively. For the hard sign the exterior root of $P$ exceeds $\lambda$, giving the negative weight at $\lambda$. To check the ordering directly, let $\beta$ be the Pisot root. The product of the moduli of the remaining conjugates is $q/\beta$, so each of them has modulus at least $1/\beta$. Coprimality excludes a root at $1/\beta$ itself. Hence $P(1/\beta)$ has the sign of $P(0)$, and $`P^*-zP`$ is positive both at zero and at $1/\beta$. Its only zero in $(0,1)$ is the simple root $1/\lambda$, so $1/\lambda>1/\beta$. Multiply each individual weight over $t_i$ by $w_i$ to obtain $v_i$. The weight remaining at $1$ is $1-2T$, proving the last inequality of (2). [Signed weights and sign of each residue](../../research/lehmer-mahler-measure/pisot-association-level-and-the-integral-trace-interlacer.md#a-positive-measure-from-a-pisot-association)

Let $C_j(z+z^{-1})=z^j+z^{-j}$. Then $b_j=2m_j-m_{j-1}-m_{j+1}=\sum_i v_i C_j(t_i)$ for $j\ge1$, and $b_0=2K$. The weight at $1$ drops out. The stated Taylor coefficients give

~~~math
 m_1=-q,\qquad m_2=-4q-2,\qquad m_3=q^3+8q^2+4q-u_2 .
~~~

Thus $b_1=2K-1$, giving the middle relation of (2), and $b_2=u_2-q^3-8q^2-11q-4$. Since $C_2(t)=t^2-2$,

~~~math
 J=b_2-2K+4=\sum_i w_i^2v_i .
~~~

For the upper bound, $(w+\eta)(4-w)\ge0$ at every support point. Integrating against the weights gives the right side of (1). For the lower bound, $(w+\eta)(w-\eta)^2/w$ is nonnegative at the compact places and zero at the exterior place. Its weighted sum is $J-\eta-K\eta^2+\eta^3T$. Now use $T<1/2$.

If the Salem gap holds, $\eta$ is bounded below in the range under consideration, so (1) gives the linear separation. Conversely, fix any such $S$ and let $K$ tend to infinity along its associations from the universal construction. The proposed separation forces $\eta\ge c/4$ for this $S$. The excluded range $\eta\ge1$ already has a positive gap. In particular this is an arithmetic test on the third coefficient with no seed degree cutoff.

There is a further necessary condition for a sequence closing the gap. The measure with weights $w_i^2v_i$ at $t_i$ has integral power moments: the original positive trace measure does by the integral $b_j$ and mass $K$, and the multiplier $(2-t)^2$ is an integer polynomial. Its mass is $J$ and it still gives positive weight to $t>2$. The integral-moment gap estimate implies $2\log\lambda>1/(1000\lceil4\exp(8\pi J)\rceil^2)$. Thus along a closing sequence one must have both $J\to\infty$ and $J/K\to0$ whenever $K\to\infty$. [Positive integral moment estimate](../../research/lehmer-mahler-measure/a-uniform-spectral-gap-for-positive-integral-moment-measures.md)

## A quantitative gap at unbounded norm, with arbitrary cyclotomic factors

The same estimate also applies if $`zP-P^*`$ is replaced by a general normalized shift-one host $`P^*+z\sigma P`$, $\sigma=\mathop{\mathrm{sgn}}P(0)$, with its Salem factor and an arbitrary cyclotomic cofactor. Let $q=|P(0)|$, $K=q+1$, and let $u_1$ be the linear coefficient of $`\sigma P/P^*`$. Fix a real $C\ge0$. Whenever

~~~math
                          u_1\ge q^2+4q+3-C ,
~~~

one has $\log\lambda\gg_C\sqrt{\log K/K}$ as $K\to\infty$. There is no degree restriction. It suffices to consider $0<\eta<1$ and a nonreciprocal seed. A reciprocal Pisot seed contributes no Salem factor. The positive trace measure $\nu$ of the association includes any cyclotomic traces with their weights. It has mass $K$, and at $w=2-t$ its first moment is $W=2K-b_1=q^2+4q+3-u_1\le C$. Its second moment $`J'=\int w^2\,d\nu`$ is a positive integer, as the exterior weight is positive. The measure $w^2\nu$ retains the exterior point and has all power moments integral. Its mass now satisfies

~~~math
                        J'\le (4-\eta)W+4\eta K\le4C+4\eta K .
~~~

Set $h=\log\lambda$. Here $h<1$ and $\eta=2(\cosh h-1)\le2h^2$. The positive integral moment estimate gives $\log(1/h)<\log(50000)+16\pi J'$ since $\lceil4e^{8\pi J'}\rceil\le5e^{8\pi J'}$. Consequently

~~~math
 \log(1/h)< A_C+128\pi K h^2,\qquad A_C=\log(50000)+64\pi C .
~~~

For example $\log K\ge 8A_C$ implies $h>\sqrt{\log K/(1024\pi K)}$. This is immediate for $h\ge K^{-1/4}$, and otherwise $\log(1/h)>(\log K)/4$. For a prime-field multiplier marked by a Salem factor dividing a signed word of degree below the original double-logarithmic width, the resultant identifies its binary partition with the real one. Thus the same lower bound, capped by $\log2$, applies to the normalized log cardinality. For the unpadded Salem trace order, discriminant arguments also give stronger asymptotic restrictions in terms of its least strict integral interlacer. [Positive measure with arbitrary cyclotomic factors](../../research/lehmer-mahler-measure/pisot-association-level-and-the-integral-trace-interlacer.md#a-positive-measure-from-a-pisot-association) · [Pure trace-interlacer and discriminant estimates](../../research/lehmer-mahler-measure/matveev-bound-along-the-salem-axis.md#minimum-over-pure-salem-marks) · [Finite prime transfer](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md#what-the-prefix-decides-for-binary-sums-in-a-prime-cycle)

## Which third coefficients occur at a fixed Salem polynomial

Let $c_1<\cdots<c_{d-1}$ be the positive $w_i$. The nonzero integer norm of $2-t$ gives $\eta\prod_i c_i\ge1$, so $c_{d-1}>\eta$ for $0<\eta<1$. Define

~~~math
 R=\eta c_{d-1},\qquad
 L=
 \begin{cases}
   \eta c_1,&c_1\ge\eta,
   \\ \eta(l+u)-lu,&c_1<\eta,\quad l\le\eta\le u
                   \text{ consecutive positive trace values}.
 \end{cases}
~~~

In this formula $l,u$ are values of $2-t_i$, not of $t_i$. The second expression is $\eta^2+(\eta-l)(u-\eta)$. For $d\ge3$ one has $L<R$. For each closed interval $[a,b]\subset(L,R)$, every sufficiently large integer $K$ realizes **every integer $J$ with $aK\le J\le bK$**, for the same $S$ and $q=K-1$. Every subsequential limit of $J/K$ for associations with $K\to\infty$ lies in $[L,R]$, and both endpoints can be approached. For $d=2$ there is only one positive trace value $c_1$, and the two moment conditions force $J=K\eta c_1+c_1-\eta$ exactly.

To prove the interval formula, take positive real vectors $y$ with coordinate sum one and $w$-weighted sum zero. Such a vector is a mixture of the two-point mean-zero distributions on $`\{-\eta,c_i\}`$. With mixture coefficients $h_i>0$, $\sum h_i=1$, the individual distribution puts mass $\eta/(\eta+c_i)$ at $c_i$. Its second moment is $\eta c_i$ and its reciprocal moment is $1/c_i-1/\eta$. Thus the admissible open set has $\sum h_i/c_i<1/\eta$. It has a strict interior point near the distribution concentrated at the largest $c_i$.

The maximum limiting mean of $c_i$ on its closure is $c_{d-1}$. If $c_1\ge\eta$, its minimum is $c_1$. Otherwise the lower convex hull of $(1/c_i,c_i)$ is the piecewise linear interpolation through the consecutive points, because $x\mapsto1/x$ is strictly convex. It decreases, so its lowest feasible value under the upper constraint on the first coordinate is attained at $1/\eta$. The segment joining the two neighboring compact values $l,u$ has the equation $y=l+u-lux$. Multiplication by $\eta$ gives $L$. Every point of the feasible closure is approached by strictly admissible mixtures by interpolating toward the interior point. Conversely, normalized weights $v_i/K$ from actual associations have convergent subsequences, and (2) puts every limit in this closure.

For sufficiency with integral coefficients suppose $d\ge3$. In the trace dual of $\mathbb Z[t]$ the three maps $v\mapsto(\mathrm{Tr}(v),\mathrm{Tr}(wv),\mathrm{Tr}(w^2v))$, with $w=2-t$, jointly map onto $\mathbb Z^3$. Indeed $1,w,w^2,t^3,\ldots,t^{d-1}$ form a unimodular integral basis for the order. Choose strictly admissible vectors at two second moments bracketing $[a,b]$ and interpolate between them. The resulting $y(s)$, $a\le s\le b$, have uniformly positive coordinates, uniformly negative reciprocal moments and second moments $s$. Choose a real embedding vector $z_0$ with the three trace sums $(0,1,0)$. For a proposed $K,J$ use the real vector $Ky(J/K)+z_0$, then round within the translate of the kernel lattice to a trace-dual point with the **same three traces**. A bounded fundamental parallelepiped bounds the error independently of $K,J$. For $d=3$ the fiber is a single point. For every sufficiently large $K$ the rounded point is positive at all places and has strictly negative reciprocal moment. The signed weights $v_i/w_i$ at each individual root of $S$ and $1-2\sum_i v_i/w_i$ at $1$ now give an irreducible Pisot association with the specified $q$ by the winding-number construction. This proves simultaneous realizability of all stated integers. [Construction from the trace dual](every-small-salem-number-has-a-shift-one-seed-with-two-prescribed-initial-coefficients.md#prescribing-both-traces)

## One fixed prescription for all three Taylor coefficients

There is bounded error at the two endpoints for fixed $S$ of trace degree at least three. The upper bound with the largest compact value in place of four gives $J\le RK+c_{d-1}-\eta$. If $c_1\ge\eta$, summing $(w+\eta)(w-c_1)\ge0$ gives $J\ge LK+c_1-\eta$. Otherwise sum $(w+\eta)(w-l)(w-u)/w\ge0$ at the support points. The compact places avoid the open interval $(l,u)$ and the exterior factor is zero. Using (2) gives $J>LK+l+u-\eta-\eta lu/2$.

For the reverse inclusion choose feasible endpoint mixtures in the closure at $L,R$ and a strictly admissible mixture at an intermediate slope. On either segment from an endpoint to the intermediate point, every coordinate and the negative of the reciprocal moment are bounded below by a positive constant times $\min(s-L,R-s)$. The constant can depend on $S$. Adding $z_0$ and rounding in the kernel lattice change each strict linear inequality by at most a fixed constant. Thus all integer $J$ between $LK+C_S$ and $RK-C_S$ occur for a fixed $C_S$. In particular the number of different feasible third coefficients is $(R-L)K+O_S(1)$ at each sufficiently large $K$.

For a single prescription independent of the Salem polynomial, take

~~~math
 J_K=\lfloor4K\{K\sqrt2\}\rfloor,\qquad
            u_2=q^3+8q^2+13q+2+J_K,\qquad K=q+1 ,
~~~

where braces denote fractional part. For every fixed $S$ of trace degree at least three, the set of $q$ realizing this exact third coefficient has asymptotic density $(R-L)/4>0$. Indeed $0<L<R<4$ and the fractional parts of $K\sqrt2$ are equidistributed, by the geometric sums at all nonzero integer frequencies and Weyl's criterion. All slopes in compact subintervals of $(L,R)$ occur, and every feasible slope is within $O_S(1/K)$ of $[L,R]$. Approximating its endpoints by fixed interior and exterior intervals gives the density. In trace degree two the norm $\eta c_1\ge1$ forces $\eta>1/4$. The known degree-ten Salem number lies below all those quartic values. Therefore this single prescribed triple retains **the exact infimum over all Salem numbers**. The allowable set of norms depends on $S$. [Degree-ten example](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

## Fixed longer lists using one cyclotomic factor

For every fixed $N\ge3$ there is a single explicit schedule of $N$ Taylor coefficients, indexed only by $K=q+1$, which every Salem polynomial with $0<\eta<1$ realizes for a positive lower density of integers $q$. One can choose the host to be $(z-1)\Phi_\ell S$, using the same prime $\ell$ with $(\ell-1)/2\ge N$ for every $S$. If the trace degree of $S$ is already at least $N$, the factor $\Phi_\ell$ can be omitted.

To specify the schedule take distinct primes $p_j$ for $2\le j<N$, with $p_2=2$. Prescribe the power moments in $w$ by

~~~math
 M_0=K,\qquad M_1=1,\qquad
                M_j=\lfloor 4^j K\{K\sqrt{p_j}\}\rfloor
                    \quad(2\le j\lt N).
~~~

For $j=2$ use $4$ in place of $4^2$ in this formula to retain the preceding third-coefficient schedule. Define the linear functional on polynomials of degree below $N$ by $\mathcal L(w^j)=M_j$. The prescribed Taylor list is the one recovered by formal inversion from $G=1+\sum_{j=1}^N m_jz^j+O(z^{N+1})$, where

~~~math
 m_j=1+\mathcal L\!\left(\frac{C_j(2-w)-2}{w}\right),
                \qquad \sigma P/P^*=(G^{-1}-1)/z\pmod{z^N}.
~~~

Here the seed has negative constant term, so $\sigma=-1$. The quotient inside $\mathcal L$ is integral of degree $j-1$.

For the proof take the order generated by the tuple of the distinct traces of $S\Phi_\ell$, one for each inverse pair. This order has the integral power basis for the monic squarefree trace polynomial, whether or not it is a domain. Its real algebra is a product of real lines. Its trace dual is consequently a full lattice which maps onto $\mathbb Z^N$ by the first $N$ power moments in $w$. On the real affine space $M_0=1,M_1=0$, the remaining $N-2$ moment coordinates have full rank by the Vandermonde matrix. Choose a positive vector there near the two-point distribution with compact $c>\eta$ and exterior $-\eta$. Its reciprocal moment is strictly negative, and all moments of order at least two through $N-1$ are strictly positive: at the two-point distribution the positive term dominates the negative term in every odd order $j>1$. The second moment is below four and the higher ones are below $4^j$. Thus a closed box with positive volume fits inside the attainable open set in the prescribed ranges, with a smaller open box still inside it. A local linear right inverse yields positive representatives with uniformly negative reciprocal moment throughout the smaller box. As before, add a fixed vector with moments $(0,1,0,\ldots,0)$ and round inside the exact trace fiber. These bounded perturbations preserve all the strict signs once $K$ is large.

The vectors of fractional parts are equidistributed by Weyl's criterion, since one and the square roots of distinct primes are linearly independent over the rationals. Thus the prescribed integers divided by $K$ enter the smaller box on a positive lower density of integers, including after taking the floors. The signed kernel on $(z-1)\Phi_\ell S$ has positive circle weights and one negative reciprocal pair. Its winding number produces one positive exterior Pisot root, irreducibility and the exact host as in the two-trace proof. This gives the stated schedule without a lower bound on the trace degree of $S$. The required positive density and the large-$`K`$ threshold may depend on $S$ and $N$.

## A sextic with a prescribed excess

For $S=z^6-z^4-z^3-z^2+1$, the trace polynomial is $t^3-4t-1$. Its $w$ polynomial is $w^3-6w^2+8w+1$, which has roots in $(-1/8,-1/10)$, $(9/4,23/10)$ and $(19/5,39/10)$ by signs. The cubic is irreducible by the rational-root test. The corresponding monic reciprocal $S$ has one exterior root and none of its circle roots is torsion, since the conjugate trace above two precludes it. Kronecker's theorem then gives irreducibility of $S$.

For $K=100$ and $J=35$, the positive trace weights are the residues of $(100w^2-599w+829)/(w^3-6w^2+8w+1)$. The numerator roots interlace the denominator roots, as one also verifies by rational signs at $2,11/5,19/5,383/100$ and by the tighter denominator bound $w_3>383/100$. The reciprocal moment is $-829$. The resulting Pisot polynomial is

~~~math
 P=z^6-100z^5-300z^4-431z^3-431z^2-299z-99 .
~~~

Direct polynomial operations give $`zP-P^*=(z-1)S`$ and the first three coefficients of $`-P/P^*`$ are $99,10199,1050031$. Substituting gives $J=35$. The whole exact worked check can be run in PARI/GP.

~~~gp
S=x^6-x^4-x^3-x^2+1;
P=x^6-100*x^5-300*x^4-431*x^3-431*x^2-299*x-99;
f=w^3-6*w^2+8*w+1; A=100*w^2-599*w+829;
if(!polisirreducible(S) || !polisirreducible(P),error("irreducibility"));
if(x*P-polrecip(P)!=(x-1)*S,error("host"));
if(Vec(-P/polrecip(P)+O(x^3))!=[99,10199,1050031],error("prefix"));
if(1050031-99^3-8*99^2-13*99-2!=35,error("excess"));
if([polsturm(f,-1/8,-1/10),polsturm(f,9/4,23/10),polsturm(f,383/100,39/10)]!=[1,1,1],error("trace roots"));
if([polsturm(A,2,11/5),polsturm(A,19/5,383/100)]!=[1,1],error("interlacer"));
if(-subst(A,w,0)/subst(f,w,0)!=-829,error("reciprocal moment"));
~~~
