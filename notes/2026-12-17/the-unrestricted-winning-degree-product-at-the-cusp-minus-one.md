# The unrestricted winning-degree product at the cusp minus one

For each positive integer $`m`$, let $`d_m`$ be the least degree minimizing $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The powered polynomial has roots equal to the $`m`$th powers of all conjugates with multiplicity, and the norm sums absolute coefficients. Put

~~~math
 \Pi(q)=\prod_{m\ge1}(1-q^m)^{-d_m},\qquad
 J(X)=X^{-1}\log|\Pi(-e^{-1/X})|,\qquad
 C(X)=4J(X)/\zeta(2).
~~~

All widths and degrees enter this product. Write $`h=\inf_P\ln M(P)`$ for the infimum of the log Mahler measures, and $`\tau`$ for the measure of the degree-ten benchmark.

**Theorem.** If $`h=\ln\tau`$, then $`C(X)\to10`$. If $`h<\ln\tau`$ and the infimum is attained, $`C(X)`$ has a finite limit greater than $`28`$. If the infimum is unattained, $`\limsup_{j\to\infty} C(2^j)=+\infty`$. Thus an upper bound of $`28`$ on the upper limit along **all dyadic heights** would prove benchmark optimality. Finiteness of this upper limit is equivalent to attainment of a positive minimum. The independent upper bound remains open.

There is a weaker sufficient condition for a positive gap allowing near-linear growth. With $`X`$ real one has

~~~math
 h=0\quad\Longrightarrow\quad
 \limsup_{X\to\infty}
 \frac{(\ln X)^4}{X(\ln\ln X)^3}J(X)
 \ \ge\ \frac{3\zeta(3)}{32\ln2}.
                                                        \tag{1}
~~~

In particular, even a one-sided bound $`J(2^j)=O(2^j/j^4)`$ at all sufficiently large dyadic heights would imply $`h>0`$. We prove the dyadic implication without identifying a sharp dyadic constant.

## The mean difference between the actual degree and the degree of the affine minimum

Put $`a=\ln2`$, $`H_P=\ln M(P)`$ and

~~~math
 F_b(x)=\min_P(b\deg P+xH_P),\qquad F=F_a,\qquad r(x)=F(x)/x.
~~~

Write $`d(x)`$ for the least degree attaining $`F(x)`$ and $`g_m`$ for the logarithm of the original minimum score. On compact subintervals of the positive axis only finitely many lines can attain $`F`$. Comparison with a single polynomial bounds both degree and measure, and hence the integer coefficients. As $`x`$ increases, winning slopes decrease and winning degrees increase. One has $`d(x)\ll1+x`$. The coefficient bound $`M(P)^m\le\|P^{[m]}\|_1\le2^{\deg P}M(P)^m`$ gives $`0\le e_m:=g_m-F(m)\le a\,d(m)`$. The mean phase estimate gives $`\sum_{M\le m<2M} e_m\ll M^{8/5}\ln^{4/5}(2M)`$. [Proof of the mean phase estimate](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#estimating-all-the-switching-minima-on-a-dyadic-interval)

For $`0<\delta\le1/2`$ one has

~~~math
 d(m/(1+\delta))-\frac{e_m}{a\delta}
 \ \le\ d_m\ \le
 d(m/(1-\delta))+\frac{e_m}{a\delta}.                              \tag{2}
~~~

Indeed the affine cost at the actual winning polynomial is at most $`F(m)+e_m`$. Testing it with penalty $`a(1\pm\delta)`$ gives $`F_{a(1\pm\delta)}(m)\le F(m)+e_m\pm a\delta d_m`$. The secant slopes of the concave function $`b\mapsto F_b(m)`$ are bracketed by the winning degrees at its endpoints. The degree selected at $`b`$ is $`d(am/b)`$. This proves (2), including ties. It also gives $`d_m\le d(2m)+2d(m)`$.

Summing on $`[M,2M)`$, each jump of $`d`$ between $`M/(1+\delta)`$ and $`2M/(1-\delta)`$ is counted at most $`O(1+\delta M)`$ times. The sum of those jumps is $`O(M)`$. Choosing $`\delta`$ of order $`M^{-1/5}\ln^{2/5}(2M)`$ therefore gives

~~~math
 \sum_{M\le m<2M}|d_m-d(m)|\ll M^{9/5}\ln^{2/5}(2M).                \tag{3}
~~~

## The radial integral at the unrestricted cusp

Let $`K(u)=-\ln(1-e^{-u})`$ and set

~~~math
 J_0(X)=\frac12\int_0^\infty d(Xu)K(2u)\,du .
~~~

Then $`J_0`$ is positive and nondecreasing, and

~~~math
                J(X)=J_0(X)+O\big(X^{4/5}\ln^{2/5}(2X)\big)
                    \qquad(X\ge2).                                  \tag{4}
~~~

In $`XJ(X)`$ the even indices have weight $`K(m/X)`$, and the odd ones have weight $`-\ln(1+e^{-m/X})`$. Both have magnitude at most $`K(m/X)`$. Multiplying (3) by $`K(M/X)`$ and summing over dyadic $`M`$ costs $`O(X^{9/5}\ln^{2/5}(2X))`$. Here $`K(u)\ll1+|\ln u|`$ below one and $`K(u)\ll e^{-u}`$ above one.

With $`d_m`$ replaced by $`d(m)`$, the sum on either parity at either positive kernel $`f(u)=K(u)`$ or $`f(u)=\ln(1+e^{-u})`$ equals $`\tfrac12\int_0^\infty d(v)f(v/X)\,dv`$ up to $`O(X+\ln(2X))`$. To see this, write the increasing step function $`d(v)`$ on $`v\ge1`$ as the sum of its jumps times tail indicators, including its initial value. For each tail beginning at $`v`$ the monotone integral test on a mesh of size two has error $`O(f(v/X))`$, also for an open endpoint. The jumps on $`(M,2M]`$ sum to $`O(M)`$, so summing the errors costs $`O(X+\ln(2X))`$. The omitted interval below one costs $`O(\ln(2X))`$. Finally $`K(u)-\ln(1+e^{-u})=K(2u)`$. This proves (4).

The normalized tail of this single radial value recovers a positive average of the affine score. Since $`r(x)\to h`$ and $`r'(x)=-a\,d(x)/x^2`$ off the locally finite switches, Tonelli's theorem and (4) give

~~~math
 \int_X^\infty \frac{J(v)}{v^2}\,dv
 =\frac1{2a}\int_0^\infty u K(2u)\big(r(Xu)-h\big)\,du
            +O\big(X^{-1/5}\ln^{2/5}(2X)\big).                     \tag{5}
~~~

When $`h=0`$, the degree-height bound gives $`\liminf_{x\to\infty} r(x)(\ln x/\ln\ln x)^3\ge1/4`$. This follows by applying Voutier's bound to the degree-$`O(x)`$ envelope winner, whose degree tends to infinity. Fatou's lemma in (5) gives a lower limit of at least $`\zeta(3)/(32a)`$ for the left side multiplied by $`(\ln X/\ln\ln X)^3`$. Here $`\int_0^\infty uK(2u)\,du=\zeta(3)/4`$ by exponential expansion. Integrating an eventual upper bound for $`J(v)`$ and using $`\int_X^\infty(\ln\ln v)^3\,dv/(v(\ln v)^4)\sim(\ln\ln X/\ln X)^3/3`$ gives (1). A dyadic upper bound $`J(2^j)\ll2^j/j^4`$ transfers to $`J_0`$ by (4), then to all real heights by monotonicity, and back to $`J`$ by (4). [Height bound and its application to the envelope](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#the-sharp-critical-tail)

## The unrestricted upper limit distinguishes attainment

If a degree $`e`$ attains $`h`$, its score bounds all winning degrees by $`2e`$. The original product is therefore identical to the cutoff product at $`D=\max(10,2e)`$, or at any larger cutoff. The limit and the gap between 10 and 28 in the attained cases follow from the fixed-cutoff theorem. [Single-cusp estimate for cutoff products](the-cusp-at-minus-one-for-the-winning-degree-partition-product.md)

Suppose $`h`$ is unattained. Then $`d(x)\to\infty`$, since a bounded-degree subsequence would have bounded measure and yield a recurring polynomial of measure $`e^h`$. On each dyadic tail choose a dyadic $`X`$ maximizing $`d(X)/X^2`$ there. Such a maximum exists by $`d(X)\ll X`$. These choices give a sequence $`X\to\infty`$ along which

~~~math
 d(Xu)\le 4(1+u^2)d(X)\qquad(u>0).
~~~

For $`u\ge1`$ use the next dyadic multiple of $`X`$ and monotonicity. For $`u<1`$ use monotonicity alone. On these scales we claim that for any fixed $`0<A<B<\infty`$,

~~~math
       \sum_{AX\le m\lt BX} e_m=o(Xd(X)),\qquad
       \sum_{AX\le m\lt BX}|d_m-d(m)|=o(Xd(X)).                        \tag{6}
~~~

For the first bound subdivide $`[AX,BX]`$ into a fixed number of equal windows of length at most $`\epsilon X`$. Choose envelope winners at the successive boundaries with slopes $`H_i`$ and degrees $`d_i`$. Testing the polynomial from a left boundary at a site in its window costs at most $`\epsilon X(H_i-H_{i+1})`$ above the envelope before including the phase error. This follows by concavity of $`F`$ and its supporting slopes. Optimality at the first boundary gives $`AX(H_0-H_{\rm last})\le a(d_{\rm last}-d_0)\ll_{A,B}d(X)`$. The total affine excess is thus $`O_{A,B}((\epsilon X+1)\epsilon d(X))`$.

The selected polynomials have degrees tending to infinity, bounded $`H_i`$, and $`d_i\ll_B d(X)`$. For every fixed subdivision the window lengths tend to infinity. The uniform moving-window theorem for an individual polynomial gives an average of $`\ln\|P^{[m]}\|_1-mH_i`$ of size $`o(d_i)`$ on its window, with no restriction on the start. Its hypotheses are growing degree and $`H_i/d_i\to0`$. Apply it on each window, then let $`\epsilon`$ decrease to zero. This proves the first bound in (6). For the second use (2) as in (3), with jumps now summing to $`O_{A,B}(d(X))`$ on an enlarged compact interval. Take the upper limit first with $`\delta`$ fixed, then send $`\delta`$ to zero. [Uniform moving-window theorem, equation (2)](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-uniform-estimate-for-an-individual-polynomial)

On these selected scales (6) lets us replace $`d_m`$ by $`d(m)`$ at a cost $`o(d(X))`$ in $`J(X)`$. For the tails, both degree sequences are bounded by $`O((1+(m/X)^2)d(X))`$ by (2) and the scale selection. The total weight after division by $`X`$ on $`m<AX`$ is $`O(A(1+|\ln A|))`$ for $`A<1`$, by the monotone integral bound. On $`m>BX`$ the weighted polynomial tail tends to zero with $`B\to\infty`$. On the remaining compact interval use (6). On that compact interval parity summation against $`d(m)`$ differs from the half-integral by $`O_{A,B}(d(X)/X)`$ after normalization, by the same jump argument used for (4). Discarding the tails in the integral as well now proves

~~~math
 J(X)=J_0(X)+o(d(X))\quad\text{along the selected dyadic scales}.
~~~

The part $`1\le u\le2`$ in $`J_0(X)`$ is at least $`d(X)\int_1^2 K(2u)\,du/2`$. This proves divergence of the upper limit on the stated branch. It uses the unrestricted product at each height.

## A finite interval and a specified prime

Put $`k_0=\tfrac12\int_1^\infty K(2u)\,du>0`$. For integers $`2\le X\le N`$ there is an absolute $`C>0`$ such that

~~~math
 r(N)\ge\frac{g_{2X}}{2X}
 -\frac{\ln2}{k_0}\int_X^N\frac{J(v)}{v^2}\,dv
 -C X^{-1/5}\ln^{2/5}(2X).                                           \tag{7}
~~~

Indeed $`J_0(v)\ge k_0 d(v)`$ by monotonicity. Integrate $`-r'(v)=a d(v)/v^2`$ and use (4). Testing the minimizer of $`F(X)`$ in the powered score gives $`g_{2X}\le2F(X)`$. This proves (7) with an error independent of the upper endpoint.

In particular take a sufficiently large prime $`p`$, $`n=\lceil\log_2p\rceil`$, and $`x`$ of order at least $`n`$ in $`\mathbb F_p^\times`$. Suppose that at $`N=n`$ the right side of (7) is at least $`\lambda>0`$. For all sufficiently small $`\lambda`$, the original first $`n`$ powers of $`x`$ have at least

~~~math
   \exp\!\left[n\left(\lambda-C_1e^{-c_1/\lambda}\right)\right]
~~~

distinct subset sums, with absolute positive constants $`c_1,C_1`$. This implication holds for each such prime with the indicated single finite interval. To verify it, write $`g=n^{-1}\ln Y_n(x)`$. For small $`g`$ the full-width transfer and the prefix entropy bound give a single nontorsion source of degree $`d`$ and log measure $`H`$ with

~~~math
 H+c_2(d/n)\,B(\ln(1/g))\le g+C_2e^{-c_3/g},\qquad
 B(v)=v^{3/2}/\sqrt{\ln v}.
~~~

Since $`B`$ tends to infinity, $`r(n)\le H+a d/n\le g+C_2e^{-c_3/g}`$. Only $`g<\lambda`$ needs this comparison. Substituting (7) gives the assertion. A uniform upper estimate on the integrated loss across these finite intervals would propagate a positive exponent to all widths. [Every-prime estimate, equation (3)](how-far-a-shorter-graeffe-score-controls-an-ordinary-prime-field-subset-sum.md#the-entropy-of-an-initial-segment-of-the-same-word)

## Comparing the unrestricted product at different cusps

For a primitive $`b`$th root of unity $`\xi`$ set $`J_\xi(X)=X^{-1}\ln|\Pi(\xi e^{-1/X})|`$. The radial values of the **same** unrestricted product at the two cusps satisfy

~~~math
 J_\xi(bX)=\frac{J_1(X)}{b^2}
      +O\big((bX)^{4/5}\ln^{2/5}(2bX)+b\big).                         \tag{8}
~~~

The constant is absolute for all integers $`b\ge1`$ and all $`X\ge2`$. The factor $`b^{-2}`$ is the cusp ratio for an ordinary eta power after this rescaling of radial height. In the zero-gap case, for every fixed $`0<\epsilon<1/14`$, there are arbitrarily large common heights $`X`$ at which

~~~math
 \sup_{\substack{b\le X^{1/14-\epsilon}\\ \xi\ {\rm primitive\ of\ order}\ b}}
 \left|\frac{b^2 J_\xi(bX)}{J_1(X)}-1\right|\longrightarrow0
~~~

along the selected sequence. This relative estimate holds simultaneously at all of the indicated cusps.

For the proof at height $`Y`$, write $`f_r(u)=-\ln|1-\xi^r e^{-u}|`$ on the residue class $`r\bmod b`$. Then $`|f_r(u)|\le K(u)`$ by the power series of the logarithm. Also $`|f_r'(u)|\le 1/(e^u-1)`$, so the total variation on $`[v,\infty)`$ is at most $`K(v)`$. The replacement of $`d_m`$ by $`d(m)`$ costs $`O(Y^{4/5}\ln^{2/5}(2Y))`$ exactly as in (4). For each residue and tail beginning at $`w\ge1`$, the error in replacing the mesh sum of $`f_r(m/Y)`$ by $`b^{-1}\int_w^\infty f_r(v/Y)\,dv`$ is at most $`2K(w/Y)`$. Compare each mesh cell with the value at its boundary, and allow one partial cell. Summing against the jumps of $`d`$, then over the $`b`$ residues and dividing by $`Y`$, costs $`O(b)`$ since $`d(w)\ll1+w`$. Extending the integral from one to zero has normalized cost $`O(\ln(2Y)/Y)`$.

Now $`\sum_{r\bmod b} f_r(u)=K(bu)`$ by the product over the $`b`$th roots of unity. At $`Y=bX`$ this gives the main term $`b^{-2}\int_0^\infty d(Xv)K(v)\,dv`$. Applying the same estimate at $`b=1`$ proves (8). If $`h=0`$, choose the sequence from (1) with $`J(X)\gg X(\ln\ln X)^3/(\ln X)^4`$. Positivity of the real-radius coefficients of $`\ln\Pi`$ gives $`J_1(X)\ge J(X)`$. On dividing the error in (8) by $`b^{-2}J_1(X)`$, the largest power of $`b`$ is $`b^{14/5}`$ against a saving $`X^{1/5}`$ up to logarithms. This proves the uniform relative assertion.
