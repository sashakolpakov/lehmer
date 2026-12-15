# A cycle Laplacian test from signed modular word relations

Let $P$ be the minimal polynomial of a nontorsion reciprocal algebraic unit, of degree $d$, and assume no distinct roots have a root-of-unity quotient. Put $H=\log M(P)$. The following test uses the Newton traces $T_m=\sum_{P(z)=0}z^m\in\mathbb Z$ for $0\le m<18d$, the signs of integer quadratic forms, and the Laplacian of one finite cycle. In particular it applies with an arbitrary number of roots off the unit circle.

Take $N=2^J$ to be the first power of two at least $8d$. For $0\le h<N$ let $C_h$ count the root arguments in the half-open interval $[h/N,(h+1)/N)$ in turns. Set $b_h=C_h-d/N$ and let $L_N$ be the graph Laplacian of the cycle of length $N$, with diagonal entries two and entries minus one at both neighbors. Write $L_N^\dagger$ for its inverse on mean-zero vectors, extended by zero on constants. Form the rational number

~~~math
                   V_N=\frac1N b^{\mathsf T}L_N^\dagger b .
~~~

The $C_h$ can all be obtained from the signatures of $N<16d$ integer symmetric matrices of size $d^2$ and the numbers of positive and negative real roots. Only the indicated traces occur in those matrices. In particular

~~~math
                     V_N\le1/4\quad\Longrightarrow\quad H>1/6000 .
~~~

At every prime $p$ put $n=\lceil\log_2p\rceil$ and suppose $x$ has order at least $n$. Let $Y_n(x)$ count the distinct subset sums of $1,x,\ldots,x^{n-1}$. Take a nonempty set of nonzero integer relations of degree below $n$ that vanish at $x$ modulo $p$ and have Euclidean coefficient norm at most $e^{12}$. For every monic irreducible reciprocal nontorsion unit factor of their gcd that vanishes at $x$, take the products within its classes of roots differing by roots of unity, and apply the graph test to the resulting unit polynomial. If all these polynomials have $V_N\le1/4$, then

~~~math
                          Y_n(x)>\exp(n/6010).
~~~

The unrestricted problem would require an estimate on the remaining graph energies or a different lower bound on their modular subset sums.

## Sampling the cumulative counts on a cycle

Let $`F(t)=\#\{i:0\le\arg(\alpha_i)/(2\pi)<t\}-dt`$ for $0\le t\le1$, using arguments in $[0,2\pi)$. Write $F_h=F(h/N)$ and extend the indices cyclically. Then $F_{h+1}-F_h=b_h$. The unique mean-zero primitive of $b$ on the cycle is $F_h-\bar F_N$, where $\bar F_N=N^{-1}\sum_h F_h$. The squared norm of this primitive is $b^{\mathsf T}L_N^\dagger b$ by diagonalizing the cyclic difference operator. In particular $V_N$ can also be calculated from the cumulative counts using rational arithmetic.

Let $`V=\min_c\int_0^1(F(t)-c)^2\,dt`$ denote the continuous variance. For every $d$ and $N$,

~~~math
                      |\sqrt V-\sqrt{V_N}|\le d/N .                    \tag{1}
~~~

To prove this, write $\delta=d/N$. On cell $h$, monotonicity of the uncentered count gives $F_h-\delta\le F(t)\le F_{h+1}+\delta$. Thus the absolute deviation from $c$ there is at most $`\delta+\max((c-F_h)_+,(F_{h+1}-c)_+)`$. The mean square of this maximum over the cells is at most $N^{-1}\sum_h(F_h-c)^2$ since each positive and negative part enters once. The triangle inequality gives the upper bound on $\sqrt V$. Conversely, the positive part of $F_h-c-\delta$ is at most the positive part of $F(t)-c$ on cell $h$, and the positive part of $c-F_h-\delta$ is at most the negative part on the preceding cell. Sum the squares and then use the triangle inequality to get the other direction, minimizing over $c$. This proves (1) even with arbitrary numbers of coincident arguments at cell boundaries.

In the angular energy estimate this $V$ is the angular displacement variance plus $1/12$. Its all-degree bound gives $H>2^{-k}$ for $k=\lceil24\sqrt{1+V}\rceil$. Thus any specified upper bound for $V_N$ above a given degree gives an effective height bound on that tail, by (1). More quantitatively, along every normalized sequence with $H\to0$,

~~~math
            \liminf\frac{V_N}{H^{-1/3}\log(1/H)}\ge\frac{12^{-1/3}}{19}.
~~~

This follows from (1) and the prime-weighted lower bound for $V$ at that scale. [Continuous variance and its degree-uniform lower bound](the-angular-energy-needed-for-a-small-measure.md)

For the numerical test $V_N\le1/4$, equation (1) gives $V\le25/64$. The capped logarithmic product deficit $B$ and the number $w$ of unordered pairs below normalized distance $1/d$, divided by $d$, satisfy $B\le1/2+19V<8$ and $w\le(2/3)(\sqrt{24V+5}-1)<2$. Use the divided-difference inequality at $k=14$. Its left side is at most $2(2^{14}-1)H$, and the right side is greater than

~~~math
  65\log2-\log14-8-2(2\log14+13\log2)
      =39\log2-5\log14-8>2(2^{14}-1)/6000 .
~~~

Here $\log2>69/100$ and $\log14<8/3$ suffice. This proves the height test. [Bounds on the capped deficit and pair count](the-angular-energy-needed-for-a-small-measure.md#the-close-pairs-in-terms-of-the-angular-variance) · [Divided-difference inequality](cutting-off-degrees-without-a-root-separation-hypothesis.md#dividing-only-the-chosen-pairs)

## Recovering all bin counts by integer signatures

Write $z=X+\mathrm{i}Y$ and $v=X-\mathrm{i}Y$ formally. Use the rational algebra

~~~math
        \mathcal A=\mathbb Q[X,Y]/(\Re P(X+\mathrm i Y),\Im P(X+\mathrm i Y)).
~~~

It is reduced of dimension $d^2$. After adjoining $\mathrm i$ its defining equations are $P(z)=P(v)=0$. After extending further to $\mathbb C$, its points are the ordered pairs of roots of $P$. The real points correspond to the $d$ pairs $(\alpha,\bar\alpha)$, with coordinates $X=\Re\alpha$, $Y=\Im\alpha$.

For a subset $`I\subseteq\{0,\ldots,J-1\}`$ put

~~~math
              G_I=\prod_{j\in I}\frac{z^{2^j}-v^{2^j}}{\mathrm i}.
~~~

At a real point a factor has the sign of the imaginary part of $\alpha^{2^j}$. A nonreal root cannot have dyadic argument, since that would make $\alpha/\bar\alpha$ a root of unity. Thus the $`j`$th factor is positive for a zero and negative for a one in the $`(j+1)`$st binary digit of its argument in turns, starting with the most significant digit.

Compute the signature $s_I$ of the rational symmetric form $(a,b)\mapsto\mathrm{Tr}_{\mathcal A/\mathbb Q}(G_I ab)$. It equals the sum of the signs of $G_I$ on the real points, with zero counted as zero. Indeed over the reals the algebra is a product of real and complex copies. On a complex copy a nonzero scalar gives a real trace form of negative determinant, hence signature zero, and a zero scalar contributes zero as well. Each real copy contributes its usual sign.

Let $r_+,r_-$ be the positive and negative real root counts of $P$, obtained by rational Sturm division. Set $h_\varnothing=s_\varnothing=d$ and, for $I\ne\varnothing$, set

~~~math
                     h_I=s_I+r_+ +(-1)^{\mathbf 1_{0\in I}} r_- .
~~~

This restores precisely the real-root contributions. A positive root belongs to bin zero, and a negative one belongs to bin $N/2$, with the terminating binary expansion. All dyadic boundary cases on the normalized list are covered. For $h$ with $J$ binary digits $\eta_0,\ldots,\eta_{J-1}$ from most to least significant, finite Fourier inversion on the binary cube gives

~~~math
                  C_h=\frac1N\sum_{I\subseteq\{0,\ldots,J-1\}}
                                    (-1)^{\sum_{j\in I}\eta_j} h_I .     \tag{2}
~~~

For explicit integer matrices take the following basis of $\mathcal A$ with $0\le a,b<d$: the $z^av^a$, and for $a<b$ the two elements $z^av^b+z^bv^a$ and $(z^av^b-z^bv^a)/\mathrm i$. After complexification the change to the ordinary tensor-product monomial basis is invertible. The trace of $z^av^b$ in that complexification is exactly $T_a T_b$. Thus expansion of $G_I$ times two basis elements gives a Gaussian integer linear combination of products $T_aT_b$. The result is real and therefore an integer. The greatest needed exponent is at most $N-1+2(d-1)<18d$. These traces follow from Newton's identities.

The signatures themselves can be found by rational symmetric elimination. Equivalently take the integer characteristic polynomial of the symmetric matrix. Its roots are real, and the counts of its positive and negative eigenvalues are the sign variations of that polynomial and its reflection at zero, respectively. Remove its factor at zero first, then omit zero coefficients in counting variations. Descartes' rule is exact here: the sum of the two variations is at most the degree and the polynomial already has that many nonzero real roots counting multiplicities.

## The even signatures and real reciprocal traces

Conjugation cancels every nonreal pair from $s_I$ when $|I|$ is odd. In fact the even Walsh coefficients admit a formula without boundary corrections. Write

~~~math
     M_I=\{\ell\ge0:\#\{j\in I:j>\ell\}\text{ is odd}\}.
~~~

For even $|I|$, $h_I$ is the signature of the trace form on $\mathcal A$ with multiplier $\prod_{\ell\in M_I}(z^{2^\ell}+v^{2^\ell})$. For nonreal roots this follows by iterating the double-angle identity for the sine: the factor $`\mathop{\mathrm{sign}}(\Im z)^{|I|}`$ disappears. All the cosines used are nonzero since nonreal rational arguments are excluded. At positive real roots every factor is positive. At negative ones the first cosine contributes exactly the sign $(-1)^{\mathbf 1_{0\in I}}$. This computes all bins with just $N/2-1$ nontrivial matrix signatures and the two real-root counts.

When every off-circle root is real, even these forms can be taken in dimension $d/2$. Write $P(T)=T^{d/2}Q(T+T^{-1})$. All the roots of $Q$ are real, and each represents one reciprocal pair. Define integer polynomials $D_0(t)=t$, $D_{j+1}=D_j^2-2$. At compact conjugates the signs of $D_j(\alpha+1/\alpha)$ are the cosine signs just used, by $D_j(\alpha+1/\alpha)=\alpha^{2^j}+\alpha^{-2^j}$. This sign equality also holds at real conjugates of either sign. Therefore for even $|I|$ the integer $h_I$ is twice the signature of the ordinary univariate trace form on $\mathbb Q[t]/Q$ with multiplier $\prod_{\ell\in M_I}D_\ell(t)$. The multiplier has degree below $N/2$. The signatures can equivalently be obtained by signed Sturm queries at the real roots of $Q$.

## One binary sign statistic on a coarser cycle

The same signature calculation works at any power-of-two resolution $N$. For comparison set $n_h=\lfloor hd/N+1/2\rfloor$ for $0\le h\le N/2$. Put $C_h^0=n_{h+1}-n_h$ in the first half of the cycle and reflect by $C_{N-1-h}^0=C_h^0$ in the other half. The degree is even, so the counts sum to $d$. Let $h_I^0$ be their binary Fourier coefficients. For odd $|I|$ they vanish by reflection of all bits. The primitive after subtracting $d/N$ stays in $[-1/2,1/2]$ by rounding on the first half and reflection on the second. Its centered root-mean-square is at most $1/2$. At every resolution one has

~~~math
             \sqrt{V_N}\le \frac12+
                    (1+1/\sqrt2)\max_{I\ne\varnothing}|h_I-h_I^0| .    \tag{3}
~~~

For a proof expand the primitive of $C-C^0$ by (2). Group the nonconstant characters by $j=\max I$. On each block of length $N/2^j$, the character indexed by $I$ is the one indexed by $`I\setminus\{j\}`$ times a sign that flips exactly halfway through the block. The first factor is constant throughout that block. Its primitive starting at zero is therefore that first factor times a triangle of height $N/2^{j+1}$, returning to zero on every block boundary. Binary Fourier orthogonality on the block labels now bounds the root-mean-square contribution of level $j$ to the primitive by

~~~math
               2^{-j-1}\left(\sum_{\max I=j}|h_I-h_I^0|^2\right)^{1/2}.
~~~

Summing over levels and using $\sum_{j\ge0}2^{-1-j/2}=1+1/\sqrt2$ proves (3). In particular a uniform bound on the individual integer deviations would give an all-degree margin at the original $8d$ resolution.

The resolution required to witness a failure is smaller. Suppose $g=(\log Y_n(x))/n\to0$ along eligible prime multipliers. The inverse theorem gives a marked unit factor of small signed relations at the original prime with $H\le g+O(e^{-c/g})$. Pass to its class product $P$ as above and write $d=\deg P$. Define

~~~math
           D_g=\left(\frac{12^{-1/3}}{19}g^{-1/3}\log(1/g)\right)^{1/2}.
~~~

Take the first power of two $N\ge4d/D_g$. The weighted angular variance inequality gives $\sqrt V\ge(1-o(1))D_g$. Since $V\le d^2$, the selected $N$ is eventually at least two. Equation (1) then gives $\sqrt{V_N}\ge(3/4-o(1))D_g$. By (3), at least one nonconstant binary sign statistic obeys

~~~math
          |h_I-h_I^0|\ge
                \left(\frac{3}{4(1+1/\sqrt2)}-o(1)\right)D_g .
~~~

Here $N<8d/D_g=o(d)$. Thus one actual signature, corrected by the real-root counts, departs from the explicit regular reference by a growing amount. The highest exponent needed in a sign observable is below $N$, and the integer matrices can be built from traces through $2d+N-3$. If the number of real roots is $o(D_g)$, the witness must have even cardinality, since odd characters have zero reference and their measured absolute values are at most the number of real roots. This test concerns the class product associated to a marked factor; the class product need not itself vanish at $x$. [Measure estimate at the original prime](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Angular variance on the normalized factor](the-angular-energy-needed-for-a-small-measure.md#dividing-close-pairs-with-multiplicities-at-prime-powers-of-a-root)

## Prime-field implication and two checks

If $g=(\log Y_n(x))/n\le1/55$, the fixed-scale lifting bound produces a marked nontorsion monic unit factor $P_0$ common to all the stated relations. It satisfies $g\ge(1-e^{-2H})/2-10^{-7}$ for $H=\log M(P_0)$. This also gives $M(P_0)<1.3$, so Smyth's bound makes it reciprocal. The product within each torsion-quotient class preserves $H$, makes every distinct quotient nontorsion and preserves reciprocity. The graph hypothesis thus gives $H>1/6000$. Since $e^{1/3000}>1+1/3000$, this implies $g>1/6002-10^{-7}>1/6010$. The case $g>1/55$ already satisfies the assertion. [Fixed-scale lift, reciprocity and explicit error](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md) · [Class-product reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

For $P(T)=T^4-T^3-T^2-T+1$, the first eight traces starting at exponent zero are $4,1,3,7,7,16,27,43$. There are two positive real roots. At $N=32$, integer trace-form signatures and (2) give two roots in bin zero and one in each of bins 11 and 20. The rational graph energy is $215/1024$. For the degree-ten Lehmer polynomial the occupied bins, with multiplicities at $N=128$, are $0,0,22,38,48,57,70,79,89,105$, giving $3517/16384$. Both pass the threshold $1/4$. Both values follow from exact integer signatures in the real trace field. As an independent check, enclosing the degree-ten arguments at 140 bits gives the same bins. Here is the PARI/GP calculation. Both polynomials have two positive real roots and no negative real roots, so every odd character has value two.

~~~gp
changes(v) = {
  my(w = select(a -> a != 0, v));
  sum(i = 1, #w-1, w[i]*w[i+1] < 0)
};
signature(M) = {
  my(c = charpoly(M,y));
  changes(Vec(c)) - changes(Vec(subst(c,y,-y)))
};
cycle(Q,J) = {
  my(m = poldegree(Q), N = 2^J, t = Mod(x,Q), D = vector(J-1));
  my(h = vector(N), C, F, w, bits);
  D[1] = t;
  for(j = 2,J-1, D[j] = D[j-1]^2-2);
  for(mask = 0,N-1,
    if(hammingweight(mask)%2,
      h[1+mask] = 2,
      w = Mod(1,Q);
      for(j = 0,J-2,
        if(hammingweight(mask>>(j+1))%2, w *= D[j+1])
      );
      h[1+mask] = 2*signature(matrix(m,m,a,b,trace(w*t^(a+b-2))))
    )
  );
  C = vector(N,k,
    bits = sum(j = 0,J-1,bittest(k-1,j)*2^(J-1-j));
    sum(i = 0,N-1,(-1)^hammingweight(bitand(i,bits))*h[i+1])/N
  );
  F = vector(N,k,sum(j = 1,k-1,C[j])-2*m*(k-1)/N);
  [select(k -> C[k+1], vector(N,k,k-1)), F*F~/N-(vecsum(F)/N)^2]
};
print(cycle(x^2-x-3,5));
print(cycle(x^5+x^4-5*x^3-5*x^2+4*x+3,7));
~~~

## Choosing the graph from the prime and multiplier alone

The following construction still supplies a test when no short signed relation is given. Its inputs are $p,x$ and, optionally, a target rate chosen in advance. At a fixed scale $w=12$ put $k=\lfloor(\log p)/w\rfloor$. For $t=n,\ldots,n+k+1$ form the index-$`p`$ lattice

~~~math
 \Lambda_t=\{v\in\mathbb Z^t:\textstyle\sum_{i=0}^{t-1} v_i x^i=0\pmod p\}.
~~~

Take a saturated sublattice $M$ of $\Lambda_t$ minimizing $`\log\det M-w\,\mathrm{rank}(M)`$ and use its rational span $V_t$. Resolve ties by largest rank, then lexicographically in reduced row-echelon form among the remaining minimizers. The calculation is finite. The zero lattice has objective zero, so squared covolumes to consider are at most $e^{2wt}$. Every candidate span is specified by an integral exterior product whose coordinates are bounded by $e^{wt}$ in magnitude. Enumerate these vectors for each rank, retain the decomposable ones, intersect the rational spans with $\Lambda_t$, and compute their squared covolumes by integer Gram matrices. For positive integer $w$, comparisons between different ranks can be decided by enclosing the exponential of a nonzero integer until it separates from the rational ratio of squared covolumes. Equality there is excluded by the transcendence of $e$.

If $n<256$, return a certificate of $Y_n(x)>e^{n/55}$. Otherwise, if some $V_t$ has full dimension or there is no pair of successive widths with the same positive codimension, return the same certificate. In the remaining case take the first such pair and the primitive gcd $D$ of a rational polynomial basis for the smaller span, with positive leading coefficient. If there is no irreducible factor of $D$ marked at $x$, or one of the marked factors fails to be a monic reciprocal nontorsion unit polynomial up to sign, return the same certificate. Otherwise select the marked factor of least degree, breaking ties by ascending lexicographic order of its coefficients starting with the constant. Normalize this factor by taking products over torsion-quotient classes, as above. Compute $V_N$ for that **one** normalized polynomial.

The certificates follow by contraposition. If $\log Y_n(x)/n\le1/55$, the fixed-scale lattice proof excludes full dimension, supplies the plateau, and shows that its span has a basis of consecutive shifts of $D$. Every factor marked at $x$ is then a nontorsion unit polynomial and satisfies $(1-e^{-2H})/2\le(\log Y_n(x))/n+10^{-7}$. Its small height forces reciprocity by Smyth's bound. Normalization preserves $H$. Consequently a graph value $V_N\le1/4$ from this construction certifies $Y_n(x)>e^{n/6010}$. All lattice and factor selections use only the modular powers. [Fixed-scale lattice proof and the marked factors](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)

There is also a test for the largest atom. Prescribe $\tau=2^{-j}$ with $j\ge40$ and take $w=\lfloor1/(10\tau)\rfloor$ in the same selection. If $n\tau<\log2$, the largest atom is at most $1/2<e^{-n\tau}$. For the other cases, suppose its negative log divided by $n$ is at most $\tau$. In the variable-scale lattice proof replace its parameter $g$ throughout the choices of $w,k$ and the estimates by the upper budget $\tau$. The measured min-entropy bound $-\log p_{\max}\le n\tau$ suffices in the digit-plane and projection estimates, while $2e^{-w}\le\tau^3$. Thus the same plateau exists, and every marked factor has $H\le\tau+3\tau^2/2$. This also gives reciprocity. It follows that if the construction fails to produce a factor, the largest atom is below $e^{-n\tau}$. [Proof at the variable scale](when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md#a-lift-using-the-observed-largest-atom)

For the normalized factor that it produces, the bound $H>2^{-\lceil24\sqrt{1+V}\rceil}$ and $H<2^{1-j}$ give $24\sqrt{1+V}>j-1$. By (1) the graph at a slow multiplier must satisfy

~~~math
 \sqrt{V_N}>\sqrt{((j-1)/24)^2-1}-1/8 .
~~~

For example $j=64$ and $V_N\le5$ certify a largest atom below $\exp(-2^{-64}n)$, irrespective of whether a cost-six relation exists. Along any sequence $\tau\downarrow0$ for which the measured negative log atom per bit is at most $\tau$, the stronger asymptotic above gives

~~~math
  \liminf\frac{V_N}{\tau^{-1/3}\log(1/\tau)}\ge \frac{12^{-1/3}}{19}.
~~~

Here $H\le(1+o(1))\tau$ and the degree tends to infinity by finiteness in bounded degree. The resulting lower bound is a necessary condition on graphs selected from cyclic inputs. A uniform estimate excluding the remaining high-energy inputs is open.
