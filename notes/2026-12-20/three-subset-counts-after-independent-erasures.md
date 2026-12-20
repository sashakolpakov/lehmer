# Three subset counts after independent erasures

Keep each of $x,x^2,\ldots,x^m$ independently with probability $q$. For a given set of retained positions, give every subset of those positions equal probability. The [three-count comparison](three-neighbouring-counts-of-ordinary-subsets.md#the-inequality-on-a-prime-cycle) has a sharp dependence on $q$. At small log Mahler measure $H$ the typical deficit is asymptotic to $4H/q$ whenever $q/H$ tends to infinity and the word is sufficiently long. In the other direction, even a small fraction of masks with a small average deficit has consequences at every prime.

## The two estimates

Let $p$ be an odd $n$-bit prime and $x$ have order at least $n$ modulo $p$. Let $`I\subseteq\{1,\ldots,m\}`$ be the random set of retained positions, called the mask. Allow $0<q\le1$ to vary. Define

~~~math
 \begin{aligned}
 B_I(v)&=\#\left\{J\subseteq I:\sum_{i\in J}x^i=v\bmod p\right\},
 &\Pr(Y=v\mid I)&=2^{-|I|} B_I(v),

 \\ C_I(Y)&=\left(1-\frac{\sqrt{B_I(Y-1)B_I(Y+1)}}{B_I(Y)}\right)_+,
 &D_I&=\mathbb E[C_I(Y)\mid I] .
 \end{aligned}
~~~

Thus $D_I$ averages over the subsets at a fixed mask. All entropies use natural logarithms.

**Inverse at every prime.** Fix $s>0$ and a constant $K\ge2048$ with $K>48(s+3)$. Take $m=\lfloor n/K\rfloor$. Along any sequence with $n\to\infty$ and $\delta\to0$ through positive values, suppose

~~~math
                        \Pr_I(D_I\le\delta)\ge\delta^s .
~~~

Then there is a nontorsion algebraic unit $\beta$ reducing to $x$, of degree $o(n)$, with

~~~math
                  \boxed{4\ln M(\beta)\le(1+o(1))q\delta .}             \tag{1}
~~~

For the original $K=2048$ this includes $s=39$. The same conclusion holds for every fixed power $s$ by taking a shorter fixed fraction of the word. There is no lower cutoff on $q$.

**Direct estimate.** Let $\beta$ be any nontorsion algebraic unit of degree $d$, put $H=\ln M(\beta)$, and define

~~~math
 \rho=1-e^{-2H},\qquad \lambda=\rho/q,\qquad
                   e_m=\frac{d\ln(8(m+2))}{q(m+1)} .
~~~

Take any $m\ge1$ with $\lambda\le1$. Use sums at $\beta$ in place of $x$ in the definitions, or a reduction to $x$ at which the full binary sums on exponents $0,\ldots,m$ have the same equality classes. Then

~~~math
          \boxed{\displaystyle
               \|C_I(Y)-2\lambda\|_{L^2(I,Y)}
                    \ll \lambda^{3/2}+\sqrt{e_m} .}                    \tag{2}
~~~

The same bound holds for $`\|D_I-2\lambda\|_{L^2(I)}`$ by conditional Jensen. The condition on a reduction suffices since the extra first bit compares suffix counts one unit apart. It holds, for example, if $mH+d\ln(2(m+1))<\ln p$ by bounding the absolute norm of any nonzero difference of readings.

In particular, if $H\to0$, $q/H\to\infty$ and $e_m=o(\lambda^2)$, both $qC_I(Y)/(4H)$ and $qD_I/(4H)$ tend to one in mean square. This includes all such $q$ on the [long reductions](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them) at any fixed $K$ above. The two estimates leave open a uniform positive lower bound on $H$.

## Selecting a unit at the required precision

For a probability law $P$, its translates $P_j(v)=P(v-j)$ and the affinity $\mathcal A(P,Q)=\sum_v\sqrt{P(v)Q(v)}$, recall

~~~math
         1-\mathcal A(P,P_2)\le
          \mathcal D(P):=\sum_v\big(P(v)-\sqrt{P_1(v)P_{-1}(v)}\big)_+ .
~~~

The functional $\mathcal D$ is convex and translation invariant, so adding independent noise decreases it weakly. At each mask it equals $D_I$ for the conditional law of $Y$. Adding all the missing fair bits to any one successful mask gives a full suffix with deficit at most $\delta$. Hence by [the entropy increment (4)](three-neighbouring-counts-of-ordinary-subsets.md#extending-a-short-interval), the entropy $F_j$ of the sum on all $j$ positions $0,\ldots,j-1$ satisfies

~~~math
                        F_j\le m\ln2+2j\delta\qquad(j\ge m).
~~~

Set

~~~math
 S=\ln(1/\delta),\qquad L=\lceil n/(\delta S)\rceil,\qquad
                 T=\tfrac12(s+2)S+\ln S .
~~~

We give the threshold calculation since the power $s$ affects the choice. For the lattice $\Lambda_j$ of integer relations on the first $j$ powers modulo $p$, put

~~~math
 C_j(t)=\min_{A\subseteq\Lambda_j}
             \big(\ln\det A+t(j-\mathop{\mathrm{rank}}A)\big),\qquad
                       u_*=\ln\sqrt2 .
~~~

The minimum is over sublattices with covolume in their span. By [the binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
 B:=C_{4L}(u_*)\le48 F_{4L}
             \le (48(\ln2)/K+o(1))n<0.017n .                          \tag{3}
~~~

Here $L\delta=o(n)$. As in [the precision argument](one-fixed-density-and-the-square-of-the-endpoint-distance.md#raising-the-precision-at-the-same-prime), take greatest-rank minimizers. At $`u_*`$ there are equal consecutive codimensions $j$ starting at some width $w\in[L,2L)$. Indeed the codimensions are positive, at most $`B/u_*<L`$, and nonincreasing in this interval since the minimizers are nonzero. By the [block determinant bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width),

~~~math
       j\ln\lfloor w/j\rfloor\le2B,\qquad
       \ln\lfloor w/j\rfloor\ge S-\ln S-O(1).
~~~

Thus throughout $[2L,4L]$ the old codimension is at most $(2+o(1))B/S$. Testing the old minimizers at $T$ bounds the new costs by

~~~math
                  (s+3+o(1))B<\ln p
~~~

by the strict condition on $K$. The new codimensions are no larger than the old ones.

For clarity, [the minimizing span properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) now give a second pair of equal consecutive codimensions in $[2L,4L]$, with a primitive integer polynomial of degree $o(n)$ and nonzero constant term generating the first of their minimizing lattices by shifts. It vanishes at $x$. Choose an irreducible factor vanishing at $x$. All rows at width $2L$ and threshold $T$ vanish at a root $\beta$ of this factor by nesting. So do all rows of the minimizer at width $n$ and threshold $`u_*`$. The latter has rank at least $`n-B/u_*>0.95n`$ and log covolume at most $B$. As in the linked precision argument, echelon orthogonalization gives $0.95n\ln M(\beta)\le B$ by Jensen and Parseval. Thus the factor has Mahler measure below two, so both extreme coefficients are units. Torsion would give order at least $n$ by reduction, contradicting the [cycle determinant bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) on the rows at width $n$. This selects the required nontorsion unit.

## The cost of revealing the mask

Let $M_i,B_i,C_i$ for $i\ge0$ be mutually independent Bernoulli variables of means $q,1/2,\delta$ respectively. Use digits $N_i=M_i(B_i+C_i)$. Write $X_l,Z_l$ for the resulting sums at $\beta,x$ on positions $0,\ldots,l-1$, and $M_{\lt l}$ for the mask on those positions. We claim

~~~math
     R_l=\mathsf H(X_l\mid Z_l,M_{\lt l}),\qquad
                      R_{2L}\ll q L T e^{-2T}.                        \tag{4}
~~~

The factor $q$ is needed even for very small retention probabilities.

Fix a mask $J$ at width $2L$ and let $\pi$ project orthogonally off the minimizing span there at $T$. If $N'$ is an independent copy of the digit vector conditional on its residue and the fixed mask, then

~~~math
 V=\pi(N-N')\in\Gamma_J:=\pi(\Lambda_{2L}\cap\mathbb Z^J),\qquad
                    \mathbb E[\|V\|^2\mid J]\le2|J| .
~~~

Embed $\mathbb Z^J$ by zeros off $J$. The moment estimate follows from twice the mean conditional variance and the variance bound one at each retained site. The copy and $V$ determine $X_{2L}$ since the minimizing span vanishes at $\beta$. The copy determines the residue and is conditionally independent of $X_{2L}$ given that residue and $J$. Thus the entropy in (4) at this fixed mask is bounded by that of $V$.

Every sublattice of $e^{-T}\Gamma_J$ has covolume at least one, by lifting a basis and adjoining it to the minimizing lattice. Crucially its rank is at most $|J|$. The [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives

~~~math
 \ln\sum_{v\in\Gamma_J}\exp(-4\pi\mathrm e T e^{-2T}\|v\|^2)
                         \le -|J|\ln(1-e^{-2T}).
~~~

As in [the conditional projection estimate (4)](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#how-much-information-reduction-can-lose), compare to these normalized weights by nonnegativity of relative entropy. The bound is $O(|J|T e^{-2T})$. Averaging over $J$ proves (4).

Removing the first digit and rescaling the remaining sums gives

~~~math
 R_l-R_{l-1}
     =I(N_0;X_l\mid Z_l,M_{\lt l})
     =q I(N_0;X_l\mid Z_l,M_{\lt l},M_0=1).
~~~

Here the last information is computed under the conditional law given $M_0=1$, since $N_0$ is constant if $M_0=0$. Some $L<l\le2L$ therefore has this last information $O(Te^{-2T})$. Only now condition also on the event $`E=\{D_I\le\delta\}`$ for $`I=\{1\le i\le m:M_i=1\}`$. It is measurable in the mask, and independent of $M_0$. With $f=\Pr(E)\ge\delta^s$, the conditional information is at most $O(Te^{-2T}/f)$ by averaging the nonnegative information at each mask.

## Comparing the two extreme digits on the rare event

Continue under $M_0=1,E$. For $j=0,2$ let $Q_j$ denote the joint law of the mask and $X_l$ given $N_0=j$. Denote its reduction by $P_j$. Reconstruct from each $P_j$ by keeping the mask and sampling $X_l$ conditionally on the residue and mask without using the first digit. Write $\widetilde Q_j$ for the resulting laws. Since $Z_l$ is a function of $X_l$, the conditional information just bounded is the average over first digits of the divergences from these reconstructions. Both extreme digits have probability at least $\delta/2$ eventually. Therefore

~~~math
   \mathop{\mathrm{KL}}(Q_j\Vert\widetilde Q_j)
       \ll \frac{Te^{-2T}}{f\delta}
       \ll_s \frac{\delta}{S}=o(\delta),\qquad j=0,2 .               \tag{5}
~~~

The Euclidean distance of the square roots of two probability vectors is at most the square root of their relative entropy, by $-\ln t\ge1-t$ applied to the square root of the density ratio in reverse.

The conditional mask laws are identical at the two digits. At every such mask the residue law at digit zero is the original successful fair sum plus independent noise. At digit two it is translated by two. The affinity bound and convolution monotonicity give $1-\mathcal A(P_0,P_2)\le\delta$. The common reconstruction increases affinity weakly by Cauchy–Schwarz. Using (5) and the triangle inequality on square roots,

~~~math
  \sqrt{2(1-\mathcal A(Q_0,Q_2))}
      \le\sqrt{2\delta}+o(\sqrt\delta).
~~~

Put $H=\ln M(\beta)$, $\rho=1-e^{-2H}$. Take the [contracting functional](the-forced-power-distance-at-any-fixed-positive-density.md#a-bounded-linear-statistic) with values $v_i$ on $\beta^i$, where $v_0=1$, $|v_i|\le1$ and $\sum_{i\ge0}v_i^2=1/\rho$. Center it at the midpoint of the two means **for each mask separately**. This gives conditional means $-1,1$ and average conditional variance

~~~math
       \sigma^2=(1/4+\delta(1-\delta))\,\mathbb E[A\mid E],
       \qquad A=\sum_{i=1}^{l-1} M_i v_i^2 .
~~~

As in the [two-translate second moment bound](three-neighbouring-counts-of-ordinary-subsets.md#why-the-factor-is-four), Cauchy–Schwarz applied to the difference of the means gives

~~~math
           4\le 8(1-\mathcal A(Q_0,Q_2))(\sigma^2+1).
~~~

Hence $\mathbb E[A\mid E]\ge(2-o(1))/\delta$.

We must account for the bias of the mask caused by $E$. Before conditioning, for every $t>0$ independence and convexity on $[0,1]$ give

~~~math
 \ln\mathbb E e^{tA}\le q\sum_{i=1}^{l-1}(e^{t v_i^2}-1)
                 \le q(e^t-1)/\rho .
~~~

By conditional Jensen at $t=\sqrt\delta$,

~~~math
  \mathbb E[A\mid E]\le
      (1+O(\sqrt\delta))q/\rho+sS/\sqrt\delta .
~~~

The last term is $o(1/\delta)$. Thus $q/\rho\ge(2-o(1))/\delta$, forcing $\rho\to0$. Since $\rho\sim2H$, this proves (1).

## Information with the initial position retained

We now prove (2) in the field of $\beta$. Set $M_0=1$, retain the later positions independently with probability $q$, and let $X_i$ be independent fair signs independent of these choices. The observed sum and its first-sign predictor are

~~~math
     Y_*=\sum_{i=0}^m M_i\,\frac{1+X_i}{2}\beta^i,\qquad
     U=\mathbb E[X_0\mid Y_*,M_0,\ldots,M_m].
~~~

For the entropy argument only, let $F_j(q)$ be the entropy of a $j$-position sum conditional on the mask when **every** position, including zero, has retention probability $q$. Then

~~~math
        F_{m+1}(q)-F_m(q)=q I(X_0;Y_*\mid M_0,\ldots,M_m).
~~~

This follows by revealing the initial bit, whose information is zero on erasure. These increments decrease weakly with length, since for each mask the next summand adds independent noise. Each conditional support is contained in the full binary support. The [embedding count](two-limiting-profiles-for-the-forced-first-power.md#information-at-the-first-position) bounds $F_{m+1}(q)$ by $(m+1)H+d\ln(8(m+2))$. The information of a fair sign is the expectation of the divergence from a fair sign at posterior mean $U$. Its power series has coefficient $1/(2k(2k-1))$ at $U^{2k}$, by integrating the series for $`\mathop{\mathrm{arctanh}} U`$ and taking limits at the endpoints. Thus

~~~math
     \tfrac12\mathbb E U^2+\tfrac1{12}\mathbb E U^4
                +\tfrac1{30}\mathbb E U^6
                   \le H/q+e_m .                                      \tag{6}
~~~

It suffices throughout the proof to take $\lambda\le1/2$ since otherwise (2) is immediate by boundedness.

Use the [contracting projection](predicting-the-first-binary-digit-to-every-fixed-order.md#a-smooth-experiment-with-exactly-known-information) in real $\ell^2(\mathbb N_0)$ onto the span of real and imaginary parts of powers of conjugates of modulus below one. Write $u_i$ for the projections of the coordinate vectors and $T$ for the operator on this span with $Tu_i=u_{i+1}$. We have

~~~math
 \sum_{i\ge0} u_i u_i^{\mathsf T}=\mathop{\mathrm{Id}},\qquad
 TT^{\mathsf T}=\mathop{\mathrm{Id}}-u_0u_0^{\mathsf T},\qquad
 p_i:=\|u_i\|^2\le p_0=\rho .
~~~

Indeed the first identity is the frame identity and the second follows by shifting the sum. The determinant of $T$ has modulus $e^{-H}$ by the contracting eigenvalues. Write $b_i=\langle u_0,u_i\rangle$, so $\sum_i b_i^2=\rho$ and $|b_i|\le\rho$. For $i\ge1$ the inverse of $TT^{\mathsf T}$ gives

~~~math
       p_{i-1}=\|T^{-1}u_i\|^2=p_i+\frac{b_i^2}{1-\rho}.
~~~

Since $\sum_i p_i$ is the dimension of the span, $p_i\to0$. Telescoping squares yields the factor one half in

~~~math
 \sum_{i\ge1}p_i b_i^2
    =\frac{1-\rho}2\left(\rho^2-\sum_{i\ge1}(p_{i-1}-p_i)^2\right)
    =\frac{\rho^2}2+O(\rho^3).                                         \tag{7}
~~~

Here $\sum_i b_i^4\le\rho^3$.

## A correction determined by the mask

Adjoin the independent tail of signs and masks past $m$ to the observation. This leaves $U$ unchanged. Put

~~~math
   a_i=u_i/\sqrt q,\qquad w=a_0,\qquad
   V=\sum_{i\ge0}M_i a_i X_i,\qquad
   \mathop{\mathrm{Id}}+W=\sum_{i\ge0}M_i a_i a_i^{\mathsf T}.
~~~

Both $V,W$ are observable. Indeed the embeddings of $`Y_*`$ and the known mask determine the projection of the finite list $(M_i X_i)_{i=0}^m$. The remaining terms use only the adjoined tail. The vector series converges in mean square and the matrix series converges absolutely at each fixed input by the finite trace. We have $`\|a_i\|^2\le\lambda=\|w\|^2`$. Given the entire mask, $V$ has covariance $`\mathop{\mathrm{Id}}+W`$ and $\mathbb E[X_0 V\mid M]=w$.

Consider the scalar predictor $`P=\langle(\mathop{\mathrm{Id}}-W)w,V\rangle`$. We claim

~~~math
 \begin{aligned}
   2\mathbb E X_0 P-\mathbb E P^2
      &=\mathbb E\,w^{\mathsf T}
                  (\mathop{\mathrm{Id}}-W+W^2-W^3)w
      \\ &=\lambda-\tfrac12(1-q)\lambda^2+O(\lambda^3).
 \end{aligned} \tag{8}
~~~

The first line is conditional covariance algebra. For the second, write $W=D+R$ with

~~~math
     D=(1-q)ww^{\mathsf T},\qquad
     R=\sum_{i\ge1}(M_i-q)a_i a_i^{\mathsf T}.
~~~

Then $w^{\mathsf T}Dw=(1-q)\lambda^2$. Using independence, (7) and $`\|D\|\le\lambda`$ in operator norm,

~~~math
 \mathbb E\,w^{\mathsf T} W^2w
     =w^{\mathsf T}D^2w+\frac{1-q}{q^2}\sum_{i\ge1}p_i b_i^2
     =\tfrac12(1-q)\lambda^2+O(\lambda^3).
~~~

For $k=2,3$, the only nonvanishing terms of $\mathbb E R^k$ have all indices equal. Since $|\mathbb E(M_i-q)^k|\le q$ and $`q\sum_{i\ge1}a_i a_i^{\mathsf T}\preceq\mathop{\mathrm{Id}}`$, this yields $`\|\mathbb E R^k\|\le\lambda^{k-1}`$. Also $0\preceq\mathbb E RDR\preceq\lambda\mathbb E R^2$. Expanding $(D+R)^3$ in its given order therefore gives $`\|\mathbb E W^3\|\ll\lambda^2`$. Multiplication on both sides by $w$ proves (8).

To use the fourth moment term in (6) let

~~~math
       L_0=\langle w,V\rangle=\sum_i c_i M_i X_i,\qquad
           c_i=b_i/q,\qquad c_0=\lambda .
~~~

We have $|c_i|\le\lambda$ and

~~~math
  v:=\mathbb E L_0^2=\lambda+(1-q)\lambda^2,\qquad
                 q\sum_i c_i^4\le\lambda^3 .
~~~

By independence and symmetry of the summands,

~~~math
 \begin{aligned}
 \mathbb E L_0^4
     &=3v^2-2\lambda^4+q(1-3q)\sum_{i\ge1}c_i^4
       =3\lambda^2+O(\lambda^3),
 \\ \mathbb E U L_0^3
     &=\mathbb E X_0 L_0^3
       =3\lambda v-2\lambda^3=3\lambda^2+O(\lambda^3).
 \end{aligned}
~~~

These fourth moment formulas follow first for finite sums and pass to the limit by the same moment bound on tails. Convexity of the fourth power gives $\mathbb E U^4\ge 4\mathbb E U L_0^3-3\mathbb E L_0^4\ge3\lambda^2-O(\lambda^3)$.

Now $2H/q=-\ln(1-\rho)/q=\lambda+q\lambda^2/2+O(\lambda^3)$. Twice (6) and the fourth moment lower bound give

~~~math
               \mathbb E U^2+\tfrac1{15}\mathbb E U^6
       \le \lambda-\tfrac12(1-q)\lambda^2+O(\lambda^3+e_m).
~~~

Subtract (8), using $\mathbb E X_0P=\mathbb E UP$. This proves

~~~math
        \boxed{\mathbb E(U-P)^2+\mathbb E U^6\ll\lambda^3+e_m .}        \tag{9}
~~~

The mask correction in (8) and the fourth moment in (6) are both needed for the second-order terms to agree.

## Two words with the same retained suffix

Keep the same mask, suffix signs and adjoined tail in two full words, but fix the initial sign to be negative and positive respectively. The readings are $Y$ and $Y+1$. Write $U_\pm,P_\pm$ for the predictors on the two words. Each marginal is the experiment in (9) conditioned on an event of probability one half. Thus (9) continues to bound both errors and sixth moments up to a factor two.

The matrix $W$ is identical in the two words and $V$ changes by $2w$. Hence

~~~math
  P_+-P_-=2\lambda-2w^{\mathsf T}Ww,\qquad
  \mathbb E(w^{\mathsf T}Ww)^2=(1-q)^2\lambda^4+
           q(1-q)\sum_{i\ge1}c_i^4\ll\lambda^3 .
~~~

It follows that $\mathbb E|U_+-U_--2\lambda|^2\ll\lambda^3+e_m$.

Outside an event of probability $O(\lambda^3+e_m)$ both predictors $U_\pm$ have magnitude at most $1/2$. On this good event, the odds for the positive first digit at a reading $v$ are $B_I(v-1)/B_I(v)$. Applying this at both readings gives

~~~math
       C_I(Y)=(1-e^{-h})_+,\qquad
       h=\mathop{\mathrm{arctanh}} U_+-\mathop{\mathrm{arctanh}} U_- .
~~~

The Taylor remainder in $`\mathop{\mathrm{arctanh}} t-t`$ is bounded by a constant times $|t|^3$ for $|t|\le1/2$. Thus the integral of $|h-2\lambda|^2$ on this event is $O(\lambda^3+e_m)$ by (9). The function $h\mapsto(1-e^{-h})_+$ is globally 1-Lipschitz and $1-e^{-2\lambda}=2\lambda+O(\lambda^2)$. On the exceptional event the deficit lies in $[0,1]$. Combining the two estimates proves (2).
