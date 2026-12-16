# The canonical unary theta lift of the dyadic score parities

For each positive integer $m$, let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. The roots of $P^{[m]}$ are the $m$th powers of the roots of $P$, retaining multiplicities, and the coefficient one-norm sums absolute values. The benchmark polynomial is $P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. At the widths $m_h=64\cdot2^h$ let $c_h$ be the least nonnegative residue of $G_{m_h}/1024$ modulo two. If $J$ is the first $h$ at which the benchmark score exceeds $G_{m_h}$, then $c_h=1$ for $h<J$ and $c_h=0$ for $h\ge J$. Under persistence set $J=\infty$. The known initial scores give $J\ge3$. [Score parity and persistence](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-dyadic-coefficients)

Put $q=e^{2\pi iz}$ for $\operatorname{Im}z>0$ and $X(q)=\sum_{r\ge1,\ r\ {\rm odd}}q^{r^2}$. The parity series $B=\sum_{h\ge0}c_h X^{2^h}$ is defined in $\mathbb F_2[[q]]$. Let $b(z)$ have as each Fourier coefficient the representative zero or one of the corresponding coefficient of $B$, with zero constant term. There is a unique complex constant $c$ such that $b+c$ is a holomorphic modular form of weight $1/2$ on some $\Gamma_1(N)$ with $4\mid N$, using the usual theta multiplier. Its least such level and all its odd Hecke eigenvalues are

| Outcome | $c$ | Least $N$ | Eigenvalue of $T_{\ell^2}$ for every odd prime $\ell$ at this level |
| --- | ---: | ---: | ---: |
| Persistence | $1$ | $8$ | $1+1/\ell$ |
| First drop at $J$ | $0$ | $8\cdot2^J$ | $1+1/\ell$ |

Thus an independent proof of weight-$1/2$ modularity of $b+c$ at any level below $64$ would force the benchmark to persist. More generally modularity at level $N$ restricts a finite first drop to $J\le v_2(N)-3$. All the odd Hecke eigenvalues agree even when the first drop varies. The meromorphic level-eight Catalan lift used for comparisons in characteristic two chooses different characteristic-zero coefficients. [Level-eight Catalan lift](a-level-eight-modular-function-for-the-dyadic-first-drop.md#a-fixed-modular-curve-and-two-cusp-values)

## The integer coefficients and the cusp at zero

Write $\theta(z)=\sum_{r\in\mathbb Z}q^{r^2}$ and $\Theta(z)=(\theta(z)+\theta(2z))/2$. By Frobenius, the support of $X^{2^h}$ consists of $2^h$ times the positive odd squares. These sets are pairwise disjoint. Their union consists of the positive squares and twice the positive squares, and their tail from $h=J$ is the same union dilated by $2^J$. Consequently the exact integral series is
~~~math
 b(z)=
 \begin{cases}
   \Theta(z)-1,&J=\infty,\\
   \Theta(z)-\Theta(Kz),\quad K=2^J,&J<\infty .
 \end{cases}
~~~
The unary theta series $\theta(kz)$ has weight $1/2$ on $\Gamma_0(4k)$ with quadratic character $\chi_k(d)=(k/d)$ relative to the theta multiplier, for $d$ coprime to $4k$. This is the Kronecker symbol. For $k$ a power of two this character is either trivial or the quadratic character modulo eight. At the levels in the table, $4k\mid N$ for every summand and all these characters restrict trivially to $\Gamma_1(N)$. This proves existence and holomorphy at all cusps. [Unary theta levels and characters, Purkait, Chapter 2](https://wrap.warwick.ac.uk/id/eprint/50236/1/WRAP_THESIS_Purkait_2012.pdf#page=27)

For necessity, let $f$ be the indicated theta combination after the displayed choice of $c$. Write $f(z)=\sum_k A_k\theta(kz)$, and $k_*$ for the largest $k$ with nonzero coefficient. Up to a fixed nonzero factor, its weight-$1/2$ transform under inversion is
~~~math
        z^{-1/2} f(-1/z)\ \propto\ \sum_k A_k k^{-1/2}
                                           \theta\big(z/(4k)\big).
~~~
This follows from Poisson summation on each one-dimensional lattice. Its constant term is nonzero. After removing the common factor it is $(1+2^{-1/2})/2$ under persistence and $(1+2^{-1/2})(1-K^{-1/2})/2$ for a drop. Its first positive frequency is $1/(4k_*)$, coming only from $r=\pm1$ at $k=k_*$. [Jacobi inversion](https://dlmf.nist.gov/20.7.E32)

If $f+C$ were modular on $\Gamma_1(N)$ for any $4\mid N$, its transform at zero would change under $z\mapsto z+N$ by a constant multiplier, since the conjugate of this translation under inversion lies in $\Gamma_1(N)$. The nonzero limit at imaginary infinity forces that multiplier to be one, also in the presence of $Cz^{-1/2}$. A holomorphic periodic cusp expansion approaches its constant term exponentially there. The extra term $Cz^{-1/2}$ therefore forces $C=0$. Periodicity then makes $N/(4k_*)$ an integer by the nonzero first frequency. Here $k_*=2$ in the persistent case and $k_*=2K$ otherwise. This proves both uniqueness and divisibility of every permissible level by the least one in the table.

## What a good Hecke operator measures

Use Shimura's Fourier normalization. At an odd prime $\ell$ the weight-$1/2$ operator on a component of character $\chi$ replaces its $n$th coefficient by
~~~math
       a_{\ell^2n}+\ell^{-1}\chi(\ell)
          \left(\frac{n}{\ell}\right)a_n
          +\ell^{-1}\chi(\ell)^2 a_{n/\ell^2}.
~~~
A nonintegral subscript contributes zero. On $\Gamma_1(N)$ the formula acts on the separate character components, so each unary theta summand uses its own $\chi_k$. At $n=kr^2>0$ with $\ell\nmid r$ the middle term is $a_n/\ell$, since $\chi_k(\ell)(n/\ell)=1$. For $\ell\mid r$ the last term supplies $a_n/\ell$ instead. In either case $a_{\ell^2n}=a_n$. Off the square class of $k$, all three terms vanish. More precisely, when $k$ has a square factor, a positive $n$ outside the support could reach it upon multiplication by $\ell^2$ only if $k$ had an $\ell$-factor, which it does not. At $n=0$ the first and last terms give $(1+1/\ell)a_0$. This proves the asserted eigenvalue for every summand. [Half-integral weight Hecke action, Buzzard](https://www.ma.imperial.ac.uk/~buzzard/maths/research/notes/modular_forms_of_half_integral_weight.pdf#page=6)

There is also an obstruction to recovering a drop from an approximate lattice interpretation. For any positive definite integral quadratic form $Q$, multiplication by two injects the vectors of norm $n$ into those of norm $4n$. Thus every nonnegative linear combination of its representation counts, allowing different forms and finite counts at each positive index, satisfies $a_{4n}\ge a_n$. Under persistence the positive coefficients of $b$ have precisely such a representation, from the two unary forms $r^2$ and $2r^2$ with weights $1/2$. At any finite first drop the uniform distance on positive indices to this entire cone is exactly $1/2$. Indeed $b_1=1$ and $b_{4^v}=0$ when $2v\ge J$, so monotonicity forces an error of at least $1/2$ on these indices. Half of the persistent representation gives an error of at most $1/2$ everywhere. An arithmetic construction with uniform error strictly below $1/2$ would prove persistence. Such a construction, or a small-level proof for the unrestricted score series, remains open.

## Which odd-square series are modular

For any bounded complex sequence $w_0,w_1,\ldots$ define
~~~math
    b_w(z)=\sum_{j\ge0}w_j\sum_{u\ge1,\ u\ {\rm odd}} q^{2^ju^2},
    \qquad w_{-2}=w_{-1}=0 .
~~~
A constant can be added to make $b_w$ a holomorphic modular form of weight $1/2$ on some $\Gamma_1(N)$ with $4\mid N$ if and only if $w_j=w_{j-2}$ for all sufficiently large $j$. For a nonzero sequence, put $m=\max\{j\ge0:w_j\ne w_{j-2}\}$ when this set is finite. The permissible levels are exactly the multiples of $4\cdot2^m$. The unique added constant is half the sum of the eventual even and odd values.

For the necessity, at a fixed level $N$ decompose the form into diamond-character components. Only even characters occur, since the weight action uses the theta multiplier. The Serre–Stark basis theorem for each component gives a linear combination of
~~~math
          \sum_{r\in\mathbb Z}\psi(r)q^{tr^2},
                   \qquad 4 f_\psi^2t\mid N ,
~~~
where $\psi$ ranges over even primitive characters with conductor $f_\psi$. The component character on units modulo $N$ is $\psi(\cdot)(t/\cdot)$. In particular the principal primitive character has conductor one and its coefficient at every integer is one. [Serre–Stark basis, Theorem 2.3.4 in Purkait](https://wrap.warwick.ac.uk/id/eprint/50236/1/WRAP_THESIS_Purkait_2012.pdf#page=27)

For each $j$ average the coefficients at indices $2^j u^2$ over positive representatives $u$ of all invertible classes modulo $N$. They are odd. In a contributing basis term $t$ divides both $N/4$ and $2^ju^2$, so $t=2^v$ with $v\le j$ and $j-v$ even. Its coefficient is $2\psi(2^{(j-v)/2})\psi(u)$. The average of $\psi(u)$ vanishes unless $\psi$ is the principal primitive character, by orthogonality and the surjection onto the units modulo its conductor. If $A_v$ is the coefficient of $\theta(2^v z)$ in the basis expansion and $s=v_2(N)-2$, the average therefore equals
~~~math
                 2\sum_{\substack{0\le v\le\min(s,j)\\
                                   v\equiv j\pmod2}} A_v .
                                                         \tag{1}
~~~
For $b_w$ the average is $w_j$, so $w_j=w_{j-2}$ for $j>s$. Conversely, for an eventually two-periodic sequence the finite combination
~~~math
               \tfrac12\sum_{v=0}^m(w_v-w_{v-2})\theta(2^v z)
~~~
has the prescribed positive coefficients by telescoping at each index, and its constant term telescopes to the one asserted. It is modular at every multiple of $4\cdot2^m$. Two modular completions at different levels restrict to a common level. Their constant difference must vanish because a nonzero constant cannot transform with weight $1/2$ under a matrix with nonzero lower-left entry. This proves the classification.

## The sharp Fourier cutoff at each fixed level

Let $N=4M$ and use the theta multiplier on $\Gamma_1(N)$. For each squarefree $t\mid M$, let $B_t$ be the largest integer whose square divides $M/t$, and put $E_t=t B_t^2$. For any holomorphic form $F(z)=\sum_{n\ge0}A_nq^n$ of weight $1/2$, the following profiles determine its positive coefficients.

- For each such $t$, there is an arbitrary even function $u_t$ on $\mathbb Z/B_t\mathbb Z$ with $A_{tk^2}=u_t(k)$ for all $k\ge1$.
- Every other positive coefficient vanishes. The functions for distinct $t$ can be prescribed independently, and $2A_0=\sum_t u_t(0)$.

Indeed the Serre–Stark summand $\sum_{m\in\mathbb Z}\psi(m)q^{t v^2m^2}$ is permitted precisely when $v f_\psi\mid B_t$, with $\psi$ even and primitive. It contributes $2\mathbf1_{v\mid k}\psi(k/v)$ at $tk^2$, where the value is taken as zero if $v\nmid k$. This is even and periodic modulo $v f_\psi$. At $k=B_t$ its value vanishes when $f_\psi>1$ and is two for the primitive character of conductor one, twice the constant coefficient of the same summand. [Serre–Stark theorem and its conductor condition](https://wrap.warwick.ac.uk/id/eprint/50236/1/WRAP_THESIS_Purkait_2012.pdf#page=27)

For surjectivity, fix $t$, write $B=B_t$, and split an even function according to $\gcd(k,B)=g$ for $g\mid B$. On that stratum $u=k/g$ ranges over the units modulo $m=B/g$, where the even Dirichlet characters span all even functions. If $\chi$ is one such character, induced from a primitive $\psi$ of conductor $f\mid m$, let $R$ be the product of primes dividing $m$ and not $f$. Extended by zero off the units, $\chi$ satisfies

~~~math
 \mathbf1_{g\mid k}\chi(k/g)
   =\sum_{e\mid R}\mu(e)\psi(e)\mathbf1_{ge\mid k}\psi(k/(ge)).
~~~

This follows by inclusion–exclusion on the primes dividing $R$, since $\psi$ already vanishes at multiples of the primes dividing $f$. Each $gef$ divides $B$, so every summand is half the positive-coefficient function of an allowed theta series in this one square class. The argument includes $m=1$, giving the indicator of the zero residue. This proves independence and realizes every choice of data.

If only positive coefficients are observed, those with $n\le M=N/4$ determine the whole form, including its constant. This is sharp at every level. In each class, the even function is determined by its values at $1\le k\le\lfloor B_t/2\rfloor$ and at $k=B_t$. All these indices satisfy $tk^2\le M$. The form $\theta(Mz)$ has first positive index $M$.

If $A_0$ is also given, the **least** sufficient cutoff for the positive indices is

~~~math
 \max\left\{\max_{t\mid M,\ t\ {\rm squarefree}}
       t\lfloor B_t/2\rfloor^2,\quad
       \text{second-largest }E_t\right\},
~~~

where a missing second endpoint contributes zero. The endpoints are distinct since each has squarefree part $t$. The largest is $M$. Observing all the nonzero residues and all but the largest endpoint recovers the omitted value from $2A_0$. For sharpness of the first term, use a single $u_t$ supported on $\pm\lfloor B_t/2\rfloor$ when $B_t\ge2$. It gives a form with zero constant whose first positive index is exactly $t\lfloor B_t/2\rfloor^2$. For the second term, let $E$ be the second endpoint. Then $\theta(Ez)-\theta(Mz)$ has zero constant and first index $E$. At $N=4$ all forms are scalar multiples of $\theta(z)$, so the constant alone determines the form.

At a dyadic level $N\ge8$ the endpoints are $N/4$ and $N/8$, one in each of the two square classes $1,2$. All nonzero residues occur by index $N/16$. The sharp cutoff is therefore $N/8$ with the constant given and $N/4$ with only positive coefficients given.

For the actual step sequences the unknown additive constant can also be handled at the smaller cutoff. This applies both to the score parities above and to the bits $\mathbf1_{G_{64\cdot2^j}\ge b^{64\cdot2^j}}$ for $b=2^{1/128}$. The latter have the same initial-run property by strict decrease of the normalized scores and their limit $h$. If an independent argument places a completion of either series in $M_{1/2}(\Gamma_1(N))$ for a specified $8\mid N$, a finite drop must satisfy $8\cdot2^J\mid N$. Its first positive disagreement with the persistent series is exactly $q^{2^J}$. Thus it suffices to test the bits through $j=v_2(N)-3$, equivalently the dyadic Fourier indices through $2^{v_2(N)-3}$. At a dyadic level this is $N/8$, or score width $8N$. All ones through that index prove persistence under the stated membership hypothesis. The threshold version then gives $h\ge(\ln2)/128$. Without the upper level supplied by an independent arithmetic argument, arbitrarily long initial runs occur among these admissible theta series.

In fact **a congruence on positive coefficients** suffices for these two step sequences. Suppose $4\mid N$ and some classical holomorphic $F\in M_{1/2}(\Gamma_1(N))$ has Fourier coefficients integral at a chosen prime above two whose reductions at all positive indices agree with the specified zero-or-one coefficients. The least possible $N$ is still eight under persistence and $8\cdot2^J$ at a finite drop. Under persistence the coefficient at index two is one, so its square class must occur and $2\mid N/4$. At a finite $J\ge3$, both square classes occur. In class $t=2^e$, $e=0,1$, the reduced coefficient at $2^e k^2$ is one precisely when $2^{r_e}\nmid k$, where $r_e=\lceil(J-e)/2\rceil$. The zeros are exactly the multiples of $2^{r_e}$, so every period of this function is divisible by $2^{r_e}$. Reduction preserves the period $B_{2^e}$ of the classical coefficients. Hence $2^{e+2r_e}\mid N/4$ for both $e$, and the larger of the two exponents is $J+1$. The integral canonical completions attain the claimed levels. Thus an independent construction of such a classical holomorphic lift at a specified level, together with the finite bit test above, would prove persistence without identifying the characteristic-zero Fourier coefficients. A congruence supplied by a meromorphic function has different hypotheses.

## Two reciprocal candidates can have an exponentially late first drop

The fixed-level cutoff can grow exponentially with the degrees even for a minimum computed from two explicit algebraic units. Let $Q(T)=T^3-T-1$, $Q^*(T)=1-T^2-T^3$, and $\theta$ be the plastic number, the real zero of $Q$. Write $P_t^\pm$ for the Salem factor of $F_t^\pm=T^tQ\pm Q^*$ when $t$ is sufficiently large. For each sufficiently large even $m$, use the benchmark $B=P_m^+$ and competitor $A=P_{5m}^-$. Both are irreducible reciprocal units of measure below $4/3$, each with a unique dominant conjugate. Let $e=\deg B$, $d=\deg A$. At width $w$ take the **restricted** minimum

~~~math
 G^{(m)}_w=\min\{2^e\|B^{[w]}\|_1,\ 2^d\|A^{[w]}\|_1\}.
~~~

On the grid $w=64\cdot2^j$, form the bits $(G^{(m)}_w/2^e)\bmod2$ and extend them by positive odd squares as above. If $N_m$ is the least weight-$1/2$ level of this series after adding a constant, then

~~~math
 N_m\asymp m\theta^m,\qquad \lim_{m\to\infty,\ 2\mid m}\frac{\ln N_m}{\max(d,e)}
                 =\frac{\ln\theta}{5} .
~~~

The same least level is necessary for its realization by positive coefficients of a classical holomorphic form modulo a prime over two. This rules out a polynomial level bound in the candidate degrees based only on taking a genuine Graeffe minimum over reciprocal units of bounded measure. The unrestricted minimum also compares against the fixed degree-ten Lehmer polynomial, which eventually beats both members of these pairs.

Here are details of the exterior roots and degrees. On the circle $|Q|=|Q^*|>0$, so Rouché applied with coefficient $\pm r$ in front of $Q^*$, $0<r<1$, gives at most one exterior root in the limit $r\uparrow1$. For the minus sign the exterior root $\lambda_t^-$ increases to $\theta$ from below for $t\ge8$. For the plus sign $F_t^+(\theta)=Q^*(\theta)<0$ and $F_t^+(\theta+\eta)>0$ for every fixed $\eta>0$ and sufficiently large $t$, yielding $\lambda_t^+\to\theta$ from above. Reciprocity up to sign and the unit constant term put the exterior root and its inverse in the same irreducible factor. All remaining factors are cyclotomic. For large $t$ the exterior root lies in $(1,4/3)$, excluding degree two by its integral trace, so the factor is Salem. [Exterior-root and reciprocal-factor argument](the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#a-salem-family-with-quadratic-lower-bounds-on-every-local-level) · [Salem's construction, Smyth, Section 3](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf#page=6)

For even $t$ the cyclotomic part has degree at most $36$, uniformly in both signs. Indeed a torsion root $z$ of order $r$ satisfies $z^t=R(z)$ for the fixed rational function $R=\mp Q^*/Q$. If $r$ is odd, $z^2$ is a conjugate, so $R(z^2)=R(z)^2$. If $r=2u$ with $u$ odd, $-z^2=z^{u+2}$ is a conjugate and evenness of $t$ gives $R(-z^2)=R(z)^2$. If $4\mid r$, $-z=z^{1+r/2}$ is a conjugate and $R(-z)=R(z)$. None of these identities holds as a rational-function identity. In the first two, the left side has simple poles and the right side has double poles. In the third the real pole $\theta$ of $R$ is sent to $-\theta$, where $R$ is regular. Clearing denominators produces three nonzero polynomials of degrees at most $12,12,6$. Thus there are at most $30$ distinct torsion roots. The polynomial $TQ(F_t^\pm)'-(tQ+TQ')F_t^\pm$ has degree at most six and is nonzero at a simple root of $Q$, since $Q,Q^*$ are coprime. Hence total multiplicity beyond distinct roots is at most six. In particular $e=m+O(1)$ and $d=5m+O(1)$.

The positive number $\delta_m=\ln M(B)-\ln M(A)$ satisfies

~~~math
             \delta_m\sim \frac{\theta+1}{3\theta^2-1}\,\theta^{-m}.
~~~

Indeed $Q(\lambda_t^\pm)=\mp(\lambda_t^\pm)^{-t}Q^*(\lambda_t^\pm)$. The mean value theorem near $\theta$ gives $|\lambda_t^\pm-\theta|=O(b^{-t})$ for a fixed $1<b<\theta$, hence $(\lambda_t^\pm/\theta)^t\to1$. Substituting back and using $Q^*(\theta)=-\theta(\theta+1)$ and $Q'(\theta)=3\theta^2-1$ gives $\ln(\lambda_t^\pm/\theta)\sim\pm(\theta+1)\theta^{-t}/(3\theta^2-1)$. The minus root at $t=5m$ has the smaller displacement.

The benchmark score divided by $2^e$ is odd at every dyadic width. In fact $T+1$ divides $F_m^+$ for even $m$, while $F_m^+(1)=-2$. Consequently $B(1)=\pm1$. Modulo two the multiset of reduced roots is preserved by the Frobenius power $w$, and the coefficient one-norm has the parity of evaluation at one. The competing score divided by $2^e$ is even since $d>e$, precluding ties. Set $R_w=2^d\|A^{[w]}\|_1/(2^e\|B^{[w]}\|_1)$. The Graeffe doubling inequality on $A$ and the elementary upper and lower score bounds on $B$ give $R_{2w}\le2^{3e-d}R_w^2$. As $d>3e$ eventually, the first strict improvement is permanent.

Finally a drop at width $w$ requires $w\delta_m>(d-2e)\ln2$, and $w\delta_m>(2d-e)\ln2$ suffices, by the same score bounds. For large $m$ the first dyadic width $w_m$ is therefore strictly above $(d-2e)\ln2/\delta_m$ and at most $2(2d-e)\ln2/\delta_m$. Thus $w_m\asymp m\theta^m$. Its initial run has $J_m=\log_2(w_m/64)$ and the exact level is $8\cdot2^{J_m}=w_m/8$, as asserted. [Graeffe score bounds and doubling](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-change-between-two-consecutive-graeffe-transforms)

For the **fixed degree-ten benchmark** $P_0$ there is an upper bound in the other direction. Suppose $1<\lambda<\tau$ is a Salem number of degree $D$ with minimal polynomial $P$. Let $w(\lambda)$ be the first width in $64,128,\ldots$ at which this particular competitor beats $P_0$. Along every sequence of distinct such numbers with $D\to\infty$,

~~~math
       \limsup \frac{\ln w(\lambda)}{D}\le\tfrac12\ln\tau .
~~~

The unrestricted minimum drops by that width as well. Indeed $|\operatorname{Res}(P,P_0)|\ge1$. The two factors $P_0(\lambda),P_0(1/\lambda)$ together have absolute product $O((\tau-\lambda)^2)$, by the mean value theorem at the two benchmark roots. The other $D-2$ conjugates equidistribute on the circle by Bilu's theorem since the Weil heights are at most $(\ln\tau)/D$. Averaging $\max(\ln|P_0|,-K)$ there and then sending $K\to\infty$ bounds the limsup of their mean log absolute value by $\ln\tau$ through Jensen's formula. Thus $\tau-\lambda\ge\exp[-(\tfrac12\ln\tau+o(1))D]$. A dyadic width $w$ with $w\ln(\tau/\lambda)>(2D-10)\ln2$ suffices by the score bounds. Such a width may be taken at most twice this threshold once the threshold exceeds $64$. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1) · [Jensen's formula for Mahler measure](https://mathworld.wolfram.com/MahlerMeasure.html)

An effective version follows by evaluating the same resultant at the ten roots of $P_0$. Reciprocity gives $P(1/\tau)=\tau^{-D}P(\tau)$, the eight compact evaluations have absolute value at most $\|P\|_1$, and $|P(\tau)|\le(\tau-\lambda)D\tau^{D-1}\|P\|_1$ by differentiation on $[\lambda,\tau]$. Hence $\tau-\lambda\ge\tau^{1-D/2}/(D\|P\|_1^5)$. The finite confluent Vandermonde bound at exponent one with $s=\lceil\sqrt D\rceil$ gives $\ln\|P\|_1=O(\sqrt D\ln(2D))$ uniformly here. This yields $\ln w(\lambda)\le(D/2)\ln\tau+O(\sqrt D\ln(2D))$. Both estimates require a supplied Salem competitor or a degree cutoff for that class. [Explicit coefficient bound, equation (1)](the-width-of-the-first-drop-for-units-of-small-measure.md#an-effective-bound-for-the-powered-coefficients)

## Best modular approximation of the full normalized minima

For real bounded $w_j$ and $8\mid N$ measure the distance $d_N(w)$ from $b_w$ to the entire holomorphic space $M_{1/2}(\Gamma_1(N))$ by the supremum of the absolute differences of their positive Fourier coefficients, taking the infimum over the approximating form. Put $s=v_2(N)-2\ge1$, and let $\operatorname{osc}(S)=\sup S-\inf S$ for a bounded nonempty set of real numbers. Then
~~~math
  d_N(w)=\tfrac12\max\left\{
      \operatorname{osc}\{w_{s-1+2k}:k\ge0\},
      \operatorname{osc}\{w_{s+2k}:k\ge0\}\right\}.                 \tag{2}
~~~
For any modular approximant its averages in (1) are constant on each indicated tail. The uniform error bounds the error of each average, so each tail's oscillation is at most twice the uniform error, even for complex coefficients. To attain (2), retain all the weights before $s-1$ and replace each indicated tail by the midpoint of its supremum and infimum. The classification supplies a modular completion of those weights at level $N$. Its coefficients vanish outside the odd-square extensions, as do the target coefficients. In particular the odd part of the level cannot improve the bound.

Take the actual normalized scores $a_j=(\ln G_{64\cdot2^j})/(64\cdot2^j)$ and put $h=\inf_P\ln M(P)$. Every candidate of degree $d$ satisfies
~~~math
        2^d M(P)^m\le2^d\|P^{[m]}\|_1\le4^d M(P)^m .
~~~
Jensen's bound gives the lower estimate and multiplication of the one-norms of the linear factors gives the upper estimate. Comparing with each fixed candidate gives $a_j\to h$. A winner at width $m$ gives $G_{2m}\le2^{-d}G_m^2$ by the identity $P^{[m]}(T)P^{[m]}(-T)=\pm P^{[2m]}(T^2)$ and submultiplicativity of the norm, so the $a_j$ decrease strictly. Formula (2) now reads
~~~math
                        d_N(a)=\frac{a_{s-1}-h}{2}.                     \tag{3}
~~~
Thus this unthresholded series admits no exact finite-level weight-$1/2$ completion, and its distance to the modular space tends to zero as the two-part of the level grows. At level eight, any independent proof of a strict improvement on the error $a_0/2$ would give a positive uniform gap. More precisely an approximant with error at most $a_0/2-\epsilon$ gives $\ln M(P)\ge2\epsilon$ for every nontorsion unit. The value of $a_0$ is determined by the single score $G_{64}=278459392$; the strict error improvement is open. [Dyadic score comparison and initial value](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-unrestricted-coefficients-through-the-ninth-dyadic-width)

For dyadic $N=4\cdot2^s$ with $s\ge1$, the width in (3) is $m=64\cdot2^{s-1}=8N$. Hence $16N d_N(a)=\ln G_m-mh$. Under persistence $h=\ln M(P_0)$ and the benchmark degree is ten, giving $16N d_N(a)\le20\ln2$ at every such level. After a first drop all sufficiently late winners have degree at least $56$, yielding $16N d_N(a)\ge56\ln2$ at every sufficiently large dyadic level. A bound $\liminf N d_N(a)<56\ln2/16$ on these levels would therefore establish benchmark optimality. [Persistence and winning-degree lower bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Finiteness of this lower limit is equivalent to attainment of $h$. Indeed every winner of degree $d_m$ at width $m$ satisfies $d_m\ln2\le16N d_N(a)$. A bounded subsequence therefore bounds those degrees, and their measures are bounded by $\exp(a_{s-1})$. Bounded degree and measure give finitely many monic integral polynomials by the coefficient bound. One winner recurs infinitely often and its log measure equals $h$ by convergence of the normalized scores. Conversely, testing an attaining polynomial of degree $d$ gives $16N d_N(a)\le2d\ln2$ for every dyadic $N\ge8$.

## Mean-square modular approximation and a summability test for a positive gap

Put $\rho=2^{-1/2}$ and $\mathcal S=\{2^i u^2:i\ge0,\ u\ge1\ {\rm odd}\}$. These are the positive squares and twice the positive squares. Use the uniform mean through $X$ **among indices in $\mathcal S$**. For $8\mid N$ let $E_N(w)$ be the smallest root mean square of $[q^m]\big(b_w-f\big)$ over these indices, for $f\in M_{1/2}(\Gamma_1(N))$. The mean exists for each $f$ and each bounded real $w$. Write $j=v_2(N)-3$ and $p_i=(1-\rho)\rho^i$. Then

~~~math
 \begin{aligned}
  \mu_v&=\sum_{k\ge0}2^{-k-1}w_{v+2k},\\
  E_N(w)^2
     &=\sum_{v=j}^{j+1}\ \sum_{k\ge0}
                     p_{v+2k}(w_{v+2k}-\mu_v)^2 .
 \end{aligned}
~~~

To prove the formula, the limiting fraction of indices in layer $i$ is $p_i$, by counting odd $u\le\sqrt{X/2^i}$. The union of layers from $i=I$ is the dilation $2^I\mathcal S$, of limiting fraction $\rho^I$. Within a fixed layer the mean of a modular coefficient exists by periodicity in $u$. For a Serre–Stark basis term $\sum_l\psi(l)q^{t l^2}$ to contribute on that layer requires $t=2^v b^2$ with $b$ odd, $i\ge v$ and $i-v$ even. Its coefficient at $2^iu^2$ is then $2\mathbf1_{b\mid u}\psi(2^{(i-v)/2}u/b)$. On averaging over odd $u$, a nonprincipal primitive character gives zero. For odd conductor the odd arguments are equidistributed modulo the conductor. For even conductor the odd arguments cover all units equally and the other arguments have character zero. A principal primitive character gives $2/b$. Since $4t\mid N$, all such $v$ satisfy $v\le j+1$. Thus the layer means are constant on each of the two tails beginning at $j,j+1$. The coefficients of each fixed modular form are bounded, so passing from finitely many layers to all layers preserves their mean square.

Jensen's inequality on each layer now bounds the squared error below by that of the best constants on the two tails. The minimizing constants are their weighted means $\mu_v$, since $\rho^2=1/2$. Use $w_i$ unchanged for $i<j$ and the two minimizing constants thereafter. The finite unary theta combination above realizes these weights at level $N$ with no variation within a layer. This proves the formula and attainment. Equivalently one may take the Abel mean with weights $e^{-m/X}$ on $\mathcal S$, divided by their sum. Partial summation gives the same limit from $\#(\mathcal S\cap[1,X])\sim (1+1/\sqrt2)\sqrt X$ and the existence of the ordinary mean.

For the full scores $a_j=(64\cdot2^j)^{-1}\ln G_{64\cdot2^j}$ define

~~~math
      R_j=\frac{2^{j/4}E_{8\cdot 2^j}(a)}{a_j},\qquad
      h=\inf_P\ln M(P).
~~~

There are absolute two-sided bounds, allowing infinity on either side,

~~~math
 \frac{1}{C_1}\ln\frac{a_0}{h}
       \ \le\ \sum_{j\ge0}R_j\
       \le\ \frac{\sqrt\rho}{1-\sqrt\rho}\ln\frac{a_0}{h},
       \qquad C_1=\frac{4\ln4}{3}\sqrt{8(1+\rho)} .
~~~

In particular the gap is positive precisely when the normalized errors are summable. A proof that their sum is at most $A$ would give $h\ge a_0 e^{-C_1 A}$. Both statements concern the unthresholded minimum.

Indeed put $\delta_j=(a_j-a_{j+1})/a_j$. After dividing the squared error by the tail mass $\rho^j$, the parity class beginning at $j$ has weight $1/(1+\rho)$. Its conditional variance contains the pair of entries $a_j,a_{j+2}$ with product weight $(1/2)(1/4)$. Hence $R_j\ge\delta_j/\sqrt{8(1+\rho)}$. A winner of degree $d$ at $2m$, with $H=\ln M(P)$, gives $\ln G_m\le 2d\ln2+mH\le2\ln G_{2m}$ by the score bounds above. Consequently $a_{j+1}\ge a_j/4$ and $-\ln(1-\delta_j)\le(4\ln4/3)\delta_j$. Summing and telescoping proves the left inequality.

For the other direction, take both parity constants to be $a_j$. Under the conditional tail law let $V$ count the number of layers after $j$, so $\Pr(V\ge i+1)=\rho^{i+1}$. The triangle inequality in $L^2$ applied to the telescoping difference $a_j-a_{j+V}$ gives

~~~math
            R_j\le\sum_{i\ge0}\rho^{(i+1)/2}\delta_{j+i},
~~~

using $a_{j+i}\le a_j$. Sum over $j$ and use $\sum_i\delta_i\le\ln(a_0/h)$. This proves the other inequality. Simply having small errors at high level gives no tail bound of this type. For example the unconditional estimate $E_{8\cdot2^j}(a)\le 2^{-j/4}a_j$ already follows by taking both tail constants zero. Summability for the unrestricted scores remains open.

The existing arithmetic lower bound $a_J\gg(\ln J/J)^3$ gives a quantitative estimate even when the gap is unknown. For $J\ge3$ and $\gamma=\sqrt\rho$,

~~~math
     \sum_{j=0}^{J-1}R_j
        \le \frac{\gamma}{1-\gamma}\ln\frac{a_0}{a_J}
                 +\frac{\gamma^2}{(1-\gamma)^2}
        =O(\ln J).
~~~

In the convolution bound, terms with $j+i<J$ sum to at most the first term displayed. In the other terms use $\delta_{j+i}\le1$ and sum the two geometric series. Uniform boundedness of these partial sums would prove the gap. [Degree-height estimate for the actual scores](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity)

The decrease in squared distance between two consecutive levels also gives an exact series for $h$. Write $E_j^*=E_{8\cdot2^j}(a)$ and define

~~~math
 D_j=\sqrt{\frac{(E_j^*)^2-(E_{j+1}^*)^2}{2p_j}} .
~~~

At the next level, layer $j$ can be fitted exactly. In its parity class the old mean is $\mu_j=(a_j+\mu_{j+2})/2$. Splitting off layer $j$ decreases the weighted variance by $2p_j(\mu_j-\mu_{j+2})^2$ because the singleton and the remaining tail have equal mass $p_j$. Monotonicity gives $D_j=\mu_j-\mu_{j+2}\ge0$. Since $\mu_j\to h$ and $a_0=\mu_0+D_0$, telescoping gives

~~~math
                     h=a_0-2D_0-\sum_{k\ge1}D_{2k}.
~~~

The terms are nonnegative. The arithmetic problem is to prove that the total subtracted is strictly smaller than the known $a_0$.

## Counting coefficients through two square radii

Write $S(n)=\sum_{1\le l\le n}[q^l]b$ and $Z(n)=S(4n)-2S(n)$. Under persistence $Z(n)\ge0$ at every integer $n$. At every finite first drop, the natural density of integers $n$ with $Z(n)<0$ is exactly $5/16$, independently of $J$. Equivalently the count in $(n,4n]$ falls short of the count through $n$ on this fraction of cutoffs. The two distributions are

| Value of $Z(n)$ | $-2$ | $-1$ | $0$ | $1$ | $2$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Persistence | $0$ | $0$ | $1/4$ | $1/2$ | $1/4$ |
| Finite first drop | $1/16$ | $1/4$ | $3/8$ | $1/4$ | $1/16$ |

Indeed the persistent count at real $x\ge0$ is $A(x)=\lfloor\sqrt x\rfloor+\lfloor\sqrt{x/2}\rfloor$. At a finite drop the count becomes $A(x)-A(x/K)$. The identity $\lfloor2t\rfloor-2\lfloor t\rfloor=\lfloor2\{t\}\rfloor$ reads one binary digit. Put $t=\sqrt n$ and $v=t/\sqrt2$. In the persistent case $Z(n)$ is the sum of the first fractional binary digit of $t$ and of $v$. In the finite case subtract the corresponding digits of $t/2^{\lceil J/2\rceil}$ and $v/2^{\lfloor J/2\rfloor}$, interchanging their order if $J$ is odd. All four digits are distinct coordinate bits since $J\ge3$.

For any fixed positive integer $D$, $(\sqrt n/D,\sqrt{n/2}/D)$ is equidistributed modulo one in the unit square. For each nonzero integer frequency pair its exponential sum has phase $b\sqrt n$ with fixed real $b\ne0$, by irrationality of $\sqrt2$. Comparing the sum through $X$ to the integral costs $O_b(\sqrt X)$ by integration of the absolute derivative. Substitution $u=\sqrt x$ and integration by parts give the same bound for the integral. Weyl's criterion proves the assertion. Taking $D$ a sufficiently large fixed power of two makes the indicated coordinate bits independent fair bits in the limiting distribution. One sum of two fair bits and the difference of two independent such sums give the table.

The first failing comparison also has a deterministic location. It cannot precede $K/4$. When $K\ge256$ some integer square in $[K/4,K/4+3\sqrt K+9]$ fails. Start with $m=\lceil\sqrt K/2\rceil$. At least one of $m,m+1,m+2$, say $l$, has $\{l/\sqrt2\}<1/2$. While the fractional part is at least $1/2$, each step subtracts $1-1/\sqrt2>1/4$. Now $n=l^2$ lies in $[K/4,K/2)$ because $(\sqrt K/2+3)^2<K/2$ for $K\ge256$. Thus $A(4n)-2A(n)=0$, $A(n/K)=0$, and $A(4n/K)=1$. This gives $Z(n)=-1$.

The same density table applies to the bits $\mathbf1_{G_{64\cdot2^j}\ge b^{64\cdot2^j}}$ at the fixed threshold $b=2^{1/128}$. The bits form an initial run of ones by the doubling inequality, and the first three pass since $G_m\ge8$ for every $m$. This last bound uses degree at least two and the nonzero leading and constant coefficients. Thus an independent upper density strictly below $5/16$ for the negative comparisons at this one threshold would prove $M(P)\ge2^{1/128}$ for every nontorsion unit. The table computes the density in each alternative and leaves this strict inequality open.

For the full normalized scores, define $S_a$ and $Z_a$ by the same formulas with $b_a$ in place of $b$. Their limiting law also has an explicit expression. If $U_0,U_1,\ldots$ are independent fair bits, $Z_a(n)$ for uniformly sampled $1\le n\le X$ converges in distribution as $X\to\infty$ to
~~~math
          a_0 U_0+a_1 U_1-\sum_{j\ge0}(a_j-a_{j+2})U_{j+2}.
~~~
Its mean is $h$. Its support has endpoints $2h-a_0-a_1$ and $a_0+a_1$, and the distribution is symmetric about $h$. In particular the mean of $S_a(4n)-2S_a(n)$ converges to $h$ without subtracting any unknown leading term.

To verify the law put $\delta_s=a_{s-1}-a_s$ for $s\ge1$. Summing the telescoping expansion by square classes gives $S_a(x)=a_0 A(x)-\sum_{s\ge1}\delta_s A(x/2^s)$. The two digits contributed by each $s$ are those of $t/2^{\lceil s/2\rceil}$ and $v/2^{\lfloor s/2\rfloor}$. Collecting the repeated bits gives first the weights $a_0,a_1$, then the negative differences in the displayed law. The tail is uniformly bounded by a tail of $2\sum_s\delta_s$, so equidistribution for the finite digit sets passes to the whole law and to its mean. Complementing all bits proves symmetry. Each extremal sign choice on a finite prefix has positive probability, and the tail tends uniformly to zero, proving both endpoints.
