# The least modular level of the signed-cycle theta series

Fix the monic minimal polynomial $P$ of a nontorsion reciprocal algebraic unit $\alpha$. Assume that no two distinct conjugates have root-of-unity quotient. This holds for every Salem number, by sending one conjugate to the unique expanding one, and for the reciprocal power-stable candidates in the score reduction. Write $H=\log M(P)$ and $d=\deg P$. Let $m$ run through powers of two, $\zeta=e^{\pi i/m}$, $O=\mathbb Z[\zeta]$, and $I=P(\zeta)O$. Give $O$ the Euclidean structure in the power basis $1,\zeta,\ldots,\zeta^{m-1}$. Write
~~~math
 N=[O:I]=|\operatorname{Res}(P,T^m+1)|,\qquad
 F_m=N\Theta_I-\Theta_O,\qquad
 \Theta_J(z)=\sum_{a\in J}e^{2\pi i z\|a\|^2}.
~~~
The form $F_m$ is the opposite-cusp transform of the signed-cycle dual theta difference. Define $L_m$ as the least level on $\Gamma_0$ of $F_m$ with any Dirichlet nebentypus, taking level one for the zero form. Then
~~~math
 \log L_m=mH+o_P(m),\qquad
 \sum_{\substack{\ell\mid L_m\\\ell\equiv\pm1\bmod{2m}}}
           v_\ell(L_m)\log\ell=mH+o_P(m).                                \tag{1}
~~~
The sum runs over rational primes. The least common level supporting all the forms at dyadic widths from 8 through $m$ has logarithm $2mH+o_P(m)$. The least common multiple of the individual levels has the same asymptotic. Thus a positive sharp exponential rate resides in the *least* scalar modular levels for every fixed input. Proving an absolute positive lower bound on these rates as $P$ varies remains open. [Signed-cycle theta and its opposite cusp](the-rank-of-short-phase-readings-and-ordinary-subset-sums.md#a-holomorphic-theta-coefficient-at-the-exact-dyadic-score-width) · [Admissible polynomial reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Exact primitive level from the cusp at zero

Let $A$ be the exponent of the odd-primary part of the finite additive group $O/I$, taking $A=1$ for the trivial group. At $m\ge8$ and $d\le m/4$, reciprocity alone gives the exact level of $\Theta_I$ as $4A^2$. The same is true for $F_m$ when $N>2$. In our nontorsion irreducible reciprocal setting $d$ is even and $P(T)=T^{d/2}Q(T+T^{-1})$ for a monic $Q\in\mathbb Z[T]$, by expressing each $T^j+T^{-j}$ in terms of $T+T^{-1}$. The norm $N$ is the square of the absolute norm of $Q(\zeta+\zeta^{-1})$ from the maximal real subfield. Thus $N=2$ cannot occur, and $N=1$ gives $F_m=0$.

The pairing on $O$ is $(a,b)=m^{-1}\operatorname{Tr}(a\bar b)$ by orthogonality of the powers of $\zeta$. Thus the Euclidean dual of $O$ is $O$ and that of $I$ is $\Lambda=\overline{P(\zeta)}^{-1}O$. For the even lattice with quadratic form $\|a\|^2$ the bilinear dual is $\Lambda/2$. Its lattice level is the least $h$ such that $h\|a\|^2/4$ is integral for every $a\in\Lambda$. At this level the even-rank theta series has weight $m/2$ with Dirichlet character given by the quadratic discriminant. At a common level divisible by four, $\Theta_I$ and $\Theta_O$ have the same character: their Gram determinants differ by the square $N^2$. The determinants $2^m$ and $2^mN^2$ are squares and the weight $m/2$ is even, so both quadratic characters are trivial on every denominator coprime to $2N$. The odd primes dividing $N$ divide $A$, and $4A^2$ contains all primes dividing $2N$. [Integral theta series and its level, Fact 10.9](https://www.math.uni-hamburg.de/personen/charlton/teaching/primes_17/primes.pdf#page=79)

The cusp at zero detects the precise denominators. Under $z\mapsto-1/z$ and the weight slash, Poisson summation gives a fixed common nonzero scalar times $N^{-1}\Theta_\Lambda(z/4)$ for $\Theta_I$ and times $(\Theta_\Lambda-\Theta_O)(z/4)$ for $F_m$. If a form has level $h$, this transformed series has period $h$ since the conjugate of translation by $h$ belongs to $\Gamma_0(h)$ with lower right entry one. Its Fourier exponents therefore belong to $h^{-1}\mathbb Z$. All relevant coefficients here are positive: for the difference one just tests vectors in $\Lambda\setminus O$.

At an odd $\ell$ the denominator condition on squared norms is equivalent by polarization to integrality of $h(\Lambda,\Lambda)$ over $\mathbb Z_\ell$. Indeed integer vectors suffice to test a rational quadratic form, and extending to the local lattice follows by continuity. The self-duality of $O$ gives the condition $h\in I\bar I$ locally: products of the two principal ideal generators times arbitrary elements of $O$ span their product ideal, and the normalized trace dual of $O$ is $O$. Now $\bar I=I$ because reciprocity changes its generator by a power of $\zeta$. Odd primes are unramified in the $2m$th cyclotomic field. Hence the required valuation of $h$ is $2\max_{\mathfrak l\mid\ell}v_{\mathfrak l}(I)=2v_\ell(A)$. Any odd denominator in a squared norm is witnessed outside $O$, so it is also forced for $F_m$.

Put $s=\operatorname{ord}_{T+1}(P\bmod2)\le d$. At the unique prime above two use uniformizer $\zeta-1$ with $v(2)=m$. In the expansion $P(1+X)$ the first odd coefficient occurs at degree $s<m$, so $v(P(\zeta))=s$ by the unique lowest valuation. Thus $v_2(N)=s$ and the local quotient is killed by two. For $s>0$ the classes in the local dual modulo $O\otimes\mathbb Z_2$ correspond to the binary coefficient vectors of $(T+1)^{m-s}$ times the ring $\mathbb F_2[T]/(T+1)^m$, by reducing twice the dual modulo two. If $t=2^{\lfloor\log_2s\rfloor}$, every such word has period $2t$, because $(T+1)^{2t}=T^{2t}+1$ annihilates it. On one period the pattern is divisible by $(T+1)^{2t-s}$: factor out $1+T^{2t}+\cdots+T^{m-2t}=(T+1)^{m-2t}$. In particular its weight on that period is even. When $s=t$ all words already have period $t$. For $s\le m/4$, each word consequently has weight divisible by four: if $t<m/4$ there are at least four periods of length $2t$, and if $t=m/4$ use the shorter period $t$. Since odd squares are one modulo four, every dual vector has squared norm integral at two. This holds also for $s=0$ by self-duality of the local integral power basis. The unit basis vector in $\Lambda$ has squared norm one, forcing the factor four in the level of $\Theta_I$.

In fact the shortest representative of a nontrivial class of exact $2$-power order in $\Lambda/O$ has squared norm $m/(4t)$ when $s>0$. The global classes of $2$-power order are exactly the half-integral vectors with twice their coefficient vector belonging modulo two to the code just described. This follows also by writing $I=P(U)\mathbb Z^m$ in the signed cyclic shift basis and taking the kernel of its transpose modulo two. The even weight per period gives a lower bound of $m/t$ on any nonzero weight. The word $1+T^t+\cdots+T^{m-t}=(T+1)^{m-t}$ attains it. Choosing entries zero or one half proves the norm formula.

If $A>1$, a nontrivial odd-order class has a representative integral at two. Adding one basis vector changes its squared norm by an odd $2$-adic integer, so the difference theta also has an exponent with denominator divisible by four. For $A=1$, $s\ge2$, the minimum-weight half-integral vector just constructed has a zero coordinate. Adding the corresponding basis vector gives the same conclusion. This proves the level formula for $N>2$.

## Recovering the exponential rate

Fix the normal closure $K$ of $P$. For all large dyadic $m$ every odd prime dividing $N$ avoids any prescribed finite set: in the residue field at an active root the root has order exactly $2m$, and every fixed residue field has bounded size. Two contributes only $s\log2$. We may therefore discard primes dividing the discriminant of $P$ or ramifying in $K$. The two presentations
~~~math
   O/I\ \simeq\ \mathbb Z[T]/(P,T^m+1)
       \ \simeq\ \mathbb Z[\alpha]/(1+\alpha^m)
~~~
show what happens after unramified splitting at any remaining $\ell$. Fix a prime $\mathfrak q\mid\ell$ of $K$, and take one $\beta_i$ in each inverse pair of roots of $P$. Put $v_i=v_{\mathfrak q}(1+\beta_i^m)$, normalizing $v_{\mathfrak q}(\ell)=1$. Factoring into distinct local linear factors after scalar extension gives
~~~math
          v_\ell(N)=2\sum_i v_i,\qquad v_\ell(A)=\max_i v_i .
~~~
The latter equality follows also because scalar extension to the unramified local integers detects the additive annihilator.

The representatives of the inverse pairs are pairwise multiplicatively independent. A dependence modulo torsion equates the positive absolute Weil heights of suitable powers. Since the two roots are conjugate the absolute exponents must agree, forcing a forbidden root-of-unity quotient with one root or its inverse. The number-field gcd theorem for $S$-units gives for $i\ne j$
~~~math
    \sum_{\mathfrak q}\min\{v_{\mathfrak q}(1+\beta_i^m),
                           v_{\mathfrak q}(1+\beta_j^m)\}
                       \log |O_K/\mathfrak q|=o_P(m).                    \tag{2}
~~~
Here the valuations are integral. Bound each summand by the corresponding one for $1-\beta_i^{2m}$ and $1-\beta_j^{2m}$. Apply Proposition 2 of Corvaja and Zannier in the group of pairs of powers, with only the archimedean places excluded. An exceptional translate of a proper subtorus contains at most one pair in this sequence, since two occurrences would give a multiplicative dependence between the representatives. The same proof works with fixed, possibly different positive integer multiples of $m$ in the two exponents. [Corvaja and Zannier, Proposition 2](https://arxiv.org/pdf/math/0311030#page=7) · [Local minima for inverse pairs](../../research/lehmer-mahler-measure/common-divisors-of-two-power-order-indices.md#galois-conjugates-and-local-minima)

At each $\ell$, $\sum_i v_i-\max_i v_i\le\sum_{i<j}\min(v_i,v_j)$. Summing (2) therefore gives $\log N-2\log A=o_P(m)$, absorbing the bounded $2$-part. For each conjugate $\beta$, Stewart’s Lemma 3 gives $\log|\beta^k-1|=k\log^+|\beta|+O_P(\log(2k))$. Subtract the formulas at $2m$ and $m$ and sum over all conjugates. This gives $\log N=mH+O_P(\log m)$, so eventually $N>2$. This proves the first limit. [Stewart, *Exceptional units and cyclic resultants*, Lemma 3](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/aa155-4-05.pdf#page=5)

If $\ell\not\equiv\pm1\pmod{2m}$, Frobenius at $\mathfrak q$ sends a root with maximal positive valuation to one in a distinct inverse pair. Otherwise its residue of order $2m$ would be equal to its own $\ell$th power or the inverse of that power. Frobenius preserves the valuation, so even $\max_i v_i$ is bounded by the sum of pairwise minima at these primes. Equation (2) proves the second assertion of (1). One may also keep only primes exceeding $m\exp(c_P\ln m/\ln\ln m)$ for a sufficiently small $c_P>0$, since $N$ divides $|N_{\mathbb Q(\alpha)/\mathbb Q}(1-\alpha^{2m})|$, whose total logarithmic mass below this size is $o_P(m)$. [Large rational primes in each period norm](../../research/lehmer-mahler-measure/large-rational-primes-in-every-period-norm-of-an-algebraic-unit.md)

For fixed $k\ge1$, the odd primes contributing to $\gcd(L_m,L_{m/2^k})$ cannot use the same inverse pair at a fixed $\mathfrak q$: its residue would have two different exact orders. Bound the minimum of the two maxima by the sum over distinct pairs of the two-exponent version of (2). This gives $\log\gcd(L_m,L_{m/2^k})=o_{P,k}(m)$. For fixed $J$ the logarithm of the least common multiple over the last $J$ widths is consequently $mH\sum_{j<J}2^{-j}+o_{P,J}(m)$, by the elementary product bound with pairwise gcds. For earlier widths the upper bound $\log L_a\le aH+O_P(1)$ holds for all sufficiently large dyadic $a$, by $2\log A\le\log N\le aH+d\log2$. For all sufficiently large widths the cusp-period lower bound shows that every possible level is divisible by $L_a$, and the form is modular at every multiple of $L_a$. For each of the finitely many small widths $a\ge8$, choose once a multiple of four and of the respective lattice level and $2N$, so the two theta series have the same character there. These finitely many levels affect the logarithm of a common level by at most a fixed constant. Taking $J\to\infty$ proves the common-level limit.

## An individual level bound for the actual score

Write $P^{[m]}(Y)=\prod_{P(\beta)=0}(Y-\beta^m)$, $S_m(P)=2^d\|P^{[m]}\|_1$, and $s=v_2(N)$. At $d\le m/4$, $m\ge8$ and $N>1$, the following inequalities hold without asymptotics:
~~~math
     2^{s-2}L_m\mid N,\qquad
     S_m(P)\ \ge\ 2^{d+s-2}L_m,\qquad
     M(P)^m\ \ge\ 2^{s-d-2}L_m .                                       \tag{3}
~~~
The first expression means $2^s(L_m/4)$ divides $N$. Put $u=\zeta+\zeta^{-1}$ and $O^+=\mathbb Z[u]$. The relation $\zeta^2=u\zeta-1$ gives $O=O^+\oplus\zeta O^+$, the directness following from $\zeta\notin\mathbb Q(u)$. As $I=Q(u)O$, the quotient $O/I$ is the direct sum of two copies of $O^+/Q(u)O^+$. Each odd-primary summand has exponent $A$, so its order is a multiple of $A$. Hence $A^2\mid N/2^s$. Now $N=|P^{[m]}(-1)|\le\|P^{[m]}\|_1$ and $N\le2^dM(P)^m$, proving (3).

For example, if $W_m$ is the exact score of the degree-ten benchmark and $2^{d+s-2}L_m\ge W_m$, the candidate cannot achieve a strict first drop. Equality still allows a tie. The same exclusion already follows from the simpler measure threshold $2^{d+s-2}L_m\ge2^{20}M(P_0)^m$, since $W_m\le2^{20}M(P_0)^m$. The first criterion uses an actual modular level and an integer benchmark at the same width. [Dyadic scores and the benchmark polynomial](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation)

There is an effective degree range in which the level exceeds $4m^2$. Under the same width and degree conditions, if $L_m\le4m^2$, then for every $\epsilon>0$
~~~math
      2m<C_{\epsilon}d^{\,3+(\log2+\epsilon)/\log\log(d+2)}.
~~~
Moreover, for a given $P$ there are at most $d$ dyadic widths with $L_m\le4m^2$ above $C d(\log(d+1))^4/(\log\log(d+2))^3$. This includes the zero form. To see this, the presentation by $\mathbb Z[\alpha]$ above gives $O/I$ at most $d$ additive generators. Its $2$-primary subgroup is killed by two, so $N\le(2A)^d$. If $F_m=0$ then $N=1$ from its constant term. Otherwise the exact level formula gives $A\le m$. As $T^m+1=\Phi_{2m}(T)$, both bounds now follow from Stewart’s criteria for $|N_{\mathbb Q(\alpha)/\mathbb Q}\Phi_{2m}(\alpha)|\le(2m)^d$, taking one distinct prime factor in his Lemma 5. The constants there are effectively computable. This produces polynomial level growth uniformly beyond an explicit degree scale. The finite benchmark exclusion above can require exponentially large levels. [Stewart, Theorem 1 and Lemma 5](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/aa155-4-05.pdf#page=2)

## Which odd primes the minimizing levels can use

There is also an arithmetic constraint uniform in $P$. If $\ell$ is an odd divisor of $N$, let $f=\operatorname{ord}_{2m}(\ell)$. A residue root of $P$ of exact order $2m$ has degree $f$ over $\mathbb F_\ell$. Consequently $d\ge f$ and $\ell^f\mid N$, since an irreducible factor of degree $f$ of $T^m+1$ occurs at $\ell$. For reciprocal $P$, unless $\ell\equiv-1\pmod{2m}$ its inverse lies in a different Frobenius orbit, so $d\ge2f$. Indeed an odd power of an odd residue can equal $-1$ modulo $2m$ only for the residue $-1$ itself, since its order is a power of two. An even power cannot equal $-1$ modulo four. For $m\ge2$ put $w=\max(v_2(\ell-1),v_2(\ell+1))$. The order formula for odd residues modulo powers of two gives $m/f\le2^{w-1}$: for even $f$, $v_2(\ell^f-1)=w+v_2(f)$, and for $f=1$ use $2m\mid\ell-1$. Writing $g=m^{-1}\log(2^d\|P^{[m]}\|_1)$ gives the joint restriction
~~~math
             2^w\ \ge\ 2\max\{m/d,(\ln\ell)/g\}.                        \tag{4}
~~~
In particular for a true dyadic minimizing tail the union of its odd theta-level primes has reciprocal sum tending to zero as the starting width tends to infinity, even if the benchmark persists. To prove this, the benchmark supplies an absolute upper bound $g\le C$, while $d/m\to0$ uniformly for all minimizers. Thus no fixed odd prime survives arbitrarily late. On $[X,2X]$ condition (4) forces $\ell$ into the two classes $\pm1$ modulo the power of two $2^{\lceil\log_2(2\ln X/C)\rceil}$. The Brun–Titchmarsh inequality gives $O_C(X/(\ln X)^2)$ eligible primes in the interval, so the union of these possible primes over all dyads has convergent reciprocal sum. Dominated convergence now proves the tail assertion. For all potential winners the odd level primes are among those dividing $N$ even when reciprocity is not assumed, by the lattice level bound. [Minimizer degrees and scores](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Brun–Titchmarsh theorem](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

Thus the positive exponential rate in (1) is compatible with vanishing reciprocal mass in the varying-width tail. Uniform height bounds cannot follow by requiring a positive reciprocal mass there. The estimate (2) is pointwise in the algebraic source, which leaves the unrestricted infimum open.
