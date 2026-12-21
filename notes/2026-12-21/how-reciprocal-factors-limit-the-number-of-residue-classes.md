# How reciprocal factors limit the number of residue classes

## A bound for every choice of classes

Let $\alpha$ be a nontorsion algebraic unit and suppose $\beta=\alpha^q$ has the same degree, for an integer $q\ge2$. Set $H=\ln M(\alpha)$ and $s=qH=\ln M(\beta)$. Select any $m$ distinct residue classes $A$ modulo $q$. On any finite set of positions in these classes let $\Lambda$ consist of the integer relations on the powers of $\alpha$, with Euclidean covolumes in their spans. Write $\theta_0=1.324717957\ldots$ for the real root of $X^3-X-1$ and put

~~~math
      \lambda=\ln\theta_0,\qquad
      c_0=\frac12+\frac{\lambda}{\ln 2}=0.90568523\ldots .
~~~

**Theorem.** For all sufficiently large $m$, every nonzero sublattice $L\subseteq\Lambda$ satisfies

~~~math
       \boxed{\displaystyle
       \frac{\ln\det L}{\mathop{\mathrm{rank}}L}
            \ge\frac1m\min\{s,c_0\ln(m/100)\}.}                     \tag{1}
~~~

There is no restriction on $q/m$ or on the additive relations in $A$. This raises the [previous logarithmic bound](a-logarithmic-threshold-for-arbitrary-residue-classes.md#keeping-the-entropy-of-the-whole-word) for arbitrary classes, whose second term in the minimum after multiplication by $m$ was asymptotic to $\tfrac12\ln m$.

There is a stronger test. If $s\le\ln(m/100)$ and any such lattice has slope strictly below $s/m$, some $D\subseteq A$ with $|D|\ge m/12$ must satisfy

~~~math
 \boxed{\begin{aligned}
       |D+D|&\ll m^{\ln 3/(2\lambda)},
       \\ E(D)&\ll m^{2+\ln(3/2)/(2\lambda)} .
 \end{aligned}}                                                       \tag{2}
~~~

Here sums and the count $E$ of ordered equal pair sums are taken modulo $q$. Thus by Cauchy–Schwarz the number of sums lies between constant multiples of $m^{2-\ln(3/2)/(2\lambda)}$ and $m^{\ln 3/(2\lambda)}$. This excludes both small sumsets and sets with nearly all sums distinct in the larger range. The proof gives an explicit interval depending on $s$.

Take all $m$ selected classes at times $0\le j<N$, using positions $a+qj$ with $0\le a<q$. Let $Y_A$ be the number of distinct ordinary subset sums. As $m\to\infty$,

~~~math
         \ln Y_A\ \ge\ (1-o(1))N\min\{s,c_0\ln(m/100)\}.              \tag{3}
~~~

The bound holds also for the negative log collision probability. Indeed at the slope on the right of (1) the zero lattice minimizes the cost, and that slope tends uniformly to zero. Apply the [scalar Fourier estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) as in the earlier logarithmic bound.

If $s\le c_0\ln(m/100)$ and $d\ln(6qN)=o(Ns)$ for $d=\deg\alpha$, the full word has log support at most $Ns+d\ln(6qN)$ by [embedding boxes](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime). Thus **every** such selection retains $(1-o(1))$ of the full log support. These assertions transfer to a prime at which $\alpha$ reduces to $x$ and $Ns+d\ln(qN)<\ln p$, since this bounds the log absolute norm of a nonzero difference. In particular the transfer holds at bit length $qN$ under these small-error assumptions.

The main point of the proof is a restriction on a hypothetical violation. Many distinct powers would have to come from integer polynomials of identical absolute value on the entire unit circle. Their number is limited by the cost of distributing irreducible factors between a polynomial and its reversal.

## The determinant of a polynomial equation

We first prove the estimate on the integral of a vector norm that we will need. Fix a list of integer polynomials $U_1,\ldots,U_b$ with gcd one in $\mathbb Z[T]$, with maximum degree $D_0$. Define

~~~math
    U(z)=(U_i(z))_{i=1}^b,\qquad
    w=\int_0^1\ln\|U(e^{2\pi\mathrm i t})\|_2\,dt .
~~~

Consider any integer lattice $M_J$ of lists of polynomials $X_i$ of degrees below $J$ satisfying $\sum_i U_i X_i=0$ identically. Suppose its rank is $(b-1)J-O(1)$. We claim

~~~math
                        \ln\det M_J\ge Jw-O(1).                      \tag{4}
~~~

Here constants may depend on the fixed list and the bound on the rank error.

Write $A_J$ for the integer matrix of the polynomial map $\sum_i U_i X_i$ into the $J+D_0$ output coefficients. For all large $J$ there is an integer matrix $B_J$ with

~~~math
              A_J B_J=cI,\qquad \|B_J\|_{\rm op}=O(1)
~~~

for a fixed positive integer $c$. Indeed the gcd over $\mathbb Q[T]$ is one, both for the original list and for the list $T^{D_0} U_i(T^{-1})$. The latter list has no common zero at zero because some degree is $D_0$. Take fixed Bézout representations of a common positive integer after clearing denominators. For the first half of the output coordinates shift the original representation to the desired position. For the second half use the reversed representation and reverse the input words of length $J$. The support lengths and the absolute row and column sums are bounded independently of $J$, proving the norm estimate.

Consequently the index of $A_J\mathbb Z^{bJ}$ is $O(1)$. The cokernel is killed by $c$. For each prime dividing $c$, at least one polynomial stays nonzero modulo that prime by the integral gcd. Multiplication by it has rank $J$ over that field, so the prime part needs at most $D_0$ generators. This proves the index bound.

The full integer kernel has covolume $`\sqrt{\det(A_J A_J^*)}`$ divided by this index. This follows by extending an integer kernel basis to a unimodular basis and taking volumes of the projection onto the orthogonal complement of the kernel. The rows of $A_J$ at positions $D_0,\ldots,J-1$ are successive full shifts of the reversed list. On orthogonalizing, each residual has squared norm

~~~math
         \int_0^1 |R(e^{2\pi\mathrm i t})|^2
                           \|U(e^{2\pi\mathrm i t})\|_2^2\,dt
~~~

for a monic polynomial $R$. Jensen gives a lower bound $e^{2w}$. The remaining $2D_0$ rows cost at most a bounded loss in log volume since $`A_J^*`$ is bounded below by the right inverse estimate. Finally the columns of $cI-B_J A_J$ span the kernel over the reals and are bounded integer vectors, since $A_J$ also has uniformly bounded operator norm. Append $O(1)$ of them to a basis of $M_J$ to get full kernel rank. The resulting volume is at least the full kernel covolume and at most a bounded multiple of $\det M_J$, proving (4).

## From a cheap lattice to equal absolute values

Set $0<u\le\min(s,\ln(m/100))$, and suppose some relation lattice has slope strictly below $v=u/m$. Then $H<v$ by scalar Jensen at $\alpha$. In particular for large $m$ the unit $\alpha$ is conjugate to $\alpha^{-1}$ by [Smyth's nonreciprocal bound, equation (15)](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7). The same bound gives $\ln M(F)\ge\lambda$ for every primitive irreducible nonreciprocal integer polynomial other than $T$, up to sign. For nonmonic polynomials with leading coefficient of absolute value at least two this is immediate.

Use the [parallel class construction (4)–(5)](entropy-growth-of-the-valuation-vectors-of-a-sparse-pattern.md#finding-one-equation-on-many-rows) and its [specialization (6)](entropy-growth-of-the-valuation-vectors-of-a-sparse-pattern.md#how-a-pair-of-rows-specializes). In that construction use threshold $v=u/m$, so the strict cost bound per time is below $u\le s$. More explicitly, the minimizing span over $\mathbb Q(T)$ has rank $r>m/3$ by the coordinate projection bound $\tfrac12\ln(r+1)<vr$. On the used rows it has codimension one or two since each missing dimension costs at least $\tfrac12\ln(1/(2v))$ per time. No coordinate axis occurs by the strict cost bound below $s$. The number of sets of independent coordinates of size $r$ is below $e^{2u}\le m^2/10000$, forcing a parallel class in the normal matrix of size $b>m/6$ as in that construction. On those rows the restricted lattice has rank $(b-1)J-O(1)$ and log determinant at most $w'J$ with $w'<u$ along arbitrarily large $J$.

Clear denominators and divide out the common gcd in the resulting equation, obtaining a primitive list $U_a$, indexed by the $b$ rows. All entries are nonzero. By (4) and the specialization,

~~~math
        w=\int\ln\|U\|_2\le w'\lt u,\qquad
        U_a(\beta)/U_e(\beta)=\alpha^{a-e}.                          \tag{5}
~~~

In fact the reduced ratios specialize with numerator and denominator nonzero. Some entry is nonzero at $\beta$ by primitivity, hence all are nonzero. All integrals here use normalized circle measure.

Choose $D$ consisting of rows with $`\int |U_a|^2/\|U\|_2^2\le 2/b`$. Thus $|D|\ge b/2>m/12$. For any $a,e\in D$ the Laurent polynomial

~~~math
            U_a(T)U_a(1/T)-U_e(T)U_e(1/T)
~~~

vanishes at $\beta$ by (5) and the automorphism inverting $\alpha$. If nonzero its log measure is at least $s$. But on the circle its log measure is at most

~~~math
       2w+\ln\int\frac{|U_a|^2+|U_e|^2}{\|U\|_2^2}
                       \le 2w+\ln(4/b)\lt u\le s.
~~~

Here $4e^u<b$. Consequently all these polynomials have the **same absolute value at every point of the circle**. Their common log measure $W$ satisfies

~~~math
                W\le w-\tfrac12\ln |D|\lt u-\tfrac12\ln(m/12).          \tag{6}
~~~

We also recover all additive quadruples. For $a+e=f+g+qj$ with entries in $D$, the polynomial $U_a U_e-T^j U_f U_g$ vanishes at $\beta$. Its log measure if nonzero is at most $2W+\ln2<s$ by the common absolute value and (6), again impossible. Negative exponents here and above can be cleared by multiplying by a power of $T$.

## Counting choices of reciprocal factors

Remove powers of $T$ and normalize signs. By unique factorization and the equality of $U_a(T)U_a(1/T)$, all entries on $D$ have the same content and the same multiplicities of reciprocal factors. For each pair of distinct mutually reciprocal irreducibles the total multiplicity $l_i$ in an entry is fixed. An entry chooses a number $e_i(a)$ between zero and $l_i$ of copies of one member, with $l_i-e_i(a)$ copies of the other. Therefore

~~~math
     e(a)\in\prod_i\{0,\ldots,l_i\},\qquad
          R=\sum_i l_i\le W/\lambda.                                \tag{7}
~~~

Distinct residues give distinct vectors, since a ratio $\pm T^j$ would give $\alpha^{a-e}=\pm\beta^j$ and hence $a=e$ by nontorsion and the chosen representatives. It follows that

~~~math
        m/12<|D|\le\prod_i(1+l_i)\le2^R,\qquad
        u>c_0\ln(m/12).
~~~

This contradiction for $u=\min(s,c_0\ln(m/100))$ proves (1).

Two pair sums agree modulo $q$ if and only if the corresponding vector sums agree. The forward implication follows from the quadruple identity. In the reverse direction equal vectors of multiplicities for the products give a ratio $\pm T^j$, so specialization proves the congruence. In particular

~~~math
                  |D+D|\le\prod_i(2l_i+1)\le 3^R .                  \tag{8}
~~~

## Two bounds for the additive energy

Here is a more precise version of (2). For every $u$ as above for which a slope below $u/m$ occurs, we have

~~~math
       \boxed{\displaystyle
          |D|^4\,2^{-3R/2}\le E(D)\le |D|^2 (3/2)^R,\qquad
              R<\frac{u-\tfrac12\ln(m/12)}{\lambda}.}              \tag{9}
~~~

For the lower bound take two independent uniform vectors in the image of $D$. In a coordinate with $l_i=1$ the entropy of their sum is at most $\tfrac32\ln 2$. Indeed the distribution is binomial with parameters $2,p$, with entropy $2h_2(p)-2p(1-p)\ln 2$ for binary entropy $h_2$ in nats. This is concave and symmetric. For $l_i\ge2$ simply use $\ln(2l_i+1)\le\tfrac32 l_i\ln 2$. Subadditivity of entropy gives the desired upper bound on the entropy of the sum. Its collision probability $E(D)/|D|^4$ is at least the exponential of minus this entropy, proving the first inequality.

For the upper bound, if a trigonometric polynomial $f$ has frequencies in $0,\ldots,l$, then with normalized circle measure

~~~math
                 \int |f|^4\le (3/2)^l\left(\int |f|^2\right)^2.     \tag{10}
~~~

For $l\ge4$ use Cauchy–Schwarz to bound the supremum squared by $(l+1)\int|f|^2$ and $l+1\le(3/2)^l$. For the other cases we can take a nonnegative real coefficient vector $a$ of Euclidean norm one, by expanding the fourth moment. Its fourth moment is $1+2\sum_{j=1}^l r_j^2$ with $r_j=\sum_i a_i a_{i+j}$ using zero extension.

We may maximize with a symmetric vector. Indeed if $a$ maximizes, take the real symmetric Toeplitz matrix $B_{ij}=r_{|i-j|}$ with $r_0=1$. Its quadratic form at any unit real vector $v$ is the integral of $|f_a|^2|f_v|^2$ with the corresponding polynomials. By Cauchy–Schwarz it is at most the maximum fourth moment, attained at $a$. Reversal commutes with $B$, so the normalized sum of $a$ and its reversal still attains this bound and hence maximizes the fourth moment.

* For $l=1$ the moment is $3/2$ at the symmetric vector.
* For $l=2$ take $(a,b,a)$ and $t=a^2$. The moment is $1+8t-14t^2\le15/7<9/4$.
* For $l=3$ take $(a,b,b,a)$ with $a^2+b^2=1/2$. Then $r_1=2ab+b^2\le(1+\sqrt5)/4$ by the largest eigenvalue of the quadratic form, $r_2=2ab\le1/2$ and $r_3=a^2\le1/2$. These bounds give a moment below $27/8$.

To iterate (10), apply it in one variable to the polynomial with the remaining variables fixed. The square of the sum of the squared absolute values of its coefficient functions integrates to at most the square of the sum of their squared $L^4$ norms by the triangle inequality in $L^2$. Induction on the remaining variables and Parseval now give (10) on the product box with $R$ in place of $l$. Use coefficients one on the image of $D$ and zero elsewhere. The fourth moment counts precisely $E(D)$, proving (9). Equations (8) and (9) at $u=s$ yield (2).

These estimates still allow an intermediate range of additive energies. Even the floor $s/m$ can tend to zero, so the uniform exponential bound for ordinary sums remains open.
