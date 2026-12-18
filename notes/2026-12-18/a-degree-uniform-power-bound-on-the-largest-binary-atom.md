# A degree-uniform power bound on the largest binary atom

Let $\alpha$ be a nontorsion algebraic unit of degree $d$. Write

~~~math
        A_N(\alpha)=-\ln\max_y\Pr\left(\sum_{i=0}^{N-1}B_i\alpha^i=y\right),
             \qquad R=N/d ,
~~~

where the bits are independent and fair.

**Theorem.** For absolute $c>0$ and $R_0$, whenever $R\ge R_0$,

~~~math
                   A_N(\alpha)\ge c d\,
                         \frac{R^{1/11}}{(\ln R)^{4/11}} .               \tag{1}
~~~

There is no further condition on $d$. The exponent $4/11$ in the logarithmic factor comes from keeping track of the total degree of the auxiliary polynomials.

The [earlier power bound (1)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md) gives the larger power $1/5$ when $\ln(2d)\le2R^{2/5}$. Its proof chooses many primes $q$ for which $\alpha^q$ retains the degree of $\alpha$. Here we use every prime in the selected interval. A drop by a factor $e_q$ gives $e_q$ independent sums in the original word. For the larger drops we also use $\alpha^{q^2}$ and substitute $X^q$ into its auxiliary polynomial. This recovers the full modular divisibility needed for those primes.

**Curvature consequence.** In the [first-bit experiment](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#a-finite-experiment), put $b_n=S_n/n$ and $C_n=S_n-nI_n$. At any sequence of widths with $b_n\to0$, for every minimizing unit of degree $d$ realizing the chosen partition,

~~~math
       C_n\gg \frac{d\,b_n^{-1/10}}{(\ln(1/b_n))^{2/5}},
       \qquad
       d\ll n b_n^{11/10}(\ln(1/b_n))^{2/5}.                            \tag{2}
~~~

We also give an application at each prime below. These are lower bounds for entropy and curvature. The upper bound on curvature in the sufficient Tauberian test remains open.

## A degree drop at an odd prime

First remove pure compositions. If the monic minimal polynomial of $\alpha$ is $P_0(X^a)$ with $a$ maximal, then $\beta=\alpha^a$ has irreducible polynomial $P_0$ and degree $d/a$. The powers $1,\alpha,\ldots,\alpha^{a-1}$ are independent over $\mathbb Q(\beta)$. The residue classes modulo $a$ therefore give independent sums in independent coefficient directions. Shortening every class to the shortest size gives

~~~math
                   A_N(\alpha)\ge a A_{\lfloor N/a\rfloor}(\beta).
~~~

The new ratio of width to degree lies in $[R-1,R]$, so it suffices to prove (1) for units whose minimal polynomial is not a polynomial in $X^a$ for any $a>1$. Assume this from now on, and denote the monic minimal polynomial of $\alpha^j$ by $P_j$, with $P=P_1$.

For every odd prime $q$ put $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. We have

~~~math
        1\le e_q\lt q,\qquad
        e_q>1\quad\Longrightarrow\quad
                 \mathbb Q(\alpha^{q^2})=\mathbb Q(\alpha^q).           \tag{3}
~~~

Indeed $e_q\le q$ and equality would force $P(X)=P_q(X^q)$ by the degrees and common root. In particular the conjugates of $\alpha$ cannot contain all $q$ roots of $X^q-\alpha^q$.

To prove the implication, take a finite Galois extension of $\mathbb Q$ containing $\alpha$ and a primitive root of unity $\zeta$ of order $q^2$. The subgroup fixing $\alpha^{q^2}$ acts on the roots $\alpha\zeta^j$ by affine maps

~~~math
                        j\longmapsto uj+v\bmod q^2 .
~~~

In its image the homomorphism to the multiplier $u$ is injective. A nontrivial translation would supply every index divisible by $q$ in the orbit of zero, contradicting $e_q<q$. The image is therefore abelian. Its elements with $v\equiv0\bmod q$ come from the subgroup fixing $\alpha^q$, whose orbit of zero has size $e_q$.

Suppose some map has $v$ prime to $q$. If $u\equiv1\bmod q$, its $q$-fold iterate is a nontrivial translation. In fact $u^q\equiv1\bmod q^2$ and $\sum_{i=0}^{q-1}u^i\equiv q\bmod q^2$ since $q$ is odd. Otherwise the map has a unique fixed point $z=v/(1-u)$ modulo $q^2$, prime to $q$. By commutativity all maps fix $z$. Those with $v'\equiv0\bmod q$ satisfy $v'=(1-u')z$, so $u'\equiv1\bmod q$. Any nonidentity such map has $u'=1+qh$ with $q\nmid h$, and its iterates take zero to $-j q h z\bmod q^2$ for $0\le j<q$. Again this would give all $q$ roots over $\alpha^q$. Thus the subgroup fixing $\alpha^q$ acts trivially on zero, implying $e_q=1$. We have shown that when $e_q>1$ every map has $v\equiv0\bmod q$. The two fixing subgroups coincide, which proves (3).

## A common determinant comparison

We recall the inputs from [the finite-width determinant argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md). Write $T_D(k)$ for the covolume of the first $k$ consecutive shifts of a nonzero integer polynomial $D$ in coefficient space, with $T_D(0)=1$. It is nondecreasing in $k$ because a new shift has a nonzero integer in a new highest position.

* The [finite Toeplitz inequality (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) gives

~~~math
               \ln T_{D^m}(k)\le m^2\big(\ln T_D(k)+\deg D/2\big).       \tag{4}
~~~

* Apply [the extraction lemma (9)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#extracting-an-auxiliary-multiple-from-a-binary-fiber) at stride one to a unit $\theta$ of degree $d'$ at width $N'$. Put $R'=N'/d'$ and $E'=A_{N'}(\theta)$. When $R'\to\infty$, $2w\le N'$ and $E'=o(w)$, it supplies a primitive integer polynomial $D$ divisible by the minimal polynomial of $\theta$, with

~~~math
                       \deg D\ll E',\qquad \ln T_D(w)\ll E'\ln R'.      \tag{5}
~~~

For use at one common width $W$, suppose $G_1$ and the polynomials $B_q$ are primitive integral. Put

~~~math
                 A=G_1^m,\qquad B=\mathop{\mathrm{lcm}}_q B_q,\qquad
                 J=\gcd(A,B)
~~~

using primitive representatives. Assume $\deg A+\deg B<W$. If monic $F,G$ divide $A/J,B/J$ respectively, then

~~~math
       \ln|\mathrm{Res}(F,G)|
          \le m^2\big(\ln T_{G_1}(W)+\deg G_1/2\big)
                               +\sum_q\ln T_{B_q}(W).                  \tag{6}
~~~

Indeed, for a primitive $D$ the lattice $\mathcal L_D$ of its integer multiples of degree below $W$ has determinant $T_D(W-\deg D)$. Intersections correspond to least common multiples. The product of two lattice determinants bounds the product of the intersection and sum determinants above, by projection off the common span. Thus $\det\mathcal L_B\le\prod_q\det\mathcal L_{B_q}$. Also $\mathcal L_A+\mathcal L_B$ has full rank in $\mathcal L_J$ by the degree hypothesis. Dividing by $J$ and reducing modulo $(F,G)$ maps $\mathcal L_J$ onto $\mathbb Z[X]/(F,G)$ since $F$ is monic, and kills this sum lattice. The quotient has order $|\mathrm{Res}(F,G)|$. The [index comparison](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#comparing-the-index-with-covolumes-at-a-common-width), monotonicity and (4) prove (6).

We will also use that if monic coprime integer polynomials have reductions with gcd of degree $h$ modulo $q$, their resultant is divisible by $q^h$. Indeed the quotient by both polynomials has order the absolute resultant, and its reduction modulo $q$ has dimension $h$ by the Euclidean algorithm.

## The widths and determinant budgets

Take $R\to\infty$. Write

~~~math
    Q=\frac1{64}R^{4/11}(\ln R)^{6/11},\qquad
    L=\ln Q,\qquad Y=Q^{1/4}/\sqrt L,\qquad
    W=\left\lceil d Q^{7/4}/L^{3/2}\right\rceil .
~~~

Thus $Y\asymp R^{1/11}/(\ln R)^{4/11}$. Use primes in $[Q,4Q]$. There are $\asymp Q/L$ of them by the prime number theorem, or by [the elementary prime estimates in the determinant argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). We have

~~~math
                    2Wq+2q^2\le N\qquad (Q\le q\le4Q) .                \tag{7}
~~~

In fact $8QW/(dR)\to8\cdot64^{-11/4}(11/4)^{3/2}<1/2$, and $Q^2=o(R)$.

Suppose

~~~math
                         E=A_N(\alpha)<\epsilon dY                      \tag{8}
~~~

for a sufficiently small absolute $\epsilon>0$. By (5) at $\alpha$ with $w=W$ obtain $G_1$ divisible by $P$, with degree $O(E)$ and $\ln T_{G_1}(W)\ll E L$. Here $E=o(W)$ and $2W\le N$.

For $i=1$, and also for $i=2$ when $e_q>1$, put $N_i=\lfloor N/q^i\rfloor$. The degree of $\alpha^{q^i}$ is $d/e_q$ by (3). The sites

~~~math
                b+q^i j,\qquad 0\le b\lt e_q,\quad 0\le j\lt N_i ,
~~~

are among the original $N$ sites. The coefficients $1,\alpha,\ldots,\alpha^{e_q-1}$ are independent over $\mathbb Q(\alpha^{q^i})$. The $e_q$ independent sums on these classes therefore have joint largest atom equal to the product of their largest atoms. Removing all other sites gives

~~~math
               A_{N_i}(\alpha^{q^i})\le E/e_q,\qquad
       R_i=\frac{N_i}{d/e_q}\gg R/Q^2,\qquad R_i\le R .                  \tag{9}
~~~

In particular $R_i\to\infty$ and $\ln R_i\asymp L$ uniformly. Use (5) directly on these shorter words, with $w=W$ for $i=1$ and $w=\lceil W/q\rceil$ for $i=2$. The width condition follows from (7), and even $E=o(W/q)$ since $q dY/W\ll L/\sqrt Q$. This gives primitive polynomials $G_{q^i}$ divisible by $P_{q^i}$ with

~~~math
                \deg G_{q^i}\ll E/e_q,\qquad
                \ln T_{G_{q^i}}(w)\ll E L/e_q .                        \tag{10}
~~~

All constants in (9) and (10) can be taken independent of the degree drops.

## The primes with smaller degree drops

Suppose at least half the primes have $e_q\le\sqrt Q$. In this section use only those primes. Set

~~~math
                 U=\sum_q 1/e_q\gg \sqrt Q/L=Y^2,\qquad
                 m=\lceil\sqrt U\rceil,\qquad B_q=G_q .
~~~

Form $A,B,J$ as in (6). We have $\deg A+\deg B\ll E(m+U)=o(W)$ since $U\ll Q/L$. The multiplicity of $P$ in $B$ is at most $\max_q\deg B_q/d\ll\epsilon Y$. For $\epsilon$ small this is below $m/2$, so $F=P^{\lfloor m/2\rfloor}$ divides $A/J$.

The $P_q$ are pairwise coprime and coprime to $P$ since their roots have distinct positive absolute logarithmic Weil heights at distinct strides. Discard primes with $P_q\mid G_1$. Their total weight $\sum 1/e_q$ is at most $\deg G_1/d\ll E/d=o(U)$. The product $G$ of the remaining $P_q$ divides $B/J$.

Taking powers of all the conjugates of $\alpha$ gives each root of $P_q$ exactly $e_q$ times. Frobenius on the elementary symmetric functions therefore gives

~~~math
                          P\equiv P_q^{e_q}\pmod q .
~~~

Thus $q^{d/e_q}$ divides $\mathrm{Res}(P,P_q)$. Multiplicativity, (6) and (10) give

~~~math
      m d U L\ll \ln|\mathrm{Res}(F,G)|
                 \ll (m^2+U)E L\ll U E L .
~~~

It follows that $E\gg dm\gg dY$, contradicting (8).

## The primes with larger degree drops

Otherwise use the primes with $e_q>\sqrt Q$, numbering $t\asymp Q/L$. In this section take

~~~math
          m=\left\lceil Q^{3/4}/\sqrt L\right\rceil,\qquad
          B_q(X)=G_{q^2}(X^q),\qquad F_q(X)=P_{q^2}(X^q).
~~~

Splitting the first $W$ shifts of $B_q$ into their residue classes modulo $q$ gives orthogonal blocks of shifts of $G_{q^2}$, each with at most $\lceil W/q\rceil$ shifts. Hence (10) gives

~~~math
       \deg B_q\ll \frac{qE}{e_q}\ll\sqrt Q E,\qquad
       \ln T_{B_q}(W)\le q\ln T_{G_{q^2}}(\lceil W/q\rceil)
                                          \ll\sqrt Q E L.              \tag{11}
~~~

Form $A,B,J$ as before. Now

~~~math
        \deg A+\deg B\ll E(m+t\sqrt Q)
                      \ll\epsilon d Q^{7/4}/L^{3/2}\lt W
~~~

for sufficiently small $\epsilon$. The multiplicity of $P$ in $B$ is at most $\max_q\deg B_q/d\ll\epsilon m$. Again $F=P^{\lfloor m/2\rfloor}$ divides $A/J$.

Each $F_q$ is squarefree over $\mathbb Q$ because $P_{q^2}$ has nonzero simple roots. Its roots have absolute logarithmic Weil height $q h(\alpha)$, where $h$ denotes that height. Thus the $F_q$ are pairwise coprime and coprime to $P$. Their degrees are $qd/e_q\ge d$. Delete from each $F_q$ the factors dividing $G_1$, and let $D_q$ denote the resulting monic polynomial. The total deleted degree is at most $\deg G_1\ll E$. Consequently all but $O(E/d)=o(t)$ indices have $\deg D_q\ge d/2$. Retain those indices. Their product $G=\prod D_q$ divides $B/J$.

The point of using $P_{q^2}(X^q)$ is that its surviving factors still give a large gcd with $P$ after reduction. Indeed the multiset of $\gamma^q$ as $\gamma$ ranges over the roots of $D_q$ consists of $a_q$ copies of the roots of $P_{q^2}$, for some integer $a_q$. Each power is such a root, and the multiset is Galois invariant. By Frobenius and then (3),

~~~math
           D_q\equiv P_{q^2}^{a_q}\equiv P_q^{a_q}\pmod q,\qquad
           P\equiv P_q^{e_q}\pmod q .
~~~

For the second congruence in the first chain we used that the passage from $\alpha^q$ to $\alpha^{q^2}$ preserves degree. Thus the modular gcd has degree $\min(\deg D_q,d)\ge d/2$, including any multiplicities. By (6) and (11),

~~~math
        m d t L\ll\ln|\mathrm{Res}(F,G)|
                   \ll (m^2+t\sqrt Q) E L\ll t\sqrt Q E L .
~~~

This gives $E\gg dm/\sqrt Q\gg dY$, contradicting (8) in the second case. The initial composition reduction now gives (1) for every nontorsion unit.

## Curvature at small entropy per site

Write $s_h(\alpha)$ for the Shannon entropy of the fair binary sum of width $h$. Suppose $s_n(\alpha)\le nb$ with $b\to0$. Independence of the first $\min(n,d)$ powers gives $R=n/d\ge(\ln2)/b$ eventually. Thus $R\to\infty$, and $s_n(\alpha)\ge A_n(\alpha)$ with (1) gives

~~~math
        R^{10}(\ln R)^4\gg b^{-11},\qquad
        R\gg Z(b):=b^{-11/10}(\ln(1/b))^{-2/5}.                         \tag{12}
~~~

For the second inequality only $R\le b^{-2}$ needs consideration. Choose $j=\lfloor c_0 d Z(b)\rfloor\le n$ for a sufficiently small fixed absolute $c_0>0$. Since $\ln(j/d)\sim(11/10)\ln(1/b)$, (1) at width $j$ gives

~~~math
             s_j(\alpha)-2jb\gg d\,b^{-1/10}(\ln(1/b))^{-2/5}.          \tag{13}
~~~

Indeed $s_j$ is bounded below by an absolute positive constant times $c_0^{1/11}$ times the right side, while $2jb$ costs at most $2c_0$ times that expression.

In the minimizing experiment use $b=b_n$. The [comparison with native units (4)](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) preserves the labeled partition. Its [first-bit inequality (8)](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#how-much-early-injectivity-costs) gives $C_n\ge s_j(\alpha)-jI_n$ with $I_n\le b_n$. This proves (2) by (12) and (13).

## The degree cost at every slow prime multiplier

For a prime $p$ set $n=\lceil\log_2 p\rceil$ and take $x\in\mathbb F_p^\times$ of order at least $n$. Let $g$ be the natural logarithm of the number of ordinary binary sums at $x$ of width $n$, divided by $n$. At every sufficiently large prime with $g$ sufficiently small the [measured inverse, (1) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) supplies a nontorsion unit $\alpha$ reducing to $x$, of degree $d$ and log measure $H$, with

~~~math
             H\le g+O(e^{-c/g}),\qquad
             s_n(\alpha)\le n(g+O(e^{-c/g})).
~~~

The entropy bound follows from the corresponding native log support bound. Apply (12) and (13) with $b=2g$. By the [native fair collision estimate (3)](../2026-12-15/the-degree-gain-in-ordinary-subset-counts-at-small-mahler-measure.md#bounding-collisions-uniformly-in-the-biases), the limiting Shannon entropy per site is at least $H-CH e^{-c/H}$ for $H$ small, since Shannon entropy dominates collision entropy. Every Shannon increment is at least this limit. Indeed the increment is the mutual information of the first bit with the sum at that width and can only decrease on appending an independent summand. Since $H\le 2g$ eventually, adding the increments after $j$ to (13) gives, for absolute positive constants,

~~~math
       d\ll n g^{11/10}(\ln(1/g))^{2/5},\qquad
       g+C_1 e^{-c_1/g}\ge
            H+c_2\frac{d}{n}\frac{g^{-1/10}}{(\ln(1/g))^{2/5}} .         \tag{14}
~~~

This comparison allows additional modular collisions. It uses no density restriction on primes. It still allows very small $g$ when the degree is sufficiently small relative to the word width.
