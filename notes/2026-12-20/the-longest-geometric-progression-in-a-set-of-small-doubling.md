# The longest geometric progression in a set of small doubling

Let $p$ vary over the primes of bit length $n$. In $\mathbb F_p$ choose a set $B$ of exactly $\lfloor\sqrt p\rfloor$ elements with $|B+B|\le K|B|$. How many consecutive **distinct** terms of a geometric progression can $B$ contain?

We determine the asymptotic maximum with additive error $O_K(1)$ for every fixed $K\ge2$. No conditions on the rest of $B$ are needed. The leading coefficient is constant as $K$ varies over a half-open interval between successive powers of two. Each interval has a finite degree cutoff.

## The formula

A progression has terms $a,ax,\ldots,ax^{m-1}$ with $a,x\ne0$. Multiplication by $a^{-1}$ lets us set $a=1$. Write $T_K(n)$ for the largest possible $m$, maximizing over the sets, multipliers and primes. For a nontorsion algebraic unit $\alpha$ write $d_\alpha$ for its degree and $H_\alpha$ for the natural log of the Mahler measure of its minimal polynomial.

Fix $2^k\le K<2^{k+1}$ with $k\ge1$ integral. Put

~~~math
   \theta_k(d)=\min\left(\frac12,1-\frac{d}{2k}\right),\qquad
   c_k=\max\left(\left\{\frac12\right\}\cup
      \left\{\frac{(\ln2)\theta_k(d_\alpha)}{H_\alpha}:
              2\le d_\alpha<2k,\quad 0\lt H_\alpha<\ln2\right\}\right).
~~~

**Theorem.**

~~~math
                 \boxed{T_K(n)=c_k n+O_K(1).}                    \tag{1}
~~~

In the maximum, a degree $d$ polynomial has coefficients bounded by $2\binom dj$ in position $j$. Thus the list is finite at each $k$. The baseline $n/2$ is attained up to constant error using an interval and powers of two.

Let $h$ be the infimum of the positive log measures of algebraic units. Since $\theta_k(d)=1/2$ for $k\ge d$, we obtain

~~~math
       \lim_{k\to\infty}c_k=\frac{\ln2}{2h},                           \tag{2}
~~~

with value infinity if $h=0$. Here $h<\ln2$ already follows from the golden ratio. In particular the positive gap is equivalent to the following question about prime cycles.

**Is there an absolute $C$ such that for each fixed $K$ and all sufficiently large primes depending on $K$, no set of size $\lfloor\sqrt p\rfloor$ and doubling at most $K$ contains more than $C\log_2 p$ consecutive distinct powers?**

The open step is the bound independent of $k$ in (2).

## Two consequences of bounded doubling

All constants in the upper bound may depend on $K$. Suppose we are given $B$ containing the first $m$ powers of $x$. It suffices to work with $m=O_K(n)$, since we may truncate at $\lceil(c_k+1)n\rceil$ and the bound proved below rules out this truncated length for large $n$. Assume also $m\ge n/2$.

Write $`B_0=B\cup\{0\}`$. Its doubling is bounded by $K+2$, so by the [elementary growth estimate (4)](a-bounded-number-of-decompositions-across-every-cut.md#from-bounded-doubling-to-a-finite-list), with $C=(K+2)^5$,

~~~math
                         |jB_0|\ll_K j^C\sqrt p .
~~~

Use $q=\lfloor p^{1/(8C)}\rfloor$, so $|qB_0|\ll_K p^{5/8}$. The [small character lemma (3)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#a-character-from-small-growth-of-an-arbitrary-set) gives a nonzero $\xi$ such that all of $J B_0$ have centered representatives after dilation by $\xi$ of absolute value below $p/16$, where

~~~math
             J=\left\lfloor\frac{q}{10^4(1+
              \lceil\log_2(|qB_0|/|B_0|)\rceil)^2}\right\rfloor
                  =p^{1/(8C)+o(1)}.
~~~

First, use the actual set $B$ to retain the original bound $K$. The centered dilation of $B$ has the same doubling in the integers since no two pair sums at distance less than $p$ can be distinct and congruent. Apply [van Hintum, Keevash and Tiba, Theorem 1.3](https://arxiv.org/pdf/2306.13225#page=2) to two copies of this integer set with dimension parameter $k+1$ and size ratio one. Choose their covering parameter $l$ so large that $(2-c/l)^{k+1}>K$, where $c$ is the constant of that theorem. Its contrapositive places the set inside $O_K(1)$ translates of a proper rank $k$ generalized arithmetic progression of size $O_K(|B|)$. Reduce and undo the dilation. Thus

~~~math
                 B_0\subseteq X+Q_*, \qquad |X|=O_K(1),\qquad
                     |jQ_*|\ll_K j^k\sqrt p \quad (j\ge1).              \tag{3}
~~~

Here we translate the progression to include zero and add a translate if needed. The last bound follows by counting the enlarged integer parameter box, which works even if reduction introduces coincidences.

Second, let $A_j$ be the binary sums at the first $j$ positions and set $J_0=\lfloor J/m\rfloor$. For each $j\le m$ let $W_j$ be the rational span of length-$`j`$ relations with integer coefficients of absolute value at most $J_0$. All integral vectors in this span vanish at $x$. Indeed the centered dilation of a sum of at most $J$ elements of $B_0$ equals the ordinary sum of the centered dilations. This follows one addition at a time from the bound $p/16$ on all partial sums. Each generating relation thus gives a real linear equality on the dilated powers. This persists on the span and implies the claimed congruence for integer vectors.

If $W_j$ has codimension $b_j$, select $b_j$ coordinate vectors independent modulo it. All digits from zero through $J_0$ there give different readings. Thus

~~~math
                (J_0+1)^{b_j}\le |JB_0|\ll_K p^{5/8},
                       \qquad 1\le b_j=O_K(1).
~~~

Both zero paddings take $W_j$ into $W_{j+1}$. On the last half of the widths the spaces are nonzero, and the codimensions are nonincreasing by highest degrees. At their [last equal consecutive pair](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-last-pair-of-equal-codimensions) $w,w+1$ we have $w=m-O_K(1)$ and $W_w$ consists of all fitting multiples of a primitive integer polynomial $F$ of degree $b_w$. It follows that $F(x)=0$ modulo $p$.

Use digits zero, one and two at width $w$. Since

~~~math
             |2A_w|\le|2m B_0|\ll_K m^C\sqrt p<3^w
~~~

for large $n$, there is a nonzero relation of height at most two. The polynomial $F$ divides it. Choose a primitive irreducible factor $P$ of $F$ vanishing at $x$ modulo $p$. Its leading coefficient in absolute value is at most two and its roots have modulus at most three by the geometric series bound. Since its degree is bounded, the coefficients are bounded and the list is finite. Zero is excluded as a root, and cyclotomic polynomials are excluded for large $n$ since the first $m$ powers are distinct. Every relation at width $w$ with coefficients bounded by $J_0$ is divisible by $P$. Conversely divisibility implies vanishing modulo $p$ at $x$ by Gauss's lemma.

## Counting words with a bound on the sum of the absolute digits

Take a root $\alpha$ of $P$, let $d=\deg P$, let $a$ be the absolute leading coefficient and put $H=\ln M(P)>0$. At width $w$ consider

~~~math
        Y(R)=\left\{\sum_{i=0}^{w-1}b_i\alpha^i:
             b_i\in\mathbb Z,\quad\sum_i|b_i|\le R\right\}.
~~~

For all $R\ge C_P w$ we have

~~~math
                      |Y(R)|\gg_P R^d e^{wH}.                        \tag{4}
~~~

Indeed, in real embedding coordinates, using one plane for each pair of complex conjugates, take the lattice $\Gamma_j=\sum_{i<j}\mathbb Z\alpha^i$ for $j\ge d$. Then

~~~math
             [\Gamma_w:\Gamma_d]=a^{w-d}.
~~~

For each $j\ge d$ the least positive multiple of $\alpha^j$ lying in $\Gamma_j$ has multiplier $a$. One relation comes from the shifted polynomial, and every such relation is integrally divisible by $P$.

The real image of the coefficient ball of one-norm at most $R/2$ contains a centered box of embedding radii

~~~math
                  c_P R\max(1,|z|^w)\qquad(P(z)=0).
~~~

For this use just the first and last $d$ sites. The power basis covers a fixed box with a bounded sum of absolute coefficients. Use it first for the contracting and neutral coordinates with all others zero. For expanding coordinates first divide the target by $z^{w-d}$ and then use the last block. Shrink $c_P>0$ to fit the budget. Each coset of $\Gamma_d$ in $\Gamma_w$ contributes at least a constant times the box volume in lattice points, since cells of the fixed power basis have bounded diameter and every radius tends to infinity.

Each point of $\Gamma_w$ in the box belongs to $Y(R)$. Take an integer polynomial $I$ of width $w$ representing it and a real polynomial $U$ of the same width and one-norm at most $R/2$ giving the same embedding coordinates. Then $U-I=P D$ over the reals by vanishing at every conjugate. Round the coefficients of $D$ to the nearest integers to obtain $D_0$. The word $I+P D_0$ still fits and its distance from $U$ in one-norm is at most $`w\|P\|_1/2\le R/2`$. This proves (4) on multiplying the volume bound by the index.

First take $R=\lceil C_P w\rceil$. For large $p$ we have $2R\le J_0$, so two words giving different values at $\alpha$ have different reductions at $x$. All reductions lie in $R B_0-R B_0$, of size at most $|(R+1)B_0|^2/|B_0|$ by the Ruzsa triangle inequality. Hence

~~~math
                        e^{wH}\le p^{1/2+o(1)}.
~~~

Now choose the much larger radius

~~~math
                   R=\left\lfloor\frac14(p e^{-wH})^{1/d}\right\rfloor.
~~~

This exceeds $C_P w$ for large $p$. We still have distinct readings at $x$ for different values at $\alpha$. Indeed a difference polynomial $D$ with $D(\alpha)\ne0$ has

~~~math
          0<|\mathop{\mathrm{Res}}(P,D)|
           =a^{\deg D}\prod_{P(z)=0}|D(z)|
           \le (2R)^d e^{wH}\lt p .
~~~

Vanishing at $x$ would make this integer divisible by $p$. Thus by (4) the readings at this radius occupy $\gg_K p$ residues.

## Using the rank without a loss in the length

Let $y_i$ be the centered lift of $\xi x^i$ for $0\le i<w$. In fact $|y_i|<p/(16J)$, by adding $J$ copies. Write $P(T)=\sum_{b=0}^d P_b T^b$. The congruences at $x$ therefore lift to the exact integer recurrence

~~~math
                      \sum_{b=0}^d P_b y_{i+b}=0
                               \qquad (0\le i\lt w-d).
~~~

Use the integer cover before reduction in (3). Color each $y_i$ by one of at most $M=O_K(1)$ translates of a single proper progression $Q_0$ containing it. We claim there are positive integers $s,D_1=O_K(1)$ such that

~~~math
                          s y_i\in D_1(Q_0-Q_0)
                                  \qquad(0\le i\lt w).                   \tag{5}
~~~

Consider any coloring of the exponents $0,\ldots,L-1$ with $L=M^d+d$. The differences $\alpha^u-\alpha^v$ for exponents with the same color span $\mathbb Q(\alpha)$ over $\mathbb Q$. Otherwise some nonzero rational linear functional takes at most $M$ values on these powers. Among its $M^d+1$ consecutive windows of length $d$ two agree. If their starts are $u<v$, the functional vanishes on

~~~math
                 \alpha^u(1-\alpha^{v-u})\{1,\alpha,\ldots,\alpha^{d-1}\},
~~~

a basis since $\alpha$ is nontorsion. This is impossible.

Clear denominators for all colorings of this fixed window. Each $s\alpha^i$ in the window is an integer combination of same-color differences with sum of absolute coefficients at most $D_1$, with $s,D_1$ uniform since the list of polynomials is finite. These identities are polynomial multiples of $P$ and so hold for the $y_i$ in every translated window by the recurrence. Every site lies in such a window for large $n$. Each difference lies in $Q_0-Q_0$, giving (5).

The symmetric progression on the right of (5) has a parameter box of size $O_K(\sqrt p)$ by properness of $Q_0$. Apply [Tao and Vu, Corollary 1.11](https://arxiv.org/pdf/math/0701005#page=5) in the integers, with fixed integer parameter $`t>\|P\|_1`$. We obtain a symmetric progression containing that set,

~~~math
                 Q=\left\{\sum_{b=1}^{\ell}u_b g_b:
                       u_b\in\mathbb Z,\ |u_b|\le L_b\right\},
             \qquad \ell\le k,\qquad \prod_b(2L_b+1)\ll_K\sqrt p ,
~~~

with $L_b$ integral, proper even on dilating the box by $t$. In particular the coordinate vectors $v_i$ of $s y_i$ obey the recurrence for $P$ exactly. Each combination $\sum_b P_b v_{i+b}$ lies in the enlarged box and maps to zero, hence is zero. The $v_i$ span a rational space of dimension $1\le j\le\min(k,d)$ since the first $d$ determine all later vectors.

Every word of one-norm at most $R$ gives a vector in this space with coordinates bounded by $R L_b$. Project injectively onto $j$ coordinates. There are at most $O_K(R^j\sqrt p)$ possible vectors. On reduction these words give the previous readings multiplied by $s\xi$, which is nonzero modulo $p$ for large $p$. Thus

~~~math
            p\ll_K R^j\sqrt p,\qquad
            wH\le \left(1-\frac{d}{2j}\right)\ln p+O_K(1).             \tag{6}
~~~

It follows that $d<2j$ and the factor on the right is at most $\theta_k(d)$. For $H\ge\ln2$ the resulting bound on $m=w+O_K(1)$ is at most $n/2+O_K(1)$. Otherwise the leading and constant coefficients have absolute value one since both are bounded by $M(P)$. Thus $\alpha$ is a nontorsion unit of degree at least two in the list for (1). This proves the upper bound.

## Constructing the progressions

For the baseline choose $`B=\{0,\ldots,\lfloor\sqrt p\rfloor-1\}`$ and $x=2$. The first $\lfloor\log_2\lfloor\sqrt p\rfloor\rfloor$ powers are distinct and in $B$, and $|B+B|<2|B|$.

Now fix a unit $\alpha$ from (1), its minimal polynomial $P$, degree $d$ and log measure $H$. Set $\ell=\min(k,d)$ and $\theta=1-d/(2\ell)>0$. For every sufficiently large $n$ choose an $n$-bit prime $p$ with a root $x$ of $P$ of order at least $p^{1/3}$. This uses the [prime ideal theorem in the fixed field](a-bounded-number-of-decompositions-across-every-cut.md#counting-and-reducing-to-a-prime). A positive proportion in the dyadic interval have a root, while the log absolute norm of the product of $\alpha^i-1$ for $1\le i\le2^{n/3}$ is $O_\alpha(2^{2n/3})$.

Choose a large constant $C$ depending only on $P,k$ and take

~~~math
              m=\left\lfloor\frac{\theta\ln p}{H}-C\right\rfloor,
                 \qquad V=e^{mH},\qquad \varepsilon=p^{-1/(2\ell)} .
~~~

We will place these $m$ powers in a set with doubling at most $2^\ell$, including when $K=2^k$.

### Lattices for the powers

We use the following fixed-dimensional facts. A lattice of successive minima $\lambda_i$ has a basis $b_i$ with $|b_i|\ll_d\lambda_i$. Take a shortest primitive vector, project orthogonally to its complement and induct, lifting the resulting basis with component in the first direction at most half the shortest length. The projected minima are bounded by $\lambda_{i+1}$ since projection loses at most one dimension. By Minkowski's second theorem the product of the basis lengths is comparable with the covolume. By Cramer's rule the coordinates of a vector $v$ in such a basis satisfy $|v_i|\ll_d |v|/|b_i|$. A covering radius $\rho$ also bounds $\lambda_d$ by $O_d(\rho)$, by rounding the vectors $`3\sqrt d\,\rho e_i`$ to nearby lattice points.

Use real embedding coordinates of $\mathcal O=\mathbb Z[\alpha]$ as in (4), dividing each coordinate at $z$ by $\max(1,|z|^m)$, both coordinates for a complex pair. This divides covolumes by $V$. The kernel $\mathfrak a$ of the reduction $\mathcal O\to\mathbb F_p$ at $x$ has index $p$. The two scaled lattices have covolumes comparable to $1/V$ and $p/V$, respectively. A nonzero element of $\mathcal O$ has absolute norm at least one, and a nonzero element of $\mathfrak a$ has absolute norm at least $p$, since its principal ideal lies in $\mathfrak a$. Consequently the shortest lengths are at least $(1/V)^{1/d}$ and $(p/V)^{1/d}$, respectively. The basis estimates now give bases with all lengths comparable to these scales.

Pass to coordinates of this basis of $\mathfrak a$. The image $\Gamma$ of $\mathcal O$ contains $\mathbb Z^d$ with quotient the additive group of $\mathbb F_p$. It has covering radius $O_P(p^{-1/d})$ by the basis estimates. Each of the first $m$ powers had bounded scaled embedding coordinates, so its new vector has length

~~~math
              \ll_P (V/p)^{1/d}\le e^{-CH/d}\varepsilon .              \tag{7}
~~~

Project onto the first $\ell$ coordinates. The lattice $\Gamma'$ obtained contains $\mathbb Z^\ell$ and still has covering radius $O_P(p^{-1/d})$. The induced quotient map has nonzero image since $\mathbb Z^\ell$ alone has covering radius at least $1/2$. The source has prime order, hence the map is an isomorphism onto $\Gamma'/\mathbb Z^\ell$ and $\Gamma'$ has covolume $1/p$.

### Fitting the last layer at exact doubling

Take a basis $b_i$ of $\Gamma'$ as above and put $a_i=\varepsilon/|b_i|$, ordered increasingly. Then

~~~math
        \min_i a_i\gg_P p^{1/d-1/(2\ell)}\longrightarrow\infty,
                    \qquad\prod_i a_i\asymp_P\sqrt p.
~~~

By (7) each projected power has integer coordinates of absolute value $\ll_P e^{-CH/d}a_i$ in this basis. Write $N=\lfloor\sqrt p\rfloor$. For $\ell=1$ a centered interval of length $N$ works by taking $C$ large. For $\ell\ge2$ take

~~~math
             N_i=\lfloor\delta a_i\rfloor\ (i<\ell),\qquad
             U=\prod_{i<\ell}N_i,\qquad N_\ell=\lfloor N/U\rfloor
~~~

with $\delta>0$ sufficiently small depending only on $P,k$. Then $N_\ell\asymp_{P,k}a_\ell$ and $N_\ell\ge 2N_1$ for large $p$. Take a product of centered integer intervals of these lengths, breaking ties arbitrarily. Choose $C$ large enough that all projected powers are in this box. Add $N-N_\ell U$ points of the adjacent last layer, keeping the first $\ell-1$ coordinates within their intervals. The enlarged box has Euclidean diameter $O_{P,k}(\varepsilon)$ in $\Gamma'$ and hence maps injectively modulo $\mathbb Z^\ell$. Use the quotient isomorphism to read these $N$ points back as a set $B$ in $\mathbb F_p$.

The complete box saves enough on its boundary to pay for the extra layer. Indeed

~~~math
          |B+B|\le(2N_\ell+1)\prod_{i<\ell}(2N_i-1)
                   \le 2^\ell N_\ell U\le 2^k|B|,
~~~

since $(1+1/(2N_\ell))(1-1/(2N_1))\le1$. The result contains $m=(\ln2)\theta n/H+O_{P,k}(1)$ distinct powers. Taking the maximum over the finite list proves (1).
