# Multiplicative energy of Gaussian lifts at one prime

At each length of the [irreducible recurrence](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#statement), keep the individual Gaussian weights of the residues modulo the prime. We bound the number of dilations for which their correlation differs substantially from its mean. This gives nearly maximal product growth below the square root of the prime and a variance estimate about the uniform law above it. Translations can be chosen freely. The argument switches to the additive Fourier transform when the weights have large total mass.

## Weights and the estimate

Let $P$ be monic irreducible in $\mathbb Z[X]$ of degree $d\ge1$ with constant term $\pm1$, and let $P(x)=0\bmod p$ for an odd prime $p$. Put $b=\ln p$. Write $A$ for multiplication by $X$ in the power basis modulo $P$, $v_i$ for the column of $X^i$, and

~~~math
     G_j=\sum_{i=0}^{j-1}v_i v_i^{\mathsf T},\qquad
     F_j=\tfrac12\ln\det G_j,\qquad
     X_0=(1,x,\ldots,x^{d-1})^{\mathsf T}.
~~~

Take integer representatives in $X_0$. The Gaussian weight of $r\in\mathbb F_p$ is

~~~math
       f(r)=\sum_{y\in\mathbb Z^d+rX_0/p}
                          \exp(-\pi^2 y^{\mathsf T}G_j y).
~~~

Thus $\Theta_j=\sum_r f(r)$ is precisely the sum defining the Abel series. Assume

~~~math
    j\ge 2d-1,\qquad F_j\le b,\qquad
    L=b-F_j,\qquad S=\min(L,F_j),\qquad
    E=d+F_{j+d-1}-F_{j-d+1}.
~~~

All constants below are absolute unless dependence is indicated. In particular $E\ge d$. For $j\ge4d$, concavity of $F_j$ and $F_d=0$ give $E\ll d(1+b/j)$. Thus $E=O(d)$ when $j\ge\max(4d,b)$.

Take any two translations $u,v\in\mathbb F_p$, write $M_u=\Theta_j-f(u)$, and for $a\in\mathbb F_p^\times$ put

~~~math
     B_{u,v}(a)=\sum_{r\ne0} f(r+u) f(ar+v)-\frac{M_u M_v}{p-1}.
~~~

The subtracted term is the mean over the dilations. For every $\rho>0$,

~~~math
 \boxed{\displaystyle
    \#\{a:|B_{u,v}(a)|>\rho e^L\}
                          \le \rho^{-2}\exp(CE).}                    \tag{1}
~~~

When $L\ge b/2$ the same bound holds even with the maximum over **all** $u,v$ inside the set. At every $L$, the two translations can depend on the dilation when $\rho>\exp(CE-S)$, with $C$ sufficiently large. In this last range the exceptional dilations can be assigned distinct nonzero elements $\alpha$ of the single field $\mathbb Q[X]/(P)$ with

~~~math
                d h_{\rm W}(\alpha)\le\ln(1/\rho)+CE,                \tag{2}
~~~

where $h_{\rm W}$ is absolute logarithmic Weil height.

In particular the centered second moment and the larger moments obey

~~~math
 \boxed{\begin{aligned}
        \sum_{a\ne0}|B_{u,v}(a)|^2
              &\le (1+b)\exp(2L+CE),
    \\  \sum_{a\ne0}|B_{u,v}(a)|^q
              &\le \exp(qL+C_q E)\qquad(q>2).
 \end{aligned}}                                                      \tag{3}
~~~

The elementary bound $|B_{u,v}(a)|\le\exp(L+CE)$ used here follows from (1) itself by varying $\rho$. Integrate the tail bound, using also the trivial count $p-1$ up to $\rho=p^{-1/2}$. This proves (3).

## A lattice estimate for correlations

We will apply the same argument to two Gaussian weights. In the table, $T$ is the shift, $\mathcal L$ is the source lattice, $\pi_0$ is its homomorphism onto $\mathbb F_p$ and $G$ denotes the matrix of the metric at width $j$. For the first row the residue is the unique $r$ with $y\in\mathbb Z^d+rX_0/p$.

~~~math
 \begin{array}{c|c|c|c|c|c}
    &\mathcal L&\pi_0&T&G&\text{target width }j'\\ \hline
  f & \mathbb Z^d+\mathbb Z X_0/p & r&A^{\mathsf T}&G_j& j-d+1
  \\ g & \mathbb Z^d & w^{\mathsf T}X_0\bmod p&A&G_j^{-1}& j+d-1
 \end{array}
~~~

Use exponent $-\pi^2$ times the squared norm for $f$ and minus the squared norm for $g$. Thus the second weight is

~~~math
        g(s)=\sum_{w\in\mathbb Z^d:\,w^{\mathsf T}X_0\equiv s\bmod p}
                            \exp(-w^{\mathsf T}G_j^{-1}w).
~~~

Both shifts preserve the lattices and multiply the residue by $x$. The maps $T^h$ for $0\le h\lt d$ are contractions from the metric at $j$ to the one at $j'$. For $f$ this uses a subinterval of the sequence, and for $g$ use $G_{j+d-1}\succeq A^hG_j(A^h)^{\mathsf T}$ and invert. This is the [two-metric shift argument](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#opposite-bounds-from-shifted-lattices). Write $s_0$ for minus the log covolume of $\mathcal L$ in the target metric. Then

~~~math
      s_0=b-F_{j-d+1}\quad(f),\qquad s_0=F_{j+d-1}\quad(g).
~~~

For either weight $w=f,g$ we claim

~~~math
 \begin{aligned}
           \sum_r w(r)&\le \exp(s_0+Cd),
  \\       \sum_r w(r)w(ar)
              &\le \exp(Cd)\max\{1,e^{2s_0-b},e^{s_0-d h_{\rm W}(\alpha)}\}.
 \end{aligned}                                                       \tag{4}
~~~

The last term is included only if we assign a field element to $a$. The assignments are injective for the fixed row and width. For the pair estimate we choose the row with $s_0\le S+E$, using $f$ when $L\le b/2$ and $g$ otherwise.

### Passing to an invariant space

For a lattice $\mathcal B$ in the source metric set $\mathcal F(\mathcal B)=\max_{N\subseteq\mathcal B}(-\ln\det N)$ including the zero lattice with determinant one. Use covolumes in spans. A maximum exists by discreteness in each exterior power. The log Gaussian mass of $\mathcal B$, for either of our two exponents, is at most

~~~math
                 \mathcal F(\mathcal B)+O(\mathop{\rm rank}\mathcal B).
~~~

Indeed for a maximizing $N$, every orthogonal quotient of $N$ by a primitive sublattice has determinant at most one, by comparison with the kernel. Thus its dual lattice $N^\vee$ is weakly stable, meaning each sublattice has determinant at least one. The projection of $\mathcal B$ off $N$ is weakly stable as well, by adjoining lifts of any of its sublattices. Slice the Gaussian along $N$, use Poisson on $N$ and apply the [weakly stable Gaussian bound and slicing inequality](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to the projection and $N^\vee$. This gives the asserted bound since $N$ is saturated in $\mathcal B$ by maximality.

Use this bound on $\mathcal B=\mathcal L$ and on

~~~math
            \mathcal B_a=\{(y,z)\in\mathcal L^2:
                                      \pi_0(z)=a\pi_0(y)\},
~~~

respectively. The latter has index $p$ in $\mathcal L^2$. For the pair use the orthogonal sum metric and shift both coordinates at once. If $\mathcal F>0$, take a maximizing lattice $N$ and adjoin its shifts $T^hN$ for $0\le h\lt d$, saturating inside the target lattice at each step. The first image has target determinant at most the source determinant of $N$. Every subsequent image changes the determinant by a factor at most one. Indeed project it off the preceding span, obtaining the image of an orthogonal quotient of $N$ under a contraction. The kernel in $N$ is primitive, so the quotient has determinant at most one. Saturation can only decrease determinant.

The result has rational span invariant under $T$ since $P(T)=0$. Each copy of $\mathbb Q^d$ is one-dimensional over the field generated by $T$, by irreducibility. In the single copy we get the whole target, of determinant $e^{-s_0}$. For the pair, full span gives determinant $e^{b-2s_0}$. These give the first estimate in (4) and the middle term of the second. The case $\mathcal F=0$ uses the term one, since $s_0\ge0$.

### Keeping the height of a line

It remains to treat a one-dimensional span over the field in the pair argument. A coordinate axis gives determinant $e^{b-s_0}$, which is at least $e^{b-2s_0}$. Every other such span is a graph $z=\alpha y$ for $\alpha\ne0$ in the field, acting as a rational matrix on $\mathbb Q^d$. Before imposing the residue condition its domain is

~~~math
             \mathcal T=\{y\in\mathcal L:\alpha y\in\mathcal L\}.
~~~

In the target metric the graph over this domain has log determinant at least

~~~math
           -s_0+d h_{\rm W}(\alpha).                                  \tag{5}
~~~

For clarity, take the basis columns of $\mathcal T$ and their images under $\alpha$ in coordinates of a basis of $\mathcal L$, giving integral matrices $U,V$. With $e=[\mathbb Q[X]/(P):\mathbb Q(\alpha)]$, one has

~~~math
                 \det(ZU-V)=\det(U)\prod_\sigma (Z-\sigma\alpha),
~~~

where $\sigma$ ranges over all $d$ embeddings. The polynomial on the right is a rational constant times the $`e`$th power of the primitive integral minimal polynomial of $\alpha$. By Gauss's lemma its content forces the index $|\det U|$ to be at least the $`e`$th power of the positive leading coefficient of that polynomial. The graph adds a volume factor $`\sqrt{\det(I+\alpha^*\alpha)}`$ in the target metric. This factor dominates $\prod_\sigma\max(1,|\sigma\alpha|)$, since the product of the largest $l$ singular values dominates the product of the largest $l$ eigenvalue moduli by the $`l`$th exterior power. Together these two bounds prove (5).

If imposing the congruence on the graph has index $p$, its log determinant is at least $b-s_0+d h_{\rm W}(\alpha)$, already covered by the middle term of (4). Otherwise it has index one, so $\pi_0(\alpha y)=a\pi_0(y)$ throughout $\mathcal T$. If $\pi_0(\mathcal T)=0$, the domain already has index at least $p$ in $\mathcal L$, again giving the middle term without using the height. In the remaining case $\alpha$ determines $a$ uniquely, and (5) gives the last term in (4). This proves the claim for both rows, without any assumption on ramification.

## Counting the exceptional dilations

For either row, translation of either factor in the full correlation in (4) cannot increase its value. Indeed the sum is the Gaussian mass of a coset of $\mathcal B_a$, and Poisson summation bounds it by the centered mass. We will also use

~~~math
              \Theta_j\le e^{L+CE},\qquad
              f(r)\le f(0)\le e^{Cd}.
~~~

The first follows from (4) and the second from centering the coset and $G_j\succeq I$.

If $L\le b/2$, take the first row, with $s_0\le L+E$. The mean subtracted in $B_{u,v}$ is at most $\exp(2L-b+CE)\le\exp(CE)$. Hence (4), even after translation, gives

~~~math
               |B_{u,v}(a)|\le e^{CE}
                       \big(1+\exp(L-dh_{\rm W}(\alpha))\big) .       \tag{6}
~~~

Here and below the term with $\alpha$ is omitted when no element is assigned. If $\rho>e^{C'E-L}$ for a sufficiently large $C'$, the exceptional dilations must therefore have the distinct assignments in (2). For $h\ge0$ the number of nonzero elements of this field with $d h_{\rm W}\le h$ is at most $\exp(2h+O(d))$ by the [height packing estimate (3)](../2026-12-19/products-of-two-ordinary-binary-sums-at-every-prime.md#how-many-slopes-have-a-given-height). This proves (1) in that range, even with arbitrary translations at each dilation.

At smaller $\rho$, fix the translations. The total of $|B_{u,v}(a)|$ is at most $2M_u M_v\le \exp(2L+CE)$. Dividing by $\rho e^L$ gives (1) since $\rho e^L\le\exp(C'E)$.

### Large weights and small Fourier supports

For $L\ge b/2$ we have $S=F_j$. Use the second row of (4), for which $s_0\le S+E$. Write $c=\pi^{-d/2}e^{-F_j}$ and $e_p(t)=e^{2\pi\mathrm i t/p}$. Poisson summation in the coset defining $f$ gives the exact Fourier expansion

~~~math
            f(r)=c\sum_{s\in\mathbb F_p} g(s)e_p(rs),\qquad
            \Theta_j=pcg(0) .
~~~

By orthogonality, and $g(-s)=g(s)$,

~~~math
 \sum_r f(r+u)f(ar+v)
     =\frac{\Theta_j^2}{p}
          +pc^2\sum_{s\ne0}g(s)g(as)e_p((v-au)s).
~~~

The contribution from $r=0$ and the difference between $\Theta_j^2/p$ and $M_u M_v/(p-1)$ are bounded by $e^{Cd}$. Indeed $f(r)\le e^{Cd}$ and $\Theta_j\le p e^{Cd}$. Therefore, writing $Y(a)=\sum_{s\ne0}g(s)g(as)$,

~~~math
             e^{-L}\max_{u,v}|B_{u,v}(a)|
                      \le e^{-L+Cd}+e^{-S}Y(a).                      \tag{7}
~~~

By (4) we have $Y(a)\le e^{CE}(1+\exp(S-dh_{\rm W}(\alpha)))$. For $\rho>e^{C'E-S}$ this proves (2) and (1) as before. At all $\rho$ with $\rho\le 2e^{-L+Cd}$, the trivial count $p-1$ proves (1) since $2L\ge b$. In the remaining range use $\sum_a Y(a)\le(\sum_s g(s))^2\le\exp(2S+CE)$ in (7). At most $\exp(S+CE)/\rho$ dilations have $Y(a)>\rho e^S/2$, which proves (1) since $\rho e^S\le e^{C'E}$. This argument is simultaneous in the translations.

## Products of two samples

Take two instances of the construction at the same prime, allowing distinct polynomials, roots and widths. Use subscripts $1,2$ on their parameters, and take arbitrary translations $u_1,u_2$. Write $w_i(r)=f_i(r+u_i)$ on the multiplicative group and $m_i=\sum_{r\ne0}w_i(r)$. For nonzero $z$ put

~~~math
          R(z)=\sum_{r\ne0} w_1(r)w_2(z/r).
~~~

Then

~~~math
 \boxed{\displaystyle
        \sum_{z\ne0}\left(R(z)-\frac{m_1m_2}{p-1}\right)^2
          \le (1+b)\exp(L_1+L_2+C(E_1+E_2)).}                         \tag{8}
~~~

The same holds for ratios. Indeed the second moment counts pairs of products that agree. Group them by the ratio between the first coordinates, which is the inverse ratio between the second coordinates. After subtracting the constant term, the left side equals the sum over $a$ of the products of the two centered correlations at $a$, with translations $u_i,u_i$ in each. Inverting $a$ in either autocorrelation does not change it. Apply Cauchy–Schwarz and (3).

Suppose $L_i\ge C_0 d_i$ for a sufficiently large absolute $C_0$. The zero frequency gives $\Theta_{j_i}\ge\exp(L_i-d_i\ln\sqrt\pi)$, while $f_i(u_i)\le\exp(Cd_i)$. Thus $m_i\ge \exp(L_i-Cd_i)$. For independent nonzero samples with probabilities $w_i/m_i$, the law $\mu$ of their product or ratio consequently satisfies

~~~math
         \sum_{z\ne0}\left(\mu(z)-\frac1{p-1}\right)^2
             \le (1+b)\exp(-L_1-L_2+C(E_1+E_2)).                     \tag{9}
~~~

In particular whenever $L_1+L_2-b-C(E_1+E_2)-\ln(1+b)$ tends to positive infinity, for a sufficiently large constant $C$, the total variation from uniform tends to zero.

## Residues with short real lifts

For a single instance let $\mathcal A(T)$ be the set of residues having a lift $y$ in the defining sum for $f$ with $y^{\mathsf T}G_jy\le T^2$. For $L\ge C_0d$, $T\ge C_0\sqrt d$ and any translation $u$,

~~~math
              e^{L-Cd}\le |(\mathcal A(T)-u)\setminus\{0\}|
                      \le e^{L+CE+\pi^2T^2}.                         \tag{10}
~~~

The upper bound uses $f(r)\ge e^{-\pi^2T^2}$ on $\mathcal A(T)$. For the lower bound, after normalizing the weights $f(r+u)$ on nonzero residues, the probability outside the translated set is at most

~~~math
                 2\exp\left(\tfrac d2\ln2-\tfrac12\pi^2T^2\right).
~~~

Indeed outside the ball take out the factor $e^{-\pi^2T^2/2}$ and sum the Gaussian at half the exponent. The sum over the source lattice increases by at most $2^{d/2}$ by Poisson summation, and $\Theta_j/M_u\le2$. The remaining mass and the upper bound on $f(0)$ prove (10).

In the two instances above take $`A_i=(\mathcal A_i(T_i)-u_i)\setminus\{0\}`$ under the conditions of (10). For $B=A_1 A_2$ or $A_1/A_2$ one has

~~~math
 \boxed{\displaystyle
      |B|\ge \exp(-C(E_1+E_2))\frac{\min\{p,\exp(L_1+L_2)\}}{1+b}.}      \tag{11}
~~~

Indeed $\mu(B)\ge1/2$ by the tail estimate. Use Cauchy–Schwarz and (9) to bound $\mu(B)^2$ above by $|B|\sum_z\mu(z)^2$. More precisely,

~~~math
    1-\frac{|B|}{p-1}
       \ll \sum_{i=1}^2 e^{-c_1 T_i^2}
          +(1+b)\exp(b-L_1-L_2+C(E_1+E_2)) .                          \tag{12}
~~~

To see this put $\delta=1-|B|/(p-1)$. Then $\mu(B^c)\ll \sum_i e^{-c_1 T_i^2}$. If $\delta>2\mu(B^c)$, Cauchy–Schwarz on $B^c$ and (9) bound $\delta^2/4$ by $\delta$ times the second term on the right.

For fixed sufficiently large $C_0$ and $T_i=C_0\sqrt{d_i}$, (10) and (11) give the full logarithmic size of the product up to $O(E_1+E_2+\ln(1+b))$. The reciprocal of the log measure does not occur in this error when the widths are at least $\max(4d_i,b)$.

## At a fraction of the mean of the Abel measure

Write $H=\ln M(P)>0$ and $n=\lceil\log_2 p\rceil$. For the positive series $D$ of the [irreducible recurrence theorem](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#statement) use the mean

~~~math
                       m=1+D''(1)/D'(1).
~~~

Suppose along a sequence that $H\to0$ and $d(1+\ln(d+b/H))=o(b)$. Then $m\sim b/H$. Indeed the [endpoint estimate (13)](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#a-bound-at-the-endpoint-and-the-exact-limiting-extremum) gives the upper bound. The concentration estimate (2) there bounds the expectation of $(1-kH/b)_+$ by $o(1)$ for the probability with weights $k[z^k]D(z)/D'(1)$, giving the lower bound.

For any fixed $0\lt\alpha\lt1$, use $j=\lfloor\alpha m\rfloor$. The [determinant bounds (8)](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#bounds-before-and-after-the-transition) give $F_j=\alpha b+o(b)$. Thus $L=(1-\alpha)b+o(b)$ and $E=O(d)=o(b)$. Take two such fractions $\alpha_1,\alpha_2$ of the same mean, with $T_i=C_0\sqrt d$ and arbitrary translations. By (10)–(12), for the product or ratio $B$,

~~~math
       \frac{\ln |B|}{\ln p}
                        =\min(1,2-\alpha_1-\alpha_2)+o(1).
~~~

If $\alpha_1+\alpha_2\lt1$, then $|B|/(p-1)\to1$, since $d\to\infty$ by finiteness of the possible polynomials at bounded degree and bounded measure. The product estimate is still on the full logarithmic scale at equality.

## Covering every prescribed product

There is a separate pointwise estimate above a larger size threshold. For $\lambda\ge1$ replace $\pi^2$ by $\lambda\pi^2$ in the weight $f$ and denote the new weight by $f_\lambda$, of mass $\Theta_\lambda$ at the fixed width $j$. In this section we can take any $j\ge d$. The Poisson expansion gives nonnegative Fourier coefficients with sum $f_\lambda(0)\le e^{Cd}$, and

~~~math
         \Theta_\lambda\ge
                     \exp\left(b-F_j-\tfrac d2\ln(\pi\lambda)\right).
~~~

For any $u,v$ and any $z\ne0$,

~~~math
 \left|\sum_{r\ne0} f_\lambda(r+u) f_\lambda(z/r+v)
                       -\frac{p-1}{p^2}\Theta_\lambda^2\right|
                    \le 2\sqrt p\, f_\lambda(0)^2 .                  \tag{13}
~~~

Indeed expand both factors. The two constant terms give the main term. For each other pair of frequencies the inner sum is either a character sum of modulus one or a Kloosterman sum of modulus at most $2\sqrt p$ by [Weil's theorem](https://www.renyi.hu/~gharcos/weil.pdf#page=1). Sum using nonnegativity of both sets of coefficients.

Fix $0\lt T\le1$ and set $\lambda=10d/T^2$. Suppose for a sufficiently large absolute constant $C_1$ that

~~~math
                F_j+\tfrac d2\ln(\pi\lambda)+C_1 d\le b/4 .          \tag{14}
~~~

Then **every** $u,v$ and $z\ne0$ admit at least

~~~math
           \exp\big(b-2F_j-d\ln(\pi\lambda)-Cd\big)                  \tag{15}
~~~

ordered pairs $r,s$ of nonzero elements of $\mathcal A(T)$ with $(r-u)(s-v)=z$.

To prove this, apply (13) at $\lambda$ and $\lambda/2$. By (14) the error is at most one quarter of the main term at each scale. A pair of lifts with at least one squared norm above $T^2$ contributes at most $e^{-\lambda\pi^2T^2/2}$ times its weight at $\lambda/2$. Since $\Theta_{\lambda/2}\le 2^{d/2}\Theta_\lambda$ by Poisson, the discarded contribution is at most $2^d e^{-5\pi^2d}$ times $5/4$ of the original main term. Excluding either residue equal to zero costs at most $2 f_\lambda(0)^2$, negligible by (14) after increasing $C_1$. Finally each remaining residue pair contributes at most $f_\lambda(0)^2\le e^{Cd}$. This proves (15).

## One missing inverse pair would suffice

Here is a consequence stated entirely in the prime cycle. Fix **any** positive function $h(n)\to\infty$ with $h(n)\le n^{1/3}$. For an odd $n$-bit prime, a multiplier $x$ of order at least $n$ and an integer $K\ge2$, put

~~~math
   A_K=\left\{r\in\mathbb F_p^\times:
                \sum_{l=0}^{Kn-1}\left\|\frac{r x^l}{p}\right\|^2
                                                   \lt p^{-2/h(n)}\right\},
~~~

where the bars denote distance to the nearest integer. Uniform exponential growth of the ordinary subset sums is equivalent to the following assertion.

There is a fixed integer $K\ge2$ and an unbounded set of bit lengths such that every eligible input at those lengths satisfies

~~~math
                        1\notin A_K A_K .                            \tag{16}
~~~

One can replace $1$ by the existence of **some** $u,v$ and $z\ne0$ with $z\notin(A_K-u)(A_K-v)$, allowing all three to depend on the input. Either version can use every sufficiently large bit length.

Indeed, under uniform growth the infimum of positive log measures of algebraic units is positive by the [extremum comparison](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#a-bound-at-the-endpoint-and-the-exact-limiting-extremum) and the [equivalence for the Abel series](an-abelian-and-tauberian-test-on-a-positive-series-of-gaussian-drops.md#the-inequality-to-prove). Taking $K$ sufficiently large, the [finite implication (1) for a short orbit](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md) makes $A_K$ empty. In fact $\varphi(\mathop{\rm ord}_p x)\ge\sqrt{n/2}\ge h(n)$ eventually, using $\varphi(r)^2/r\ge1/2$ by prime factorization. A single element would therefore give a positive log measure strictly below $(\ln p)/(Kn)\le(\ln2)/K$.

Conversely if growth fails, use the [slow choice of reductions](an-exponentially-small-excess-at-one-prescribed-size.md#choosing-the-reductions-slowly-enough) at every sufficiently large bit length, with positive $H\to0$ and degree $d=o(h(n))$. The last condition is possible by delaying each change of polynomial, since $h(n)\to\infty$. For each fixed $K$ use $j=Kn$ and $T=\tfrac12 p^{-1/h(n)}$. By the determinant upper bound,

~~~math
           F_j\le (j-1)H+\tfrac d2\ln j=o(b),\qquad
           d\ln(\pi\lambda)=O(d\ln(2d)+db/h(n))=o(b).
~~~

Thus (14) holds. Every nonzero element of $\mathcal A(T)$ belongs to $A_K$ because each coordinate of the real sequence is a lift of the indicated turn. By (15), on this same sequence for each fixed $K$,

~~~math
          \min_{u,v,\ z\ne0}
             \#\{(r,s)\in A_K^2:(r-u)(s-v)=z\}
                              =p^{1-o(1)} .                            \tag{17}
~~~

The minimum allows $u,v$ arbitrary and only requires $z$ nonzero. This proves both equivalences. The estimates locate the scale of product growth and force the simultaneous coverings under failure. They leave the exclusion in (16), and thus the uniform upper bound on the mean of the Abel measure in units of $n$, unresolved.
