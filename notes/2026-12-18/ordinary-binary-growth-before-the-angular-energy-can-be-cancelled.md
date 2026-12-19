# Ordinary binary growth before the angular energy can be cancelled

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$. Write

~~~math
   d=\deg P,\qquad H=\ln M(P),\qquad L=\ln(1/H),\qquad U=H^{-1/3}.
~~~

Assume $H$ sufficiently small. There is **no restriction on ratios of conjugates**. At width $n\ge d$ put $T=n/d$ and let $\lambda_n$ be the minimum log covolume per rank over nonzero integer relation lattices on $1,\alpha,\ldots,\alpha^{n-1}$, using infinity for the empty minimum. Write $D_P(w)$ for the log volume of the first $w$ coefficient shifts of $P$ and $E_P(w)=D_P(w)-wH$. Put

~~~math
  A=1+\frac{E_P(\lceil d H^{-9}\rceil)}{d},\quad
  \rho=\tfrac12\ln d-\tfrac1{2d}\ln|\mathrm{disc}(P)|+H,\quad
  J=\int_0^1\ln^-|P(e^{2\pi i x})|\,dx,
~~~

where $\ln^- y=\max(0,-\ln y)$.

**Theorem.** With absolute constants,

~~~math
   \boxed{\displaystyle
       \lambda_n\gg\min\left(L,\frac{L^2}{H T^2 A}\right),\qquad
        UL\ll A\ll\min(\rho,LJ).}                                      \tag{1}
~~~

There is a stronger bound for small slopes. For finite $\lambda=\lambda_n$ write

~~~math
   G=1+\ln^+(1/\lambda),\qquad b=\min(1,\lambda/G).
~~~

For a sufficiently small absolute $c_0>0$ we have

~~~math
       \boxed{\displaystyle
        \lambda\le c_0 L\quad\Longrightarrow\quad
         A\gg\frac{L^2}{H T^2\lambda b}.}                              \tag{1a}
~~~

The determinant on the right of (1) uses only the irreducible polynomial, even when the relation lattice has many other common factors. In particular for $\lambda\le1$ we obtain

~~~math
             J\gg\frac{G L}{H T^2\lambda^2},\qquad
             \ln d\gg\rho\gg\frac{G L^2}{H T^2\lambda^2}.              \tag{2}
~~~

For example, at any fixed ratio $T>1$, a bounded minimum slope would force the mean negative log modulus to be at least of order $L/H$. The [general negative moment bound (5)](negative-moments-with-an-arbitrary-integral-numerator.md#removing-cancellation-between-two-integer-polynomials) gives order $U$.

## Consequences for ordinary binary sums

For all

~~~math
                d\le n\le d\sqrt{\frac{L}{H A}},
~~~

every fiber of the binary sum on **any mask** of $w$ positions in the word has at most $\exp(O(w H^c))$ elements for an absolute $c>0$. Consequently the distinct sums on that mask number at least $\exp(w(\ln2-O(H^c)))$. In particular, if $\rho\le K U L$ for fixed $K$, this applies through width $c_K dU$. There is no restriction on the auxiliary factors that could occur in binary differences.

Indeed (1) gives $\lambda_n\gg L$. Pad by zeros to use the same lower bound on the mask. Subtract one word in the fiber and scale the relation lattice by $e^{-v}$ with $v=c_1 L\le\lambda_n$ and fixed $c_1>0$. Every sublattice has covolume at least one and the scaled differences have length at most $e^{-v}\sqrt w$. The [weakly stable Gaussian count](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#the-number-of-possible-lifted-words) gives log cardinality $O(w v e^{-2v})$ as required. More generally if $HT^2 A=o(L^2)$, the same proof gives $\exp(o(w))$ for the maximum fiber on every mask since $\lambda_n\to\infty$.

There is also an explicit growth rate beyond this range. Let $R=\max(1,T\sqrt{HA}/L)$. The negative log peak of the sum on any mask of $w$ positions satisfies

~~~math
                 -\ln\max_y\Pr(Y=y)\gg
                       \frac{w\sqrt{1+\ln R}}{R},                     \tag{2a}
~~~

where $Y$ uses independent fair bits on that mask. Indeed $\lambda_n\gg\sqrt{1+\ln R}/R$ is immediate if $\lambda_n\ge R^{-1/2}$. Otherwise (1a) gives $\lambda_n^2\gg G/R^2$ with $G\ge1+\tfrac12\ln R$. Every nonzero relation sublattice on the mask has at least the full minimum slope by zero padding, so the [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives a negative log peak at least $w\min(\ln\sqrt2,\lambda_n)/48$.

For a finite-field consequence take $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$ modulo $p$. Let $a$ be the negative log peak per bit of the ordinary sum. If $a$ is sufficiently small, the [ordinary marking argument (4)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) gives a marked nontorsion unit polynomial $P$ dividing every row of the greatest-rank lattice attaining the modular minimum slope. Indeed that slope is at most $48a$, so $H\le48a$, and $\lambda_n$ at a complex root of this $P$ is also at most $48a$. Thus (2) applies with $G\gg 1+\ln(1/a)$ and gives

~~~math
         \boxed{\displaystyle
              a\gg\frac{d L\sqrt{1+\ln(1/a)}}{n\sqrt{H\rho}},
              \qquad a\gg\frac{d\sqrt{L(1+\ln(1/a))}}{n\sqrt{H J}}.}   \tag{3}
~~~

These statements give lower estimates on actual binary growth. They leave open the case of large angular energy relative to the width.

## Two comparisons for the energy

The lower bound $A\gg UL$ follows from the [fine width estimate](transferring-angular-energy-to-a-prescribed-positive-log-measure.md#one-density-and-its-images-at-powers) by monotonicity. The determinant lower bound there uses only the [fourth-root estimate](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree), valid without any restriction on ratios.

For the discriminant bound, the [complementary minors formula (4)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality) gives the squared volume of $w$ shifts as the sum of squared maximal minors of the remainder matrix on $w+d$ monomials. Multiply it on the left by the Vandermonde evaluation matrix at the roots of $P$. Cauchy–Binet and Hadamard on the resulting rows give

~~~math
      \exp(2D_P(w))\,|\mathrm{disc}(P)|
                   \le(w+d)^d\exp(2(w+d-1)H).
~~~

At $w=\lceil dH^{-9}\rceil$ this gives $A\le\rho+O(L)$ and hence $A\ll\rho$.

Use $V(x)=-\ln|2\sin\pi x|$ and write $\mu_F$ for the sum of the Poisson probability measures at the angles of the roots of $F$ with radii $\exp(-|\ln|\beta||)$, using atoms at radius one. For real bounded densities use the positive semidefinite pairing $`\langle f,g\rangle=\int f(V*g)`$ and $`\|f\|_V^2=\langle f,f\rangle`$. At width $w$ sufficiently large compared with $D=\deg F$ the [variational formula (2)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) supplies $0\le\nu_F\le w+D$ of mass $D$, and $\eta_F\ge0$ with

~~~math
  \begin{aligned}
       V*\mu_F &\ge V*\nu_F-\eta_F,
       \\ E_F(w)&\le w\eta_F+\tfrac12\|\nu_F\|_V^2
              \le E_F(w)+D/2,\qquad
       E_F(w)\le\int \nu_F (V*\mu_F).
  \end{aligned}                                                       \tag{4}
~~~

These bounds also hold for a nonmonic polynomial with nonzero constant coefficient by dividing by its leading coefficient. Both $E_F$ and the folded measure are unchanged. With $F=P$ and $w=K d$ for a sufficiently large fixed integer $K$, this gives $E_P(Kd)\ll d(J+H)$ since $`V*\mu_P=H-\ln|P|`$. The [comparison of widths (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) now gives $A\ll L(1+J)$, proving $A\ll LJ$ by the lower bound for $A$.

## Test polynomials of full irreducible degree

First assume $P$ is not a polynomial in $X^a$ for $a>1$. Let $P_j$ be the minimal polynomial of $\alpha^j$. For each odd prime $q\le 8L^2/H^2$ we construct a monic integral test polynomial $B_q$ with the following properties for some integer $1\le h_q\le q$.

* $B_q$ is a product of $h_q$ distinct irreducible factors of degree **exactly** $d$. All their roots have absolute logarithmic Weil height $qH/d$, so the tests are pairwise coprime.
* $\ln|\mathrm{Res}(P,B_q)|\ge h_q d\ln q$.
* At $w=\lceil dH^{-5}\rceil$ we have

~~~math
                      E_{B_q}(w)\ll h_q^2 d (A+qH).                         \tag{5}
~~~

Write $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. If $e=1$ take $B_q=P_q$, $h_q=1$. Otherwise let

~~~math
                B_q(X)=\frac{P_{q^2}(X^q)}{P_q(X)},
                  \qquad h_q=(q-1)/e .
~~~

Here we omit exactly the untwisted factor. By the [prime-square lemma (3)](a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-degree-drop-at-an-odd-prime), $e<q$ and $K_q=\mathbb Q(\alpha^q)=\mathbb Q(\alpha^{q^2})$. Taking a relative norm and using $\gcd(e,q)=1$ shows that $\alpha^q$ has a $`q`$th root in $K_q$. Its ratio to $\alpha$ is a primitive $`q`$th root $\zeta$, so $\mathbb Q(\alpha)=K_q(\zeta)$. Every remaining root, up to conjugacy, is $y=\alpha^q\zeta^j$ with $q\nmid j$. Then $\mathbb Q(y)$ contains $K_q$ by taking $`q`$th powers, and hence contains $\zeta$. Thus $\mathbb Q(y)=\mathbb Q(\alpha)$, giving the asserted degrees. The roots are distinct by separability and the height assertion follows from invariance under roots of unity.

For $e=1$, Frobenius gives $P_q\equiv P\bmod q$. For $e>1$ the minimal polynomial of $y$ reduces to $P$ modulo $q$ too. Indeed taking $`q`$th powers of all its roots yields each conjugate of $\alpha^{q^2}$ exactly $e$ times. The same list results from taking $`q^2`$th powers of the roots of $P$, and both operations preserve the respective polynomials modulo $q$. Thus each factor of $B_q$ evaluated at $\alpha$ is in $q\mathbb Z[\alpha]$, proving the resultant bound by norms.

For (5), the [interleaving estimate (8)](interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at stride $j$ and block width $2w$ gives, with $e_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]$,

~~~math
     e_j E_{P_j}(w)\le E_P(2jw)+d jH/e_j
                    \qquad (j=q,q^2).
~~~

The first $e_j$ sorted polynomials are all $P_j$ and the rest constant. The first term on the right is $O(dA)$ by monotonicity and the [width comparison (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Indeed $2jw\ll dH^{-9}L^4$, so even beyond the defining width of $A$ the ratio of the two logarithms of width divided by degree is bounded. This proves (5) for $e=1$. Otherwise $e_q=e_{q^2}=e$. Splitting the shifts of $P_{q^2}(X^q)$ into orthogonal residue classes gives

~~~math
  E_{P_{q^2}(X^q)}(w)\le q E_{P_{q^2}}(w)
                      \ll \frac qe dA+\frac{q^3}{e^2}dH .
~~~

Since $h_q=(q-1)/e\ge1$, the last bound is $O(h_q^2 d(A+qH))$. The same holds for $E_{P_q}(w)$. Use the [signed log modulus comparison (3)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) to bound the energy of their quotient. Explicitly the centered log modulus of $B_q$ is the difference of the two centered log moduli. Testing with $\nu_{B_q}$ gives, for $Z=E_{B_q}(w)+\deg B_q/2$,

~~~math
       Z\ll\sqrt{Z h_q^2 d (A+qH)}+h_q^2 d (A+qH) .
~~~

Here the degrees are $O(h_q d)$ and all fit in (4). Absorbing the square root proves (5) in the required range.

## A small lattice slope forces large energy at the irreducible factor

Write $\lambda=\lambda_n$ and assume it is finite. Take a greatest-rank attaining lattice at threshold $\lambda$, and let $F$ be the primitive positive-leading gcd of its rows. By the [shift argument (8)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#a-comparison-at-the-original-multiplier), $P\mid F$, $F(0)\ne0$, $D=\deg F<n$ and $D_F(2n-D)\le(2n-D)\lambda$. Thus, with $H_F=\ln M(F)$,

~~~math
         H\le H_F\le\lambda,\qquad D\ll n b,\qquad
                   D_F(n)\le 2n\lambda .                               \tag{6}
~~~

For the degree estimate use the [disjoint block bound](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots), valid also for nonmonic primitive polynomials. It gives $D_F(n)\gg D\ln(1+n/D)$ since the ambient width is $n+D\ge2D$. Hence $D\ll n\lambda$ first, then $\ln(1+n/D)\gg G$, giving $D\ll n b$ since also $D<n$. At width $Kn$ in (4), subadditivity and (6) imply

~~~math
            \|\nu_F\|_V^2\ll n\lambda,\qquad \eta_F\ll\lambda .
~~~

We may assume

~~~math
       \lambda\le c_0 L,\qquad
       A<\frac{L^2}{H T^2\lambda b},                                    \tag{7}
~~~

since outside this range (1a) is immediate. Write $X=c_1 L/(H T b)$ with $0<c_1<1$ a small fixed constant. In particular for $\lambda\le1$ this takes $X=c_1 L G/(H T\lambda)$. We have

~~~math
        H(Tb)^2\ll \frac{Lb}{U\lambda}\le L/U=o(1),
        \qquad X\le 2L^2/H^2,\qquad \ln X\asymp L.
~~~

Indeed the first bound uses $A\gg UL$ and (7). It gives $X\gg c_1 H^{-2/3}\sqrt L$, while $T\ge1$ and $b\ge H/(1+L)$ give the upper bound. Take all primes $X\le q\le4X$ for which $B_q$ is coprime to $F$. There are $s\asymp X/L$ by the [elementary prime count](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Indeed the number excluded is at most $D/d\ll T b=o(X/L)$ since every irreducible factor of every test has degree $d$ and the tests are pairwise coprime. Omitting the untwisted factor in the degree-drop construction was needed for this count.

Apply (4) to $B_q$ at the width in (5) and put $u_q=\nu_{B_q}/h_q$. We have

~~~math
            \|u_q\|_V^2\ll d (A+XH),\qquad
        \eta_{B_q}/h_q\ll X(A+XH)H^5=o(XH).
~~~

Indeed $h_q\le4X$ and $A\ll L^3/H^3$, the latter by (7) since $\lambda b\ge H^2/(1+L)$. The [folded resultant comparison](negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) combined with (4) gives for any two coprime integer polynomials $F_0,J_0$ in this construction

~~~math
    \langle\nu_{F_0},\nu_{J_0}\rangle
       \le \deg F_0\,(H_{J_0}+\eta_{J_0})
           +\deg J_0\,(H_{F_0}+\eta_{F_0})
           -\ln|\mathrm{Res}(F_0,J_0)|.
~~~

The widths can differ. Multiplicativity of resultants and $P\mid F$ preserve the forced lower bound on $\ln|\mathrm{Res}(F,B_q)|$. Since $H_{B_q}=h_q q H$, this proves

~~~math
 \begin{aligned}
   \langle \nu_F,u_q\rangle
      &\le -d\ln q+O(d\lambda+D XH)\le-c dL,
   \\ \langle u_q,u_r\rangle&\le C d XH\qquad(q\ne r),
 \end{aligned}                                                        \tag{8}
~~~

where the second line is an upper bound only. Choose $c_1,c_0$ sufficiently small in the first line using $DXH\ll c_1 d L$ by (6) and $\ln q\ge L/2$ for sufficiently small $H$. Now apply Cauchy–Schwarz to $\nu_F$ and the sum of the $u_q$. It gives

~~~math
        s^2 d^2 L^2\ll n\lambda \big(s d (A+XH)+s^2 d XH\big),
             \qquad L^2\ll T\lambda(A/s+XH).
~~~

The last term is $c_1 L\lambda/b$. Since $\lambda/b=\max(\lambda,G)\le 1+L$ by (6)–(7), we can absorb it by taking $c_1$ sufficiently small. Thus $A\gg s L^2/(T\lambda)\gg L^2/(HT^2\lambda b)$, proving (1a). This implies the first estimate of (1) since $b\le1$.

## Full substitutions

For a general minimal polynomial write $P=P_0(X^a)$ with $a$ maximal and $d_0=d/a$. The unit $\alpha^a$ has minimal polynomial $P_0$ and log measure $H$. The first $a$ powers of $\alpha$ starting at one are linearly independent over $\mathbb Q(\alpha^a)$. Thus the relation lattice on $n$ positions is the orthogonal direct sum of the relation lattices at $\alpha^a$ on the residue classes modulo $a$. Its minimum slope is at least that of the longest class, of width $n_0=\lceil n/a\rceil$. Indeed for any sublattice take the kernel and image of projection to one class at a time. Its determinant is at least the product of their determinants, since orthogonal projection contracts the orthogonal quotient by the kernel. Shorter classes embed into the longest.

We have $n_0/d_0\le 2T$. Splitting the shifts into the same classes gives $E_P(aw)=aE_{P_0}(w)$. In particular $1+E_{P_0}(\lceil d_0 H^{-9}\rceil)/d_0\le 2A$ by monotonicity and subadditivity, since $a\lceil d_0 H^{-9}\rceil\le2\lceil dH^{-9}\rceil$. If $\lambda_n\le c_0 L$, the slope at $P_0$ and width $n_0$ is at most $\lambda_n$. The function $\lambda\mapsto\lambda b$ is increasing. Thus applying (1a) at $P_0$ proves (1a) and hence (1) in general.

## The signed logarithms on an entire list

The bound at the original multiplier has a consequence for the [smallest moduli on one circle](the-smallest-log-moduli-on-one-circle-of-powers-or-rotations.md#two-lists-and-one-estimate). Here assume that no two distinct conjugates have torsion ratio. In either list of that theorem, with $s$ members and $1\le k\le s/2$, write $\mathcal T_k$ for the pointwise mean of the $k$ largest entries. Then

~~~math
       \int \mathcal T_k\big(-\ln|Q_i(z)|\big)\,dx
           \gg \frac{A}{L}\ln\big(2+\min(B,s/k)\big),                   \tag{9}
~~~

where $B=U^4$ for all $s$ rotations, and $B=U$ for any sublist of the good powers in that theorem. Consequently whenever $\lambda_n\le c_0 L$, the right side is at least a constant times

~~~math
               \frac{L}{H T^2\lambda b}\ln\big(2+\min(B,s/k)\big)
~~~

by (1a), using $\lambda=\lambda_n$ and the same $b$ as there. The constants for the powers may depend on the fixed interval parameters there.

Indeed set $w_0=\lfloor c d U^4 L\rfloor$ as in the [one-density transfer (2)–(4)](transferring-angular-energy-to-a-prescribed-positive-log-measure.md#one-density-and-its-images-at-powers). The [comparison of widths (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_P(w_0)\gg dA$, since $\ln(w_0/d)\asymp L$ and $A\to\infty$. Thus the original optimizing energy in that transfer is $\gg d A$. At each good power its push retains at least $1/27$ of the original energy by the [three-factor selection](a-positive-proportion-of-powers-in-every-short-log-measure-interval.md#three-factors-with-bounded-multiplicity). The transfer gives $E_{Q_i}(\lfloor td\rfloor)\gg d A\ln(t)/L$ for every sufficiently large constant through $t\le U$. For rotations the same holds through $t\le U^4$ by the width comparison at $P$ itself.

Consequently the optimizing energies in [equation (4) of the signed bound](the-smallest-log-moduli-on-one-circle-of-powers-or-rotations.md#the-arithmetic-input-at-a-common-width) are $\gg d A\ln(t)/L$ at its test width. Its error absorptions still hold since $A/L\gg U$. The proof there through (10) gives the sum of these optimizing energies divided by $sd$ as a lower bound up to a constant factor and a bounded additive cost. This proves (9).
