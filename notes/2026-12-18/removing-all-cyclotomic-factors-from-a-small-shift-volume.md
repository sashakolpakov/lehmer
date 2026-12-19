# Removing all cyclotomic factors from a small shift volume

Suppose the minimum lattice slope at an ordinary multiplier is small and below twice the least positive log measure available in the word length. Its **entire excess over the log measure of the marked unit** is comparable to the Gram excess of the marked irreducible polynomial divided by the word length. This works at the original prime, with no exception for torsion ratios between conjugates. The point is to rule out a potentially cheaper lattice obtained by adjoining any collection of cyclotomic factors.

## The polynomial comparison

For a monic integer polynomial $A$ with unit constant term let $d_A=\deg A$, $H_A=\ln M(A)$, and put

~~~math
                 E_A(n)=D_A(n)-nH_A ,
~~~

where $D_A(n)$ is the log volume of the first $n$ coefficient shifts of $A$. Both quantities vanish for the polynomial $1$. The excess is nonnegative, nondecreasing and subadditive by Jensen on orthogonalized monic shifts and projection of a second block off the first.

**Theorem.** Let $P$ be the minimal polynomial of any nontorsion algebraic unit, $t\ge1$ an integer and $C$ any product of cyclotomic polynomials, allowing repetitions. Set $Q=P^t$, $F=QC$, $D=\deg F$ and $H=H_F=tH_P$. Uniformly at all $n\ge D$,

~~~math
 \boxed{\displaystyle
          E_Q(n)+E_C(n)\ll E_F(n)+D(1+H).}                            \tag{1}
~~~

If $H\le(\ln 2)/4$ the right hand side can be replaced by $O(E_F(n))$. The constants are absolute.

Indeed $D_F(D)\ge D\ln 2/2$ by the [two-block estimate in (6)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots). This proves the last assertion from (1). We will prove (1) when $n\ge K D$ for a sufficiently large absolute integer $K$. Applying this version at $Kn$ and using monotonicity and subadditivity gives the stated range.

## Testing a quotient of coprime polynomials

Use the normalized circle and $V(x)=-\ln|2\sin\pi x|$. For each polynomial write

~~~math
 f_A(x)=\ln|A(e^{2\pi i x})|-H_A=-V*\mu_A,
 \qquad \mathcal E(v)=\int (V*v)v=\sum_{l\ge1}|\widehat v_l|^2/l ,
~~~

where each root contributes to $\mu_A$ the Poisson probability at its argument with radius $\exp(-|\ln|\alpha||)$, a point mass at radius one. For $n\ge K_0d_A$ with a sufficiently large absolute constant $K_0$, put

~~~math
 L_A(n)=\sup_{0\le v\le n+d_A,\ \int v=d_A}
                    \left(-\int v f_A-\tfrac12\mathcal E(v)\right).
~~~

Use $L_1=0$. The [density estimate (4) and variational formula](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give a maximizer $\nu_A$ and $h_A\ge0$ with

~~~math
 \begin{aligned}
      V*(\mu_A-\nu_A)&=h_A-\bar h_A,\qquad \bar h_A=\int h_A,
 \\ E_A(n)\le L_A(n)&=n\bar h_A+\tfrac12\mathcal E(\nu_A)
                                   \le E_A(n)+d_A/2 .
 \end{aligned}                                                         \tag{2}
~~~

For roots on the circle use the [weak limit in (2)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound). The maximizing identity passes to the limit since the potentials converge strongly in $L^2$, the densities weakly there, and the energies converge. In particular $-\int\nu_A f_A\ge L_A(n)$.

Omit $n$ from $L$ at this common width. For any two polynomials in the range of (2),

~~~math
      \left|\int\nu_A f_B\right|
          \le 2\sqrt{L_A L_B}+3L_B .                                   \tag{3}
~~~

Indeed use Fourier Cauchy–Schwarz for the pairing of $\nu_A,\nu_B$. The remaining cost is at most $(n+2d_A)\bar h_B$. If $A,B$ are coprime, the [folded resultant calculation](negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) also gives

~~~math
            \int\nu_A f_B\ge -d_AH_B-d_B(H_A+\bar h_A).
~~~

It applies to reducible polynomials and repeated roots since the resultant is a nonzero integer and the potential comparison $`V*\nu_A\le V*\mu_A+\bar h_A`$ holds everywhere.

Consequently if $B/A$ is in lowest terms and $f_B-f_A$ is a signed sum of a bounded number of functions $f_R$ with $L_R\ll Z$, then

~~~math
                  L_A+L_B\ll Z+d_A H_B+d_B H_A.                       \tag{4}
~~~

In fact testing the difference against $\nu_A$ gives a lower bound $L_A/2-d_AH_B-d_BH_A$ since $d_B\bar h_A\le L_A/2$. Its absolute value is $O(\sqrt{L_A Z}+Z)$ by (3). Absorb the square root and reverse the roles. We also use the simple consequence that $L_A\ll Z$ whenever $f_A$ itself is such a signed sum. This follows by the same test without any resultant.

## Three residue classes remove the cyclotomic contribution

First suppose $P$ is not a polynomial in $X^3$. For each $w\ne0$ give $G_i$ the $`i`$th largest multiplicity in $F$ among the three cube roots of $w$, including zeros. These are monic integral polynomials with unit constant term. Their degrees sum to $D$ and their log measures sum to $3H$. By [interleaving (8)](interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with stride three and block width $2n$,

~~~math
            \sum_{i=1}^3 E_{G_i}(n)\le E_F(6n)+3DH
                                   \le 6E_F(n)+3DH.
~~~

Also $E_{G_2(X^3)}(n)\le3E_{G_2}(n)$ by the three orthogonal classes of shifts. Thus for $Z=E_F(n)+D(1+H)$ all factors on the right of

~~~math
       \frac{B(X)}{A(X)}
          =\frac{G_1(X)G_3(X)G_2(X^3)}{F(X)G_2(X)^2}                   \tag{5}
~~~

have $L\ll Z$. Take the quotient in lowest terms. All degrees here are at most $5D$ and all log measures are $O(H)$, so (4) gives $L_A+L_B\ll Z$.

**Every cyclotomic factor cancels in (5).** Write $a_r$ for the multiplicity at primitive roots of order $r$ in $C$. For $3\nmid r$ the three preimage multiplicities are $a_r,a_{3r},a_{3r}$. For $3\mid r$ all three equal $a_{3r}$. Thus $G_2$ has multiplicity $a_{3r}$ in either case. The sum of the outer two multiplicities is respectively $a_r+a_{3r}$ or $2a_{3r}$, while $G_2(X^3)$ contributes respectively $a_{3r}$ or $a_r$. This gives $a_r+2a_{3r}$ on both sides of the cancellation for every $r$.

Let $R$ be the minimal polynomial of the cube of a root of $P$. Every root of $R$ has the same number $e$ of preimages in $P$ by conjugacy. If $e=3$ then $P=R(X^3)$, excluded for now. No root of $R$ is a root of $R(X^3)$ since their absolute logarithmic heights differ by a factor of three and are positive.

* If $e=1$, only $G_1$ contains the factor $R^t$. Thus $B/A=R^t/P^t$ in lowest terms, giving $L_Q\ll Z$.
* If $e=2$, the first two $G_i$ contain $R^t$ and the third does not. Put $J=R(X^3)/P$. Then $B/A=J^t/R^t$ in lowest terms. We have $L_{J^t}+L_{R^t}\ll Z$, hence also $L_{R(X^3)^t}\ll Z$ by orthogonal classes and (2). Apply (3) to $f_Q=f_{R(X^3)^t}-f_{J^t}$ to obtain $L_Q\ll Z$.

This proves the bound for $Q$ when there is no full cubic substitution.

## Removing any number of full substitutions at once

Let $s$ be the largest power of three for which $P=P_0(X^s)$ with $P_0$ integral, necessarily irreducible. Write $F_{[s]}$ for the monic polynomial obtained by raising every root to the power $s$, **keeping summed multiplicities**. It has degree $D$, log measure $sH$ and nontorsion part $P_0^{st}$. There is no loss per level of substitution because

~~~math
                     L_{F_{[s]}}(n)\le s L_F(n).                      \tag{6}
~~~

Indeed let $\pi$ be the pushforward under multiplication by $s$ on the circle. Then $\mu_{F_{[s]}}=\pi\mu_F$, and pushing the relation in (2) gives

~~~math
      V*(\pi\mu_F-\pi\nu_F)=s(\pi h_F-\bar h_F),\qquad
                       \mathcal E(\pi\nu_F)\le s\mathcal E(\nu_F).
~~~

Both follow from $`\widehat{\pi v}_l=\widehat v_{sl}`$. For any admissible test density $v$ the part of the objective involving $\pi\nu_F$ and $-\mathcal E(v)/2$ is at most $\mathcal E(\pi\nu_F)/2$ by completing the square. The remaining integral is at most $sn\bar h_F$ by positivity and the cap, proving (6).

We may increase $n$ to $w=s\lceil n/s\rceil\le2n$. Apply the preceding case to $F_{[s]}$ at $w$, using (6), (2) and subadditivity to obtain

~~~math
                 E_{P_0^{st}}(w)\ll sZ .
~~~

For any polynomial $U$ the variational formula gives $L_{U^s}(w)=s^2L_U(w/s)$ by dividing each admissible density by $s$. Consequently

~~~math
 \begin{aligned}
       E_Q(n)&\le E_Q(w)=sE_{P_0^t}(w/s)
                \le s^{-1}L_{P_0^{st}}(w)\ll Z .
 \end{aligned}
~~~

The equality uses the $s$ orthogonal residue classes of shifts. Finally $L_Q\ll Z$ by (2), so testing $f_C=f_F-f_Q$ by (3) gives $E_C(n)\ll Z$. This proves (1).

## A comparison at the original multiplier

For integer $n\ge2$ write $H_{n-1}$ for the smallest positive log measure of a nontorsion unit of degree below $n$, using infinity for an empty class. Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ have order at least $n$ in $\mathbb F_p^\times$. Let $\lambda$ be the minimum of log covolume divided by rank over nonzero lattices of integer relations on $1,x,\ldots,x^{n-1}$. There is an absolute $c_0>0$ such that if

~~~math
                     \lambda<\min(c_0,2H_{n-1}),
~~~

then the primitive gcd of the rows of the greatest-rank minimizing lattice has **just one nontorsion factor** $P$, with multiplicity one. It is monic, $P(x)=0\bmod p$ and

~~~math
                  \boxed{\displaystyle
                \lambda-H_P\asymp E_P(n)/n.}                           \tag{7}
~~~

The same conclusion holds under the weaker condition $\lambda<H_P+H_{n-1}$ once a marked nontorsion factor $P$ of that gcd is known and $\lambda<c_0$.

Here is a useful direct way to pass from a minimizing lattice to its gcd. It also works below in the kernel of divisibility by a polynomial with nonzero constant term. At a threshold $v$ take the greatest-rank minimizer $M$ of

~~~math
               (n-\mathop{\mathrm{rank}}M)v+\ln\det M
~~~

inside the kernel. Suppose $M\ne0$ and write $F$ for its primitive positive-leading gcd of degree $D$. By the [minimizing lattice argument](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase), $M$ uses both end positions, so $F(0)\ne0$, and every rank-$`r`$ orthogonal quotient of $M$ by a primitive sublattice has covolume at most $e^{rv}$. Add the shifted lattices $X^i M$ for $0\le i\le n$ at width $2n$. Each new rank gain $r$ multiplies the covolume by at most $e^{rv}$, since projection off the existing span contracts such a quotient and enlarging the lattice inside that span can only decrease covolume.

The rational span of the sum is all multiples of $F$ at width $2n$. Indeed divide by $F$ and use a row of degree $n-1-D$ after division. Its shifts supply all its multiples in width $2n-D$. The other divided rows generate the unit ideal modulo that row by the gcd property, so their shifts already span the remaining quotient. The saturated lattice has as a basis all $2n-D$ shifts of $F$ by Gauss's lemma. Thus

~~~math
                      D_F(2n-D)\le(2n-D)v.                             \tag{8}
~~~

Here $D_F$ uses the same coefficient volume definition even for nonmonic $F$.

At $v=\lambda$ the tie rule gives the lattice attaining the minimum slope. The [ordinary cycle estimate and marking proof (4)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) show that $F$ is monic with unit constant, $H_F<\lambda$, and a nontorsion factor $P$ reduces to zero at $x$. Thus the height hypothesis gives $F=PC$ with $C$ cyclotomic. By (8) and (1),

~~~math
            E_P(n)\ll E_F(n)\le (2n-D)(\lambda-H_P).
~~~

The two-block bound and (8) imply $D\ll n\lambda$, hence $d_P\le n/2$ for small $c_0$. Conversely the first $n-d_P$ shifts of $P$ are themselves relations, so $\lambda-H_P\le E_P(n-d_P)/(n-d_P)$. This proves (7).

In particular the ordinary log support divided by $n$ is comparable to $H_P+E_P(n)/n$ in this regime by the [first slope estimate (10)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) and [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). The excess comparison (7) is at the level of the slope itself.

## An additional factor in binary readings of powers

Let $\alpha$ be a nontorsion algebraic unit with no torsion ratios between distinct conjugates. Put $d=[\mathbb Q(\alpha):\mathbb Q]$, $h=\ln M(\alpha)>0$, $U=h^{-1/3}$ and let $P_m$ denote the minimal polynomial of $\alpha^m$. Fix $0<a<b$ and $0<\beta<1/3$. For every interval $I\subseteq[a,b]$ of length at least $h^\beta$, take the positive fraction of indices $m$ with $mh\in I$ supplied by the [power interval theorem (1)](a-positive-proportion-of-powers-in-every-short-log-measure-interval.md#statement). Provided $h$ is sufficiently small, for each of these $m$ and every

~~~math
          A\le T\le U,\qquad n=\lfloor Td\rfloor,\qquad
                     v=c U\ln(T)/T
~~~

with $A$ sufficiently large and $c>0$ sufficiently small depending only on the fixed parameters, the following alternative holds for ordinary binary words of width $n$ evaluated at $\alpha^m$.

* Every fiber has at most $\exp(O(n v e^{-2v}))$ words.
* One can choose a common primitive irreducible integral polynomial $J$ of degree below $n$, distinct up to sign from $P_m$, with nonzero constant and nontorsion roots, such that **every** fiber gives at most $\exp(O(n v e^{-2v}))$ different integer polynomial classes modulo $J$. Moreover $H_J+mh\le v$.

The first alternative implies log support at least $n(\ln2-O(v e^{-2v}))$. In the second, $J$ divides every row of the nonzero greatest-rank minimizing lattice at threshold $v$. Here $H_J=\ln M(J)$ includes its leading coefficient, which need not be a unit. The same alternative works for $m=1$ by the [original intermediate-width lower bound](the-abel-sum-of-spacings-at-dyadic-ranks.md#what-a-small-log-measure-forces).

To prove this, the supplied bound is $E_{P_m}(n)\gg dU\ln T$. We claim for **every** $F=P_m^t C$ of degree $D<n$, with $t\ge1$ and $C$ cyclotomic as above,

~~~math
                    D_F(n)\gg t\,dU\ln T.                               \tag{9}
~~~

Indeed $D_F(n)\ge nH_F$ and $D_F(n)\ge D\ln2/2$. Therefore (1) gives $E_{P_m^t}(n)\ll D_F(n)$. To compare with one copy, increase the width to $kn$ with $k$ a sufficiently large absolute integer. By subadditivity, (2), and the scaling of $L$,

~~~math
 \begin{aligned}
          kt E_{P_m^t}(n)+td/2
                &\ge L_{P_m^t}(ktn)=t^2 L_{P_m}(kn)
                 \ge t^2 E_{P_m}(n).
 \end{aligned}
~~~

This proves (9) since $U$ tends to infinity.

Now choose $M$ at threshold $v$ inside the relation kernel of divisibility by $P_m$. If $M\ne0$ then its gcd $F$ is divisible by $P_m$ and satisfies (8) and $H_F\le v$ by Jensen. If $F$ had only this one distinct nontorsion factor, (9) would contradict $D_F(n)\le 2nv$ by the choice of $c$. Hence there is another factor $J$ as claimed.

In either case project the relation kernel off the span of $M$ and scale by $e^{-v}$. The resulting lattice has all sublattice covolumes at least one by minimality. Inside any fiber, subtract a fixed word in that fiber. The scaled projections have norm at most $e^{-v}\sqrt n$ and the [Gaussian projection count](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#the-number-of-possible-lifted-words) gives at most $\exp(O(n v e^{-2v}))$ different projections, since $v$ tends uniformly to infinity. Equal projections imply equal words when $M=0$, and equal classes modulo $J$ otherwise by primitivity inside the kernel. This proves the alternative.

The comparison removes the possibility that cyclotomic factors alone lower the cost by an unbounded factor. Cancellation involving several different nontorsion factors still has to be controlled for a uniform ordinary growth bound.
