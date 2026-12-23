# A longer starting width for doubling at small measure

## The bound

Let $\theta$ be a nontorsion algebraic unit with minimal polynomial $P$, degree $d$ and log Mahler measure $H$. Assume $d\to\infty$ and $H\to0$. Set

~~~math
 L=\ln d,\qquad \ell=\ln L,\qquad
 \sigma=\max(1,\sqrt{HL\ell}),\qquad R=\max(\ell,\sigma),\qquad
 A_N=\sum_{i=0}^{N-1}\{0,\theta^i\}.
~~~

There are no restrictions on quotients of conjugates. We enlarge the width in the [stable recurrence construction](a-stable-recurrence-with-few-extra-roots.md) to pay for the extra roots of unity. This part works for every $H\to0$. For the entropy estimate we require the additional condition $HT\to0$ below.

**Theorem.** For a sufficiently large absolute $C$, take any real $T$ with

~~~math
                    CR\le T\le L,\qquad HT\to0.
~~~

Uniformly at all integers $N\ge d\exp(2T)$ we have

~~~math
 \boxed{\displaystyle
     \ln\frac{|A_N+A_N|}{|A_N|}
       =d\ln 2+
          O\left(d\left(\eta+\frac{\sigma}{T}
                             \ln\frac{\mathrm e T}{\sigma}\right)\right),
 \qquad \eta=\max\left(\frac1T,(HT)^{1/12}\right).}                    \tag{1}
~~~

For any fixed positive integer $j$ the same estimate holds for the sum of $j$ copies with main term $d\ln j$ and an implied constant depending on $j$.

In particular, $H^3L\ell\to0$ gives $HR\to0$. At $T=CR$ this proves an absolute $O(d)$ bound on the log doubling at all the indicated widths. The error in (1) is $o(d)$ whenever $\sigma=o(T)$, including when $T/R\to\infty$ or when $T=CR$ and $HL=o(\ell)$. The first option is available under $H^3L\ell\to0$ by letting $T/R$ grow sufficiently slowly, since $R=o(L)$.

## A stable recurrence for arbitrary rates tending to zero

For this section assume only $CR\le T\le L$ and $H\to0$. For a polynomial $F$ of degree $`d_F`$ let $`\mathcal T_F(w)`$ be the lattice of its fitting shifts in coefficient width $w$, generated over the integers. Put

~~~math
    H_F=\ln M(F),\qquad
    E_F(v)=\ln\det\mathcal T_F(v+d_F)-vH_F.
~~~

Determinants of lattices are covolumes in their spans. We will obtain a monic integral multiple $Q$ of $P$ with $Q/P$ a product of cyclotomic polynomials, allowing multiplicities. Write $D=\deg Q=d+a$. We prove

~~~math
   a\ll d\sigma/T,\qquad
   d e^T\le m\le 3d e^T,\qquad \lambda=2H,                             \tag{2}
~~~

where $m$ is an integer such that

~~~math
   \begin{aligned}
   \det U&\ge e^{-\lambda r}
       &&\text{for every rank-}r\text{ sublattice }U
                          \text{ of }\mathcal T_Q(m)^\vee,
   \\ \ln\frac{\det\mathcal T_Q(m+1)}{\det\mathcal T_Q(m)}&\le\lambda .
   \end{aligned}                                                       \tag{3}
~~~

The dual is taken in the span. In particular $D=O(d)$ under no rate assumption on the decay of $H$.

### Choosing the recurrence before substitution

Write $`P(X)=P_0(X^e)`$ with $e$ maximal. Then $\beta=\theta^e$ has minimal polynomial $`P_0`$, degree $`d_0=d/e`$ and log measure $H$. Thus $`d_0\to\infty`$ by finiteness at bounded degree and measure. We keep $L,\ell$ defined using the original $d$. The [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) implies $H\gg(\ell/L)^3$, and the same lower bound holds for every positive log measure of an algebraic unit of degree at most $dL^5$.

Put $`M=\lceil d_0 e^T\rceil`$ and $`X_0=d_0 L`$. For every $0\le v\le 10L\ell M$ the [Vandermonde bound (4)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#determinants-and-a-multiple-near-the-required-length) gives

~~~math
  E_{P_0}(v)\le\tfrac12d_0\ln(1+v/d_0)+\tfrac12d_0\ln d_0+(d_0-1)H
                   \ll X_0,                                           \tag{4}
~~~

since $T\le L$. At widths $M\le w\le 2M$ minimize $`\ln\det J+\lambda(w-\mathop{\mathrm{rank}}J)`$ over sublattices of $`\mathcal T_{P_0}(w)`$, taking greatest rank at ties. Testing the whole lattice gives codimension at most

~~~math
      d_0+(wH+O(X_0))/(2H)\le (1/2+o(1))w .
~~~

In particular the initial codimension is less than $M$. By [nesting at consecutive widths](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the codimensions decrease weakly, so they coincide at some $`m_0,m_0+1`$ with $`M\le m_0\lt 2M`$. The minimizer at $`m_0`$ is $`\mathcal T_{Q_0}(m_0)`$ for a primitive multiple $`Q_0`$ of $`P_0`$ with nonzero constant term. Indeed the evaluation kernel is saturated, so the consecutive shifts spanning the minimizing space generate the lattice by Gauss's lemma.

Write $`k=\deg Q_0`$, $`a_0=k-d_0`$, $`g=m_0-k`$. Comparing with $`P_0`$ gives

~~~math
    E_{Q_0}(g)+H a_0+g(H_{Q_0}-H)
                     \le E_{P_0}(m_0-d_0)\ll X_0.                     \tag{5}
~~~

The excess is nonnegative by Jensen and Parseval after orthogonalization, including the leading coefficient in the measure. Thus $`k\ll d_0 L/H\lt d_0 L^5`$, $`g\sim m_0`$ and $`H_{Q_0}-H\ll L e^{-T}`$. Since $T\ge C\ell$, this last bound is $o((\ell/L)^3)$. Both end coefficients are units by $`H_{Q_0}=o(1)`$, and the degree bound excludes any extra nontorsion factor. Take $`Q_0=P_0 A`$ monic with $A$ cyclotomic or a product of cyclotomic factors, possibly empty.

### Estimating the extra degree

Assume $`a_0>0`$. Write $`Y=E_A(m_0)`$. By [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) and subadditivity, $`Y\ll E_{Q_0}(m_0)\le2E_{Q_0}(g)\ll X_0`$. On the other hand the disjoint consecutive power bases give

~~~math
       Y\ge\tfrac{a_0}2\ln\lfloor(m_0+a_0)/a_0\rfloor\gg a_0 T,
            \qquad \ln(m_0/a_0)\ge T-5\ell .                          \tag{6}
~~~

We use the [prime strides and mixed estimate (8)–(10)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#the-prime-strides) with changed parameters. Take $J=L\ell/\sigma$. We have $\ln J\asymp\ell$ and $J\ge\sqrt{L\ell}$ eventually. Of the primes in $[J,2J]$, only $O(\ell/\ln J)$ can lower the degree of $\beta$. Indeed the [degree drop argument](../2026-12-21/a-degree-estimate-for-power-stable-lifts-from-the-additive-dimension.md#a-range-without-a-power-stability-assumption) puts the $`p`$th roots of unity in $\mathbb Q(\beta)$ for each such prime $p$, by maximality of $e$. The simultaneous cyclotomic field has degree the product of $p-1$ over these primes and the [abelian subfield estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) bounds that degree by $O(L^3)$. We retain $t\gg L/\sigma$ primes with full degree.

For precision, take $b=\lfloor g/L\rfloor$, $v=g-b$. Here are the bounds needed in that mixed estimate.

* The [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_A(b)\asymp E_A(v)\asymp E_A(2pv)\asymp Y`$, since $`\ln(b/a_0)`$ and $`\ln(2pv/a_0)`$ differ from $`\ln(m_0/a_0)`$ by $O(\ell)$ and (6) holds with $C$ sufficiently large. The degree term is absorbed by disjoint power bases at the smaller width.
* For the minimal polynomial $`P_p`$ of $\beta^p$ we have $`E_{P_p}(v)\le E_{P_0}(2pv)+p d_0H\ll X_0`$ by the powered layer bound and (4), since $pH\le2\sigma$ and $2pv\le 10L\ell M$. In the notation of the [mixed estimate](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#a-mixed-term-at-all-the-needed-widths), the potential error of the optimizer $\nu$ for $`P_0`$ at $v$ satisfies $`\delta_{P_0}\ll X_0/m_0\ll H`$.
* Thus the averaged pushforward of $\nu$ has energy $`O(X_0/t+d_0\sigma)=O(d_0\sigma)`$ by (9) there. The diagonal energies are $`O(X_0)`$ and different primes give coprime polynomials of log measures $pH$, so the off-diagonal pairings are at most $`O(d_0\sigma)`$. For the auxiliary cyclotomic factor with multiplicity at order $l$ equal to that in $A$ at order $pl$, (8) there gives excess $O(Y/p)$ by the preceding angular comparison. Hence its mixed contribution costs $`O(\sqrt{X_0Y/p})=O(\sqrt{d_0\sigma Y})`$.

In particular (10) there bounds the pairing of $\nu$ with the root measure of $A$ below by $`-O(\sqrt{d_0\sigma Y}+a_0\sigma+d_0Y/m_0)`$. Add to $\nu$ the optimizer for $A$ at $b$. The masses and caps add to exactly those for $`Q_0`$ at $g$. The [degree comparison after (10)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#paying-for-the-extra-degree) now gives, for an absolute $c>0$,

~~~math
     E_{Q_0}(g)\ge E_{P_0}(v)+cY
                  -O\left(\sqrt{d_0\sigma Y}+a_0\sigma
                                      +d_0Y/m_0+d_0+a_0\right).
~~~

All width comparison factors stay bounded independently of $C$ once $C$ is large. By (6), choosing $C$ sufficiently large allows the terms proportional to $`a_0`$ to be absorbed, since $\sigma\le T/C$. Absorb the square root at cost $`O(d_0\sigma)`$ and use (5) and concavity to get

~~~math
     Y\ll d_0\sigma+E_{P_0}(m_0-d_0)-E_{P_0}(v)
       \ll d_0\sigma+X_0(a_0+b)/m_0\ll d_0\sigma .
~~~

The last inequality uses $`a_0\le d_0 L^5`$ and $`b\le m_0/L`$. This proves $`a_0\ll d_0\sigma/T`$.

### Returning to all residues

Optimality at $`m_0`$ gives (3) for $`Q_0,m_0`$ by the [dual and endpoint argument](a-stable-recurrence-with-few-extra-roots.md#the-dual-and-the-endpoint-projections). Take $`Q(X)=Q_0(X^e)`$ and $`m=e m_0`$. Then $`a=e a_0`$ and (2) holds. At width $m$ the shift lattice is the orthogonal sum of $e$ copies of $`\mathcal T_{Q_0}(m_0)`$ by separating positions modulo $e$. At $m+1$ just one copy changes to width $`m_0+1`$, proving the second part of (3). The dual bound persists under orthogonal sums. For two summands intersect the sublattice with the first summand and project it onto the second. The ranks add and the product of the two determinants is at most the original determinant by orthogonal projection. Iterate to prove the first part of (3).

## A final block with adjustable parameters

Now suppose $HT\to0$. We verify the parameter changes in the [finite entropy argument](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#the-largest-atom-for-varying-bit-probabilities) and [extension theorem](rounding-all-prefixes-into-one-entropy-estimate.md#the-extension-theorem). Put

~~~math
           n=\lceil mT^6\rceil,\qquad q=T^2/\eta,\qquad
           s=\eta(1-\eta),\qquad \eta=\max(T^{-1},(HT)^{1/12}).
~~~

Thus $n\le d e^{2T}$ eventually and $\eta\to0$. The key conditions are

~~~math
       \lambda\le 2\eta^{10},\qquad
       \frac{qm}{\eta^2 n}\le \frac1T,\qquad
       \frac{\eta^2}{\lambda T}\to\infty .                            \tag{7}
~~~

Indeed $\eta^{12}\ge HT$ and $\eta T\ge1$.

Use the $n$ columns of $Q$ in the power basis and let $G$ be the sum of their outer products. For independent bits with $j$ copies at each position, all copies at a site having probability $`p_i`$ with $`p_i(1-p_i)\ge s e^{-\eta}`$, the largest atom of the reading has log at most

~~~math
                -\tfrac12\ln\det(2\pi jsG)+O(D\eta).
~~~

Here and below the constants are independent of the positive integer $j$. To check the estimate, the clipped quadratic in the cited proof is $`\min(\|t\|_{\mathbb R/\mathbb Z}^2,\eta)`$ and its coefficient before averaging is

~~~math
      b_0=2js e^{-\eta}\sin^2(\pi\sqrt\eta)/\eta,\qquad
                      b=(1-\eta)b_0=2\pi^2js(1+O(\eta)).
~~~

Averaging a starting interval of length $m$ with Gaussian coefficient $bq$ costs at most the available slack by $qm/(\eta^2n)=o(1)$. The initial dual sum and the one-dimensional comparisons cost in total

~~~math
           O\left(m e^{-c bq}+n e^{-c b\eta/\lambda}\right)=o(D\eta),
~~~

since $bq\gg T^2$, $b\eta/\lambda\gg\eta^2/\lambda$, $\ln(n/D)=O(T)$ and (7) holds. The determinant normalization costs $O(D\eta)$. These are all uses of the scale restrictions in the atom comparison.

For $`p_i`$ in $[\eta,1-\eta]$ with at most $D$ interior exceptions, [tilting and averaging](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#entropy-with-most-probabilities-at-the-two-extremes) give conditional entropy at least

~~~math
                  \tfrac12\ln\det(2\pi\mathrm e jsG)-O(D\eta).
~~~

In fact every leverage is at most $2\lambda$ by (3), so the additional costs there are $O(D\lambda/s^2+D\sqrt\lambda/(\eta s^3))=O(D\eta)$ by (7). The same holds in any translated interval by unimodularity of the shift.

Let $`B_N`$ denote the binary readings modulo $Q$ at width $N$, and $`Z_N`$ their full zonotope, the sum of the corresponding segments from zero. At any $N\ge n$ use the [prefix rounding](rounding-all-prefixes-into-one-entropy-estimate.md#rounding-the-prefix) before the final block of $n$ positions. Its error in each coordinate whitened by the final Gram matrix is $`O(\sqrt\lambda\,\eta^{-5/2})=O(\eta^{5/2})`$. The triangular rounding applies since $\lambda\ll\eta^{10}$ and uses the same $\eta$ as the bias interval. Consequently the squared bias in the coordinates of $(jsG)^{-1/2}$ is $O(D\eta^5/(js))$ using the translated Gram matrix. The conditional covariance there has trace at most $D+O(D\lambda/s)$. The [last-block entropy comparison](rounding-all-prefixes-into-one-entropy-estimate.md#the-final-block-pays-for-the-rounding-error) therefore gives

~~~math
     \ln |jB_N|=\ln\mathop{\mathrm{vol}}(Z_N)+D\ln j+O(D\eta).             \tag{8}
~~~

The upper bound uses the same fundamental cell estimate as in that argument, with $D^2/N=o(D\eta)$. The number of prefix sites does not occur in the error.

## Projecting to the original readings

Fix $N$ and center $`Z_N`$ by translation, writing $Z$ for the resulting body. Let $\pi$ be the linear reduction modulo $P$ in power coordinates, of kernel dimension $a$. Then $`\pi B_N=A_N`$. Put $`C_0=2Z\cap\ker\pi`$ and $`r_j=|jC_0\cap\mathbb Z^D|`$. The [kernel covering comparison](finite-width-moments-and-the-ranked-representation-count.md#from-columns-to-representation-counts) gives

~~~math
              r_1\le r_j\le (1+4j)^a r_1,\qquad
                  |jA_N|\ge |jB_N|/r_j .
~~~

Indeed each fiber in $`jB_N`$ has all its differences in $`jC_0`$, and $`jC_0`$ is covered by at most $(1+4j)^a$ translates of $`C_0/2`$.

For $a>0$ cover $`C_0`$ by at most $(1+4/\epsilon)^a$ translates of $\epsilon Z$ with $\epsilon=a/D$. Choose one representative in $`jB_N`$ over each point of $`jA_N`$ and add all $`r_1`$ lattice points in $`C_0`$. The resulting points are distinct. Attach to each the [fundamental cell](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#filling-the-volume-in-logarithmic-size) $F$ with $`\ln(\mathop{\mathrm{vol}}(Z+F)/\mathop{\mathrm{vol}}(Z))\le 2D^2/N`$. The union is contained in a translate of $`jZ+C_0+F`$. Thus

~~~math
           |jA_N| r_1\le (1+4/\epsilon)^a(j+\epsilon)^D
                                \mathop{\mathrm{vol}}(Z)\exp(2D^2/N).
~~~

For $a=0$ omit the covering factor and use $\epsilon=0$. Combining the bounds with (8) at $j$ and at one gives

~~~math
        \ln\frac{|jA_N|}{|A_N|}
           =d\ln j+O_j\left(D\eta+a\ln(\mathrm e D/a)\right),
~~~

with the last term interpreted as zero if $a=0$. By (2) this proves (1).

This argument gives stable recurrences of degree $O(d)$ for every $H\to0$ by increasing the starting width. For doubling it still needs a width exponent $T$ with $HT\to0$. In the entropy estimate, the accumulated error from one-dimensional comparisons is bounded using $n\exp(-c\eta^2/H)$, while $n/d$ grows at least as $e^T$.
