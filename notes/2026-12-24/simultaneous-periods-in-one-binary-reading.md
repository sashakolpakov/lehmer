# Simultaneous periods in one binary reading

## Prescribing the data

Use the [retained near-minima and notation](full-coverage-with-prescribed-counts-in-every-position-class.md#the-cost-of-fixing-the-counts). Thus $n=2^j$, $p$ is an $n$-bit prime, $x$ has order at least $n$ and $s$ is the log number of ordinary binary sums on the first $n$ powers divided by $n$. The minimum rate $`s_j`$ satisfies $`i^3s_i\ge j^3s_j`$ for $`j<i\le 2j`$, with $`s_j\to0`$ and $`s\le(1+O(1/j))s_j`$. For the lifted unit $\alpha$ of degree $d$, minimal polynomial $P$ and log measure $H$, write

~~~math
   S=ns,\qquad X=S-nH,\qquad L=\ln(1/H).
~~~

For a word $e$ on $v$ sites write $`e(T)=\sum_{0\le i\lt v}e_iT^i`$. Set

~~~math
  1\le m\le n^{1/1000},\qquad
  B=\prod_{l=1}^m(T^l-1)=\prod_q\Phi_q^{b_q},\qquad
  b_q=\lfloor m/q\rfloor,\qquad W=X+m^2\ln^2 n .
~~~

One further period $0\le k\le cv$ is optional. Put $D=T^k-1$ for $k>0$, $D=1$ for $k=0$, and $u=v-k$. Prescribe **one integral remainder modulo $DB$**. Require that the same remainder have a real lift on the $v$ sites with all entries in $[0.499,0.501]$. No binary lift is assumed.

This fixes all counts in residue classes of positions modulo each $1\le l\le m$ and also modulo $k$ if present. It fixes some higher moments as well. For instance the values $`\sum_i i^a e_i`$ are fixed for $`0\le a<m`$. More generally the roots of order $q$ record the Fourier sums of $`i^a e_i`$ up to the multiplicity at that order minus one. This follows by applying $`T\,d/dT`$ repeatedly.

Let $A$ consist of the values $e(x)$ modulo $p$ among the binary words with the prescribed data. There are constants $c>0$ sufficiently small and $C$ sufficiently large, depending only on the fixed near-minimum tolerance, such that for $n\le v\le 2(\ln p)/H$,

~~~math
 \boxed{\begin{aligned}
       \ln |A| &\ge \min(\ln p,uH)-C W,
       \\ uH&\ge\ln p+C W\quad\Longrightarrow\quad A=\mathbb F_p.
 \end{aligned}}                                                       \tag{1}
~~~

Here $W\ll S/\ln n$. At $k=0$ the reverse count up to $O(W)$ follows from the unrestricted estimate $`\ln|A_v(\alpha)|=vH+O(X)`$ in the [one-period proof](full-coverage-with-prescribed-counts-in-every-position-class.md#the-upper-estimate). For $k>0$ its upper estimate still applies, giving the reverse bound up to $O(W+d\ln(v/k))$.

For a concrete prescription with $k=0$ and $j\le m\le n^{1/1000}$, take all data from the first $v$ entries of the Thue–Morse word, the parity of the number of ones in the binary expansion of the position. At $v=n$ this leaves $(1+O(1/\ln n))S$ in log size. At every multiple of $n$ in the indicated range it prescribes exactly half the total of each position moment of orders $0$ through $j-1$. We verify the real lift below. Thus even when $m$ grows as a power of $n$, one can impose all these period profiles at once and still reach every residue above the threshold in (1).

## A determinant estimate for the prescribed factors

Use $`\mathcal T_F(N)`$ for the lattice of integral multiples of $F$ in $N$ places, and $`t_N(F)=\ln\det\mathcal T_F(N)`$ for log covolume in its span. Write $`d_F=\deg F`$. For monic integral $F$ with unit constant term the remainder matrix has the initial identity columns. Its log row volume equals $`t_N(F)`$ by complementary minors.

For $n/3\le N\le 2(\ln p)/H$ we have

~~~math
                   t_N(B)\ll m^2\ln^2 n.                            \tag{2}
~~~

The upper bound (2) also holds at every shorter width at least $`d_B`$, in particular at $w-k$ below. The row volume of the remainder matrix is nondecreasing as columns are added.

We will need the following uniform lower bound. For every cyclotomic product $J$ of degree $r>0$ with $r=o(n)$,

~~~math
             t_N(BJ)-t_N(B)\ge c_1 r                                \tag{3}
~~~

for any fixed $`c_1>0`$ once $n$ is sufficiently large and $r/n$ sufficiently small. All estimates are uniform over the multiplicities in $J$.

For the proof take a cyclotomic product $F$ with multiplicities $`a_q`$. At each primitive $q$-th root $z$ form the rows
$\binom{i}{h}z^{i-h}$ for $`0\le h<a_q`$, $`0\le i<N`$. They are the normalized derivative readings. The log volume of these complex rows minus the log absolute determinant on the first $`d_F`$ columns equals $`t_N(F)`$, since the derivative readings factor through the remainder matrix. The initial determinant in absolute value is

~~~math
   \prod_{z\lt z'}|z-z'|^{a(z)a(z')},                                 \tag{4}
~~~

where the distinct roots are ordered arbitrarily and $a(z)$ denotes multiplicity. Indeed replace the monomials by the successive monic products of preceding linear factors, listing equal roots together. The derivative matrix becomes triangular with these factors in its diagonal product. The contribution within order $q$ is the absolute Vandermonde determinant of the primitive roots raised to $`a_q^2`$, between one and $`q^{\varphi(q)a_q^2/2}`$ by the nonzero integral discriminant and Hadamard. The contributions between distinct orders are powers of nonzero integral resultants. In particular (4) is at least one. Each row has norm at most $N^{h+1/2}$, proving (2) since
$`\sum_q\varphi(q)b_q^2\ll m^2\ln(2m)`$ and $\ln N\ll\ln n$ by the [retained rate bound](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift).

If $r\ge n^{1/400}$ the disjoint unimodular bases bound gives
$`t_N(BJ)\ge(d_{BJ}/2)\ln\lfloor N/d_{BJ}\rfloor`$, which suffices by (2). In the remaining case put $`D_0=d_{BJ}\le n^{3/1000}`$. Every order is at most $`Q=2D_0^2`$ by $\varphi(q)\ge\sqrt{q/2}$.

### Separation of the derivative rows

For polynomials $`g_z`$ of degrees less than the multiplicities at distinct roots of $BJ$, on the $N$ sites one has

~~~math
        \left\|\sum_z z^i g_z(i)\right\|_2^2
                          \ge \tfrac12\sum_z\|g_z\|_2^2 .           \tag{5}
~~~

In detail, for a polynomial $g$ of degree less than $`D_0`$ the supremum on $[0,N-1]$ is $`O(D_0^{3/2}\|g\|_2/\sqrt N)`$ and its total variation is at most $`O(D_0^3)`$ times that supremum. To see this, rescale to $[-1,1]$ and expand in $\cos(h\arccos t)$. The coefficients are bounded by twice the supremum by cosine orthogonality, and the derivatives by $h^2$ for each basis function by $`|\sin(h\theta)|\le h|\sin\theta|`$. Thus on an interval of length $`\gg N/D_0^3`$ around a maximum the modulus stays at least half the supremum. This proves both assertions. By summation by parts each cross inner product is at most

~~~math
        O(Q^2 D_0^6/N)\|g_z\|_2\|g_{z'}\|_2 ,
~~~

since distinct rational angles with denominators at most $Q$ have circular distance at least $1/Q^2$. There are at most $`D_0`$ frequencies, so (5) follows.

Orthogonalize the rows of $B$ first and then the added rows in increasing derivative order at each root. The contribution of an added row of order $h$ to row volume is at least
$`2^{-1/2}\sqrt l\,(l/2)^h`$ with $l=\lfloor N/(h+1)\rfloor$. Indeed (5) reduces the distance to the same-root distance. A polynomial with leading coefficient of modulus $1/h!$ has $h$-th forward difference of step $l$ and modulus $l^h$. On each of the $l$ disjoint progressions of length $h+1$ the Euclidean norm is therefore at least $(l/2)^h$ by the binomial formula.

Write $`c_q`$ for multiplicity in $J$ and $`Z=\sum_q\varphi(q)(b_qc_q+c_q^2/2)`$. Thus the increase in log row volume is at least $`Z\ln(N/(8D_0))`$. We check the cost of (4).

### The cost of the initial determinant

For distinct orders $`q<q'`$ the only nontrivial absolute resultant occurs at $`q'=q p_0^a`$ for a prime $`p_0`$ and $a\ge1$, when it is $`p_0^{\varphi(q)}`$. Indeed modulo any prime the roots have their exact prime-to-characteristic orders, by removing the characteristic power from the order. Thus a common root is possible only in the indicated case. Writing $`q=q_0p_0^b`$ with $`p_0\nmid q_0`$, evaluate

~~~math
 \Phi_{q'}(T)=
 \frac{\Phi_{q_0}(T^{p_0^{a+b}})}{\Phi_{q_0}(T^{p_0^{a+b-1}})}
~~~

at the primitive $q$-th roots using derivatives. The two lists of arguments in the derivative factors are the same up to permutation, giving the stated product.

The increase in log determinant within each order costs in total at most $Z\ln Q$. Between distinct orders the increase is

~~~math
    \sum_{q'=q p_0^a\le Q}
       \varphi(q)\ln p_0\,
                 (b_qc_{q'}+c_qb_{q'}+c_qc_{q'}).
~~~

Here $`\varphi(q')\ge p_0^a\varphi(q)/2`$. Use
$`b_q\le p_0^a(1+b_{q'})`$, $`b_{q'}\le (1+b_q)/p_0^a`$ and
$`2c_q c_{q'}\le c_q^2/p_0^a+p_0^a c_{q'}^2`$. Summing first toward each end uses

~~~math
 \sum_{p_0^a\mid q'}\ln p_0=\ln q',\qquad
 \sum_{p_0^a\le Q}\frac{\ln p_0}{p_0^a}\le 2\ln Q ,
~~~

the latter by counting prime factors of $Q!$. The first two terms together cost at most $`4\ln Q\sum_q\varphi(q)c_q(1+b_q)\le8Z\ln Q`$ and the last at most $4Z\ln Q$. Hence the net gain is at least

~~~math
             Z\big(\ln(N/(8D_0))-13\ln Q\big)\gg r\ln n .
~~~

This proves (3). The multiplicity profile $`b_q`$ matters in the two cross terms.

## The multiple and the quotient

Take the stable multiple in the [one-period argument (5)–(7)](full-coverage-with-prescribed-counts-in-every-position-class.md#keeping-the-dimension-small-after-fixing-the-counts), with trial $DBP$ instead of $DP$ and $`M=\lceil A_0(k+W/H)\rceil`$. Here $`A_0`$ is a sufficiently large fixed constant and $c$ is chosen small after $`A_0`$. We record the details of the changes. At widths $w\in[M,2M]$ the coprime intersection and sum inequality gives $`t_w(DBP)\le t_w(DB)+t_w(P)`$. When $k>0$, even though $D$ and $B$ can have common factors,

~~~math
             t_w(DB)\le t_w(D)+t_{w-k}(B)+d_B\ln(w/k).
~~~

This follows by restricting multiplication by $D$ to a codimension $`d_B`$ space. Its full volume factor is $`\exp t_w(D)`$ and its least singular value is at least $k/w$, by splitting the difference map into chains. On a chain with $l$ output places the Gram matrix on the $l-1$ inputs is tridiagonal with diagonal two and neighbors minus one. The sine vectors give least singular value $2\sin(\pi/(2l))\ge 2/l$, and $l\le\lceil w/k\rceil$.

Thus, also when $D=1$, the trial log covolume is at most $`t_w(D)+wH+O(W)`$ by (2), monotonicity in the width and the ordinary excess estimate for $P$. We have $`t_w(D)\le(k/2)\ln(w/k)`$ when $k>0$ and $`t_w(1)=0`$. In particular the trial cost divided by $M$ can be made arbitrarily small at any sufficiently small fixed price $\lambda$. The same consecutive-width construction gives an optimizer $`\mathcal T_G(w)`$ with $G=DR$, $BP\mid R$, $`a=d_R`$, $g=w-k-a\ge M/2$. Here $a/M$ is as small as needed. The optimizer has the dual determinant and endpoint bounds of the cited proof.

Cancel multiplication by $D$ between the nested trial spaces for $R$ and $BP$, using operator norm at most two. Optimality gives

~~~math
   t_{w-k}(R)\le t_{w-k}(BP)+(a-d_B-d)\ln2
            \le (w-k-d)H+O(W)+a\ln2 .
~~~

The constants in $O(W)$ are independent of large fixed $`A_0`$. As in that proof, Jensen first forces unit ends, and disjoint power bases give $a\ll wH$ and $`H_R\ll H`$, where $`H_R`$ is log measure. At $l=\min(g,\lceil a/H\rceil)$ the same power bases give $`t_{l+a}(R)-l H_R\gg a L`$. The excess is nondecreasing in $l$. It follows that

~~~math
         a\ll W/L,\qquad
         t_{w-k}(R)-g H_R+g(H_R-H)\ll W .
~~~

In particular $`H_R-H<H/2`$ for $`A_0`$ sufficiently large. The [retained height comparison](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift) gives $R=P C$ with $C$ cyclotomic, $B\mid C$. Also $C(x)D(x)\ne0$ by the [Sylvester and norm tests](full-coverage-with-prescribed-counts-in-every-position-class.md#keeping-the-dimension-small-after-fixing-the-counts), now with log resultant $O(W)=o(n)$.

### The dual determinant tests

Project the lattice $`\mathcal T_B(u)`$ orthogonally off the span of $`\mathcal T_R(u)`$ and call the resulting lattice $\mathcal L$ in its own span $E$, of dimension $`b=a-d_B`$. Let $\Lambda\subset\mathcal L$ be its sublattice of prime reading zero. This is well defined since $P\mid R$, and the index is $p$ since $B(x)\ne0$. For an arbitrarily large fixed $`c_2`$ we claim, for every rank-$`h`$ sublattice $U$ of the indicated dual,

~~~math
 \begin{aligned}
    \ln\det U &\ge c_2 h &&(U\subseteq\mathcal L^\vee),
    \\ \ln\det U &\ge c_2 h-(\ln p-uH+C_2 W)_+
                                     &&(U\subseteq\Lambda^\vee).
 \end{aligned}                                                       \tag{6}
~~~

Take $`C_2`$ large enough after $`c_2`$. To check this, use the [quotient lemma (5)](common-choices-before-selecting-the-powers.md#a-quotient-of-two-recurrence-lattices) over the widths $u-b$ through $u$. The two inclusions at adjacent widths by $1,T$ induce contractions on the orthogonal quotients. Dividing by $B$ identifies the integral group with $\mathbb Z[T]/(R/B)$, or with its index-$`p`$ ideal given by evaluation zero at $x$. The two maps are isomorphisms of these integral groups since the variable is a unit and $x\ne0$. The two dual restrictions are therefore also contractions and integral isomorphisms.

For completeness minimize $`\ln\det U-c_2 h`$ at each width, choosing greatest rank. The minima exist by exterior discreteness. On restricting the longer optimizer, its image is contained in the shorter optimizer. Indeed project the image off the shorter optimizer. The increase in log determinant upon adjoining it is at most the log determinant of the corresponding quotient of the longer optimizer by the inverse image of the intersection, by contraction. This is at most $`c_2`$ times the rank gain by optimality at the longer width. Greatest rank and primitivity give inclusion.

If the minimum at $u$ is strictly below the claimed bound on the objective, so are all earlier minima by contraction. The positive ranks increase weakly going backwards and are at most $b$. Thus two adjacent ranks agree. At the shorter of these widths $N$, invariance of the rational span under the transpose of multiplication by $T$ follows from the two restrictions. Its annihilator is an ideal of $\mathbb Q[T]/(R/B)$, given by a monic divisor $J$ of $R/B$. The optimizer is primitive, hence dual to the corresponding orthogonal quotient. With $`r=d_J`$ its log determinant is

~~~math
                    t_N(BJ)-t_N(B)-e_J ,
~~~

where $`e_J=0`$ for the unmarked lattice. For the marked lattice $`e_J=\ln p`$ if $P\mid J$ and zero otherwise. Indeed the projection after division by $B$ is reduction modulo $J$. If $P\nmid J$, we can correct evaluation at $x$ by a multiple of $J$ since $C(x)\ne0$. Otherwise the index-$`p`$ test descends to that projection.

When $P\nmid J$, (3) suffices. When $P\mid J$, Jensen gives

~~~math
             t_N(BJ)-t_N(B)\ge (N-a)H-O(W)\ge uH-O(W).
~~~

Here $N\ge u-b\ge n/3$ and $r\le a\ll W/L$. Since $uH\gg S\gg W\ln n$, both cases contradict the assumed strict failure. This proves (6).

## From a thin section to counts and coverage

Write $\rho=0.002$. For $`c_2`$ sufficiently large, (6) and the [central section covering bound](common-choices-before-selecting-the-powers.md#a-quotient-of-two-recurrence-lattices) give covering radius at most $`\pi e^{-c_2}\le\rho`$ in ambient sup norm for $\mathcal L$. If $`uH\ge\ln p+C_2 W`$, the same holds for $\Lambda$.

Let $e$ be the real lift of the prescribed data and $`e_0`$ any integral lift on the $v$ sites, available by using the remainder itself. Then $`e-e_0=D h`$ with $h$ a real multiple of $B$ on $u$ sites. Write $z$ for its orthogonal projection into $E$. Every point of $\mathcal L$ within sup distance $3\rho$ of $z$ gives a binary representative with the prescribed data. Indeed write the point as the projection of $`l\in\mathcal T_B(u)`$ and let $\eta$ be its difference from $z$. Then $e+D\eta$ agrees modulo $G$ with $`e_0+D l`$, and lies within $0.001+6\rho$ of half in each coordinate. Apply the [oblique cube estimate (3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) to $`\mathcal T_G(v)`$ as in the one-period argument, using the optimizer at $w$ and $w/v$ sufficiently small. An integral lift within $1.47$ of that real lift is binary. Its prescribed remainder is unchanged and its reading is $`e_0(x)+D(x)l(x)`$.

Thus coverage follows from the covering by each translate of $\Lambda$. To count below the threshold, put

~~~math
           Z=\{z'\in E:\|z'\|_\infty\le\rho,\ \|z'\|_2\le K\sqrt b\}.
~~~

For a fixed sufficiently large $K$, its $b$-volume is at least $\exp(-O(b))$. Indeed a standard Gaussian in $E$ has coordinate variances $`u_i\le1`$ summing to $b$. By the [Gaussian strip estimate](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means) the negative log probability of the sup constraint is at most $`C_3\sum u_i`$, since each marginal negative log probability is $`O(u_i)`$ by the Gaussian tail and continuity. The Euclidean tail can be made smaller than half that probability by increasing $K$, by the exponential moment of the squared norm. The Gaussian density bound proves the volume assertion.

Averaging translates of $Z$ over a cell of $\mathcal L$ yields one containing at least $\exp(-O(b))/\det\mathcal L$ lattice points. Translate the entire cluster by a single lattice vector so its center is within $\rho$ of $z$. All its points now give binary representatives. For any fixed prime reading, differences from one member of that class belong to $\Lambda$ in the ball of radius $2K\sqrt b$. By Poisson summation, for any sufficiently large fixed $t$ their number is at most

~~~math
   e^{O(b)}\sum_{l\in\Lambda} e^{-\|l\|^2/(2t^2)}
       = \frac{e^{O(b)}}{\det\Lambda}
                    \sum_{y\in\Lambda^\vee}e^{-2\pi^2t^2\|y\|^2}.
~~~

By (6) and the [Gaussian determinant bound (13)](deleting-an-interval-from-the-ordinary-subset-sums.md#from-invariant-subspaces-to-every-lattice), the last sum is at most $`\exp((\ln p-uH+C_2 W)_++O(b))`$. Dividing the cluster size by this multiplicity bound and using $\det\Lambda=p\det\mathcal L$ proves (1).

## Examples and the role of compatibility

The condition on real lifts is nonempty even with $k>0$. In fact any real vector sufficiently close to half can be changed by $`O(\sqrt{(k+d_B)/v})`$ in sup norm to have integral remainder modulo $DB$, by the [absolute bound (6)](common-choices-before-selecting-the-powers.md#an-absolute-bound-with-no-measure-restriction). Choose $c$ small enough.

### Data from a single explicit binary word

Take $k=0$. Let $`\epsilon_i`$ be the parity of the number of ones in the binary expansion of $i$, and $`w_i=(-1)^{\epsilon_i}`$. The projection of $w$ onto the row space for $B$ has sup norm $o(1)$. Consequently projecting $\epsilon-\mathbf1/2$ onto that space and adding back $\mathbf1/2$ gives the required real lift.

Here are details. At $`|z|=1`$ the sums on the first $2^a$ sites satisfy

~~~math
        \sum_{i<2^a}w_i z^i=\prod_{l=0}^{a-1}(1-z^{2^l}).
~~~

Each adjacent pair of factors has modulus at most $16/(3\sqrt3)$ by maximizing $`|(1-z)(1-z^2)|`$. Thus the sum is $O((2^a)^{5/6})$. On any aligned dyadic block the signs are the same up to a common sign. Splitting each prefix into such blocks gives a uniform bound $O(v^{5/6})$ on all prefix sums with this phase.

Write $`D_1=d_B`$ and $`f_i=\sum_z z^i g_z(i)`$ for a vector of the row space. The variation and supremum bounds used for (5), now with $`D_1`$ in place of $`D_0`$, give

~~~math
      \|f\|_\infty\ll D_1^2 v^{-1/2}\|f\|_2,\qquad
      |\langle w,f\rangle|\ll D_1^5 v^{5/6-1/2}\|f\|_2 .
~~~

Indeed sum the bounds on the individual polynomials by Cauchy–Schwarz and (5), using summation by parts for the second estimate. Taking $f$ to be the projection gives $`\|f\|_\infty\ll D_1^7 v^{-1/6}=o(1)`$. Finally for $n\mid v$ each successive block of $n=2^j$ signs is the first block times the sign at its block index. Hence the signed polynomial of length $v$ is divisible by the product on the first $n$ sites. It vanishes to order at least $j$ at one. This proves the assertions on the half moments since $B$ fixes all moments through order $m-1$ when $m\ge j$.

### An obstruction for the least common multiple alone

Consider the weaker prescription given only by the counts at all periods through $m$. This is equivalent to fixing a remainder modulo $`B_0=\prod_{q\le m}\Phi_q`$, the monic least common multiple. An integral remainder and a real lift with all entries within $0.001$ of half no longer suffice, even for existence of one binary lift.

Take $v=n$, $m=\lceil10\ln n\rceil$ and prescribe the remainder of $\epsilon(T)+T^{n^3}-1$ modulo $`B_0`$. It has a real lift on $n$ sites near half. Indeed for $\epsilon$ alone the preceding argument applies. For the correction the readings on each of the $`d_{B_0}`$ distinct roots have modulus at most two. If $V$ is the matrix of their power rows, (5) gives $`VV^*\succeq(n/2)I`$. Thus for the vector of correction readings $b'$ the real lift $`V^*(VV^*)^{-1}b'`$ has Euclidean norm $`O(\sqrt{d_{B_0}/n})=o(1)`$, with reality by conjugation.

On the other hand a binary lift $a$ must satisfy

~~~math
             a'(1)-\epsilon'(1)\equiv n^3\pmod{B_0'(1)} .
~~~

This follows by differentiating the integral divisibility. The modulus is $`\prod_{1<q\le m}\Phi_q(1)=\mathop{\rm lcm}(1,\ldots,m)`$ by the resultant formula above. It exceeds $2n^3$ for all sufficiently large $n$. Indeed each binomial coefficient in row $m$ divides this least common multiple, since its valuation at each prime is a sum of terms zero or one over prime powers at most $m$, by the factorial formula. The largest coefficient is at least $2^m/(m+1)$. The absolute difference of the derivatives of two binary words is less than $n^2$, a contradiction.

This obstruction concerns whether the prescribed data can be realized at all. Estimate (1) treats compatible data, and still leaves open a uniform positive lower bound for $S/n$.
