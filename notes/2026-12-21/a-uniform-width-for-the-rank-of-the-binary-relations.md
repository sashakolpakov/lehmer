# A uniform width for the rank of the binary relations

Let $\beta$ be a nontorsion algebraic unit of degree $d$, with monic minimal polynomial $P$ and $H=\ln M(P)\le 1/400$. Set $O=\mathbb Z[\beta]$ and

~~~math
 B_m=\sum_{i=0}^{m-1}\{0,\beta^i\},\qquad
 L_m=\left\langle c\in\{-1,0,1\}^m:
                \sum_{i=0}^{m-1} c_i\beta^i=0\right\rangle_{\mathbb Z}.
~~~

The generators of $`L_m`$ are differences of **single** binary words that agree. Keep the first site at exponent zero.

**Theorem.** There is an absolute constant $C$ such that

~~~math
 \boxed{\displaystyle
   \ln m\ge C d H\ln(2d)
     \quad\Longrightarrow\quad
   L_m=\{P A:A\in\mathbb Z[X],\ \deg(PA)\lt m\}.}                       \tag{1}
~~~

Vectors on the right are coefficient vectors. The equality holds integrally, so the quotient is the additive group $O$ and the rank of the relation matrix is $m-d$ in every characteristic. This quantifies the [fixed-unit result](the-integral-lattice-of-binary-differences-at-a-fixed-unit.md). No restriction on the signature or on degree drops under powering is necessary.

The weaker sufficient bound $\ln m\ge C d(1+H\ln(2d))$ follows without the angular estimate below. In particular, for every fixed $\epsilon>0$, at all sufficiently small $H$ it suffices to take $\ln m\ge\epsilon d\ln(2d)$. The theorem leaves open a uniform positive lower bound for $H$.

For [rank over the rationals](#a-smaller-width-for-rank) and at $m$-bit primes, we prove the smaller sufficient bound $\ln m\ge C\sqrt d\ln(2d)$ in (6) below.

## Removing one residue class without losing the exponential rate

There is an absolute $A$ such that for integers $q\ge A d\ln(2d)$ and $n$ a positive multiple of $q$,

~~~math
     Y=\sum_{\substack{0\le i\lt n\\q\nmid i}}\{0,\beta^i\}
              \quad\Longrightarrow\quad |Y|\ge e^{nH}.              \tag{2}
~~~

The same holds on omitting any one class. In particular $qH$ need not be small. We prove this by constructing triangular matrices on the retained sites.

For $l>d$, let $`V_l`$ be the log covolume of $P,XP,\ldots,X^{l-d-1}P$ in real coefficient coordinates, with $`V_d=0`$. The increments $`V_l-V_{l-1}`$ are nonincreasing, by shifting a best approximation of the last column by its predecessors. We use

~~~math
                       V_l\le lH+\tfrac d2\ln l.
~~~

Indeed the power matrix of the conjugates at the $l$ sites has rows annihilating the shift columns. Its maximal minors are proportional up to signs to the complementary minors of the shift matrix. The absolute factor is $`|\mathop{\mathrm{disc}} P|^{1/2}\ge1`$ by the initial Vandermonde and the complementary monic triangular minor. Apply Cauchy–Binet and Hadamard to the power rows, as in the [full lattice bound](covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer).

On an interval of $l$ positions consider the real row space of the conjugate readings, using real and imaginary parts. The largest squared value at its last position divided by the total squared norm of a nonzero row in this space equals

~~~math
                   1-\exp(-2(V_l-V_{l-1})).
~~~

In fact the orthogonal complement consists of the fitting real multiples of $P$. Its projection of the last coordinate vector has squared length $`\exp(-2(V_l-V_{l-1}))`$, by the final Gram–Schmidt residual with last entry one. The first position gives the same formula by orthogonalizing from the other end and using $`|P(0)|=1`$. Translation of the interval does not change the row space in local coordinates since all conjugates are nonzero.

For $l\ge q/2$,

~~~math
       V_l-V_{l-1}\le \frac{lH+(d/2)\ln l}{l-d}.
~~~

Take $A$ sufficiently large that the squared ratio at either endpoint is at most $1/100$. This is possible since $2H\le1/200$. In a block of length $q$ every position is the endpoint of a subinterval of length at least $q/2$. Thus for every row its squared value at **any** site is at most $1/100$ of its total squared norm. Removing one position leaves the corresponding bound $1/99$ on the other positions.

Let $I$ be the retained nonnegative sites. For every $i\in I$ use the block $[i,i+q)$ with the omitted position removed. Project the first coordinate vector onto the orthogonal complement of the retained row space and normalize its first coordinate to one. The result $c^{(i)}$ annihilates all conjugate readings. Its squared norm off the first coordinate is at most $1/98$, since the squared norm of the projection is its first entry and is at least $1-1/99$.

Stack the columns $c^{(i)}$ on $I$ with zeros outside their blocks. For every real input $`|v_i|\le1/32`$ the [triangular rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) gives signs $`s_i`$ and $`|w_i|\le50`$ with

~~~math
                        s-v=\sum_{i\in I} w_i c^{(i)}.
~~~

Indeed $`1/98<67/3200`$. Apply the theorem on finite leading sections and take a diagonal subsequence, since each row has only finitely many entries. In every contracting embedding the series of columns can be evaluated absolutely, by the geometric decay and the bounded column lengths at fixed $q$. Thus $s$ and $v$ have identical readings there.

Write $T$ for multiplication by the contracting conjugates in their real embedding space, with $e$ the image of one. The compact set of sums $`\sum_{i\in I}s_iT^i e`$ has positive volume because it contains the real input body just obtained and $I$ contains $d$ consecutive positions. The tail after $n$ positions is the image of this same compact set under $T^n$ by periodicity. Its volume ratio is $`|\det T|^n=e^{-nH}`$ by the unit condition. The distinct sign prefixes cover the set by translates of the tail, and they number at most $`|Y|`$ by affine change of digits. This proves (2).

## A character test on the omitted sites

For a positive multiple $n$ of $q$ as above define

~~~math
    D_q(X)=\prod_{\sigma}(X-(\sigma\beta)^q),\qquad
    F_q(X)=D_q(X^q),\qquad U_q=\max_{|z|=1}|D_q(z)|.
~~~

These are monic integer polynomials, retaining repetitions in the product. We claim

~~~math
 \#\{0\le a\lt n/q-d:X^{qa}F_q\notin L_n\}
                        \ll U_q^2\,d\ln(8n).                         \tag{3}
~~~

Here and below the implied constants are absolute. In particular we test membership in the actual integer lattice.

Take any character of $`\mathbb Z^n/L_n`$ with coordinate phases $`\lambda_i\in\mathbb R/\mathbb Z`$. Write $e(t)=\exp(2\pi\mathrm i t)$. All representations of a binary value have the same phase sum modulo one. This applies to $Y$ by padding the omitted sites by zeros. On $O$ let $g$ be the indicator of $Y$ multiplied at each point by $e$ of its phase sum. Define a complex measure

~~~math
       \mu=\mathop{*}_{0\le i\lt n,\ q\mid i}
                          \frac{\delta_0+e(\lambda_i)\delta_{\beta^i}}2 .
~~~

All contributions at any point of $`g*\mu`$ have the same phase, as the two lists of sites are disjoint. Hence $`\|g*\mu\|_1=|Y|`$ and the support lies in $`B_n`$. By Cauchy–Schwarz and Parseval on the additive lattice $O$,

~~~math
        \frac{|Y|^2}{|B_n|}\le\|g*\mu\|_2^2
                      \le |Y|\max_\chi|\widehat\mu(\chi)|^2 .
~~~

Use additive characters written as $e(\chi(x))$. The usual norm packing gives $`|B_n|\le e^{nH}(8n)^d`$. Indeed at each embedding the bound is $`n\max(1,|\sigma\beta|)^n`$, and two distinct points in the same box of side $1/2$ in real and imaginary parts would have difference of absolute norm less than one. By (2) there is some $\chi:O\to\mathbb R/\mathbb Z$ with

~~~math
       \prod_{j=0}^{n/q-1}\cos^2(\pi t_j)\ge(8n)^{-d},
       \qquad t_j=\lambda_{qj}-\chi(\beta^{qj})\pmod1,
       \quad -1/2\le t_j\le1/2 .
~~~

It follows that $`\sum_j t_j^2\ll d\ln(8n)`$ by $1-\cos^2(\pi t)\ge4t^2$ in this interval. Write $`D_q=\sum_{i=0}^d b_i X^i`$. For each tested $a$, the value of the original character in turns on $`X^{qa}F_q`$ is $`\sum_i b_i t_{a+i}`$ modulo one, since $`D_q(\beta^q)=0`$. Thus the sum over $a$ of squared distances of these values to the nearest integer is at most

~~~math
           \sum_a\left|\sum_i b_i t_{a+i}\right|^2
                  \le U_q^2\sum_j t_j^2\ll U_q^2 d\ln(8n).
~~~

The convolution bound is Parseval after extending the list by zero. Average over Haar characters of $`\mathbb Z^n/L_n`$. For a nonzero class $x$ the mean of $`|1-e(\lambda(x))|^2`$ is two by orthogonality, also when $x$ has finite order. Hence its mean squared distance in turns is at least $1/(2\pi^2)$. This proves (3).

## Choosing many strides

Put $L=\ln(2d)$ and $Q=A d L$. Increase the absolute $A$ if necessary so there are at least $3d+2$ primes $Q\le q\le2Q$, by the prime number theorem. For every such prime the elementary bound is

~~~math
                         \ln U_q\le qH+d\ln2 .
~~~

For all but at most $d$ of them we have the refinement

~~~math
                   \ln U_q\le qH+O(\sqrt d\,L^{3/2}).                 \tag{4}
~~~

Here is the angular estimate. Fold the roots to $`z_i=\beta_i/\max(1,|\beta_i|)^2`$, where $`\beta_i`$ runs over all conjugates, and put $`s_k=\sum_i z_i^k`$. The [smoothed discriminant bound (2)](an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities) applied just to the original polynomial gives

~~~math
                 \sum_{k\le 2Qd^3}\frac{|s_k|^2}{k}\ll d L .
~~~

Indeed take $r=\exp(-1/(2Qd^3))$ and expand the corresponding infinite sum with weights $r^k$ as $`-\sum_{i,j}\ln|1-rz_i\overline{z_j}|`$. The diagonal contributes at most $d\ln(1/(1-r))$. Off the diagonal use

~~~math
 |1-rw|\ge\sqrt r\,|1-w|\quad (|w|\le1),\qquad
 |1-z_i\overline{z_j}|
 \ge \frac{|\beta_i-\beta_j|}
             {\max(1,|\beta_i|)\max(1,|\beta_j|)} .
~~~

The latter follows by separating inside and outside roots and using $`|1-u\bar v|^2-|u-v|^2=(1-|u|^2)(1-|v|^2)`$. The off-diagonal sum is at most $`2(d-1)H-\ln|\mathop{\mathrm{disc}}P|+O(d^2/(Qd^3))`$. The discriminant is a nonzero integer. This argument makes no assumptions on quotients of roots.

Every $k\le2Qd^3$ is divisible by only $O(1)$ primes at least $Q$. Hence

~~~math
    \sum_{Q\le q\le2Q,\ q\ {\rm prime}}
         \sum_{l\le d^3}\frac{|s_{ql}|^2}{l}
                       \ll Q d L\ll d^2 L^2.
~~~

Outside at most $d$ primes the inner sum is $O(d L^2)$. On the unit circle write $x=e(t)$. Then

~~~math
      \ln|D_q(x)|=qH+\sum_i \ln|1-z_i^q\bar x|
             \le qH+\frac12+
                     \sum_{l\ge1}\frac{e^{-l/d}|s_{ql}|}{l}.
~~~

We used the same radial comparison at $r=e^{-1/d}$ before expanding. For $l\le d^3$ use Cauchy–Schwarz and the inner sum bound. For larger $l$ use $`|s_{ql}|\le d`$. This proves (4).

The [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md) gives $`\sqrt d\,L^{3/2}\ll dHL`$ uniformly. Indeed for large $d$ it suffices that $H\gg L^{-3}$, and bounded degree and bounded measure leave finitely many possibilities. We conclude that at least $d+2$ distinct primes $q$ in our interval satisfy $`\ln U_q\ll dHL`$.

## Removing common factors in every characteristic

Put $w=\lfloor m/3\rfloor$. For each selected prime apply (3) at $n=q\lfloor w/q\rfloor$. For $C$ in (1) sufficiently large,

~~~math
                       n/q-d\gg U_q^2 d\ln(8n)
~~~

with a factor larger than the absolute constant in (3). Indeed $q=O(d L)$, $`dHL\gg\sqrt d\,L^{3/2}`$ and $`\ln U_q=O(dHL)`$, so the exponential in (1) absorbs all these factors and the single logarithm of the width. The same comparison using only the elementary bound on $`U_q`$ works with $\ln m\ge C d(1+HL)$. Thus for every selected $q$ some $`X^{t_q} F_q`$ belongs to $`L_w`$ by zero padding.

The cofactors $`C_q=F_q/P`$ generate the unit ideal in $\mathbb Z[X]$. To prove it use

~~~math
           F_q(X)=\pm\prod_{\zeta^q=1}P(\zeta X),
           \qquad C_q(X)=\pm\prod_{\substack{\zeta^q=1\\\zeta\ne1}}
                                                P(\zeta X).           \tag{5}
~~~

The formulas hold up to signs by factoring each monic binomial for one conjugate. The cofactor formula remains true over any algebraically closed field of characteristic different from $q$, for example by reducing the resultant with $1+Z+\cdots+Z^{q-1}$ in the variable $Z$ of $P(ZX)$. If the ideal were proper, pass to the residue field of a maximal ideal containing it and then to an algebraic closure. Let $\omega$ be the image of $X$. Since $`C_q(0)=\pm1`$, we have $\omega\ne0$. Discard at most one prime equal to the characteristic. For each remaining $q$, (5) produces a root $`\zeta_q\omega`$ of $P$ with $`\zeta_q`$ of exact order $q$. They are all distinct. There are at least $d+1$, impossible for a monic polynomial of degree $d$.

## Returning to the finite interval

Take a nonzero signed relation of width $w$, which exists since $`L_w`$ contains a nonzero polynomial. Trim its initial zeros to get $W=P U$ with $U\in\mathbb Z[X]$ having leading and constant coefficients $\pm1$. All fitting shifts of $W$ are signed relations. If $U$ is constant we are done.

Otherwise put $e=\deg U$. In $\mathbb Z[X]/(U)$ the variable $X$ is invertible. Hence the $`X^{t_q} C_q`$ still generate the unit ideal there. Reducing the multipliers by division by $U$, there are integral polynomials $`A_q`$ of degree below $e$ and an integral polynomial $B$ such that

~~~math
               \sum_q A_q X^{t_q} F_q=P+B W .
~~~

Every summand on the left has degree below $2w$ and belongs to $`L_{2w}`$ by shifting relations originally in $`L_w`$. All the shifts of $W$ on the right fit too, by the degree bound on the left. Thus $`P\in L_{2w}`$.

By shifting the last certificate inside the full width, $`L_m`$ contains $X^jP$ for $0\le j\le m-2w$. This is a run of at least $e$ consecutive shifts. The relations $`X^j W=\sum_{i=0}^e U_i X^{j+i}P`$ extend the run one step at a time to the right, since $`U_e=\pm1`$. All fitting shifts of $P$ therefore occur. They generate the integer kernel by monic division, proving (1).

## At an individual prime

If $p$ is an $m$-bit prime and $\beta$ reduces to $`y\in\mathbb F_p`$, the partitions of binary words and of pairs of binary words agree with the native ones at every width through $2m$ under (1). A nonzero difference of pair sums has log absolute norm at most $`d\ln(4m)+2mH<\ln p`$, increasing the absolute constant in (1) if needed. Thus reduction cannot kill it. The [normalized additive labels](the-integral-lattice-of-binary-differences-at-a-fixed-unit.md#additive-labels-and-reduction-at-a-prime) at $y$ have dimension exactly $d$ over both $\mathbb Q$ and $`\mathbb F_p`$. The single-word partition alone gives this rank.

In particular, if $H\to0$ and $\ln m\gg d\ln(2d)$ with a fixed positive implied lower constant, this conclusion holds eventually. It applies in the small-doubling range with bounded $T$ of the [test for the Salem case](isolating-the-salem-case-by-two-counts-and-the-additive-rank.md#two-ranges-at-every-prime) when the lifted log measures tend to zero. The quantitative width here can still be far larger than the degree.

## A smaller width for rank

Let $`R_m(k)`$ denote the codimension over a field $k$ of the span of the signed relations defining $`L_m`$. For an absolute $C$,

~~~math
 \boxed{\displaystyle
   \ln m\ge C\sqrt d\,\ln(2d)
      \quad\Longrightarrow\quad
   R_m(\mathbb Q)=R_m(\mathbb F_p)=d
             \quad\text{for every }m\text{-bit prime }p.}             \tag{6}
~~~

In particular at a reduction $\beta\mapsto y$ the same statement holds for the single-word partition at $y$, and the normalized additive labels on its sumset have dimension $d$ over both fields. The norm bound of the preceding section still holds. Formula (6) permits torsion at smaller primes in the quotient by $`L_m`$. The integral conclusion (1) removes that possibility at its stated width.

First assume $\beta^2$ has degree $d$. Then its log measure is $2H$, and (2) holds with $q=2$ at every even $n$. Indeed the odd readings are $\beta$ times the ordinary readings of length $n/2$ at $\beta^2$, so the [contracting volume estimate (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) applies. Thus (3) holds at $q=2$ since its only use of the stride hypothesis was (2).

Here $`D_2`$ is the minimal polynomial of $\beta^2$, and $`\ln U_2\ll\sqrt d\ln(2d)`$. To see this, take $l=\lceil\sqrt d\rceil$ and the [confluent Vandermonde estimate](../2026-12-16/recovering-the-parity-recurrence-from-additions-of-ordinary-words.md#the-lattice-determined-by-endpoint-addition),

~~~math
     |D_2(z)|^l\le
        (d+l)^{(d+l)/2+l(l-1)/2}\exp(2(d+l-1)H)
                         \quad (|z|=1).
~~~

Indeed adjoin the divided derivative rows of orders $0,\ldots,l-1$ at $z$ to the power rows of the $d$ distinct conjugates, using $d+l$ columns. The absolute determinant is $`|D_2(z)|^l|\mathop{\mathrm{disc}}D_2|^{1/2}`$. Hadamard gives the inequality since a divided derivative row of order $j$ has norm at most $(d+l)^{j+1/2}$.

Let $`\ln n\ge C_1\sqrt d\ln(2d)`$ with $`C_1`$ sufficiently large and $n$ even. By (3) some fitting shift of $`F_2=\pm P(X)P(-X)`$ belongs to $`L_n`$. Let $G$ be the monic rational gcd of the nonzero signed relations in this width. Since initial zeros of a signed relation can be trimmed, $G(0)\ne0$. Hence $`P\mid G\mid F_2`$. If $G$ were a monic associate of $`F_2`$, every binary equality at $\beta$ would hold at $-\beta$ as well. Adding and subtracting the two equalities would separate the even and odd readings. Thus

~~~math
              |B_n|=|B_{n/2}(\beta^2)|^2\ge e^{2nH}.
~~~

This contradicts $`|B_n|\le e^{nH}(8n)^d`$ since $nH>d\ln(8n)$, using the degree estimate above. Irreducibility of $P(-X)$ now gives $G=P$.

Consequently $P$ is in the rational span of signed relations of width $2n$. In a Bézout identity for the gcd, choose a nonzero signed relation $W$ of width $n$ with nonzero constant term. Reduce all multipliers except that of $W$ modulo $W$. The other products now have degree below $2n$, and the remaining multiple of $W$ does too. Each product is a combination of fitting signed relations. As in the finite interval argument above, padding and then using $W/P$ gives every shift of $P$ in the rational span at every width at least $3n$. Taking the largest even $n\le m/3$ proves the rational part for $\beta^2$ of full degree.

In general square repeatedly until squaring preserves degree. At each proper drop the degree halves and the log measure stays unchanged. Thus for some power of two $a\le d$ the unit $\alpha=\beta^a$ has degree $d/a$, log measure $H$, and $\alpha^2$ has the same degree as $\alpha$. The powers $1,\beta,\ldots,\beta^{a-1}$ are a basis over $\mathbb Q(\alpha)$ by the relative degree. Relations therefore split exactly by sites modulo $a$. Each class has length at least $\lfloor m/a\rfloor$, sufficient for the preceding rational rank conclusion at $\alpha$ on enlarging $C$. Summing the codimensions gives $`R_m(\mathbb Q)=d`$.

Finally take $v=\lfloor\sqrt m\rfloor$, still large enough for the rational conclusion upon increasing $C$. Some rank-$`(v-d)`$ minor of signed rows at width $v$ has nonzero determinant of magnitude at most $`v^{v/2}<p`$. Thus over $`\mathbb F_p`$ their span contains every fitting shift of $P$ at that width, since it lies in the space of multiples of the monic reduction of $P$ and has its full dimension. Padding and shifting now give every fitting shift in width $m$. This proves (6) even when $P$ has multiple roots modulo $p$.
