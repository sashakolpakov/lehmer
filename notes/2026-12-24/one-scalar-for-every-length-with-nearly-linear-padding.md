# One scalar for every length with nearly linear padding

## A test at one length per degree

For any $z$ write $`A_n(z)=\sum_{0\le i<n}\{0,z^i\}`$. Fix a stride $r\ge2$ and set

~~~math
                    b_d=d\lceil\log_2(2d)\rceil^4 .
~~~

Consider the following question. Does there exist **one** $r$ such that for every sufficiently large $d$, every nontorsion algebraic unit $\alpha$ of degree $d$ with minimal polynomial coefficients of absolute value at most $2^{d+1}$ satisfies

~~~math
   \boxed{\displaystyle
       y+cA_{rb_d}(\alpha)\not\subseteq A_{2b_d}(\alpha^r)
               \quad\text{for every }y\text{ and every }c\ne0 ?}      \tag{1}
~~~

The question is equivalent to uniform exponential growth of ordinary binary subset sums in prime cycles. The uniform exclusion in (1) remains open. Each degree is a finite test. Take $y$ in the output set and $c$ in its difference set, since the inputs include zero and one. All comparisons can be made by monic division. There is no need to enumerate functions between the two cubes.

The scalar in (1) is free. The [prescribed difference of powers](an-explicit-degree-cutoff-for-a-binary-table-at-a-fixed-unit.md#a-finite-bound-for-a-specified-source) has a separate cutoff. Allowing a free scalar lets us use a polynomial and its derivative to treat all residue classes at once. It also lets us choose the scalar **before** choosing the input length.

## The uniform padding estimate

Let $\alpha$ be a nontorsion algebraic unit, and suppose

~~~math
       \beta=\alpha^r,\qquad
       [\mathbb Q(\beta):\mathbb Q]=[\mathbb Q(\alpha):\mathbb Q]=d,
       \qquad h=\ln M(\beta)=r\ln M(\alpha)\le10^{-6}.
~~~

Write $`A_{n,L}(z)=\sum_{0\le i<n}\{0,1,\ldots,L\}z^i`$ for integral $L\ge1$. Fix an integer $b\ge0$. At input lengths $r\ell$ allow $\ell+b$ binary output positions. Count the distinct nonzero scalars $c$ for which at **every** $\ell\ge1$ a translate of $`c A_{r\ell,L}(\alpha)`$ lies in $`A_{\ell+b}(\beta)`$. Denote this count by $N$.

There is an absolute $C$ such that

~~~math
 \boxed{\displaystyle
       bh\ge d\ln L+C d\ln(2d)
       \quad\Longrightarrow\quad
       \ln N=bh-d\ln L+O(d\ln(2d)).}                                 \tag{2}
~~~

The lower bound uses **one center per length** common to all the constructed scalars. It works simultaneously for sums using different scalars, as long as the total absolute integer coefficient at each input position is at most $L$.

For even one scalar valid at all lengths it is necessary that

~~~math
             bh\ge d\ln(rL)+2\ln I,\qquad
                    I=[\mathbb Z[\alpha]:\mathbb Z[\beta]].          \tag{3}
~~~

Consequently the minimum padding in output positions is $(d\ln L+O(d\ln(2d)))/h$. All constants are uniform in the unit, stride, alphabet and lengths. The [fixed-field padding estimate](../2026-12-22/the-sharp-padding-cost-for-an-entire-digit-alphabet.md) treats balanced signs with a bounded error at a fixed source. Here we use a translate of a single binary sumset, with a degree bound on the error and no divisibility condition on the length.

Throughout, the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness in bounded degree give $h^{-1},r\ll\ln^3(2d)$. Only these weak polynomial bounds are needed for (2).

## One small projected polynomial

Let $P$ be the minimal polynomial of $\beta$. For a monic integral polynomial $S$ let $`T_S(j)`$ denote the integer multiples of $S$ of degree below $j$, with Euclidean covolume in their real span. Write $`h_S=\ln M(S)`$.

We recall exactly what is needed from the [short multiplier construction (5)–(6)](../2026-12-23/a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) with the [binary covering argument](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits). Use $\lambda=10^{-5}$ and
$`M_0=\lceil C_0 d\ln(2d)/h\rceil`$ with a sufficiently large absolute $`C_0`$. There are $`M_0\le j\le2M_0`$ and a monic integral $Q=P A$ of degree $`D\le M_0/4`$ with unit constant term such that

~~~math
 \begin{aligned}
   &h_Q\le\lambda,\qquad h_A\lt h,\qquad P\nmid A,
   \\ &\ln\det T_Q(j)\le (j-D)h_Q+O(d\ln(2j)).
 \end{aligned}                                                        \tag{4}
~~~

Indeed the comparison at consecutive widths there gives
$`\ln\det T_Q(j)-(j-D)h_Q+(j-D)h_A+(\lambda-h)(D-d)\le dh+(d/2)\ln j`$,
with each term after the excess nonnegative. The excess is nonnegative by Jensen and Parseval. This gives $`h_A<h`$ by taking $`C_0`$ large. The initial dual determinant bound and all subsequent increment bounds there give the hypotheses of the oblique cube argument. Thus for every $`t\ge C_1 j`$ one can fix an integer reading $`y_t`$ modulo $Q$ such that

~~~math
              y_t+\left(\mathbb Z[X]/(Q)\ \cap
                    \ V_t[-0.01,0.01]^t\right)
                        \subseteq V_t\{0,1\}^t,                      \tag{5}
~~~

where $`V_t`$ takes the remainder of the coefficient vector modulo $Q$ in its power basis. This is the integer center step of that argument. The ratio $`C_1`$ is absolute since the covering comparison requires only that $j/t$ be sufficiently small. We will use (4)–(5) directly, without a bound on the coefficients of $A$.

Project $`T_Q(j)`$ off the real span of $`T_{PQ}(j)`$, obtaining a lattice $\Lambda$ of rank $d$. The smaller lattice is primitive in the larger one by monic division. The determinant of the projection is the quotient of covolumes, by extending a basis of the kernel. For $`T_{PQ}(j)`$, orthogonalizing the consecutive shifts in increasing order gives residual monic real multiples of $PQ$, of norm at least $`\exp(h_Q+h)`$ by Jensen and Parseval. Therefore

~~~math
 \begin{aligned}
     \ln\det\Lambda
       &\le (j-D)h_Q+O(d\ln(2j))-(j-D-d)(h_Q+h)
       \\ &\le -(j-D-d)h+O(d\ln(2j)).
 \end{aligned}                                                        \tag{6}
~~~

Minkowski's theorem in dimension $d$ gives a nonzero $F\in\Lambda$ with $`\|F\|_2\le 2\sqrt d(\det\Lambda)^{1/d}`$. We may and do take $`C_0`$ so large that

~~~math
                    r d e^h j^{3/2}\|F\|_2\le 0.01.                  \tag{7}
~~~

Indeed $j-D-d\ge j/2$, and $`\ln(2j)\ll \ln C_0+\ln(2d)`$ with an absolute constant for $`C_0\ge2`$. The negative term in (6) divided by $d$ is at most $`-(C_0/2)\ln(2d)`$. The implied constant on the excess in (4) is independent of $`C_0`$.

The coefficients of $F$ can be real. Projection gives

~~~math
           F=Q B,\qquad B=B_0+P B_1,\qquad
               B_0\in\mathbb Z[X],\quad B_1\in\mathbb R[X].
~~~

Moreover $`P\nmid B_0`$, since otherwise $F$ lies both in the real kernel of the projection and perpendicular to it. Thus
$`c_*=F'(\beta)=Q'(\beta)B_0(\beta)\ne0`$ by (4).

## Interpolating all residues in the same lattice

For $`0\le s<r`$ define

~~~math
 \begin{aligned}
   W_s(X)&=\sum_{\sigma}(\sigma\alpha)^s\frac{P(X)}{X-\sigma\beta},
   \\ U_s(X)&=\sum_{\sigma}(\sigma\alpha)^s\frac{F(X)}{X-\sigma\beta}
                              =A(X)B(X)W_s(X).
 \end{aligned}                                                        \tag{8}
~~~

The sum is over the $d$ embeddings of the common field. Each coefficient of $`W_s`$ is the trace of an algebraic integer by synthetic division, so $`W_s\in\mathbb Z[X]`$. In particular

~~~math
       U_s\equiv A B_0 W_s\pmod Q,\qquad
       U_s(\beta)=c_*\alpha^s,\qquad Q\mid P U_s                      \tag{9}
~~~

over the reals, with the evaluation following because exactly one term of (8) survives. The last divisibility will allow real representatives of integer readings modulo $P$.

For any root $z$ of $P$ the coefficients of $F(X)/(X-z)$ have absolute value at most $`\|F\|_1`$. Compute down from the leading coefficient when $`|z|\le1`$, and up from the constant coefficient when $`|z|>1`$, so all multipliers have modulus at most one. Since $`|(\sigma\alpha)^s|\le e^h`$, we obtain from (7)

~~~math
             \sum_{s\lt r}\|U_s\|_1
                  \le r d e^h j^{3/2}\|F\|_2\le0.01 .                \tag{10}
~~~

This is why the input length can now be arbitrarily large. Convolving with bounded digits costs the sum of these norms, independently of how many shifts occur. In particular $`c_*`$ alone works at every length for $L=1$ and $`b\ge C_1 j+j`$ by (5).

## Using the rest of the padding

Enlarge the constant in (2) so that $`b\ge C_1j+j+d`$. Put $u=b-j-d$. In the power basis of $\mathbb Z[\beta]$ let $M$ represent multiplication by $\beta^u$. Some $d$ columns of $`[\,\mathrm{Id}\ \ M\,]`$ have determinant of modulus at least

~~~math
                              2^{-d}e^{uh}.
~~~

Indeed if $a$ conjugates have modulus greater than one, the $`a`$th exterior power of $M$ has spectral radius $e^{uh}$. Its matrix of $a$-rowed minors therefore has an entry of modulus at least $e^{uh}/\binom da$ by the maximum row sum bound. Complete that minor by identity columns. These $d$ columns are among the readings of $1,X,\ldots,X^{u+d-1}$ modulo $P$.

Take the parallelepiped on those columns with coefficients in $[-1/(2dL),1/(2dL)]$. Some translate contains at least its volume in integer points by averaging over a fundamental cell. Subtract one such point. We obtain a set $\mathcal V\subseteq\mathbb Z[\beta]$ containing zero with

~~~math
                |\mathcal V|\ge e^{uh}(2dL)^{-d} .                    \tag{11}
~~~

Each $v\in\mathcal V$ has a real representative $`R_v`$ of degree below $u+d$ and $`\|R_v\|_1\le1/L`$, congruent modulo $P$ to its integral power basis representative. By (9) each $`R_v U_s`$ is congruent modulo $Q$ to an integral polynomial, and has reading $`v c_*\alpha^s`$ at $\beta$.

For a positive integer $\ell$ take arbitrary integers $`a_{v,i}`$ with $`\sum_v |a_{v,i}|\le L`$ for every $`0\le i<r\ell`$. The polynomial

~~~math
          \sum_{s\lt r}\sum_{k<\ell} X^k U_s(X)
                   \sum_{v\in\mathcal V}a_{v,rk+s} R_v(X)             \tag{12}
~~~

has degree below $\ell+b$ and is integral modulo $Q$. Each $`R_v`$ uses the **same** $d$ exponents and each coefficient is at most $1/(dL)$ in absolute value. Thus each coefficient of $`\sum_v a_{v,rk+s}R_v`$ is at most $1/d$ in absolute value, on those same exponents. For each of the $d$ exponents the sum over $k$ after multiplication by $`U_s`$ costs at most $`\|U_s\|_1/d`$. Summing over $s$ gives the bound $0.01$ by (10).

Apply (5) at $t=\ell+b$ and evaluate at $\beta$. The result is

~~~math
       y_{\ell+b}(\beta)+
        \sum_{i\lt r\ell}\sum_{v\in\mathcal V}a_{v,i} (c_*v)\alpha^i
                                \in A_{\ell+b}(\beta).               \tag{13}
~~~

The scalars $`c_*v`$ are distinct. Since $jh\ll d\ln(2d)$, (11) gives the lower bound in (2) after omitting zero, on increasing $C$ so the lower bound for the size is at least two. All choices of the scalars were made before fixing $\ell$.

## The converse bound and reduction modulo primes

Given a scalar valid for every length, take $r\ell\ge d$. Subtracting the zero output from the singleton outputs shows that $c\mathbb Z[\alpha]\subseteq\mathbb Z[\beta]$. In particular $c$ is integral and its norm is divisible by $I^2$ by the [conductor formula (3)](the-conductor-and-the-density-of-binary-table-lags.md#the-conductor-and-the-two-norm-bounds). The same holds for every difference of two scalars. At an embedding write $`R=|\sigma\alpha|`$. Comparing widths of the convex hulls of the inputs and outputs, integrated over planar directions, gives

~~~math
        L|\sigma c|\sum_{i\lt r\ell} R^i
                       \le\sum_{k<\ell+b} R^{rk}.
~~~

This follows since a segment contributes a common constant times its length. Letting $\ell$ tend to infinity gives

~~~math
                 |\sigma c|\le
             \frac{\max(1,R)^{rb}}{L\sum_{s\lt r}R^s}.                  \tag{14}
~~~

The product of denominators is at least $(rL)^d$ by the arithmetic-geometric mean inequality and the unit norm of $\alpha$. This proves (3).

For completeness divide each embedding by the right side of (14). Every pair of distinct scaled points, including zero, is separated in the maximum complex modulus by at least
$\delta=(I^2(rL)^d e^{-bh})^{1/d}$, by the norm of their difference. Packing translates of the radius-$`\delta/2`$ ball in the real embedding space gives
$N+1\le(1+2/\delta)^d$.
If $N>0$ then $\delta\le1$, proving the upper estimate in (2).

All inclusions (13) survive any scalar reduction of $\alpha$ at a prime. The constructed nonzero scalars stay distinct and nonzero outside a finite set of primes, by excluding divisors of finitely many nonzero norms. This exclusion is independent of $\ell$.

## The equivalence with growth in a prime cycle

At an odd prime $p$ write $`n=\lceil\log_2p\rceil`$. Uniform growth means there is an absolute $\kappa>0$ with $`\ln|A_n(x)|\ge\kappa n`$ for every sufficiently large prime and every $x$ of order at least $n$.

First assume uniform growth. Fix an integer $r>\ln(3)/\kappa$ with $r\ge2$. If a containment as in (1) holds for any $d$, the scalar and center are integral, by the inputs zero and one. Take arbitrarily large primes admitting reductions $x$ of $\alpha$ of order greater than $\sqrt p$, keeping $c\ne0$ by excluding finitely many primes. These exist by the [fixed-source prime estimate](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source).

Concatenate $a$ input blocks of length $`rb_d`$, multiplying the successive identities by $`x^{rb_di}`$ for $`0\le i<a`$. Each output site of the stride-$`r`$ progression occurs in at most two blocks. Hence
$`|A_{arb_d}(x)|\le 3^{(a+1)b_d}`$,
since the sum of the translated centers is fixed and the scalar is nonzero. With $`a=\lceil n/(rb_d)\rceil`$ this contradicts uniform growth as $p$ increases at fixed $d$. This direction even excludes a single successful degree.

Conversely, failure of uniform growth gives nontorsion units of arbitrarily small positive log measure by the [all-prime estimate (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md). We can take units whose positive powers all preserve degree. If a power of a unit $a$ drops degree, take the norm of $a$ down to the field of that power. Over each embedding of the smaller field all images of $a$ have the same modulus. The product over that fiber therefore contributes exactly the same positive log modulus as the sum of the individual positive parts. Counting repetitions, the log measure of the norm is at most that of $a$ and stays positive. Iterate in strictly decreasing degrees.

Fix any $r\ge2$. Take such a sequence of units with $H=\ln M(\alpha)\to0$. The degrees tend to infinity by finiteness at bounded degree, since the elementary symmetric functions of the conjugates have modulus at most $e^H\binom di$ in degree $i$. This also gives the coefficient bound of (1). We have $h=rH\le10^{-6}$ eventually, and

~~~math
              b_d h/(d\ln(2d))\longrightarrow\infty
~~~

by the degree estimate cited above, using $H\gg(\ln\ln d/\ln d)^3$. Thus (2) with $L=1$ applies at $`b=b_d`$ and $`\ell=b_d`$, contradicting the exclusion at these arbitrarily large degrees. This proves the equivalence.

In the same failure direction one can fix a single such unit for the chosen stride. On a positive proportion of primes in every sufficiently large dyadic interval there is then one $x$ with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ and a fixed padding $b$ for which **one nonzero residue** $c$ works at all $\ell\ge1$,

~~~math
                  y_\ell+c A_{r\ell}(x)\subseteq A_{\ell+b}(x^r).
~~~

Indeed use (13) and the square reductions in the fixed-source estimate. Conversely such a statement for every stride rules out uniform growth simply by taking $\ell=\lceil n/r\rceil$ and counting the binary outputs. The bound on $b$ in (2) is independent of the prime, but still depends on the degree of the source.

## A test using only disjoint progressions in the prime cycle

For an odd prime $p$ set $`n=\lceil\log_2p\rceil`$, $m=n-\lceil\sqrt n\rceil$ and take $x$ of order at least $n$. Let $K(p,x)$ be the largest $1\le r\le n$ for which there is a **single** $c\ne0$ in the prime field satisfying

~~~math
 \boxed{\displaystyle
   \text{for every }0\le a\lt r\text{ there is }y_a\text{ with }
   y_a+c A_m(x)\subseteq
         \sum_{\substack{0\le i\lt n\\i\equiv a\bmod r}}\{0,x^i\}.}    \tag{15}
~~~

The right sides use disjoint positions. They must contain copies with identical scale and orientation, and the input uses all but $\lceil\sqrt n\rceil$ positions. The choice $r=1$ always works.

**Uniform exponential growth is equivalent to an absolute upper bound on $K(p,x)$ on a density-one set of primes.** For this upper bound one may test just $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. At all inputs, for large $n$ and $`s=n^{-1}\ln |A_n(x)|`$,

~~~math
                    K(p,x)\le 2\ln(2)/s .
~~~

Indeed $n\le2m$ gives $`|A_n|\le |A_m|^2`$ by concatenation. The smallest progression has at most $n/r$ bits, so (15) gives $`\ln |A_m|\le(n/r)\ln 2`$. Thus uniform growth gives the upper bound even without restricting the primes or orders.

For the reverse direction we show a quantitative construction. Suppose $\alpha$ is as above and fix $r\ge2$ with degree preserved and $h=rH\le10^{-6}$, where $H=\ln M(\alpha)$. Take $L=1$ and $b$ as in (2). For **any** input length $m\ge1$ put
$\ell=\lceil(m+r-1)/r\rceil$. For every $`0\le a<r`$ the input shifted by $r-1-a$ fits in the first $r\ell$ positions. Use (13) on this shifted input and multiply through by $\alpha^a$. The resulting containment is

~~~math
    \alpha^a y_{\ell+b}(\beta)+
        \underbrace{\alpha^{r-1} c_* v}_{\text{independent of }a}
              A_m(\alpha)
                  \subseteq \alpha^a A_{\ell+b}(\beta) ,
                      \qquad 0\ne v\in\mathcal V.                    \tag{16}
~~~

It fits into any total length $n$ with $n-m\ge rb+2r$. In particular the number of extra positions in the original scale sufficient for all progressions is $O(d\ln(2d)/H)$ by choosing $b$ just above the threshold in (2). The table can be filled with only the positions on **any one** of these progressions allowed to vary.

Keep the unit and $r$ fixed and reduce as above. For large $n$ the omitted strip of $\lceil\sqrt n\rceil$ positions suffices. On a positive proportion of primes in each sufficiently large dyadic interval we therefore get $K(p,x)\ge r$ in the restricted order range. If uniform growth fails we can take arbitrarily large fixed $r$ by the degree descent and small measures already proved. This establishes the equivalence.

In fact suppose all powers preserve degree and $H\le 5\cdot10^{-7}$. Take $r=\lfloor10^{-6}/H\rfloor$. At these reductions $s\to H$ as $n\to\infty$ by the [ordinary subset sum rate (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums). All comparisons of sums at length $n$ survive reduction, since any nonzero difference has norm of absolute value at most $`n^d e^{nH}<p`$. Thus $K(p,x)\asymp1/s$ with absolute comparison constants along the reductions. Whether $K$ is bounded uniformly remains open.

## Counting the common multipliers at the original prime

Allow any $m$ with $n/2\le m\le n$ and put $w=n-m$. Fix $r\ge2$ with $r\le n/4$. For $L\ge1$ let $`D_{r,L}`$ count all nonzero $c$ satisfying (15) with $`A_{m,L}`$ as input, allowing the centers to depend on $c$. Let $`D^*_{r,L}`$ be the largest size of a set $\mathcal C$ of nonzero residues for which there are fixed centers $`y_a`$ such that, for every $a$,

~~~math
     y_a+\sum_{i\lt m}\sum_{c\in\mathcal C} e_{c,i} c x^i
                 \in \sum_{\substack{0\le j\lt n\\j\equiv a\bmod r}}\{0,x^j\}
        \quad\text{whenever}\quad
      e_{c,i}\in\mathbb Z,\qquad \sum_c |e_{c,i}|\le L
                    \quad\text{for every }i .                        \tag{17}
~~~

In particular all choices of the multiplier and sign can be made independently at different input sites when $L=1$. Clearly $`D^*_{r,L}\le D_{r,L}`$.

Suppose $x$ is a scalar reduction of a unit satisfying the hypotheses of (2), and
$`(4n)^d e^{nH}<p`$. With absolute constants,

~~~math
 \boxed{\begin{aligned}
       wH &\ge d\ln L+C d\ln(2d)
       \\ &\Longrightarrow\quad
       \ln D^*_{r,L},\ \ln D_{r,L}
                  = wH-d\ln L+O(d\ln(2d)).
 \end{aligned}}                                                       \tag{18}
~~~

For the lower estimate take $b=\lfloor w/r\rfloor-2$. Then $bh\ge wH-3h$, so we can use (13) with this $L$ in (16), retaining the independent choices of coefficients. Distinct scalars, including zero, remain distinct at this prime. In fact each scaled multiplier in (16) is a difference of two binary outputs from the first progression by using input one and zero. The norm of a nonzero difference between two such differences is at most $(4n)^d e^{nH}$, which rules out a collision.

For the upper estimate even the first progression suffices. Write $t=\lceil n/r\rceil$. Given a successful residue $c$, choose an output reading $z(u)$ in $`A_t(\beta)`$ lifting the output at each input word $u$. Let $`z_i=z(\mathbf e_i)-z(0)`$ for the word with just bit $i$ set. Modulo the prime we have $`z_{i+1}=\alpha z_i`$, as well as $`z(u+\mathbf e_i)-z(u)=z_i`$ for every edge in the digit box. These equalities hold over the field of $\alpha$ since every discrepancy has coefficient one-norm at most $4n$ in powers through $\alpha^n$ and thus a nonzero discrepancy would have absolute norm below $p$. The edge test avoids any dependence of this bound on $L$. Adding along paths shows that the entire containment lifts with scalar $`z_0\ne0`$ and center $z(0)$. Distinct residues give distinct integral scalars.

Now $a=\lfloor m/r\rfloor\ge1$, and for any embedding with $`R=|\sigma\alpha|`$ the same width comparison yields

~~~math
          L|\sigma z_0|
          \le\frac{\sum_{j\lt t} R^{rj}}{\sum_{i\lt m}R^i}
          \le \frac ta \max(1,R)^{r(t-a)}
          \le 5\max(1,R)^{w+2r} .
~~~

Compare averages of the decreasing terms, reversing the two progressions when $R>1$. The last bound uses $r\le n/4$ and $m\ge n/2$. The product over all embeddings of the final radii after division by $L$ is at most $5^d e^{wH+2h} L^{-d}$. Distinct lifts differ by an algebraic integer of absolute norm at least one. Packing as after (14) proves the upper estimate.

For example take $w=\lceil\sqrt n\rceil$ and $L=1$. If uniform growth fails, then for every fixed $r\ge2$ there is a constant $`\eta_r>0`$ such that on a positive proportion of the primes in every sufficiently large dyadic interval a single multiplier $x$ in the restricted order range gives

~~~math
                         D^*_{r,1}\ge e^{\eta_r\sqrt n}.
~~~

Take a fixed source as for (16), for which the norm condition holds eventually, and $`\eta_r=H/2`$. Conversely, under uniform growth, for a sufficiently large fixed $r$ even $`D_{r,1}`$ vanishes at every sufficiently large eligible input. Hence just a subexponential upper bound for the sizes of the families in (17), on the $\sqrt n$ scale at one fixed stride on a density-one set of primes, would suffice. We do not know that upper bound.

## An upper bound at every prime and the loss needed for growth

Allow any $2\le r\le n$ and any integer $0\le w\le\lceil\sqrt n\rceil$. Put $m=n-w$. Write $`S=\ln|A_n(x)|`$. Uniformly for all sufficiently large $n$ and **all** $x$ of order at least $n$,

~~~math
 \boxed{\displaystyle
       1+D^*_{r,1}\le |A_n(x)|^{w/n}.}                              \tag{19}
~~~

More precisely if $`D^*_{r,L}>0`$, there is a nontorsion unit of degree $d=O(1+w/r)$ reducing to $x$ with the same binary partition, and

~~~math
          \ln(1+D^*_{r,L})\le
            \frac wn S-d\ln(2rL/3)-2\ln I+o(d).                     \tag{20}
~~~

The error divided by $d$ tends to zero uniformly. For $`D_{r,L}>0`$ the same estimate for $`D_{r,L}`$ holds with $rL/3$ in place of $2rL/3$.

### Lifting from the first progression

We may assume $r\ll\ln^3(2n)$ whenever one of the counts is positive. Indeed $n\le2m$ gives $S\le2(n/r)\ln2$ from the smallest progression. The [all-prime estimate](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and the degree estimate give $S/n\gg(\ln(2n))^{-3}$. In particular the following argument is uniform in all possible strides.

Put $a=\lfloor m/r\rfloor$, $t=\lceil n/r\rceil$, $B=t-a$, $N=ra$, $`W=A_a(x^r)`$ and $`A=A_N(x)`$. Existence of even one scalar for the first progression gives

~~~math
      W+xW\subseteq A,\quad |A|\le 2^B|W|,\quad
             |A|\le 2^t,\qquad |A+A|\le 2^{4B}|A| .
~~~

Indeed $c A$ is covered by $2^B$ translates of $W$. Also $`|W+W|=|W-W|\le |W+xW|^2/|W|`$ by symmetry and the Ruzsa triangle inequality. Adding the covering to itself gives the last estimate.

Use the [lifting proof (5)–(7)](../2026-12-22/the-order-forced-by-a-universal-difference.md#lifting-the-whole-containment) on the $N$ input positions. We specify the parameter changes since only the lower order bound $n$ is assumed here. Up to the selection of an irreducible factor that proof uses only these cardinality bounds and $\ln p\ge (N-1)\ln2$. In detail, a sufficiently high fixed polynomial digit bound $`K=2^{\lceil C_2\log_2 N\rceil}`$ gives $`\ln|K\cdot A|\le\ln|A|+O(B\ln N)`$ for the sum of $K$ copies. The fiber estimate at price $\ln(K/N^3)$ and the last tie of consecutive codimensions then give an integral polynomial $F$ of degree $D=o(N)$ vanishing at $x$, with unit extreme coefficients and

~~~math
        N\ln M(F)+4D\ln N\le \ln|A|+O((B+1)\ln N).                   \tag{21}
~~~

The height estimate holds before excluding cyclotomic factors. Choose a monic irreducible factor vanishing at $x$ and a root $\alpha$, of degree $d\le D$ and log measure $H$. Then $rH\le\ln2+o(1)$. All equalities with coefficient magnitudes at most four on powers through exponent $n$ lift exactly since

~~~math
                 nH+d\ln(4(n+1))<\ln p
~~~

by (21), $n-N=O(w+r)$, $B=O(1+w/r)$ and $(w+r)\ln n=o(n)$. This also gives the norm bound used in (18).

The doubled set bound now holds over $\mathbb Z[\alpha]$. The [discrete cube argument after (7)](../2026-12-22/the-order-forced-by-a-universal-difference.md#lifting-the-whole-containment) uses the first $d$ positions as an integral basis and gives $(3/2)^d\le2^{4B}$, even for a torsion root. Hence $d=O(1+w/r)$. A cyclotomic root of order $v$ would force $v\ge n$ since $x^v=1$, whereas $\varphi(v)\gg v^{2/3}$. For this last bound multiply the prime power ratios $\varphi(p^j)/p^{2j/3}$, which are at least one for $p\ge5$, and bounded below by absolute positive constants for $p=2,3$. This excludes torsion for large $n$. Finally, the lifted outputs at the zero input and two singletons put $`z_0,\alpha z_0`$ in $\mathbb Z[\alpha^r]$ with $`z_0\ne0`$, giving field equality. Thus the index $I$ in (20) is defined.

### Packing the lifted multipliers

Now use the **shortest** progression, with residue $r-1$ and $`t_0=\lfloor n/r\rfloor`$ positions. Divide each containment by $x^{r-1}$ before lifting the resulting scalars along edges as for (18). When counting $`D^*_{r,L}`$ the entire alphabet from $-L$ to $L$ is available for each individual scalar with a common center, so edges work on the negative half as well. Use $L'=2L$ in this case and $L'=L$ for ordinary $`D_{r,L}`$. Write $`R=|\sigma\alpha|`$ at each embedding. Let $`S_i(R)=\sum_{k<i}R^k`$. Keeping the full geometric denominator in the width comparison shows that every lifted scalar $z$ satisfies

~~~math
      L'|\sigma z| \le
             \frac{S_{rt_0}(R)}{S_m(R)S_r(R)}
                  \le\frac{n}{m}
                        \frac{\max(1,R)^w}{S_r(R)} .
~~~

Indeed $`rt_0\le n`$ and $`S_n(R)/S_m(R)\le(n/m)\max(1,R)^w`$ by comparing decreasing averages, reversing the two lists when $R>1$. Each lift lies in the conductor since $m\ge d$. For either positive count $D'$ the argument after (14), with these radii, gives

~~~math
     \ln(1+D')\le wH+d\ln(n/m)-d\ln(rL'/3)-2\ln I .
~~~

Here $d\ln(n/m)=o(d)$ uniformly. To compare $wH$ with $wS/n$, go back to the **ordinary doubling** after the lift. Write $`\widetilde A=A_N(\alpha)`$. The [all-length bound for a fixed digit alphabet (1)](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md) applies with digits zero through ten since $11>2\pi e^H$ by (21). The doubled set bound for $\widetilde A$ and Plünnecke's inequality give

~~~math
            NH\le\ln|10\cdot\widetilde A|
                  \le\ln |A|+40 B\ln2\le S+40 B\ln2 .
~~~

Thus $nH\le S+O(1+w/r)$ by $n-N\le w+r$ and $rH=O(1)$. Multiplying by $w/n$ gives $wH\le (w/n)S+O(1)$. This suffices for (20) when $d\to\infty$.

If the comparison $wH\le(w/n)S+o(d)$ fails along any sequence, we can therefore pass to bounded $d$. There are only finitely many possible minimal polynomials in bounded degree with $H\le1$, so pass to a single fixed source $\alpha$. Write $`S_j(\alpha)=\ln |A_j(\alpha)|`$. On this subsequence $`S=S_n(\alpha)`$ by lifting, so the preceding bound on $nH$ gives $`\liminf S_n(\alpha)/n\ge H`$ along the subsequence. The full sequence $`S_j(\alpha)`$ is subadditive by concatenation. Consequently its normalized limit exists and equals its infimum, which must be at least $H$. This gives $`S_n(\alpha)\ge nH`$ at each of these lengths, a contradiction. This proves the uniform error in (20). As $\ln(2r/3)\ge\ln(4/3)>0$, it gives (19) for positive counts. The zero case is immediate.

### A bounded loss versus a diverging loss

Return to $w=\lceil\sqrt n\rceil$. Uniform exponential growth is equivalent to the existence of a fixed $r\ge2$ for which the displayed difference tends to positive infinity uniformly in the eligible multipliers on a density-one set of primes.

~~~math
          \boxed{\displaystyle
             \frac{\lceil\sqrt n\rceil}{n}\ln|A_n(x)|
                              -\ln(1+D^*_{r,1}).}                    \tag{22}
~~~

It suffices to test the restricted order range. Under uniform growth choose $r$ large enough that (15) is impossible, so the first term alone tends to infinity. Under failure take the fixed source for this $r$ used in (18). At its reductions $`S=nH+O_\alpha(\ln n)`$ by the embedding box bound and the all-length lower bound. Hence (18) bounds (22) by a constant depending on the fixed source on a positive proportion of primes in every sufficiently large dyadic interval.

In particular at any prescribed upper bound for (22), only finitely many source polynomials are possible for all sufficiently large $n$. If $`D^*_{r,1}>0`$ this follows from (20), the fixed bound on $H$ and the elementary coefficient bound. If $`D^*_{r,1}=0`$, the [all-prime growth estimate](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and the degree estimate imply $S/n\gg(\ln(2n))^{-3}$, so (22) diverges in this case. Finiteness for each bounded loss still leaves the uniform divergence in (22) open.

There is an unconditional growth rate for the loss as a function of the **stride**. For some absolute $c>0$, if $r$ is sufficiently large and (17) has even one nonzero multiplier at $L=1$, then

~~~math
        \frac wn S-\ln(1+D^*_{r,1})
                         \ge \exp(c r^{1/3}\ln r).                   \tag{23}
~~~

Indeed $H\le 1/r$ for large $n$ by (21). Thus $d$ tends to infinity with $r$, and the degree estimate gives $\ln d\gg r^{1/3}\ln\ln d$. First use $\ln d\gg r^{1/3}$ and substitute back to get $\ln d\gg r^{1/3}\ln r$. Apply (20). For $w=\lceil\sqrt n\rceil$ and each sufficiently large fixed $r$ the same bound holds for zero counts once $n$ is sufficiently large depending on $r$. The missing quantifier in (22) is divergence with $n$ at a single fixed stride.
